import itertools
import math
import tempfile
import unittest
from dataclasses import replace
from pathlib import Path
from unittest.mock import patch

import numpy as np

from probalign.blast import btop_operations
from probalign.dp import Alignment, anchored_viterbi, exact_viterbi, fixed_forward
from probalign.evaluate import SeedObserver, apply_reporting_cutoff, per_query, reporting_cutoff
from probalign.hits import aligned_pairs
from probalign.index import IndexLimit, build_index, cached_index
from probalign.io import (
    ALPHABET, Reference, base_codes, read_fasta, read_jsonl, read_reference, reverse_complement,
)
from probalign.model import CONSUMES, M, OPERATIONS, HMMParameters, path_score, scoring_model
from probalign.search import SearchParameters, Searcher
from probalign.simulate import SimulationParameters, generate_benchmark


def enumerate_paths(query, reference, params):
    """Enumerate paths in probability space, independent of the score recurrence."""
    transitions = params.transitions()
    uniform = (0.25,) * 4
    codes = [ALPHABET.index(letter) for letter in query]
    emissions = [
        [sum(prob * (1 - params.epsilon if b == q else params.epsilon / 3)
             for b, prob in enumerate(profile)) for profile in reference.probabilities]
        for q in codes
    ]

    def paths(i, j, last, probability, ops, matched, qi, rj):
        if last == M:
            length = i - qi
            query_probability = (1 - params.r) * params.r ** length * 0.25 ** length
            yield math.log2(probability * params.omega / query_probability), (qi, i, rj, j), matched, ops
        for state, (di, dj) in enumerate(CONSUMES):
            move = transitions[last][state]
            if not move or i + di > len(query) or j + dj > len(reference.called):
                continue
            emit = emissions[i][j] if state == M else uniform[codes[i]] if di else 1.0
            if emit:
                pairs = matched | {(i, j)} if state == M else matched
                yield from paths(i + di, j + dj, state, probability * move * emit,
                                 ops + OPERATIONS[state], pairs, qi, rj)

    for i in range(len(query)):
        for j in range(len(reference.called)):
            if emissions[i][j]:
                yield from paths(i + 1, j + 1, M, emissions[i][j], "M", {(i, j)}, i, j)


class ReferenceTests(unittest.TestCase):
    def test_normalization_and_uncertain_calls(self):
        reference = Reference.from_calls("aC", [0.10, 1.0])
        np.testing.assert_allclose(reference.probabilities.sum(axis=1), 1.0)
        np.testing.assert_allclose(reference.probabilities[0], [0.10, 0.30, 0.30, 0.30])
        self.assertEqual(reference.map_sequence(), "CC")
        with self.assertRaisesRegex(ValueError, "finite"):
            Reference.from_calls("A", [math.nan])
        with self.assertRaisesRegex(ValueError, "unsupported"):
            Reference.from_calls("AN", [1.0, 0.5])

    def test_raw_and_fasta_inputs(self):
        with tempfile.TemporaryDirectory() as directory:
            path = Path(directory) / "sequence.fa"
            confidence = Path(directory) / "sequence.conf"
            confidence.write_text("0.95 0.80\n1.00\n")
            for content in ("AC\nG\n", ">ref\nACG\n"):
                path.write_text(content)
                self.assertEqual(read_reference(path, confidence).called, "ACG")
            path.write_text(">one\nACG\n>one\nGTA\n")
            with self.assertRaisesRegex(ValueError, "duplicate"):
                list(read_fasta(path))


class ScoringTests(unittest.TestCase):
    def test_dynamic_programs_against_path_enumeration(self):
        rng = np.random.default_rng(2026)
        params = HMMParameters(alpha_i=0.10, alpha_d=0.06, beta_i=0.2, beta_d=0.4,
                               omega=0.13, r=0.79, background="uniform")
        for _ in range(12):
            query = "".join(rng.choice(list(ALPHABET), size=5))
            called = "".join(rng.choice(list(ALPHABET), size=4))
            reference = Reference.from_calls(called, rng.uniform(0.4, 0.99, len(called)))
            model = scoring_model(reference, params)
            paths = list(enumerate_paths(query, reference, params))
            local = exact_viterbi(query, model)
            self.assertAlmostEqual(local.score, max(row[0] for row in paths))
            self.assertAlmostEqual(local.score, path_score(
                query, model, local.query_start, local.reference_start, local.ops,
            ))
            fixed = [score for score, ends, _, _ in paths if ends == (0, 5, 0, 4)]
            self.assertAlmostEqual(exact_viterbi(query, model, local=False).score, max(fixed))
            self.assertAlmostEqual(fixed_forward(query, model), math.log2(sum(2**s for s in fixed)))
            for anchor in itertools.product(range(5), range(4)):
                expected = max(score for score, _, pairs, _ in paths if anchor in pairs)
                anchored = anchored_viterbi(base_codes(query), model, *anchor)
                self.assertAlmostEqual(anchored.score, expected)
                self.assertAlmostEqual(anchored.score, path_score(
                    query, model, anchored.query_start, anchored.reference_start, anchored.ops,
                ))

    def test_impossible_and_substitution(self):
        reference = Reference.from_calls("AA", [1.0, 1.0])
        strict = scoring_model(reference, HMMParameters(epsilon=0, background="uniform"))
        self.assertIsNone(exact_viterbi("C", strict))
        self.assertIsNone(anchored_viterbi(base_codes("C"), strict, 0, 0))
        self.assertEqual(fixed_forward("C", strict.interval(0, 1)), -math.inf)
        tolerant = scoring_model(reference, HMMParameters(epsilon=0.02, background="uniform"))
        result = exact_viterbi("C", tolerant)
        self.assertAlmostEqual(result.score, math.log2(0.02 / 3 / (0.99 * 0.25)))

    def test_legacy_eta_preserves_nonempty_null(self):
        reference = Reference.from_calls("A", [1.0])
        legacy = HMMParameters(eta=0.01, background="uniform")
        self.assertAlmostEqual(
            fixed_forward("A", scoring_model(reference, legacy)),
            math.log2(0.98 / 0.25),
        )
        with self.assertRaisesRegex(ValueError, "either r or legacy eta"):
            HMMParameters(r=0.99, eta=0.01)

    def test_xdrop_can_prune_a_gapped_recovery(self):
        left, right = "ACGTGACTGA", "CCTGGTACATCG"
        reference = Reference.from_calls(left + "GGG" + right, [1.0] * 25)
        model = scoring_model(reference, HMMParameters(background="uniform"))
        query = left + right
        codes = base_codes(query)
        exact = anchored_viterbi(codes, model, 3, 3)
        self.assertEqual(exact.ops, "M" * len(left) + "DDD" + "M" * len(right))
        self.assertAlmostEqual(anchored_viterbi(codes, model, 3, 3, 12.0).score, exact.score)
        self.assertLess(anchored_viterbi(codes, model, 3, 3, 5.0).score, exact.score)


class IndexTests(unittest.TestCase):
    def test_multiple_pilot_lengths_share_one_dictionary(self):
        reference = Reference.from_calls("ACGT" * 4, [1.0] * 16)
        lengths = [3, 5, 7, 11, 13]
        cutoffs = {length: 0.8**length for length in lengths}
        index = build_index(reference, lengths, "weighted", cutoffs)
        for length in lengths:
            word = reference.called[:length]
            cutoff = index.search_log_cutoff(length, cutoffs[length])
            self.assertEqual(list(index.lookup(word, cutoff)),
                             [(start, 0.0) for start in range(0, 17 - length, 4)])

    def test_weighted_dictionary_matches_exhaustive_words(self):
        reference = Reference.from_calls("ATCGT", [0.95, 0.95, 0.55, 1.0, 1.0])
        cutoffs = {1: 0.55, 2: 0.05, 3: 0.8**3, 5: 0.8**5}
        index = build_index(reference, list(cutoffs), "weighted", cutoffs)
        for length, threshold in cutoffs.items():
            cutoff = index.search_log_cutoff(length, threshold)
            for bases in itertools.product(ALPHABET, repeat=length):
                word = "".join(bases)
                expected = {}
                for start in range(len(reference.called) - length + 1):
                    probability = math.prod(
                        reference.probabilities[start + offset, ALPHABET.index(base)]
                        for offset, base in enumerate(bases)
                    )
                    if probability >= threshold:
                        expected[start] = math.log2(probability)
                actual = dict(index.lookup(word, cutoff))
                self.assertEqual(set(actual), set(expected), (word, threshold))
                for start, log_probability in actual.items():
                    self.assertAlmostEqual(log_probability, expected[start])
        self.assertFalse(list(index.lookup("ATC", index.search_log_cutoff(3, 0.8**3))))
        self.assertTrue(list(index.lookup("ATCGT", index.search_log_cutoff(5, 0.8**5))))
        self.assertIn(1, dict(index.lookup("TG", index.search_log_cutoff(2, 0.05))))
        with self.assertRaisesRegex(ValueError, "below the build cutoff"):
            index.search_log_cutoff(2, 0.01)

    def test_cache_and_incomplete_build(self):
        reference = Reference.from_calls("ACGTT", [0.9] * 5)
        with tempfile.TemporaryDirectory() as directory:
            cache = Path(directory)
            with self.assertRaises(IndexLimit):
                cached_index(cache, reference, [2], "weighted", {2: 0.1}, max_occurrences=1)
            self.assertEqual(list(cache.iterdir()), [])
            first, path = cached_index(cache, reference, [2], "weighted", {2: 0.1})
            loaded, reused = cached_index(cache, reference, [2], "weighted", {2: 0.1})
            self.assertEqual(path, reused)
            np.testing.assert_array_equal(loaded.positions, first.positions)
            path.write_bytes(b"broken file")
            rebuilt, _ = cached_index(cache, reference, [2], "weighted", {2: 0.1})
            np.testing.assert_array_equal(rebuilt.positions, first.positions)


class SearchTests(unittest.TestCase):
    def setUp(self):
        self.word = "GACTGTTACCTGGACCTGAATCGC"
        called = "TTTTGG" + self.word + "AAAA" * 10 + self.word + "TGCA"
        self.reference = Reference.from_calls(called, [0.99] * len(called))
        self.index = build_index(self.reference, [5], "weighted", {5: 0.1})
        self.settings = SearchParameters(word_length=5, t_u=None, report_cutoff=15)
        self.hmm = HMMParameters(background="uniform")

    def test_search_supplied_orientation_and_locus_ties(self):
        engine = Searcher(self.reference, self.index, self.settings, self.hmm)
        result = engine.align("query", self.word)
        self.assertEqual(result["status"], "complete")
        hits = result["hits"]
        self.assertEqual((hits[0]["strand"], hits[0]["reference_start"], hits[0]["cigar"]),
                         ("+", 6, f"{len(self.word)}M"))
        self.assertEqual(hits[1]["reference_start"], 6 + len(self.word) + 40)
        self.assertGreaterEqual(hits[0]["forward_segment_log_odds_bits"] + 1e-12,
                                hits[0]["viterbi_log_odds_bits"])
        self.assertEqual(next(aligned_pairs(hits[0])), (0, 6))
        reverse = engine.align("reverse", reverse_complement(self.word))
        self.assertFalse(any(hit["reference_start"] == 6 for hit in reverse["hits"]))

    def test_gapped_search_and_no_hit_status(self):
        left, right = "ACGTGACTGA", "CCTGGTACATCG"
        called = "AAC" + left + "GGG" + right + "CCC"
        reference = Reference.from_calls(called, [1.0] * len(called))
        index = build_index(reference, [5], "conventional", {})
        engine = Searcher(reference, index, self.settings, self.hmm)
        result = engine.align("gapped", left + right, include_strings=True)
        hit = result["hits"][0]
        self.assertEqual(hit["cigar"], "10M3D12M")
        self.assertEqual(hit["reference_start"], 3)
        self.assertEqual(hit["aligned_query"], left + "---" + right)
        no_hit = engine.align("short", "A")
        self.assertEqual((no_hit["status"], no_hit["stop_reason"], no_hit["hits"]),
                         ("complete", None, []))
        limited = Searcher(self.reference, self.index, replace(self.settings, max_dp_cells=1), self.hmm)
        stopped = limited.align("limited", self.word)
        self.assertEqual((stopped["status"], stopped["stop_reason"]), ("incomplete", "dp_cell_limit"))
        uncapped = Searcher(self.reference, self.index, replace(self.settings, max_dp_cells=None), self.hmm)
        finished = uncapped.align("limited", self.word)
        self.assertEqual((finished["status"], finished["stop_reason"]), ("complete", None))
        self.assertGreater(finished["counts"]["gapped_dp_cells"], 1)
        self.assertEqual(finished["hits"], Searcher(self.reference, self.index, self.settings, self.hmm)
                         .align("limited", self.word)["hits"])

    def test_truth_observer_and_recovery(self):
        query = self.word
        truth = {"query_id": "q", "query_length": len(query), "kind": "positive", "strand": "+",
                 "source_start": 6, "source_end": 6 + len(query),
                 "query_to_reference": list(range(6, 6 + len(query)))}
        observer = SeedObserver(truth, 5)
        result = Searcher(self.reference, self.index, self.settings, self.hmm).align(
            "q", query, observe=observer,
        )
        self.assertTrue(observer.seed_on_truth)
        self.assertTrue(observer.anchor_on_truth)
        self.assertEqual(per_query(truth, result)["pair_recall"], 1)
        self.assertFalse(per_query(truth, {**result, "status": "incomplete"})["top1"])

    def test_locus_coverage_is_independent_of_traceback_precision(self):
        truth = {"query_id": "q", "query_length": 4, "kind": "positive", "strand": "+",
                 "source_start": 100, "source_end": 104, "query_to_reference": [100, 101, 102, 103]}
        hit = {"strand": "+", "query_start": 1, "query_end": 4, "reference_start": 100,
               "reference_end": 103, "cigar": "3M", "query_coverage": .75}
        result = {"status": "complete", "hits": [hit]}
        row = per_query(truth, result)
        self.assertTrue(row["top1"])
        self.assertEqual(row["pair_precision"], 0)
        self.assertEqual(row["pair_recall"], 0)
        self.assertFalse(per_query(truth, {"status": "complete", "hits": [
            {**hit, "reference_start": 101, "reference_end": 103, "cigar": "2M"},
            {**hit, "reference_start": 103, "reference_end": 104, "cigar": "1M"},
        ]})["top5"])

    def test_calibration_with_tied_negative_scores(self):
        truths = [{"query_id": str(i), "kind": "negative"} for i in range(4)]
        results = [
            {"query_id": str(i), "status": "complete", "hits": [{"viterbi_log_odds_bits": s}]}
            for i, s in enumerate((20, 12, 12, 9))
        ]
        cutoff = reporting_cutoff(truths, results, rate=0.5)
        self.assertGreater(cutoff, 12)
        self.assertEqual(sum(bool(row["hits"]) for row in apply_reporting_cutoff(results, cutoff)), 1)

    def test_one_traceback_and_forward_score_per_endpoint_group(self):
        query = "CAAG"
        reference = Reference.from_calls("CAAAG", [.98, .99, .55, .99, .98])
        index = build_index(reference, [1], "conventional", {})
        engine = Searcher(reference, index, SearchParameters(word_length=1, report_cutoff=-100),
                          self.hmm)
        first, second = Alignment(0, 4, 0, 5, 0, "MDMMM"), Alignment(0, 4, 0, 5, 0, "MMDMM")
        scores = {aln.ops: path_score(query, engine.model, 0, 0, aln.ops)
                  for aln in (first, second)}
        expected = "2M1D2M" if scores[second.ops] > scores[first.ops] else "1M1D3M"
        for paths in ((first, second), (second, first)):
            with patch("probalign.search.library", None), patch(
                "probalign.search.ungapped_anchor",
                side_effect=lambda *args: (args[2], args[3]) if args[2] in (0, 3) else None,
            ), patch("probalign.search.anchored_viterbi", side_effect=paths), patch(
                "probalign.search.forward_interval", return_value=20.0,
            ) as forward:
                result = engine.align("q", query, raw=True)
            self.assertEqual(len(result["hits"]), 1)
            self.assertEqual(result["hits"][0]["cigar"], expected)
            self.assertEqual(result["counts"]["forward_cells"], 20)
            forward.assert_called_once()

    def test_forward_can_promote_a_weaker_viterbi_candidate(self):
        with patch("probalign.search.library", None), patch("probalign.search.path_score",
            side_effect=lambda seq, model, q, r, ops, **kw: 20.0 if r == 6 else 10.0,
        ), patch("probalign.search.forward_interval",
            side_effect=lambda seq, model, q0, q1, r0, r1, transitions: 30.0 if r0 == 6 + len(self.word) + 40 else 22.0,
        ):
            result = Searcher(self.reference, self.index, replace(self.settings, report_cutoff=25),
                              self.hmm).align("q", self.word)
        self.assertEqual(len(result["hits"]), 1)
        self.assertEqual(result["hits"][0]["reference_start"], 6 + len(self.word) + 40)

    def test_btop_preserves_insertions_and_deletions(self):
        self.assertEqual(btop_operations("2A-3-C1AT"), "MMIMMMDMM")


class SimulationTests(unittest.TestCase):
    def test_reproducible_independent_dataset(self):
        called = "ACGTGCACTA" * 60
        r = Reference.from_calls(called, np.random.default_rng(15).uniform(0.4, 1.0, len(called)))
        settings = SimulationParameters(
            block_size=100, spans=(12, 18), development_per_group=2, test_per_group=2,
            controls_per_span=2, diagnostic_queries=2,
        )
        with tempfile.TemporaryDirectory() as directory:
            out = Path(directory)
            first, second = out / "first", out / "second"
            summary = generate_benchmark(r, HMMParameters(), settings, first)
            generate_benchmark(r, HMMParameters(), settings, second)
            self.assertEqual(summary["query_counts"]["test"], {"positive": 36, "negative": 4})
            self.assertFalse(set(summary["blocks"]["development"]) & set(summary["blocks"]["test"]))
            self.assertEqual((first / "test.fa").read_bytes(), (second / "test.fa").read_bytes())
            for truth in read_jsonl(first / "test.truth.jsonl"):
                if truth["kind"] == "positive":
                    mapping = truth["query_to_reference"]
                    self.assertEqual(len(mapping), truth["query_length"])
                    self.assertEqual(truth["source_block"], (truth["source_end"] - 1) // 100)
                    self.assertEqual(truth["strand"], "+")
                    if truth["noise"] == "none":
                        expected = list(range(truth["source_start"], truth["source_end"]))
                        self.assertEqual(mapping, expected)


if __name__ == "__main__":
    unittest.main()
