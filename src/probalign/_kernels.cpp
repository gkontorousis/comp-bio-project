#include <algorithm>
#include <array>
#include <cmath>
#include <cstdint>
#include <limits>
#include <vector>

namespace {
constexpr double impossible = -std::numeric_limits<double>::infinity();
constexpr int M = 0, I = 1, D = 2;
using Scores = std::array<double, 3>;
constexpr Scores empty{impossible, impossible, impossible};

double log_add(double a, double b) {
    if (a == impossible) return b;
    if (b == impossible) return a;
    const double high = std::max(a, b), low = std::min(a, b);
    return high + std::log1p(std::exp2(low - high)) * 1.4426950408889634074;
}

struct Diagonal {
    int first = 0;
    std::vector<Scores> cells;

    const Scores& get(int q) const {
        const auto offset = static_cast<unsigned>(q - first);
        return offset < cells.size() ? cells[offset] : empty;
    }
};

struct Trace {
    int first;
    std::vector<unsigned char> prior;
};
}

extern "C" double forward(
    const int8_t* query, int n, const double* match, int stride, int start, int m,
    const double* a, double insertion
) {
    std::vector<Scores> previous(m + 1, empty), current(m + 1, empty);
    for (int i = 1; i <= n; ++i) {
        const double* emissions = match + query[i - 1] * stride + start;
        for (int j = 1; j <= m; ++j) {
            const auto& diagonal = previous[j - 1];
            const auto& up = previous[j];
            const auto& left = current[j - 1];
            current[j] = {
                emissions[j - 1] + (i == 1 && j == 1 ? 0 :
                    log_add(log_add(diagonal[M] + a[0], diagonal[I] + a[3]), diagonal[D] + a[6])),
                insertion + log_add(up[M] + a[1], up[I] + a[4]),
                log_add(left[M] + a[2], left[D] + a[8])
            };
        }
        previous.swap(current);
    }
    return previous[m][M];
}

extern "C" int ungapped(
    const int8_t* query, int n, const double* match, int m, int q, int r, int w,
    double mm, double finish, double drop, double threshold, int budget,
    int* visited, int* offset
) {
    if (w > 1 && mm == impossible) return 0;
    if (w > budget) return -1;
    *visited = w;
    double seed = w > 1 ? (w - 1) * mm : 0.0;
    for (int k = 0; k < w; ++k) seed += match[query[q + k] * m + r + k];
    if (seed == impossible) return 0;
    int left_bases = 0, right_bases = 0;
    double gain = 0.0;
    for (int step : {-1, 1}) {
        int k = step == -1 ? -1 : w;
        int bases = 0, best_bases = 0;
        double score = 0.0, best = 0.0;
        for (; q+k >= 0 && q+k < n && r+k >= 0 && r+k < m; k += step) {
            if (*visited == budget) return -1;
            ++*visited;
            score += match[query[q + k] * m + r + k] + mm;
            if (score == impossible || best - score > drop) break;
            ++bases;
            if (score > best) {
                best = score;
                best_bases = bases;
            }
        }
        gain += best;
        (step == -1 ? left_bases : right_bases) = best_bases;
    }
    *offset = (w + left_bases + right_bases - 1) / 2 - left_bases;
    return seed + gain + finish >= threshold;
}

extern "C" int extend_with_budget(
    const int8_t* query, int n, const double* match, int m, int anchor_q, int anchor_r,
    int direction, const double* a, double insertion, double drop, int64_t budget,
    int64_t* visited, int* best_q, int* best_r, double* best, char* ops
) {
    const int max_q = direction == 1 ? n - anchor_q - 1 : anchor_q;
    const int max_r = direction == 1 ? m - anchor_r - 1 : anchor_r;
    Diagonal previous{0, {{0.0, impossible, impossible}}}, two_back, current;
    std::vector<Trace> trace(1);
    const auto transition = [&](int from, int to) {
        return direction == 1 ? a[3 * from + to] : a[3 * to + from];
    };
    const double mm = transition(M, M), im = transition(I, M), dm = transition(D, M);
    const double mi = transition(M, I), ii = transition(I, I);
    const double md = transition(M, D), dd = transition(D, D);
    for (int distance = 1; !previous.cells.empty() || !two_back.cells.empty(); ++distance) {
        int low = distance, high = -1;
        if (!previous.cells.empty()) {
            low = previous.first;
            high = previous.first + static_cast<int>(previous.cells.size());
        }
        if (!two_back.cells.empty()) {
            low = std::min(low, two_back.first + 1);
            high = std::max(high, two_back.first + static_cast<int>(two_back.cells.size()));
        }
        low = std::max(low, distance - max_r);
        high = std::min(high, max_q);
        current.first = low;
        current.cells.assign(std::max(0, high - low + 1), empty);
        trace.push_back({low, std::vector<unsigned char>(current.cells.size())});
        int first_live = high + 1, last_live = -1;
        for (int q = low; q <= high; ++q) {
            const int r = distance - q;
            const auto& diagonal = q && r ? two_back.get(q - 1) : empty;
            const auto& up = q ? previous.get(q - 1) : empty;
            const auto& left = r ? previous.get(q) : empty;
            if (diagonal == empty && up == empty && left == empty) continue;
            if (*visited == budget) return -1;
            ++*visited;
            const Scores to_match{diagonal[M] + mm, diagonal[I] + im, diagonal[D] + dm};
            const auto match_from = std::max_element(to_match.begin(), to_match.end());
            double match_score = *match_from;
            if (match_score != impossible) {
                match_score += match[query[anchor_q + direction * q] * m + anchor_r + direction * r];
            }
            if (match_score > *best) {
                *best = match_score;
                *best_q = q;
                *best_r = r;
            }
            const double from_mi = up[M] + mi, from_ii = up[I] + ii;
            const double from_md = left[M] + md, from_dd = left[D] + dd;
            Scores scores{match_score, std::max(from_mi, from_ii) + insertion,
                          std::max(from_md, from_dd)};
            for (double& score : scores) if (score < *best - drop) score = impossible;
            if (scores == empty) continue;
            current.cells[q - low] = scores;
            trace.back().prior[q - low] = static_cast<unsigned char>(
                (match_from - to_match.begin()) |
                ((from_mi >= from_ii ? M : I) << 2) |
                ((from_md >= from_dd ? M : D) << 4)
            );
            first_live = std::min(first_live, q);
            last_live = q;
        }
        if (last_live < 0) {
            current.cells.clear();
        } else {
            current.cells.erase(current.cells.begin(), current.cells.begin() + first_live - low);
            current.cells.resize(last_live - first_live + 1);
            current.first = first_live;
        }
        std::swap(two_back, previous);
        std::swap(previous, current);
    }
    int q = *best_q, r = *best_r, state = M, length = 0;
    while (q || r) {
        ops[length++] = "MID"[state];
        const auto& cell = trace[q + r];
        const int prior = (cell.prior[q - cell.first] >> (2 * state)) & 3u;
        q -= state != D;
        r -= state != I;
        state = prior;
    }
    std::reverse(ops, ops + length);
    return length;
}
