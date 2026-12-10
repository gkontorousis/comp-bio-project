# Notes about the experimental design and project

1. Does it make sense to take the MAP of the reference genome and apply regular BLAST as a baseline method to compare our probabilistic model method against?

2. What length queries should we be using to evaluate our algorithm? I think we now use 50, 100 and 200 base pair lengths, but perhaps we should instead do something like 100, 200, 500, 1000, 2000, 5000, 10_000, 100_000 ?

3. Reading the paper from [Blanchette](https://pmc.ncbi.nlm.nih.gov/articles/PMC534665/#sec5) it mentions this HKY model for simulating the evolutionary change of the ancestral genome to different modern extant genomes. Could and should we use the insertion/deletion probabilities by this HKY model for our pair-HMM model, or it is not related or applicable here?

4. Are we doing both forward and backward strands from the single FASTA file and if yes how is this working?


# Notes when Reading over the report:

## 1. Introduction

- Currently the introduction describes the experiment we did and our goal, but we need to setup the problem and motivate it better. Need to find a few more papers that situate the problem of searching for a given concrete query sequence within a probabilstic reference genome. Discuss when such reference genome is the case like when genome assembly is ambiguous at certain positions (polymorphic sites) or we have inferred ancestral sequences. Why ancestral sequences are probabilistic, and why it is useful and valuable to be able to do this search (that our BLAST-like method is trying to accomplish)

- Why does and how does reference [3] relate here?

## 1.1 Prior work and study questions
- Our method is heavily inspired by BLAST and its different versions. We should mention the papers by Altschul and the Zhang and relate it to how our method works. But currently it reads more like a listing off of different papers without connecting it as well to our method. 
- I would like in a separate document (.md) to explicitly point out where in each referenced paper i can read and verify that its inclusion is valid (ie what we quote from it is actually in the paper)
- Need to decide whether to state the commonalities with our method and the standard BLAST method here, and then explicitly highlight the differences in section 2 methods or instead blend everything in the methods section


## 2 Methods

### 2.1 
We should first start off by defining what "optimally aligning" the query with a probabilistic sequence means. So we should frame it as the first part, relate it to regular blast and highlight how the probabilistic nature of the reference genome requires this new definition.

 - Is this optimal alignment maximizing the score based on our pair-HMM?
 - why does the pair-HMM start and end its alignment in state M? Is this a good choice, or should we change it?
 - We should be introducing the inspiration, logic and reasoning for choosing a pair-HMM for modeling the scorer instead of just stating it
 - Also should explain the transition probabilities and how they map logically
 - Need to describe the background model and base the use of this ratio of H1 / H0 in some relevant papers

 Then explain why we use viterbi

The use of mermaid diagrams for displaying the pair-HMM and how it is using the probabilistic reference genome would be very useful

### 2.2
The seed extension part is very similar or the same with the BLAST algorithm so we can be more brief about some parts

Be a bit more explicit on how the w-mers indexing works. What values of w-mers 

Overall the methods section needs to go into more details about how and why the pair-HMM is used, how we score and what it means to align a probabilistic reference genome with the query and have some visuals for the indexing and HMM


## Evaluation

- Should clarify why and how the generator for sampling queries from the reference genome to test our method is different from the scorer model
- what is source confidence?
- What is weighted vs called seeds? This is never defined or explained, just stated
- explain how the blastn was applied given the probabilistic reference genome. Explain how we just took the most probable base for the reference genome and used regular blastn. 
- explain this use of 1% false-hit rate and why it was done

- what is the difference between seed and anchor recovery and how does recording how many gapped DP cells were visited a valuable metric?
- i am curious why called seeds was faster than weighted seeds in search

As mentioned in the overall notes also, we should use much greater range of query lengths to evaluate our methods

How does evaluation and results sections differ? Meaning what is their respective goals and what different things are they addressing?

## Results
- What is a 95% source-block bootstrap interval? What is a source-block bootstrap interval? 
- what is source confidence? Is it the confidence that the reference genome had?

- I don't understand the 4.2 test and what it means to give Vitervi the "true reference span"

- again what is anchors vs seeds?


## Discussion
- I need to understand the results better to give good comments but some follow
- The order of magnitude faster `blastn` can be explained by the fact that we use a compiled cli tool that is bound to have optimizations making it much faster than our python implementation


We should have an appendix and specify there more of the details for what we chose for our tunable parameters like the X-drop, the cutoff and how, how we used the BLAST cli tool and where we got it from etc etc







