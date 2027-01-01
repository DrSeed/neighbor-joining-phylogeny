# Neighbour-Joining Phylogeny From Scratch

> The tree-building algorithm is rarely what gets your tree wrong. The distances you fed it are.

## Demo Output

![Demo](figures/demo.png)

Produced from simulated alignments by `demo.py`: a neighbour-joining tree with bootstrap support, how raw sequence difference saturates against true divergence, and how often each distance recovers the true topology as the alignment gets longer.

## Why This Exists

Neighbour-joining is three steps that get discussed as one. Turn an alignment into distances. Turn distances into a topology. Decide which branches to believe. The middle step is a tidy O(n³) algorithm with a proof of correctness *given correct distances*. The first step is where the biology hides, and it is the step people skip past. Here the true tree is known, so every claim is checkable.

## How It Works

| Function | What it does |
|----------|--------------|
| `simulate_alignment` / `evolve` | Evolves sequences down a known tree under Jukes-Cantor |
| `p_distance` | The raw proportion of differing sites |
| `jc69_distance` | Corrects for multiple hits: substitutions that happened and were overwritten |
| `neighbor_joining` | Saitou & Nei's algorithm, including the Q matrix that stops long branches pairing up on raw distance alone |
| `tree_splits` / `robinson_foulds` | Compares topologies by the bipartitions their internal edges induce |
| `bootstrap_support` | Resamples alignment columns and counts how often each branch reappears |

The simulated tree has eight taxa, two of which (A and G) sit on branches 0.50 substitutions per site long, in different clades. That is the textbook setup for long-branch attraction.

## Results

20 replicates per alignment length. "Exact" means Robinson-Foulds distance 0 — the inferred topology is the true one.

| Alignment | JC69: true topology | mean RF | p-distance: true topology | mean RF |
|-----------|---------------------|---------|---------------------------|---------|
| 100 bp   | 70%  | 0.60 | 15% | 3.80 |
| 200 bp   | 90%  | 0.40 | 10% | 3.60 |
| 500 bp   | 95%  | 0.30 | 0%  | 4.50 |
| 1,000 bp | 100% | 0.00 | 5%  | 4.30 |
| 2,000 bp | 100% | 0.00 | 0%  | 4.20 |

Read the two halves of that table against each other. Corrected distances converge: by 1,000 bp every run recovers the true tree. Uncorrected distances do not converge on anything. They are no better at 2,000 bp than at 100, because the problem is not noise — it is bias, and more data estimates a biased quantity more precisely.

The saturation panel shows where the bias comes from. At a true distance of 1.5 substitutions per site, the raw p-distance reads 0.651, because it cannot exceed 0.75 however far apart two sequences drift. The JC69 correction reads 1.519.

On a single 1,000 bp alignment, the JC69 tree matched the truth exactly (RF = 0) and every branch had 100% bootstrap support. The p-distance tree from *the same alignment* had RF = 4, pulling A and G together — and its two wrong branches also had 100% bootstrap support.

## When NOT to Use This

- **Serious phylogenetics.** Use IQ-TREE, RAxML or MrBayes. Maximum likelihood with a fitted substitution model beats distance methods, and model selection matters.
- **Anything beyond Jukes-Cantor's assumptions.** JC69 assumes all substitutions are equally likely and all sites evolve at the same rate. Real sequences show transition/transversion bias, base composition skew and rate heterogeneity; use K80, GTR or GTR+Γ.
- **Large taxon sets.** This implementation is O(n³) in dense NumPy. Past a few hundred taxa, use RapidNJ or FastTree.
- **Trees whose root matters.** Neighbour-joining gives an unrooted tree. The root in the figure is drawn, not inferred.

## The Uncomfortable Truth

The bootstrap resamples your columns, not your assumptions. Every replicate in the p-distance analysis inherited the same saturated distances, so every replicate attracted the same two long branches, so the wrong branch got 100% support. High bootstrap values mean "the data say this consistently". With a mis-specified distance, that is precisely the problem.

## Further Reading

- Jukes T. H. & Cantor C. R. "Evolution of protein molecules." In: Mammalian Protein Metabolism (1969).
- Felsenstein J. "Cases in which parsimony or compatibility methods will be positively misleading." Systematic Zoology (1978).
- Robinson D. F. & Foulds L. R. "Comparison of phylogenetic trees." Mathematical Biosciences (1981).
- Felsenstein J. "Confidence limits on phylogenies: an approach using the bootstrap." Evolution (1985).
- Saitou N. & Nei M. "The neighbor-joining method: a new method for reconstructing phylogenetic trees." Molecular Biology and Evolution (1987).
