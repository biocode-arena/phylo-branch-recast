# Design card: branch-recast (phylo)

> Algorithmic similarity and reference-relative distinctiveness only. Scores depend on the ontology version and the named reference library; they are not percentages, not evidence of code copying or of access to source code, and an unexplained component is not evidence of novelty. draft ontology, not reviewed by a domain expert

## Resemblance (method level)

| Reference | S at method level | Share of components explained alone |
|---|---|---|
| fasttree | 0.595 | 0.646 |
| raxml-ng-fast | 0.607 | 0.531 |
| veryfasttree | 0.595 | 0.646 |
| iqtree-fast | 0.789 | 0.719 |
| veryfasttree-cuda | 0.595 | 0.646 |

iqtree-fast explains the largest share of this tool's components alone (0.719).

## Outside the library

RUS is 0.156: the slot-weighted share of this tool's components whose method no reference tool uses.

Counting the 3 unmapped items as explained gives RUS 0.156; counting them as unexplained gives 0.227.

The reference tools score 0.000 to 0.139 against each other; this tool is above that range. Leave-one-out RUS of each reference, scored against the other references: fasttree 0.000, raxml-ng-fast 0.083, veryfasttree 0.000, iqtree-fast 0.139, veryfasttree-cuda 0.000. Each reference is scored against the other 4 references and this tool against all 5, so the two numbers are not on equal terms.

By prior-art tier: published_in_field 0.156, related_in_field 0.000, textbook 0.000, none_recorded 0.000. The tier none_recorded means that the prior-art file records no earlier use; it is not evidence that none exists.

Components that no reference tool explains:

| Slot | Concept | Prior-art tier | Basis | Evidence |
|---|---|---|---|---|
| topology_search | `topology_search/stochastic_search/iterated_perturbation_search/random_nni_perturbation` | published_in_field | IQ-TREE perturbs a tree of its candidate set by 0.5(n-3) random NNIs, hill-climbs, and stops after 100 unsuccessful perturbations; its predecessor IQPNNI removed a random fraction of taxa and reinserted them by important quartet puzzling. | main.cpp:766-766; main.cpp:774-774; main.cpp:782-782; main.cpp:787-787; main.cpp:788-788 |
| model_selection | `model_selection/model_comparison/information_criterion_search/bic` | published_in_field | ModelFinder ranks models by AIC, AICc or BIC on a parsimony tree, and ModelTest-NG selects by AIC, BIC or decision theory. | main.cpp:748-748; main.cpp:718-718; main.cpp:720-720; main.cpp:721-721; main.cpp:722-722; main.cpp:323-323 |

## Not measured

Design choices with no ontology term. They are in neither the numerator nor the denominator of RUS:

| Slot | Description | Reason |
|---|---|---|
| likelihood_evaluation | Search likelihoods can use an evenly spaced subset of columns, followed by full-alignment acceptance and refinement; subset selection changes the objective rather than merely accelerating an identical score. | No method fits alignment-subsampled likelihood evaluation: local_move_scoring describes which branches are reoptimized, and sparse_difference_likelihood requires reference differences and a short-branch approximation. Pruning itself is mapped separately, but the sampling approximation has no node. |
| parameter_optimisation | Pairwise maximum-likelihood distances are optimized over a logarithmic grid by discrete ternary narrowing, a final scan and parabolic interpolation in log distance. | No method explicitly fits discrete grid-index optimization followed by interpolation. Unlike the continuous bounded golden-section model fits, this optimizes pretabulated likelihoods at a finite set of lengths. It is neither derivative-based Newton-Raphson nor a continuous bracketing line search; the distance-estimation role is mapped separately. |
| parameter_optimisation | Full-alignment refinement proposes simultaneous branch-length changes from per-branch derivatives and accepts a scaled joint step by likelihood backtracking. | No method fits these simultaneous derivative-based branch updates: the univariate family requires one parameter at a time, while quasi_newton specifies an approximate-Hessian BFGS or L-BFGS-B scheme not reported here. The separate scalar branch optimizer is already mapped to Newton-Raphson. |

Slots in which the mapping found no component: branch_support.

This card does not measure the effect of any component on benchmark results.

## Provenance

- Extractor: gpt-6-astra, prompt version extraction_v2, 218 anchors checked against the source.
- Mapper: gpt-6, prompt version mapping_v2.
- Ontology: ontology_v1.yaml, version 1, sha256 01774f69d309.
- Reference library: phylo_sota_v1 (fasttree, raxml-ng-fast, veryfasttree, iqtree-fast, veryfasttree-cuda).
- Prior-art file: prior_art_v1.yaml, version 1, status draft.
