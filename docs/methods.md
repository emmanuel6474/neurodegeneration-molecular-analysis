# Methods

## Molecular association profiles

The IMEx feature tables are parsed as tab-delimited records. Binary human protein associations are selected using exact UniProt accessions and taxon 9606. Binding region and post-translational modification records define the reference network. Mutational readouts are grouped by focal protein, publication and amino acid substitution set. Equal-length sequence replacements with explicit coordinates are resolved into elementary substitutions. Partner observations with conflicting categorical effects are excluded. The association profiles retain exact accession, publication and mutation identifiers, and the evidence table retains the original feature and interaction accessions.

PSI-MI terms MI:0573, MI:1128 and MI:1129 are represented as `loss`; MI:0119, MI:1133 and MI:1130 as `down`; MI:0382, MI:1132 and MI:1131 as `up`; MI:2226 as `same`; and MI:2227 as `gain`. The RAC1 P106A/P109A construct is mapped using the plasmid description in [PMID 19264842](https://pubmed.ncbi.nlm.nih.gov/19264842/) and the four feature accessions in `constructs.json`. The adapter accepts `--feature-only` to retain the separate feature substitutions.

The graph comprises undirected associations. The augmented graph includes reference associations inferred from measured mutation profiles, excluding gained associations. Canonical accession projection collapses numeric isoform suffixes and resolves consistent partner effects. Mutational effects remain traceable to their original accessions. MI:1129 denotes a change in reaction rate; its graph suppression represents a functional perturbation, as in the ATXN3 C14A assay. The publication identifier defines the experimental grouping.

## Molecular configurations

`AssociationProfiles` enumerates categorical genotype configurations, mixed finite differences and restoration histories from measured effects. Unobserved unmodified genotypes receive the reference label `same`. The structural scan evaluates association topology and the changes in triangle counts induced by individual and collective perturbations. `Biology` indexes residue-level molecular strategies and compresses the witnesses by community, strategy and effect counts. Binding region and PTM annotations are deduplicated by accession, focal and partner identity, coordinates, publication and annotation type.

Chordless cycles of variable association edges are enumerated to length six. For each orientation of a cycle of length four to six, compatible within-cycle assignments are sought with one focal molecule per changed edge and no measured incoming edge in the focal profile. Assignments sharing within-cycle observations form a fibre. The connected contrast is evaluated on the binary indicator of simultaneous presence of the cycle edges.

## Network propagation

The loss-only perturbation model retains the reference transition weights. For an undirected graph with adjacency matrix A and degree matrix D, the reference transition matrix is D⁻¹A. Suppressed edges carry zero probability; the remaining entries retain their reference weights. The first-arrival probability at a target is computed by repeated multiplication with the target boundary fixed at one. Relative reductions are evaluated for sources distinct from targets and with positive reference probability.

APP and MAPT are evaluated against GSK3B, and PSEN1 against GSK3B and MAPK3, at depths three, four and five. Both reference and augmented graphs are considered, with exact accessions and canonical projection. The multi-target screen evaluates APP, MAPT and PSEN1 against 17 targets, with depths three and four and budgets of two, three and four perturbations. Paired channel objectives impose a 15% upper bound on the protected third channel. Triple objectives optimize all three channels. Selected perturbations are evaluated against BECN1, SQSTM1, PICALM, DLG4 and APOE at depths three, four and five. The search maximizes the smallest relative reduction over the selected channels. Time limits are 0.25 seconds for each multi-target branch-and-bound search, three seconds for dual and selectivity searches in the IMEx adapter, and five seconds for the corresponding accession-resolved and canonical propagation analyses. Compilation precedes these search limits. Equivalent optima and elapsed times may vary by execution.

Targeted evaluations identify profiles by exact UniProt accession, substitution set and PMID. The molecular selections are specified in `analysis/network/selectivity.py`, `analysis/association/propagate.py`, and `analysis/evidence_selection.json`.

## Statistical analysis

Distinct focal proteins from the same publication are compared on their jointly measured partner sets. A decreased effect includes `loss` and `down`. Pairwise convergence uses the exact hypergeometric distribution and Fisher's exact test on the 2 × 2 contingency table. The conditional odds ratio and its confidence interval are calculated with SciPy. Leave-one-partner-out and canonical-accession analyses evaluate sensitivity to individual observations and isoform handling. The pairwise scan is repeated across minimum common-partner thresholds from five to 23.

For configurations of three and four focal proteins, the conditional intersection-size distribution is obtained by repeated hypergeometric convolution. The model conditions on the common measured partner set and the number of decreased associations in each profile, with exchangeable partner identities under the null. The analysis applies Benjamini–Hochberg correction separately by order and across all orders. Targeted sensitivity analyses use the APP Swedish, SNCA A30P, SNCA E46K and TARDBP M337V profiles from PMID 32814053. Partner-level observations from a common screen can be dependent. The statistical design is exploratory.

The pathway analysis enumerates measured changes on pairs from a 12-protein neurodegeneration panel, and annotated two-edge paths between the eight shared-loss partners and that panel. It excludes PMID 32814053 and requires different publications across the two edges. The paths integrate undirected molecular associations across experimental systems.

## Catalytic flows

Two serial branches represent Aβ49 → Aβ46 → Aβ43 → Aβ40 and Aβ48 → Aβ45 → Aβ42 → Aβ38. Product concentrations from the source table are treated as endpoint molar amounts. At each step, the conversion efficiency is the ratio of the total downstream product concentration to the total remaining concentration. The sum of products in a branch defines its molar input. Negative or missing estimates are excluded from the relevant branch; branches derived from the same measurements or wild-type reference are statistically dependent. APP V46G is excluded from the Aβ49 branch because of its noncanonical initial cleavage.

The inverse problem fixes the mutant branch inputs and the wild-type concentrations of Aβ38, Aβ40 and Aβ42. Linear constraints determine feasible product vectors and extrema of the pooled Aβ43, Aβ45, Aβ46, Aβ48 and Aβ49 concentrations. A second objective considers Aβ45, Aβ46, Aβ48 and Aβ49. The increase-only scenario requires efficiencies at least equal to mutant values. Full catalytic restoration sets each efficiency to the greater of its mutant and wild-type values. APP mutation labels follow C99 numbering in the concentration table.

The restoration sequence is optimized jointly across admissible catalytic branches. At each intermediate state the penultimate peptide is bounded by its initial concentration. Hypothetical terminal conversion targets of 90%, 95% and 97.5% are considered. The objective maximizes the smallest fractional reduction in the nonterminal product pool. These calculations are endpoint biochemical models; concentrations and efficiency targets refer to the reconstructed purified-enzyme reactions.

## Numerical verification

`analysis/verification.py` calculates the total hidden pool by mass conservation, reconstructs products from cumulative conversion probabilities and enumerates all permutations and partial sequences of the three catalytic interventions. It independently computes exact convergence distributions, Fisher tests, confidence intervals and false-discovery corrections. Sparse-matrix multiplication independently evaluates the association propagation vectors for the multi-target configurations and selected molecular perturbations.
