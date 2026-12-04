# Data attribution

## IMEx Consortium and IntAct

The association analysis uses the three IMEx feature tables `mutations.tsv`, `ptms.tsv` and `bindings_regions.tsv` distributed through IntAct. The exact snapshot used here is preserved in `data/imex.zip` and identified by the digest of each original file in `data/SHA256SUMS`. The database release date is unavailable in the feature tables. The current datasets are available from the [IntAct dataset page](https://www.ebi.ac.uk/intact/download/datasets). IntAct data are licensed under [Creative Commons Attribution 4.0 International](https://creativecommons.org/licenses/by/4.0/) according to the [IMEx Consortium terms](https://www.imexconsortium.org/about/). The derived association tables preserve the contributing publications and feature and interaction accessions. Redistribution and adaptation of the data require attribution to IntAct, the IMEx Consortium and the original contributing studies.

Del-Toro N et al. Capturing variation impact on molecular interactions in the IMEx Consortium mutations data set. *Nature Communications* (2019). [doi:10.1038/s41467-018-07709-6](https://doi.org/10.1038/s41467-018-07709-6).

IMEx Consortium. Towards a unified open access dataset of molecular interactions. *Nature Communications* (2020). [doi:10.1038/s41467-020-19942-z](https://doi.org/10.1038/s41467-020-19942-z).

Haenig C et al. Interactome mapping provides a network of neurodegenerative disease proteins and uncovers widespread protein aggregation in affected brains. *Cell Reports* (2020). [PMID 32814053](https://pubmed.ncbi.nlm.nih.gov/32814053/).

## Amyloid product concentrations

`analysis/association/source_data.csv` contains numerical estimates transcribed from the following published studies. Missing and negative estimates are retained in the input table, with branch eligibility recorded in `excluded.csv`. APP concentrations are transcribed from the text representation of figure 6B (net peptide concentrations in nM).

Devkota S et al. *Journal of Biological Chemistry* (2021), figure 6B. [doi:10.1016/j.jbc.2021.100281](https://doi.org/10.1016/j.jbc.2021.100281).

Arafi P et al. *eLife*, table 1. [doi:10.7554/eLife.102274](https://doi.org/10.7554/eLife.102274).

*Biomolecules* (2025), 15(7), 955, table 1. [doi:10.3390/biom15070955](https://doi.org/10.3390/biom15070955).

## Software

The association, configuration, network and catalytic searches use [MAKISE Bio 0.1.0](https://pypi.org/project/makise-bio/0.1.0/). The independent verification uses NumPy, SciPy and NetworkX. Their versions are recorded in `requirements.txt`.

The SHA-256 digest of the published universal MAKISE Bio 0.1.0 wheel is `f6b40831b371f3575ab611df1affa644ee799ea578c63030e4bbd6f31b245937`. The repository software is licensed under MIT; the IMEx data retain the data license described above.
