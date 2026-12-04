"""Resolve experimental profiles by accession, substitution set and publication."""


def profile_id(profiles, accession, variant, publication):
    matches = [i for i, row in profiles.items()
               if (row['protein'], row['variant'], row['study']) ==
               (accession, variant, publication)]
    if len(matches) != 1:
        raise ValueError(f'Expected one profile for {accession} {variant} (PMID {publication}); found {len(matches)}')
    return matches[0]


APP_SWEDISH = ('P05067', 'K670N;M671L', '32814053')
SNCA_A30P = ('P37840', 'A30P', '32814053')
SNCA_E46K = ('P37840', 'E46K', '32814053')
TARDBP_M337V = ('Q13148', 'M337V', '32814053')
