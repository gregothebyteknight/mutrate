# Primer selection report

## Selection method

Both strategies build a panel one primer at a time from the 41 V-fragment
sequences. A candidate is accepted only when its Primer3 heterodimer Tm is at
most 35 C against every primer already selected. The reported counts are:

- **New**: uncovered fragments this primer adds to the panel.
- **Total**: all fragments in the ensemble this primer matches.

The rarest-first strategy starts with the fragment covered by the fewest
remaining candidates, then chooses the compatible candidate covering the most
uncovered fragments. The most-first strategy instead tries candidates in order
of how many uncovered fragments they cover.

## Coverage result

Neither selected set reaches 100% coverage: each covers **40 of 41 fragments
(97.6%)**. `IGHV3-43` remains uncovered, so these runs do not produce a
100%-coverage set. The stored notebook outputs predate the heterodimer check;
the lists below were recomputed from the current primer-generation filters,
`v_frag/v_upstreams.fa`, and the 35 C compatibility limit.

## Rarest-first set

| Primer | New | Total |
|---|---:|---:|
| `CAGCTCCCAGATGTGAGTGTCTC` | 5 | 5 |
| `GAGAGATTTAGTGTGTGTGGATATGAG` | 2 | 2 |
| `CCTTAGTTCCAGGGCTGATGAGG` | 2 | 2 |
| `GTTCTTCCTTCTCCTGGTGGCA` | 1 | 1 |
| `CAGTGAGGAGGAAGGGATCGAG` | 1 | 1 |
| `GCTTCCTAGTCCTAAGGCTGAG` | 2 | 2 |
| `ATGGAGTTTGGGCTGAGCTG` | 10 | 10 |
| `GTCCCAGGGCTGAGAGAGAAAC` | 1 | 1 |
| `TAGGAAGATTGAGTGTGTGTGGATATGAG` | 1 | 1 |
| `TCCTGTGAGTGCTGTGGTCA` | 3 | 3 |
| `TGGAGAACTAGAGATATTGAGTGTGAATGG` | 1 | 1 |
| `GGTAATTCATGGTGTACTAGAGATACTGAG` | 1 | 1 |
| `CCAAGTCCCAGTGATGAGGAG` | 2 | 2 |
| `GAGAACTAGAGATATCGAGTGTGAGTGAAC` | 1 | 1 |
| `TAGCTCCAGGTAAAGGGCCAAC` | 1 | 1 |
| `AGATGTGAGTGTTTCTAGGATGCAGAC` | 1 | 1 |
| `GTCTGTCTCCTTCCTCATCTTCCTG` | 1 | 1 |
| `CTTGAGGTCACAGAGGAGAACGG` | 1 | 1 |
| `GAACTAAGGATATTGAGTGAGTGGACATGA` | 1 | 1 |
| `CTGCTGACCATCCCTTCATGTGA` | 1 | 1 |
| `CTAGTCCCAGTGATGAGAAAGAGATTGAG` | 1 | 1 |

## Most-first set

| Primer | New | Total |
|---|---:|---:|
| `ATGGAGTTTGGGCTGAGCTG` | 10 | 10 |
| `CAGCTCCCAGATGTGAGTGTCTC` | 5 | 5 |
| `ATCCTCTTCTTGGTGGCAGCAG` | 3 | 3 |
| `TCCTGTGAGTGCTGTGGTCA` | 3 | 3 |
| `GAGAGATTTAGTGTGTGTGGATATGAG` | 2 | 2 |
| `GCTTCCTAGTCCTAAGGCTGAG` | 2 | 2 |
| `GAACTAAGGATATTGAGTGAGTGGACATGA` | 1 | 1 |
| `GAGAACTAGAGATATCGAGTGTGAGTGAAC` | 1 | 1 |
| `GGTAATTCATGGTGTACTAGAGATACTGAG` | 1 | 1 |
| `TGGAGAACTAGAGATATTGAGTGTGAATGG` | 1 | 1 |
| `TAGGAAGATTGAGTGTGTGTGGATATGAG` | 1 | 1 |
| `AGATGTGAGTGTTTCTAGGATGCAGAC` | 1 | 1 |
| `GTCTGTCTCCTTCCTCATCTTCCTG` | 1 | 1 |
| `CTGCTGACCATCCCTTCATGTGA` | 1 | 1 |
| `GAGATGCCAAGTCCCAGTGATGA` | 1 | 1 |
| `CCTTAGTTCCAGGGCTGATGAGG` | 1 | 2 |
| `CTTGAGGTCACAGAGGAGAACGG` | 1 | 1 |
| `TAGCTCCAGGTAAAGGGCCAAC` | 1 | 1 |
| `GTTCTTCCTTCTCCTGGTGGCA` | 1 | 1 |
| `GTCCCAGGGCTGAGAGAGAAAC` | 1 | 1 |
| `CAGTGAGGAGGAAGGGATCGAG` | 1 | 1 |
