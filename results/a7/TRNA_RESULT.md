# A7 tRNA test of P10K's Euplotes CUG label

Pre-registered in PREREGISTRATION_A7.md (eukcode-scan v0.7.0) before any output. Cases: `trna_cases.json`. Tool: tRNAscan-SE 2.0.12 (Infernal 1.1.5), eukaryotic mode, --detail. Code written by AI agents working in MV2's name; no person has checked these results yet.

Install smoke test (human tRNA-Leu-CAG-1-1): found=True, isotype=.

## Grades

- **P12** (CUG-Ser yeasts show a Ser-type CAG tRNA): **fail** {"calb": "fail", "dhan": "fail"}
- **P13** (ciliate CUG-Leu control: CAG tRNAs Leu-type): **fail** {"tthe": "fail"}
- **P14** (E. focardii TN1 genome outcome): **{"efoc": "cag-other-isotype"}**
- **P15** (other Euplotes genomes): {"eaed": "no-cug-decoder-found", "ewoo": "cag-other-isotype"}
- Transcriptomes (secondary, A7.5): {"gklj": "no-cug-decoder-found", "hbjk": "no-cug-decoder-found"}

> P12 did not pass: Ser-type detection is not validated, so a result without a Ser-type CAG tRNA does not count against CUG = Ser.

> P13 failed: Leu-type calls are not reliable in a ciliate genome.

## Per input

| label | role | accession | contigs | Mb | GC | telomere contigs | tRNAs | pseudo | IPD | CAG (Leu/Ser/other) | TAG (Leu/Ser) | minutes | error |
|---|---|---|---|---|---|---|---|---|---|---|---|---|---|
| calb | positive | GCA_000182965.3 | 8 | 14.3 | 0.3346 | 0 | 126 | 0 | 1 | 1 (0/0/1) | 0 (0/0) | 0.8 |  |
| dhan | positive | GCA_000006445.2 | 7 | 12.2 | 0.3635 | 0 | 200 | 0 | 1 | 1 (0/0/1) | 0 (0/0) | 1.0 |  |
| efoc | main | GCA_001880345.2 | 31114 | 49.3 | 0.3168 | 23928 | 60 | 2 | 10 | 1 (0/0/1) | 2 (0/0) | 27.9 |  |
| tthe | negative | GCA_000189635.1 | 1158 | 103.0 | 0.2232 | 1 | 714 | 4 | 112 | 2 (0/0/2) | 3 (0/0) | 6.2 |  |
| gklj | transcriptome | GKLJ01000000 | 30996 | 21.3 | 0.32 | 9 | 25 | 2 | 5 | 0 (0/0/0) | 0 (0/0) | 28.7 |  |
| hbjk | transcriptome | HBJK01000000 | 45163 | 30.1 | 0.3664 | 16 | 32 | 3 | 6 | 0 (0/0/0) | 0 (0/0) | 47.6 |  |
| ewoo | euplotes | GCA_027382605.1 | 35099 | 72.2 | 0.3656 | 28276 | 79 | 4 | 17 | 1 (0/0/1) | 1 (0/0) | 30.9 |  |
| eaed | euplotes | GCA_030463445.1 | 35465 | 97.3 | 0.3071 | 27796 | 80 | 0 | 32 | 0 (0/0/0) | 1 (0/0) | 30.2 |  |

## Every CUG-reading tRNA (anticodon CAG or TAG, pseudogenes included)

### calb (Candida albicans SC5314, GCA_000182965.3)

| id | contig | anticodon | isotype CM | isotype score | Inf score | note | telomere | 3' end |
|---|---|---|---|---|---|---|---|---|
| c5.trna6 | CP017627.1 | CAG | - | None | 68.9 | Ser 96.7 IPD:-14.00 | False | GTCG |

### dhan (Debaryomyces hansenii CBS767, GCA_000006445.2)

| id | contig | anticodon | isotype CM | isotype score | Inf score | note | telomere | 3' end |
|---|---|---|---|---|---|---|---|---|
| c2.trna9 | CR382134.2 | CAG | - | None | 69.5 | Ser 94.8 IPD:-9.70 | False | GTCG |

### efoc (Euplotes focardii TN1, GCA_001880345.2)

| id | contig | anticodon | isotype CM | isotype score | Inf score | note | telomere | 3' end |
|---|---|---|---|---|---|---|---|---|
| c24700.trna1 | MJUV02024700.1 | CAG | - | None | 69.5 | Leu 99.2 | True | GTCA |
| c27255.trna1 | MJUV02027255.1 | TAG | - | None | 58.8 | Arg 51.5 IPD:-3.30 | False | CGCA |
| c28900.trna1 | MJUV02028900.1 | TAG | - | None | 69.3 | Leu 98.6 | True | GTCA |

### tthe (Tetrahymena thermophila SB210, GCA_000189635.1)

| id | contig | anticodon | isotype CM | isotype score | Inf score | note | telomere | 3' end |
|---|---|---|---|---|---|---|---|---|
| c632.trna2 | GG662731.1 | CAG | - | None | 44.3 | His 45.5 IPD:-55.90 | False | CAGG |
| c806.trna1 | GG662557.1 | TAG | - | None | 67.8 | Leu 96.9 | False | ATCA |
| c806.trna2 | GG662557.1 | TAG | - | None | 67.8 | Leu 96.9 | False | ATCA |
| c806.trna3 | GG662557.1 | TAG | - | None | 67.8 | Leu 96.9 | False | ATCA |
| c1030.trna1 | GG662333.1 | CAG | - | None | 65.2 | Leu 98.3 | False | ATCA |

### gklj (Euplotes focardii TN1 (2023 sequencing, PRJNA896607), GKLJ01000000)

| id | contig | anticodon | isotype CM | isotype score | Inf score | note | telomere | 3' end |
|---|---|---|---|---|---|---|---|---|
| none | | | | | | | | |

### hbjk (Euplotes focardii TN1 (2021 EBI re-assembly of MMETSP0205 reads), HBJK01000000)

| id | contig | anticodon | isotype CM | isotype score | Inf score | note | telomere | 3' end |
|---|---|---|---|---|---|---|---|---|
| none | | | | | | | | |

### ewoo (Euplotes woodruffi Iz01, GCA_027382605.1)

| id | contig | anticodon | isotype CM | isotype score | Inf score | note | telomere | 3' end |
|---|---|---|---|---|---|---|---|---|
| c990.trna1 | JAJLLT010000990.1 | TAG | - | None | 72.7 | Leu 100.0 | True | GTCA |
| c22916.trna1 | JAJLLT010022916.1 | CAG | - | None | 69.5 | Leu 96.0 | True | GTCA |

### eaed (Euplotes aediculatus QDEA, GCA_030463445.1)

| id | contig | anticodon | isotype CM | isotype score | Inf score | note | telomere | 3' end |
|---|---|---|---|---|---|---|---|---|
| c8305.trna1 | JAQGFW010008305.1 | TAG | - | None | 72.3 | Leu 97.4 | True | GTCA |

