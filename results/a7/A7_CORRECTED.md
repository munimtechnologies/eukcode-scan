# A7 corrected result: the Euplotes CUG label is a P10K annotation artifact (tRNA evidence)

Pre-registered in `PREREGISTRATION_A7.md` (A7.1-A7.7, v0.7.0, before any output). This file
reports the corrected grade after the parsing fix of **addendum A7.8** (2026-12-02). The first
run's frozen output is in `TRNA_RESULT.md` and `trna_results.json`; the corrected grade is in
`a7_corrected_grade.json` and is reproduced from the written results, with no new compute, by:

```
python grade_a7_corrected.py --in results/a7/trna_results.json --out results/a7/a7_corrected_grade.json
```

Code written by AI agents working in MV2's name. No person has checked these results.

## The question

The P10K protist database (Gao et al. 2024, *Nucleic Acids Res* 52:D747) labels the ciliate
genus *Euplotes* with NCBI codon tables "10,12". Table 12 reads CUG as serine. Every known
nuclear CUG to serine change, in the CTG-clade budding yeasts, is carried by a tRNA that reads
CUG (anticodon CAG) but has a serine-type body. We asked whether *Euplotes* genomes even carry
such an adaptor, using tRNAscan-SE 2.0's isotype-specific covariance models.

## What we found

The positive controls behave as known: the single CAG-anticodon tRNA of *Candida albicans* and
of *Debaryomyces hansenii* scores best on the **serine** isotype model (96.7 and 94.8 bits),
so the method sees a CUG-serine tRNA where one exists (P12 pass). In all three *Euplotes*
genomes there is **no** serine-type CUG reader: *E. focardii* TN1 and *E. woodruffi* each carry
one CAG tRNA that scores best as **leucine** (99.2 and 96.0 bits), and *E. aediculatus* carries
no CAG tRNA but a leucine-type TAG (U34) tRNA that can read all CUN codons. Neither
poly(A)-selected TN1 transcriptome carries a CUG-reading tRNA, as expected.

With the controls validated, the pre-registered reading (A7.4) applies: **P10K's table-12
(CUG = Ser) label for *Euplotes* is not supported at the tRNA level.** The CUG reader is
leucine-type, as in the standard code and the *Tetrahymena* negative control, and unlike the
CUG-serine yeasts. This matches the established picture that ciliate code changes reassign
**stop** codons (*Euplotes*: UGA to cysteine/selenocysteine), not CUG. The table-12 label is
best read as a pipeline annotation artifact, not a real sense-codon reassignment.

## Corrected grade

| test | result | detail |
|---|---|---|
| P12 (controls show a Ser-type CAG tRNA) | **pass** | calb pass, dhan pass |
| P13 (ciliate control: all CAG Leu-type) | fail | tthe: one CAG scores His, not Leu (no spurious Ser) |
| P14 (*E. focardii* TN1) | **cug-leu-supported** | 1 Leu-type CAG tRNA, 0 Ser-type |
| P15 *E. woodruffi* | cug-leu-supported | 1 Leu-type CAG tRNA |
| P15 *E. aediculatus* | no-cag-trna-leu-u34 | Leu-type TAG/U34, no CAG tRNA |
| transcriptomes GKLJ01, HBJK01 | no-cug-decoder-found | poly(A)-selected |

## Every CUG-reading tRNA (best-scoring isotype model)

| input | role | tRNA | anticodon | isotype | bits | telomere contig |
|---|---|---|---|---|---|---|
| *C. albicans* | positive | c5.trna6 | CAG | **Ser** | 96.7 | no |
| *D. hansenii* | positive | c2.trna9 | CAG | **Ser** | 94.8 | no |
| *E. focardii* TN1 | main | c24700.trna1 | CAG | Leu | 99.2 | yes |
| *E. focardii* TN1 | main | c28900.trna1 | TAG | Leu | 98.6 | yes |
| *E. focardii* TN1 | main | c27255.trna1 | TAG | Arg | 51.5 | no |
| *T. thermophila* | negative | c1030.trna1 | CAG | Leu | 98.3 | no |
| *T. thermophila* | negative | c632.trna2 | CAG | His | 45.5 | no |
| *T. thermophila* | negative | c806.trna1/2/3 | TAG | Leu | 96.9 | no |
| *E. woodruffi* | euplotes | c22916.trna1 | CAG | Leu | 96.0 | yes |
| *E. woodruffi* | euplotes | c990.trna1 | TAG | Leu | 100.0 | yes |
| *E. aediculatus* | euplotes | c8305.trna1 | TAG | Leu | 97.4 | yes |

## Limits

- A tRNA gene count is not a decoding measurement: this test does not replace the Codetta
  codon-usage test (A6.4, which asks what amino acid sits at CUG positions and has not yet run).
- The first grade reported "method not validated" because of a field-mapping bug in our own
  code, corrected in A7.8 and disclosed as a post-hoc correction; the scan itself is unchanged.
- P13 fails on a strict reading because one *Tetrahymena* CAG tRNA scores best as histidine at a
  low 45.5 bits (a weak call with a large anticodon disagreement), not leucine; no control
  produced a spurious serine call, which is what P13 guards against.
- This is one line of evidence and corrects one database label. It is not published as a
  research article: it confirms known biology rather than reporting a new result.
