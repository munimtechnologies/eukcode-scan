# Addendum A10: KACI triage, tranche 1 (non-ciliate protist lineages; P25, P26)

Registered 2026-12-15, before any KACI output on any genome exists in this project (the
A8 control job has not run yet; see "Environment correction to A8" below). Licence:
Apache-2.0. By MV2 of Munim, Inc.; the code and this text were written by AI agents
working in his name, and no human expert has reviewed them yet.

## Why

eukcode-scan asks which protist lineages use an alternative nuclear genetic code. The
ciliates are being mapped by others with the same tools (Maturova, Zarsky & Elias,
bioRxiv 10.64898/2026.11.04.764322; McGowan et al., PLoS Genet 20:e1011512). The
published computational screens cover bacteria and archaea (Shulgina & Eddy 2021, eLife
10:e71402; Melnykov 2026, PNAS 123:e2610659123) and yeasts. On 2026-12-15 we again found
no published screen of nuclear codes across the other protist supergroups, and no
published use of KACI on eukaryote nuclear genomes. A10 is the first tranche of that
screen, on the lineages where no one is looking systematically.

## Gate (unchanged from A8)

A10 runs only if, in the same job, all six A8 controls (P16-P21) pass, so that
`a8_grade.json` has `adopt_kaci_triage: true`. If the gate is closed, `run_a10.py` writes
`a10_status.json` with `gate-closed` and does nothing else; the A8 failure is published
as it is and stage 2 goes back to the registered Codetta path.

## Tool, pins and calling rule

Exactly as in A8: lib-kaci commit `cc8601f2121ddb2546b69c5d494652c38294c02a`, reference
`ref_k11_link20` (Zenodo 10.5281/zenodo.19318166, md5 in `kaci_controls.json`), k = 11,
max query count 2, input table = standard code, organelle records removed by header
word, and the author's calling rule (`n_` > 3 and probability > 0.9999;
`eukcode/kaci_io.py`, unchanged since v0.8.0). The genome download and KACI call are the
same functions the A8 controls use (`run_kaci.fetch_genome`, `process_query`).

## Targets (rules, fixed before the census is taken)

Census: NCBI Datasets v2 genome dataset reports, GenBank assemblies, for these taxon
names, in this group order (`a10_targets.json`):

1. orphans: CRuMs, Apusozoa, Breviatea, Malawimonadida, Ancyromonadida,
   Hemimastigophora, Telonemia, Picozoa, Rhodelphea, Provora
2. Metamonada  3. Rhizaria  4. Amoebozoa  5. Haptista  6. Cryptophyceae  7. Discoba

A taxon name NCBI does not resolve, or that has no assembly, is recorded with its count
or error in `a10_results.json` and is not replaced. Planning counts read on 2026-12-15
(not used by the job): Discoba 384, Amoebozoa 109, Metamonada 78, Rhizaria 74, Haptista
22, Cryptophyceae 19, CRuMs 2, Apusozoa 1, Breviatea 1, Malawimonadida 1.

Selection (`eukcode/a10.py: select_targets`), in this order:

1. an accession listed twice keeps its first row;
2. excluded: assemblies NCBI marks atypical; total length below 5 Mb (organelle-like,
   nucleomorph and partial assemblies) or above 400 Mb (run time on the host);
3. one assembly per species (genus + epithet; the full name for "sp." names): the
   reference genome if there is one, else the highest contig N50, else the smallest
   accession string;
4. at most 2 species per genus (highest contig N50 first); genera with a documented
   variant code keep every species;
5. run order: first the **anchors** (genera with a documented variant code and the
   standard-code control genera below), ascending length; then all other targets, one
   group after another in the order above (round robin), ascending length in a group.

The job stops starting new genomes after a 30 h time budget. Targets not reached are
listed as "not run" and stay registered for the next tranche run, in the same order.
Every excluded assembly is written to `a10_excluded.csv` with its reason.

## Flag

A genome is **flagged** iff KACI calls at least one standard stop codon as an amino
acid, or at least one sense codon as an amino acid other than its standard one. AGA/AGG
called as Lys are KACI's known artefacts (A8) and never flag. Uncalled codons never
flag.

## Predictions

**P25 (documented variant codes are found again).** Every processed assembly of
*Blastocrithidia* (UAA = E, UAG = E, UGA = W; Nenarokova et al. 2025, mBio 16:e00885-25),
*Spironucleus*, *Hexamita*, *Trepomonas* (UAA = Q, UAG = Q), *Streblomastix* (UAA = Q,
UAG = Q) and *Iotanema* (UAG = Q) has at least one of its documented changes called
exactly, and no called change that is not a documented one. One failing assembly fails
P25. On 2026-12-15 NCBI lists four *Blastocrithidia* species, two *Spironucleus*,
*Hexamita inflata* and *Streblomastix strix* within the size limits.

**P26 (standard-code controls are not flagged).** No processed assembly of
*Leishmania*, *Trypanosoma*, *Giardia*, *Dictyostelium*, *Entamoeba*, *Naegleria*,
*Acanthamoeba*, *Trichomonas*, *Monocercomonoides*, *Guillardia*, *Bigelowiella* or
*Emiliania* (at most two species each) is flagged.

Both can fail and either failure is a result. P25 can fail because *Blastocrithidia*
also uses UAA as its stop and reads UGA through a mutated release factor and a shortened
tRNA anticodon stem, because *Streblomastix* is a fragmented single-cell assembly, or
because KACI has only been validated on prokaryotes. P26 can fail through bacterial
contamination of an assembly (for example a Mycoplasma-type UGA = W) or through false
calls on intron-rich genomes. If either is "not graded" (no such assembly processed
before the time budget), it stays open.

## Candidates, and what is not claimed

A flagged assembly outside both anchor sets is a **candidate**, nothing more. Candidates
are ranked: first those whose change is also called in a second species of the same
genus, then by the number of k-mer hits behind the call. KACI alone makes no claim in
this project (A8). Each candidate goes to the registered Codetta + check-2 path and a
literature check against `eukcode/known.py`, under a later addendum written before
that output exists. If P26 fails, candidates are read with that false-flag rate in hand.
If no assembly is flagged, the result is "no KACI flag among N species of these
lineages", which is not a claim that no variant code exists there: KACI cannot call a
codon that is rare in conserved positions, and it cannot see a sense codon turned stop.

## Environment correction to A8 (disclosed, no rule changed)

The A8 container job (`eukcode-kaci-v1`, queued 2026-11-27) has not started. Reading
lib-kaci's `src/libkaci_wrapper.py` at the pinned commit on 2026-12-15 showed that it
imports numpy, which that job does not install, so it would stop at the import. A8's
code, pins, calling rule, predictions and gate are unchanged; numpy is added to the
environment (`inspiron/job_a8_a10.sh`, and a `-v2` of the container job). The A8
controls and A10 now run on one of MV2's own machines outside the queue (Ubuntu, a 2011
laptop CPU, no container, no root); the host is not part of any rule.

## Files

`a10_targets.json` (taxa, limits, anchor genera), `eukcode/a10.py` (selection, flag,
grading), `test_a10.py`, `run_a10.py` (writes `a10/a10_census.csv`, `a10_targets.csv`,
`a10_excluded.csv`, `a10_rows.jsonl`, `a10_results.json`, `A10_RESULT.md`, raw KACI JSON
per genome), `inspiron/job_a8_a10.sh` (A8 controls, then A10 only if its tests pass and
this file on GitHub is byte-identical to the copy being run).
