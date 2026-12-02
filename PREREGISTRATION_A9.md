# Addendum A9: two ciliate codes published while the screen waited, and what they test

Registered 2026-12-02, before any eukcode-scan output on any of the genomes below exists
(no eukcode job has run yet; the oldest has been queued since 2026-11-17). Licence:
Apache-2.0 (code), CC BY 4.0 (text). By MV2 of Munim, Inc.; the code and this text were
written by AI agents working in his name, and no human expert has reviewed them yet.
Nothing in PREREGISTRATION.md or addenda A1-A8 changes, except that the A1 catalogue
gains three entries (A9.2), as A1.1 ("and anything newer") provides for.

## A9.1 New prior art

Maturová, Žárský and Eliáš, *An unprecedented codon reassignment and two new genetic code
variants in ciliates*, bioRxiv doi:10.64898/2026.11.04.764322, posted 2026-11-06
(https://www.biorxiv.org/content/10.64898/2026.11.04.764322v1). Using Codetta 2.0 (FACIL
in some cases), decontamination by BLAST, and tRNA gene searches on public genomes and
transcriptomes, they report:

- *Balantidium ctenopharyngodoni* (Litostomatea): **UGA = Leu**, with UAA and UAG kept
  as stops, a reassignment not reported before in any organism. NCBI Taxonomy still gives
  this species the standard code (table 1, checked 2026-12-02).
- *Licnophora* (Spirotrichea): UAA = Glu and UAG = Gln, with UGA read as Arg in-frame and
  as a stop at gene ends.
- UGA stop/Arg homonymy also in *Uronychia* and *Aspidisca*, weaker in *Certesia*
  (proposed earlier by Chen et al. 2023, Mol Biol Evol 40:msad064).
- The other litostomateans they examined, and *Phacodinium*, use the **standard code**,
  contrary to earlier assignments.

What this means for eukcode-scan, plainly: one genome in our registered stage-2 census
(GCA_036325645.1, under Sar) carries a genetic code that nobody had reported when the
screen was registered on 2026-11-17. Had the screen run then, a TGA = L call there would
have been classified `unreported_type`. That discovery now belongs to Maturová et al.;
from 2026-11-06 on, such a call is *known*. It also shows that the ciliates are being
mapped by a specialist lab with the same tool. The screen's best chance of a new code is
outside the ciliates, which is where its scope was always widest.

## A9.2 Catalogue update (eukcode/known.py)

Three entries, marked `"added": "A9"`: `balantidium-UGA-L` (TGA=L; *B. ctenopharyngodoni*),
`licnophora-UAA-E-UAG-Q` (TAA=E, TAG=Q; *Licnophora*), `spirotrich-UGA-R` (TGA=R;
*Licnophora*, *Uronychia*, *Aspidisca*, *Certesia*). `known.pre_a9_catalogue()` returns
the 19 entries registered before A9, so every report can give a call's class both ways.

## A9.3 Predictions (Codetta, the registered pilot settings: 8 Mb seeded chunk sample, seed 0)

The genomes are pinned in `controls_a9.json` and run by the unchanged `run_pilot.py
--controls controls_a9.json --skip-census`; `grade_a9.py` (`eukcode/a9.py`) grades them.

- **P22 (a code found by others, found again):** on *B. ctenopharyngodoni* GCA_036325645.1,
  Codetta calls **TGA = L**, and no other codon disagrees with table 1 (TAA and TAG
  uncalled). This asks whether our pipeline, as registered, would have found the new code.
  It is not blind (the answer is published), but the sample, settings and calling rule
  were fixed before we saw any output.
- **P24 (an independent check of a negative claim):** on *Entodinium caudatum*
  GCA_002087855.3 and *Isotricha prostoma* GCA_023807205.1, Codetta makes **no call that
  disagrees with table 1**. Holds if every one that finishes has zero disagreements and at
  least one finishes.
- **Exploratory, not graded:** *Uronychia setigera* GCA_021439965.1 and *Certesia
  quadrinucleata* GCA_021439955.1 (NCBI table 6). Their TAA, TAG and TGA calls are
  reported. Maturová et al. found Codetta support for UGA = Arg weak, so an 8 Mb sample may
  leave TGA uncalled; no outcome is predicted.

A control that cannot be fetched or does not finish is "not graded", never a fail, and is
rerun. If P22 fails, the miss is diagnosed (sample size, UGA frequency, contamination) and
reported before stage 2 starts, because a screen that misses a known UGA reassignment at
8 Mb would need a larger cap for AT-rich ciliates.

## A9.4 KACI path

If A8 adopts KACI triage, the first stage-2 KACI job runs GCA_036325645.1 first and
reports **P22K: KACI calls TGA = L** (A8 calling rule, unchanged). P22K is graded but does
not gate anything; KACI remains triage only.

## A9.5 Novelty statement, revised

As of 2026-12-02 (searches: "eukaryote nuclear genetic code reassignment screen protist
genomes 2026 preprint"; bioRxiv; the A3.4/A5.1 papers), no eukaryote-wide nuclear screen
has been published. eukcode-scan's claim stays the one in A5.1. Ciliate candidates are now
also compared with Maturová et al. 2026 before anything is said.
