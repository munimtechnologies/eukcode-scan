#!/usr/bin/env python3
# eukcode-scan A7.8: re-grade the eukcode-trna-v1 output with the corrected isotype rule.
# Copyright 2026 MV2 of Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
# Code written by AI agents working in MV2's name.
"""Re-grade a written trna_results.json without re-running tRNAscan-SE (PREREGISTRATION_A7 A7.8).

The first A7 run graded every CUG-reading tRNA from the blank "Isotype CM" column, so the
positive controls failed P12 and the test reported "method not validated". tRNAscan-SE had in
fact written each tRNA's best-scoring isotype model into the Note field (e.g. "Ser 96.7"),
which A7.2 defines as the tRNA's isotype. This script re-derives the body class from the Note
(eukcode.trna.summary_from_decoders) and re-grades. The scan is unchanged, so this is the same
measurement, read correctly; it is a transparent post-hoc correction, not the frozen first grade.

Usage: python grade_a7_corrected.py --in results/a7/trna_results.json \
                                    --out results/a7/a7_corrected_grade.json
"""

import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from eukcode import trna  # noqa: E402


def regrade(doc):
    results = {}
    per_decoder = {}
    for rec in doc.get("records", []):
        label = rec["label"]
        corrected = trna.summary_from_decoders(rec.get("summary"))
        results[label] = {"role": rec.get("role"), "summary": corrected}
        if corrected is not None:
            per_decoder[label] = [
                {"id": d.get("id"), "anticodon": d.get("anticodon"), "note": d.get("note"),
                 "isotype": d.get("isotype"), "body": d.get("body"),
                 "telomere": d.get("telomere")}
                for d in corrected.get("decoders", [])
            ]
    grade = trna.grade_a7(results)
    counts = {
        lab: {k: results[lab]["summary"][k] for k in
              ("cag", "cag_leu", "cag_ser", "cag_ser_telomere", "cag_other", "tag", "tag_leu", "tag_ser")}
        for lab in results if results[lab]["summary"] is not None
    }
    return grade, counts, per_decoder


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--in", dest="inp", default="results/a7/trna_results.json")
    ap.add_argument("--out", dest="out", default="results/a7/a7_corrected_grade.json")
    a = ap.parse_args(argv)
    with open(a.inp) as fh:
        doc = json.load(fh)
    grade, counts, per_decoder = regrade(doc)
    out = {
        "addendum": "A7.8",
        "source": os.path.basename(a.inp),
        "method": "body class from the tRNAscan-SE Note (best-scoring isotype model) when the "
                  "Isotype CM column is blank; faithful to PREREGISTRATION_A7 A7.2. The first run "
                  "read the blank column and reported P12 fail / method not validated.",
        "grade": grade,
        "counts": counts,
        "decoders": per_decoder,
    }
    with open(a.out, "w") as fh:
        json.dump(out, fh, indent=1)
    print(json.dumps(grade, indent=1))
    return 0


if __name__ == "__main__":
    sys.exit(main())
