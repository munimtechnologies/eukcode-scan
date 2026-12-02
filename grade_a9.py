#!/usr/bin/env python3
# eukcode-scan addendum A9: grade P22 and P24 from run_pilot.py output.
# Copyright 2026 MV2 of Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
# Code written by AI agents working in MV2's name.
"""Usage: python grade_a9.py --results /out/codetta/results.json --out-dir /out

Writes a9_grade.json and A9_RESULT.md. See PREREGISTRATION_A9.md.
"""

import argparse
import json
import os
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)

from eukcode import __version__, a9  # noqa: E402


def verdict(g):
    if g is None:
        return "absent"
    if g.get("holds") is None:
        return "NOT GRADED"
    return "HOLDS" if g["holds"] else "DOES NOT HOLD"


def main(argv=None):
    ap = argparse.ArgumentParser()
    ap.add_argument("--results", required=True)
    ap.add_argument("--controls", default=os.path.join(HERE, "controls_a9.json"))
    ap.add_argument("--out-dir", default="/out")
    args = ap.parse_args(argv)
    with open(args.controls, encoding="utf-8") as fh:
        cfg = json.load(fh)
    results = {}
    if os.path.exists(args.results):
        with open(args.results, encoding="utf-8") as fh:
            results = json.load(fh).get("results", {})
    g = a9.grade_all(cfg, results)
    g["eukcode_version"] = __version__
    os.makedirs(args.out_dir, exist_ok=True)
    with open(os.path.join(args.out_dir, "a9_grade.json"), "w", encoding="utf-8") as fh:
        json.dump(g, fh, indent=1)
    lines = ["# Addendum A9 results", "",
             "- **P22** (Balantidium ctenopharyngodoni, TGA = Leu): %s" % verdict(g["P22"]),
             "- **P24** (other litostomateans use the standard code): %s" % verdict(g["P24"]), "",
             "| label | accession | organism | status | TAA | TAG | TGA | disagreements with table 1 |",
             "|---|---|---|---|---|---|---|---|"]
    for lab, o in g["controls"].items():
        st = o.get("stops") or {}
        dis = ", ".join("%s %s->%s" % (d["codon"], d["expected"], d["called"]) for d in o.get("vs_standard", [])) or "-"
        lines.append("| %s | %s | %s | %s | %s | %s | %s | %s |" % (
            lab, o["accession"], o["organism"], o["status"], st.get("TAA", ""), st.get("TAG", ""),
            st.get("TGA", ""), dis))
    lines += ["", "```", json.dumps({"P22": g["P22"], "P24": g["P24"], "exploratory": g["exploratory"]}, indent=1), "```"]
    with open(os.path.join(args.out_dir, "A9_RESULT.md"), "w", encoding="utf-8") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines[:4]))
    return 0


if __name__ == "__main__":
    sys.exit(main())
