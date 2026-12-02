# eukcode-scan addendum A9: grade P22 and P24 from a run_pilot.py results.json.
# Copyright 2026 MV2 of Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
# Code written by AI agents working in MV2's name.
"""Pure grading functions for PREREGISTRATION_A9.md.

P22: Codetta on Balantidium ctenopharyngodoni (GCA_036325645.1) calls TGA = L, and no other
     codon disagrees with the standard code (so TAA and TAG are uncalled).
P24: Codetta on the two other litostomateans (Entodinium caudatum, Isotricha prostoma) has
     no disagreement at all with the standard code.
Exploratory controls are reported with their stop-codon calls and candidate classes, never
graded. A control that did not finish is "not graded" (holds = None), never a fail.
"""

from . import known
from .codes import CODON_INDEX, compare


def outcome(ctrl, res):
    """Flatten one control's run_pilot result."""
    res = res or {}
    out = {"label": ctrl["label"], "accession": ctrl.get("accession", ""),
           "organism": (ctrl.get("taxa") or [""])[0], "a9": ctrl.get("a9", ""),
           "table": ctrl["table"]}
    inferred = ((res.get("codetta") or {}).get("inferred") or "")
    if len(inferred) != 64:
        out["status"] = "error" if "error" in res else ("skipped" if "skipped" in res else "not_run")
        out["reason"] = str(res.get("error") or res.get("skipped") or "")[:300]
        return out
    out["status"] = "finished"
    out["inferred"] = inferred
    out["stops"] = {c: inferred[CODON_INDEX[c]] for c in ("TAA", "TAG", "TGA")}
    out["vs_standard"] = compare(inferred, 1)
    out["vs_ncbi_table"] = compare(inferred, ctrl["table"])
    a = ((res.get("input") or {}).get("assembly") or {})
    out["sample_bp"] = (res.get("input") or {}).get("sample_bp")
    out["resolved_accession"] = a.get("accession", "")
    out["minutes"] = (res.get("codetta") or {}).get("minutes")
    return out


def classes(o, ctrl):
    """Candidate classes of every disagreement with the NCBI table, before and after A9."""
    rows = []
    for d in o.get("vs_ncbi_table", []):
        args = (d["codon"], d["called"], ctrl.get("lineage", ""), o["organism"])
        rows.append({"codon": d["codon"], "called": d["called"], "expected": d["expected"],
                     "class_now": known.classify_change(*args)["class"],
                     "class_before_a9": known.classify_change(*args, catalogue=known.pre_a9_catalogue())["class"]})
    return rows


def grade_p22(o, ctrl):
    rule = "TGA called L and no other codon disagrees with table 1"
    if o["status"] != "finished":
        return {"rule": rule, "holds": None, "status": "not graded", "reason": o.get("status")}
    other = [d for d in o["vs_standard"] if d["codon"] != "TGA"]
    tga = o["stops"]["TGA"]
    return {"rule": rule, "holds": tga == "L" and not other, "tga_call": tga,
            "other_disagreements": other, "classes": classes(o, ctrl)}


def grade_p24(outs):
    rule = "every finished P24 control has zero disagreements with table 1 (at least one finished)"
    done = [o for o in outs if o["status"] == "finished"]
    if not done:
        return {"rule": rule, "holds": None, "status": "not graded", "finished": 0}
    return {"rule": rule, "holds": all(not o["vs_standard"] for o in done), "finished": len(done),
            "not_finished": [o["label"] for o in outs if o["status"] != "finished"],
            "disagreements": {o["label"]: o["vs_standard"] for o in done if o["vs_standard"]}}


def grade_all(cfg, results):
    """cfg: controls_a9.json; results: the 'results' dict of run_pilot's results.json."""
    by = {c["label"]: c for c in cfg["controls"]}
    outs = {lab: outcome(c, results.get(lab)) for lab, c in by.items()}
    p22 = [lab for lab, c in by.items() if c.get("a9") == "P22"]
    p24 = [lab for lab, c in by.items() if c.get("a9") == "P24"]
    exploratory = {}
    for lab, c in by.items():
        if c.get("a9") == "exploratory":
            o = outs[lab]
            exploratory[lab] = {"status": o["status"], "stops": o.get("stops"),
                                "classes": classes(o, c) if o["status"] == "finished" else []}
    return {
        "addendum": "A9",
        "P22": grade_p22(outs[p22[0]], by[p22[0]]) if p22 else None,
        "P24": grade_p24([outs[lab] for lab in p24]),
        "exploratory": exploratory,
        "controls": outs,
    }
