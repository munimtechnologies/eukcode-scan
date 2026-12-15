# eukcode-scan: a systematic screen for alternative nuclear genetic codes in eukaryotes.
# Copyright 2026 MV2 of Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
# Code written by AI agents working in MV2's name.
"""Addendum A10: target selection, flagging and grading for the KACI triage tranche 1.

Everything here is pure (no network, no KACI), so the registered rules can be tested
on synthetic input. The rules are stated in PREREGISTRATION_A10.md; this file is their
implementation. KACI calls are read with eukcode.kaci_io (addendum A8, unchanged).
"""
from __future__ import annotations

from .kaci_io import CODONS, STANDARD, compare

SP_WORDS = ("sp.", "sp", "cf.", "aff.", "nr.")
STOPS = ("TAA", "TAG", "TGA")


def genus_of(name: str) -> str:
    parts = (name or "").split()
    return parts[0] if parts else ""


def species_key(name: str) -> str:
    """Genus + epithet in lower case; the full name when the epithet is 'sp.' and the like."""
    parts = (name or "").split()
    if len(parts) < 2:
        return " ".join(parts).lower()
    if parts[1].lower() in SP_WORDS:
        return " ".join(parts).lower()
    return (parts[0] + " " + parts[1]).lower()


def _int(value) -> int:
    try:
        return int(value)
    except (TypeError, ValueError):
        return 0


def trim_report(report: dict, group: str, taxon: str) -> dict:
    """The fields A10 uses from one NCBI Datasets v2 genome dataset report."""
    org = report.get("organism") or {}
    info = report.get("assembly_info") or {}
    stats = report.get("assembly_stats") or {}
    atypical = info.get("atypical") or {}
    return {
        "accession": str(report.get("accession") or ""),
        "organism": str(org.get("organism_name") or ""),
        "tax_id": _int(org.get("tax_id")),
        "group": group,
        "taxon": taxon,
        "length": _int(stats.get("total_sequence_length")),
        "contig_n50": _int(stats.get("contig_n50")),
        "level": str(info.get("assembly_level") or ""),
        "reference": str(info.get("refseq_category") or "") == "reference genome",
        "atypical": bool(atypical.get("is_atypical")),
    }


def select_targets(rows: list[dict], spec: dict) -> tuple[list[dict], list[dict]]:
    """Apply the registered selection rules. Returns (targets in run order, excluded rows).

    1. an accession seen twice keeps its first row;
    2. atypical assemblies and assemblies outside [min_bp, max_bp] are excluded;
    3. one assembly per species: reference genome first, then highest contig N50, then
       the smallest accession string;
    4. at most max_per_genus species per genus (highest contig N50 first, then smallest
       accession); genera with a documented variant code keep every species;
    5. run order: anchors first (documented-variant and standard-control genera,
       ascending length, then accession), then the rest, one group after another in
       the registered group order (round robin), ascending length within a group.
    """
    known = set(spec["known_variant_genera"])
    standard = set(spec["standard_control_genera"])
    group_order = [g["id"] for g in spec["groups"]]
    excluded: list[dict] = []
    seen: set[str] = set()
    pool: list[dict] = []
    for row in rows:
        acc = row["accession"]
        if not acc or acc in seen:
            continue
        seen.add(acc)
        if row["atypical"]:
            excluded.append(dict(row, reason="atypical"))
        elif row["length"] < int(spec["min_bp"]):
            excluded.append(dict(row, reason="too_small"))
        elif row["length"] > int(spec["max_bp"]):
            excluded.append(dict(row, reason="too_large"))
        else:
            pool.append(row)

    by_species: dict[str, list[dict]] = {}
    for row in pool:
        by_species.setdefault(species_key(row["organism"]), []).append(row)
    species_best: list[dict] = []
    for key in sorted(by_species):
        ranked = sorted(by_species[key],
                        key=lambda r: (0 if r["reference"] else 1, -r["contig_n50"], r["accession"]))
        species_best.append(ranked[0])
        excluded.extend(dict(r, reason="other_assembly_of_species") for r in ranked[1:])

    by_genus: dict[str, list[dict]] = {}
    for row in species_best:
        by_genus.setdefault(genus_of(row["organism"]), []).append(row)
    kept: list[dict] = []
    cap = int(spec["max_per_genus"])
    for genus in sorted(by_genus):
        ranked = sorted(by_genus[genus], key=lambda r: (-r["contig_n50"], r["accession"]))
        if genus in known:
            kept.extend(ranked)
        else:
            kept.extend(ranked[:cap])
            excluded.extend(dict(r, reason="genus_cap") for r in ranked[cap:])

    def role(row: dict) -> str:
        genus = genus_of(row["organism"])
        if genus in known:
            return "known_variant"
        if genus in standard:
            return "standard_control"
        return "screen"

    size_key = lambda r: (r["length"], r["accession"])  # noqa: E731
    anchors = sorted((r for r in kept if role(r) != "screen"), key=size_key)
    rest: dict[str, list[dict]] = {g: [] for g in group_order}
    for row in kept:
        if role(row) == "screen":
            rest.setdefault(row["group"], []).append(row)
    for group in rest:
        rest[group].sort(key=size_key)
    ordered = list(anchors)
    depth = max([len(v) for v in rest.values()] or [0])
    groups = group_order + sorted(g for g in rest if g not in group_order)
    for i in range(depth):
        for group in groups:
            if i < len(rest[group]):
                ordered.append(rest[group][i])
    targets = [dict(row, role=role(row), order=n + 1) for n, row in enumerate(ordered)]
    return targets, excluded


def flag_genome(inferred: str, result: dict | None = None) -> dict:
    """Compare a KACI call with the standard code. A genome is flagged iff at least one
    stop codon is called as an amino acid or one sense codon is called as a different
    amino acid (AGA/AGG read as Lys are KACI's known artefacts and never flag)."""
    cmp = compare(inferred, STANDARD)
    changes = {}
    for codon, got in cmp["stop_called"]:
        changes[codon] = got
    for codon, _exp, got in cmp["sense_unexpected"]:
        changes[codon] = got
    detail = {}
    for codon, got in changes.items():
        entry = (result or {}).get(codon) or {}
        detail[codon] = {"called": got, "standard": STANDARD[CODONS.index(codon)],
                         "n": _int(entry.get("n_")), "p": entry.get(got)}
    return {
        "flagged": bool(changes),
        "changes": changes,
        "detail": detail,
        "artefacts": cmp["artefacts"],
        "n_sense_called": len(cmp["sense_expected"]) + len(cmp["sense_unexpected"]) + len(cmp["artefacts"]),
        "n_sense_uncalled": len(cmp["sense_uncalled"]),
    }


def grade_known(changes: dict, expected: dict) -> dict:
    """P25, one assembly of a genus with a documented variant code: pass iff at least one
    documented change is called exactly and every called change is a documented one."""
    matched = sorted(c for c, aa in expected.items() if changes.get(c) == aa)
    contradicting = sorted([c, aa] for c, aa in changes.items() if expected.get(c) != aa)
    return {"pass": bool(matched) and not contradicting, "matched": matched,
            "contradicting": contradicting,
            "missed": sorted(c for c in expected if c not in changes)}


def grade_tranche(rows: list[dict], spec: dict) -> dict:
    """Grade P25 and P26 and list candidates from processed rows.

    Each row: {"accession", "organism", "group", "role", "changes": {codon: aa},
    "detail": {...}} for a genome KACI processed without error.
    """
    known = spec["known_variant_genera"]
    p25_rows, p26_rows, candidates = [], [], []
    for row in rows:
        genus = genus_of(row["organism"])
        if row["role"] == "known_variant":
            g = grade_known(row["changes"], known[genus]["changes"])
            p25_rows.append({"accession": row["accession"], "organism": row["organism"],
                             "expected": known[genus]["changes"], "called": row["changes"], **g})
        elif row["role"] == "standard_control":
            p26_rows.append({"accession": row["accession"], "organism": row["organism"],
                             "flagged": bool(row["changes"]), "called": row["changes"]})
        elif row["changes"]:
            candidates.append(row)

    def verdict(items: list[dict], ok) -> str:
        if not items:
            return "not graded"
        return "pass" if all(ok(i) for i in items) else "fail"

    seen: dict[tuple, set] = {}
    for row in candidates:
        for codon, aa in row["changes"].items():
            seen.setdefault((genus_of(row["organism"]), codon, aa), set()).add(species_key(row["organism"]))
    ranked = []
    for row in candidates:
        genus = genus_of(row["organism"])
        replicated = sorted(c for c, aa in row["changes"].items() if len(seen[(genus, c, aa)]) >= 2)
        max_n = max([_int((row.get("detail") or {}).get(c, {}).get("n")) for c in row["changes"]] or [0])
        ranked.append({"accession": row["accession"], "organism": row["organism"], "group": row["group"],
                       "changes": row["changes"], "detail": row.get("detail") or {},
                       "replicated_in_genus": replicated, "max_n": max_n,
                       "stop_changes": sorted(c for c in row["changes"] if c in STOPS),
                       "sense_changes": sorted(c for c in row["changes"] if c not in STOPS)})
    ranked.sort(key=lambda r: (0 if r["replicated_in_genus"] else 1, -r["max_n"], r["accession"]))
    return {
        "P25": {"verdict": verdict(p25_rows, lambda i: i["pass"]), "n": len(p25_rows), "rows": p25_rows},
        "P26": {"verdict": verdict(p26_rows, lambda i: not i["flagged"]), "n": len(p26_rows),
                "n_flagged": sum(1 for i in p26_rows if i["flagged"]), "rows": p26_rows},
        "n_screen_processed": sum(1 for r in rows if r["role"] == "screen"),
        "candidates": ranked,
    }
