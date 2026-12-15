# eukcode-scan addendum A10: KACI triage tranche 1 (non-ciliate protist lineages).
# Copyright 2026 MV2 of Munim, Inc. Licensed under the Apache License, Version 2.0 (Apache-2.0).
# Code written by AI agents working in MV2's name.
"""Usage (after run_kaci.py has written a8_grade.json):

    python run_a10.py --data-dir DATA --out-dir OUT --gate OUT/a8_grade.json --threads 2

Runs only if the A8 gate is open (all six KACI controls passed in that run). It takes a
census of NCBI GenBank assemblies for the registered taxa, selects targets by the
registered rules (eukcode/a10.py), runs KACI on each with the A8 pins and calling rule,
and grades P25 and P26. KACI alone never makes a claim: flagged assemblies are
candidates for the registered Codetta + check-2 path. See PREREGISTRATION_A10.md.
"""
from __future__ import annotations

import argparse
import csv
import json
import shutil
import sys
import tempfile
import time
import traceback
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from eukcode.a10 import flag_genome, grade_tranche, select_targets, trim_report  # noqa: E402
from eukcode.kaci_io import STANDARD, infer_code  # noqa: E402
from run_kaci import UA, ensure_reference, fetch_genome, log, peak_rss_gb  # noqa: E402

CENSUS_COLUMNS = ["accession", "organism", "tax_id", "group", "taxon", "length", "contig_n50",
                  "level", "reference", "atypical"]


def api_json(url: str, tries: int = 6) -> dict:
    last = None
    for attempt in range(tries):
        try:
            with urllib.request.urlopen(urllib.request.Request(url, headers=UA), timeout=120) as r:
                return json.loads(r.read().decode("utf-8"))
        except (urllib.error.URLError, OSError, ValueError) as error:
            last = error
            log(f"census attempt {attempt + 1} failed: {error}")
            if isinstance(error, urllib.error.HTTPError) and error.code in (400, 404):
                break  # a taxon name NCBI does not know: recorded, not retried
            time.sleep(10 * (attempt + 1))
    raise IOError(f"census request failed: {url}: {last}")


def take_census(spec: dict) -> tuple[list[dict], dict]:
    rows, info = [], {}
    for group in spec["groups"]:
        for taxon in group["taxa"]:
            base = spec["report_url"].format(taxon=urllib.parse.quote(taxon))
            token, n, total, error = "", 0, None, None
            try:
                while True:
                    url = base + ("&page_token=" + urllib.parse.quote(token) if token else "")
                    data = api_json(url)
                    if total is None:
                        total = data.get("total_count", 0)
                    for report in data.get("reports") or []:
                        rows.append(trim_report(report, group["id"], taxon))
                        n += 1
                    token = data.get("next_page_token") or ""
                    time.sleep(1.5)
                    if not token:
                        break
            except Exception as err:  # noqa: BLE001 - recorded per taxon, never hidden
                error = f"{type(err).__name__}: {err}"
            info[taxon] = {"group": group["id"], "total_count": total, "rows": n, "error": error}
            log(f"census {taxon}: {n} rows (total_count {total}) {error or ''}")
    return rows, info


def write_csv(path: Path, rows: list[dict], columns: list[str]) -> None:
    with open(path, "w", encoding="utf-8", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=columns, extrasaction="ignore")
        w.writeheader()
        for row in rows:
            w.writerow(row)


def write_json(path: Path, obj) -> None:
    tmp = path.with_name(path.name + ".tmp")
    tmp.write_text(json.dumps(obj, indent=1), encoding="utf-8")
    tmp.replace(path)


def result_md(summary: dict) -> str:
    g = summary["grades"]
    lines = ["# A10 KACI triage tranche 1", "",
             f"Targets {summary['n_targets']}, processed {summary['n_processed']}, "
             f"errors {summary['n_errors']}, not run {summary['n_not_run']} ({summary['stopped']}).", "",
             f"P25 (documented variant codes found again): {g['P25']['verdict']} (n = {g['P25']['n']})", "",
             "| accession | organism | expected | called | pass |", "|---|---|---|---|---|"]
    for r in g["P25"]["rows"]:
        lines.append(f"| {r['accession']} | {r['organism']} | {json.dumps(r['expected'])} | "
                     f"{json.dumps(r['called'])} | {r['pass']} |")
    lines += ["", f"P26 (standard-code controls not flagged): {g['P26']['verdict']} "
                  f"(n = {g['P26']['n']}, flagged {g['P26']['n_flagged']})", "",
              "| accession | organism | called |", "|---|---|---|"]
    for r in g["P26"]["rows"]:
        if r["flagged"]:
            lines.append(f"| {r['accession']} | {r['organism']} | {json.dumps(r['called'])} |")
    lines += ["", f"Candidates (flagged, outside both control sets): {len(g['candidates'])} of "
                  f"{g['n_screen_processed']} screened. Candidates are not findings; each goes to "
                  "Codetta + check 2.", "",
              "| accession | organism | group | changes | n | replicated in genus |", "|---|---|---|---|---|---|"]
    for r in g["candidates"]:
        lines.append(f"| {r['accession']} | {r['organism']} | {r['group']} | {json.dumps(r['changes'])} | "
                     f"{r['max_n']} | {', '.join(r['replicated_in_genus'])} |")
    return "\n".join(lines) + "\n"


def main() -> int:
    ap = argparse.ArgumentParser()
    ap.add_argument("--data-dir", required=True)
    ap.add_argument("--out-dir", required=True)
    ap.add_argument("--gate", required=True, help="a8_grade.json written by run_kaci.py")
    ap.add_argument("--threads", type=int, default=2)
    ap.add_argument("--time-budget-h", type=float, default=30.0)
    ap.add_argument("--max-genomes", type=int, default=0, help="0 = no cap (debug only)")
    args = ap.parse_args()
    out = Path(args.out_dir) / "a10"
    out.mkdir(parents=True, exist_ok=True)
    started = time.time()

    try:
        gate = json.loads(Path(args.gate).read_text(encoding="utf-8"))
    except (OSError, ValueError) as error:
        write_json(out / "a10_status.json", {"stage": "gate-missing", "error": str(error)})
        log(f"A10 not run: gate file unreadable: {error}")
        return 2
    if gate.get("adopt_kaci_triage") is not True:
        write_json(out / "a10_status.json", {
            "stage": "gate-closed", "adopt_kaci_triage": gate.get("adopt_kaci_triage"),
            "passed": gate.get("passed"), "failed": gate.get("failed"), "not_graded": gate.get("not_graded")})
        log("A10 not run: the A8 gate is closed (not all six controls passed)")
        return 0

    spec = json.loads((HERE / "a10_targets.json").read_text(encoding="utf-8"))
    pins = json.loads((HERE / "kaci_controls.json").read_text(encoding="utf-8"))
    status = {"stage": "census", "started": started}
    write_json(out / "a10_status.json", status)
    census_rows, census_info = take_census(spec)
    write_csv(out / "a10_census.csv", census_rows, CENSUS_COLUMNS)
    targets, excluded = select_targets(census_rows, spec)
    write_csv(out / "a10_targets.csv", targets, ["order", "role"] + CENSUS_COLUMNS)
    write_csv(out / "a10_excluded.csv", excluded, ["reason"] + CENSUS_COLUMNS)
    log(f"census {len(census_rows)} rows, targets {len(targets)}, excluded {len(excluded)}")
    if args.max_genomes:
        targets = targets[:args.max_genomes]

    ref_bin = ensure_reference(Path(args.data_dir), pins["reference"])
    sys.path.insert(0, str(HERE / "lib-kaci"))
    from src.libkaci_wrapper import LibKaci  # type: ignore  # noqa: E402

    lib = LibKaci(str(HERE / "lib-kaci" / "src" / "libkaci.so"))
    p = pins["params"]
    lib.set_kmer_size(int(p["kmer_size"]))
    lib.set_translation_table(STANDARD)
    lib.set_verbose(False)
    lib.set_report_query_details(False)
    raw_out = out / "raw"
    raw_out.mkdir(parents=True, exist_ok=True)
    (out / "kaci").mkdir(exist_ok=True)
    lib.set_output_dir(str(raw_out))
    lib.set_max_query_count(int(p["max_query_count"]))
    lib.set_n_threads(int(args.threads))
    status["stage"] = "loading reference"
    write_json(out / "a10_status.json", status)
    lib.load_ref_bin(str(ref_bin))
    log(f"reference loaded, peak RSS {peak_rss_gb()} GB")

    rows_path = out / "a10_rows.jsonl"
    rows_path.write_text("", encoding="utf-8")
    processed, errors, stopped = [], [], "all targets run"
    budget_s = args.time_budget_h * 3600.0
    tmp = Path(tempfile.mkdtemp(prefix="kaci-a10-"))
    n_done = 0
    for t in targets:
        if time.time() - started > budget_s:
            stopped = f"time budget of {args.time_budget_h} h reached"
            break
        acc = t["accession"]
        row = {k: t[k] for k in ("order", "role", "accession", "organism", "group", "length")}
        status.update(stage=f"genome {t['order']}/{len(targets)} {acc}", n_done=n_done)
        write_json(out / "a10_status.json", status)
        try:
            genome, counts = fetch_genome(acc, tmp)
            row["fasta"] = {k: counts[k] for k in ("kept", "dropped", "bytes")}
            lib.set_input_dir(str(tmp))
            before = {q.name for q in raw_out.glob("*.json")}
            t1 = time.time()
            lib.process_query(str(genome))
            row["kaci_s"] = round(time.time() - t1, 1)
            new = sorted(q for q in raw_out.glob("*.json") if q.name not in before)
            if len(new) != 1:
                raise RuntimeError(f"expected one new KACI output, found {[q.name for q in new]}")
            dest = out / "kaci" / f"{acc}.kaci.json"
            new[0].replace(dest)
            result = json.loads(dest.read_text(encoding="utf-8"))
            code = infer_code(result, int(p["min_n"]), float(p["high_conf"]))
            row["inferred_code"] = code
            row.update(flag_genome(code, result))
            processed.append(row)
        except Exception as error:  # noqa: BLE001 - one genome's failure is recorded
            row["error"] = f"{type(error).__name__}: {error}"
            errors.append(row)
            traceback.print_exc()
        for leftover in tmp.iterdir():
            if leftover.is_file():
                leftover.unlink()
        n_done += 1
        with open(rows_path, "a", encoding="utf-8") as fh:
            fh.write(json.dumps(row) + "\n")
        summary = {
            "addendum": "A10", "complete": False, "stopped": "running",
            "census": census_info, "n_census_rows": len(census_rows), "n_targets": len(targets),
            "n_processed": len(processed), "n_errors": len(errors),
            "n_not_run": len(targets) - n_done, "peak_rss_gb": peak_rss_gb(),
            "elapsed_h": round((time.time() - started) / 3600.0, 2),
            "grades": grade_tranche(processed, spec),
        }
        write_json(out / "a10_results.json", summary)
        log(f"{t['order']}/{len(targets)} {acc} {t['organism']}: "
            f"{row.get('changes', row.get('error'))} ({row.get('kaci_s')} s)")
    shutil.rmtree(tmp, ignore_errors=True)
    lib.free_resources()

    summary = {
        "addendum": "A10", "complete": n_done == len(targets), "stopped": stopped,
        "census": census_info, "n_census_rows": len(census_rows), "n_targets": len(targets),
        "n_processed": len(processed), "n_errors": len(errors),
        "n_not_run": len(targets) - n_done, "peak_rss_gb": peak_rss_gb(),
        "elapsed_h": round((time.time() - started) / 3600.0, 2),
        "grades": grade_tranche(processed, spec),
    }
    write_json(out / "a10_results.json", summary)
    (out / "A10_RESULT.md").write_text(result_md(summary), encoding="utf-8")
    status.update(stage="done", n_done=n_done)
    write_json(out / "a10_status.json", status)
    return 0


if __name__ == "__main__":
    sys.exit(main())
