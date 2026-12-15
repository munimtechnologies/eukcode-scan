#!/usr/bin/env bash
# eukcode-scan: run addendum A8 (six KACI controls) and, only if its gate opens, addendum
# A10 (KACI triage tranche 1) on a plain Linux host without root: no apt, no sudo, no
# container. Copyright 2026 MV2 of Munim, Inc. Apache-2.0. Code written by AI agents
# working in MV2's name.
#
# Usage: bash inspiron/job_a8_a10.sh JOB_ROOT
#   JOB_ROOT gets venv/ data/ out/ logs/. The repository checkout this script sits in is
#   the work folder (lib-kaci is cloned and built inside it).
# Environment (optional): EUKCODE_PYTHON (default python3, must be >= 3.10),
#   EUKCODE_THREADS (default 2), EUKCODE_A10_BUDGET_H (default 30).
# A venv that already exists at JOB_ROOT/venv with numpy in it is used as it is.
set -u
ROOT="${1:?usage: job_a8_a10.sh JOB_ROOT}"
HERE="$(cd "$(dirname "$0")/.." && pwd)"
COMMIT=cc8601f2121ddb2546b69c5d494652c38294c02a
PY="${EUKCODE_PYTHON:-python3}"
THREADS="${EUKCODE_THREADS:-2}"
BUDGET_H="${EUKCODE_A10_BUDGET_H:-30}"
PREREG_URL=https://raw.githubusercontent.com/munimtechnologies/eukcode-scan/main/PREREGISTRATION_A10.md
mkdir -p "$ROOT/data" "$ROOT/out" "$ROOT/logs"
ROOT="$(cd "$ROOT" && pwd)"
LOGS="$ROOT/logs"
VPY="$ROOT/venv/bin/python"
date -u +%FT%TZ > "$LOGS/started_utc"
: > "$LOGS/exit_codes.tsv"
rm -f "$LOGS/DONE"

step() {  # step NAME COMMAND...: run it, keep stdout/stderr, record the exit code
  local name="$1"; shift
  "$@" > "$LOGS/$name.stdout" 2> "$LOGS/$name.stderr"
  local code=$?
  printf '%s\t%s\n' "$name" "$code" >> "$LOGS/exit_codes.tsv"
  return $code
}

finish() {  # finish MESSAGE EXIT_CODE
  date -u +%FT%TZ > "$LOGS/finished_utc"
  echo "$1" > "$LOGS/DONE"
  echo "$1"
  exit "$2"
}

check_tools() {
  local tool
  for tool in git make cc curl sha256sum; do
    command -v "$tool" || { echo "missing tool: $tool"; return 1; }
  done
  "$PY" -c 'import sys; print(sys.version); sys.exit(0 if sys.version_info >= (3, 10) else 1)' \
    || { echo "python >= 3.10 needed (lib-kaci uses match statements)"; return 1; }
  printf '#include <zlib.h>\nint main(void){return 0;}\n' | cc -x c - -lz -o "$ROOT/zlib_check" \
    || { echo "zlib headers or library missing (set CPATH and LIBRARY_PATH to a user-space zlib)"; return 1; }
  rm -f "$ROOT/zlib_check"
}

make_venv() {
  if [ ! -x "$VPY" ]; then
    "$PY" -m venv "$ROOT/venv" || return 1
  fi
  "$VPY" -c 'import numpy' 2>/dev/null || "$VPY" -m pip install --quiet numpy || return 1
  "$VPY" -c 'import sys, numpy; print(sys.version); print("numpy", numpy.__version__)'
}

build_kaci() {
  cd "$HERE" || return 1
  if [ ! -d lib-kaci ]; then
    git clone --quiet https://github.com/artmeln/lib-kaci.git lib-kaci || return 1
  fi
  git -C lib-kaci checkout --quiet "$COMMIT" || return 1
  [ "$(git -C lib-kaci rev-parse HEAD)" = "$COMMIT" ] || { echo "lib-kaci is not at the pinned commit"; return 1; }
  (cd lib-kaci/src && make libkaci) || return 1
  ls -l lib-kaci/src/libkaci.so
}

record_code() {
  cd "$HERE" || return 1
  git rev-parse HEAD 2>/dev/null || echo "no git checkout"
  sha256sum run_kaci.py eukcode/kaci_io.py kaci_controls.json test_kaci.py \
    run_a10.py eukcode/a10.py a10_targets.json test_a10.py PREREGISTRATION_A8.md PREREGISTRATION_A10.md
}

prereg_public() {  # A10 runs only if its pre-registration is public and identical to this copy
  local want got i
  want="$(sha256sum "$HERE/PREREGISTRATION_A10.md" | cut -d' ' -f1)"
  for i in $(seq 1 24); do
    got="$(curl -fsSL "$PREREG_URL" | sha256sum | cut -d' ' -f1)"
    echo "attempt $i: local $want github $got"
    [ "$want" = "$got" ] && return 0
    sleep 300
  done
  return 1
}

step 00_tools check_tools || finish "failed: tools missing (see logs/00_tools.stdout); nothing was installed" 3
step 01_venv make_venv || finish "failed: venv or numpy" 4
step 02_build_kaci build_kaci || finish "failed: lib-kaci build" 5
step 03_code record_code
cd "$HERE" || finish "failed: cd" 6
step 04_test_a8 "$VPY" -m unittest -v test_kaci || finish "failed: test_kaci" 7
step 05_test_a10 "$VPY" -m unittest -v test_a10
A10_TESTS=$?
step 06_a8_controls "$VPY" run_kaci.py --data-dir "$ROOT/data" --out-dir "$ROOT/out" --threads "$THREADS" \
  || finish "failed: A8 control run (see logs/06_a8_controls.stderr)" 8
[ -f "$ROOT/out/a8_grade.json" ] || finish "failed: A8 wrote no grade" 9
if [ "$A10_TESTS" -ne 0 ]; then
  finish "A8 done; A10 skipped: test_a10 failed" 0
fi
step 07_prereg_public prereg_public || finish "A8 done; A10 skipped: PREREGISTRATION_A10.md on GitHub is missing or differs" 0
step 08_a10 "$VPY" run_a10.py --data-dir "$ROOT/data" --out-dir "$ROOT/out" --gate "$ROOT/out/a8_grade.json" \
  --threads "$THREADS" --time-budget-h "$BUDGET_H" || finish "A8 done; A10 failed (see logs/08_a10.stderr)" 10
finish "A8 and A10 steps done (A10 runs only if the A8 gate is open: see out/a10/a10_status.json)" 0
