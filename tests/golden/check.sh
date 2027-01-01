#!/bin/bash
# Run the suites and compare against the golden manifest.
#
# Usage: tests/golden/check.sh [work_dir] [suite...]
#   work_dir defaults to a new temporary directory.
# Exits 0 only if every expected output is present and matches.
H=$(cd "$(dirname "$0")" && pwd)
W=${1:-$(mktemp -d)}; shift 2>/dev/null
"$H/run_suites.sh" "$W/out" "$@"; run_rc=$?
"$H/hash_outputs.sh" "$W/out" | LC_ALL=C sort -k2 > "$W/actual.sha256"
cases=$(cut -d' ' -f3 "$W/actual.sha256" | cut -d/ -f1 | sort -u | paste -sd'|')
grep -E "  ($cases)/" "$H/expected.sha256" | LC_ALL=C sort -k2 > "$W/expected.sha256"
if diff "$W/expected.sha256" "$W/actual.sha256" > "$W/diff.txt"; then
  [ $run_rc = 0 ] || { echo "Outputs match, but a command exited non-zero"; exit 1; }
  echo "GOLDEN OK: $(wc -l < "$W/expected.sha256") outputs match ($W)"
else
  echo "GOLDEN MISMATCH ($W/diff.txt):"; cat "$W/diff.txt"; exit 1
fi
