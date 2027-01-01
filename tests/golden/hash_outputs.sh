#!/bin/bash
# Print "<sha256>  <case>/<file>" for every output under <out_dir>, after
# removing run-specific text: wall-clock timings, absolute paths and the
# auto-generated seed that imode records in its .log file, and ilmode's
# "Processed in <t> seconds" line.
# Copied input files are skipped.
#
# Usage: tests/golden/hash_outputs.sh <out_dir>
O=$1; [ -d "$O" ] || { echo "Usage: $0 <out_dir>"; exit 2; }
INPUTS='^(1ab3\.pdb|funcTSS\.txt|1sx4A\.pdb|1oel\.ccp4|1oel\.pdb|1aon\.pdb|3hsz\.pdb|3ht0\.pdb|4ake\.pdb)$'
norm() {
  sed -E -e '/[Tt]ime|TIME|[Ee]lapsed|--seed [0-9]+$|Processed in/d' \
         -e 's#/[^ ]*/bin/[^ ]*#<PATH>#g' \
         -e 's/[0-9]+\.[0-9]+ ?(s|sec)\b/<T>s/g' "$1"
}
cd "$O" && find . -type f | sed 's#^\./##' | LC_ALL=C sort | while read -r f; do
  basename "$f" | grep -qE "$INPUTS" && continue
  echo "$(norm "$f" | sha256sum | cut -d' ' -f1)  $f"
done
