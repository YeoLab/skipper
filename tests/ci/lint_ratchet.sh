#!/usr/bin/env bash
# Run `snakemake --lint` and fail if it reports more findings than the baseline.
# When CI was added Skipper had 54 findings single-end (ENCODE4) and 58 paired-end (ENCODE3).
# Lower the baseline files as you fix them.
# Usage: bash tests/ci/lint_ratchet.sh CONFIG BASELINE_FILE [SNAKEMAKE_COMMAND...]
set -uo pipefail
cd "$(dirname "$0")/../.."
config=$1
baseline_file=$2
shift 2
snakemake=("${@:-snakemake}")
report=$(mktemp "${TMPDIR:-/tmp}/skipper-lint.XXXXXX") || exit 1

"${snakemake[@]}" -s Skipper.py --configfile "$config" --lint --cores 1 >"$report" 2>&1
rc=$?
count=$(grep -cE '^    \* ' "$report")
baseline=$(tr -d '[:space:]' <"$baseline_file") || exit 1
[[ $baseline =~ ^[0-9]+$ ]] || { echo "FAILED: $baseline_file must hold a number"; exit 1; }
cat "$report"

if [ "$rc" -ne 0 ] && [ "$count" -eq 0 ]; then
  echo "FAILED: snakemake --lint exited $rc without reporting lints (did the workflow fail to parse?)"
  exit 1
fi
echo "snakemake --lint: $count findings (baseline $baseline)"
if [ "$count" -gt "$baseline" ]; then
  echo "FAILED: new lint findings. Fix them, or explain why in the pull request."
  exit 1
fi
if [ "$count" -lt "$baseline" ]; then
  echo "Fewer findings than the baseline: lower $baseline_file to $count."
fi
