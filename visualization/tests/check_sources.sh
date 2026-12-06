#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")/.." && pwd)"
[[ -f "$ROOT/.venv/bin/activate" ]] && source "$ROOT/.venv/bin/activate"
python -m compileall -q "$ROOT/scripts" "$ROOT/advanced" "$ROOT/workflow" "$ROOT/adapters" "$ROOT/analysis" "$ROOT/tests"
for script in "$ROOT"/install.sh "$ROOT"/run*.sh; do bash -n "$script"; done
if command -v Rscript >/dev/null; then
  Rscript -e 'for(p in commandArgs(TRUE)) {parse(file=p);cat("Parsed",p,"\n")}' "$ROOT/scripts/install_R.R" "$ROOT/scripts/plot_R.R" "$ROOT/advanced/plot_R.R" "$ROOT/analysis/paired_de.R"
else
  echo 'R syntax check skipped: Rscript unavailable'
fi
echo 'Source checks completed; this does not establish runtime success.'
