#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
[[ -f "$ROOT/.venv/bin/activate" ]] && source "$ROOT/.venv/bin/activate"
DEMO=(); if [[ ${1:-} == --demo ]]; then
 python "$ROOT/scripts/demo_data.py"; INPUT="$ROOT/source_data/demo"; OUTPUT="$ROOT/output/demo"; DEMO=(--demo); FORMATS="${2:-pdf}"
elif [[ $# -ge 2 ]]; then INPUT="$(realpath "$1")"; OUTPUT="$(realpath -m "$2")"; FORMATS="${3:-pdf,svg,png}"; else echo 'Usage: ./run.sh --demo | ./run.sh INPUT OUTPUT [pdf,svg,png,tiff]'; exit 2; fi
mkdir -p "$OUTPUT"
python "$ROOT/scripts/plot_python.py" --input "$INPUT" --output "$OUTPUT/python" --formats "$FORMATS" "${DEMO[@]}" 2>&1 | tee "$OUTPUT/python.log"
if command -v Rscript >/dev/null; then
 Rscript "$ROOT/scripts/plot_R.R" "$INPUT" "$OUTPUT/R" "$ROOT/config/palette.json" "${DEMO[@]}" "--formats=$FORMATS" 2>&1 | tee "$OUTPUT/R.log"
else echo 'Rscript missing; Python complete, R not executed' | tee "$OUTPUT/R.log"; exit 3; fi
