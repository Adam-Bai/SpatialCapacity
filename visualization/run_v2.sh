#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
[[ -f "$ROOT/.venv/bin/activate" ]] && source "$ROOT/.venv/bin/activate"
DEMO=()
if [[ ${1:-} == --demo ]]; then
  python "$ROOT/advanced/demo.py"
  INPUT="$ROOT/source_data/demo_v2"; OUTPUT="$ROOT/output/demo_v2"; FORMATS="${2:-pdf}"; DEMO=(--demo)
elif [[ $# -ge 2 ]]; then
  INPUT="$(realpath "$1")"; OUTPUT="$(realpath -m "$2")"; FORMATS="${3:-pdf}"
  [[ "$(basename "$INPUT")" != demo && "$(basename "$INPUT")" != demo_v2 ]] || { echo 'Use --demo for synthetic fixtures'; exit 2; }
else
  echo 'Usage: bash run_v2.sh --demo [pdf] | INPUT OUTPUT [pdf,svg,png,tiff]'; exit 2
fi
mkdir -p "$OUTPUT"
python "$ROOT/scripts/plot_python.py" --input "$INPUT" --output "$OUTPUT/python" --formats "$FORMATS" "${DEMO[@]}" 2>&1 | tee "$OUTPUT/python.log"
python "$ROOT/advanced/run.py" --input "$INPUT" --output "$OUTPUT/advanced_python" --formats "$FORMATS" "${DEMO[@]}" 2>&1 | tee "$OUTPUT/advanced_python.log"
if ! command -v Rscript >/dev/null; then echo 'Rscript missing: Python finished, R not executed'; exit 3; fi
Rscript "$ROOT/scripts/plot_R.R" "$INPUT" "$OUTPUT/R" "$ROOT/config/palette.json" "${DEMO[@]}" "--formats=$FORMATS" 2>&1 | tee "$OUTPUT/R.log"
Rscript "$ROOT/advanced/plot_R.R" "$INPUT" "$OUTPUT/advanced_R" "$ROOT/config/palette.json" "${DEMO[@]}" "--formats=$FORMATS" 2>&1 | tee "$OUTPUT/advanced_R.log"
