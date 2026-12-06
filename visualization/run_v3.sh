#!/usr/bin/env bash
set -euo pipefail
ROOT="$(cd "$(dirname "$0")" && pwd)"
[[ -f "$ROOT/.venv/bin/activate" ]] && source "$ROOT/.venv/bin/activate"
DEMO=()
if [[ ${1:-} == --demo ]]; then
  python "$ROOT/advanced/demo.py"
  INPUT="$ROOT/source_data/demo_v2"; OUTPUT="$ROOT/output/demo_v3"; FORMATS="${2:-pdf}"; DEMO=(--demo)
elif [[ $# -ge 2 ]]; then
  INPUT="$(realpath "$1")"; OUTPUT="$(realpath -m "$2")"; FORMATS="${3:-pdf}"
else
  echo 'Usage: bash run_v3.sh --demo [pdf,svg,png] | INPUT OUTPUT [pdf,svg,png,tiff]'; exit 2
fi
mkdir -p "$OUTPUT"
python "$ROOT/workflow/audit.py" --input "$INPUT" --output "$OUTPUT" "${DEMO[@]}"
python "$ROOT/scripts/plot_python.py" --input "$INPUT" --output "$OUTPUT/python" --formats "$FORMATS" "${DEMO[@]}" 2>&1 | tee "$OUTPUT/python.log"
python "$ROOT/advanced/run.py" --input "$INPUT" --output "$OUTPUT/advanced_python" --formats "$FORMATS" "${DEMO[@]}" 2>&1 | tee "$OUTPUT/advanced_python.log"
python "$ROOT/workflow/spatial_qc.py" --input "$INPUT" --output "$OUTPUT/qc" --formats "$FORMATS" "${DEMO[@]}" 2>&1 | tee "$OUTPUT/qc.log"
if command -v Rscript >/dev/null; then
  Rscript "$ROOT/scripts/plot_R.R" "$INPUT" "$OUTPUT/R" "$ROOT/config/palette.json" "${DEMO[@]}" "--formats=$FORMATS" 2>&1 | tee "$OUTPUT/R.log"
  Rscript "$ROOT/advanced/plot_R.R" "$INPUT" "$OUTPUT/advanced_R" "$ROOT/config/palette.json" "${DEMO[@]}" "--formats=$FORMATS" 2>&1 | tee "$OUTPUT/advanced_R.log"
else
  echo 'Rscript missing: R panels not generated' | tee "$OUTPUT/R.log"
  python "$ROOT/workflow/gallery.py" "$OUTPUT"
  exit 3
fi
python "$ROOT/workflow/gallery.py" "$OUTPUT"
if [[ ${#DEMO[@]} -gt 0 && ",$FORMATS," == *,pdf,* ]]; then
  if python -c 'import pypdf' 2>/dev/null; then
    python "$ROOT/workflow/assemble.py" --root "$OUTPUT" --layout "$ROOT/workflow/demo_layout.json" --output "$OUTPUT/Figure_demo.pdf"
  else
    echo 'Optional assembly not run: install requirements_assembly.txt'
  fi
fi
