#!/usr/bin/env bash
# run_followup.sh -- settle the graphs that the census (run_census.sh) left open; see followup/settle_open_graphs.py.
#
#   ./run_followup.sh                 order 10, 4 parallel Singular jobs
#   ORDER=9 ./run_followup.sh         order 9
#   WORKERS=2 ./run_followup.sh       fewer parallel jobs
# Restartable: answers already computed are kept in work/order<ORDER>/followup/configurations.log.
# Writes work/order<ORDER>/followup/followup.txt and work/order<ORDER>/results/M<ORDER>_final.txt.
# Needs Singular (macOS: brew install singular; Debian/Ubuntu: apt install singular).
# Note: on the Mac Studio used for the census, 10 or 6 simultaneous Singular jobs crashed the machine twice;
# 4 was stable.  Large Groebner computations can use a lot of memory.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")" && pwd)
ORDER=${ORDER:-10}; WORKERS=${WORKERS:-4}
OUT=${OUT:-"$ROOT/work/order$ORDER"}
[ -x "$ROOT/.venv/bin/python3" ] || { echo "run ./run_census.sh first (it sets up .venv)"; exit 1; }
export PATH="$ROOT/.venv/bin:$PATH" OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
S=$(command -v Singular || ls /opt/homebrew/bin/Singular 2>/dev/null | head -1 || true)
[ -n "$S" ] || { echo "Singular not found: brew install singular (macOS) or apt install singular"; exit 1; }
export SINGULAR="$S"
echo 'ring r=0,(x),dp; ideal I = x2+x+1; print(std(I)); quit;' | "$SINGULAR" -q > /dev/null || { echo "Singular does not run"; exit 1; }
[ -f "$OUT/results/unresolved.txt" ] || { echo "no $OUT/results/unresolved.txt: run ./run_census.sh first"; exit 1; }
echo "$(wc -l < "$OUT/results/unresolved.txt" | tr -d ' ') graphs to settle, $WORKERS parallel jobs"
if grep -q '^ICzvbp}xo ' "$OUT/results/unresolved.txt"; then
  (mkdir -p "$OUT/followup" && cd "$OUT/followup" && python3 "$ROOT/followup/real_obstruction_example.py")
fi
caffeinate_cmd=""; command -v caffeinate > /dev/null && caffeinate_cmd="caffeinate -i"
$caffeinate_cmd python3 -u "$ROOT/followup/settle_open_graphs.py" "$OUT/results/unresolved.txt" "$OUT/followup" \
  --workers "$WORKERS" --apply "$OUT/results/M$ORDER.txt"
