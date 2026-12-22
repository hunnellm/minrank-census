#!/usr/bin/env bash
# run_census.sh -- the census: maximum nullity of every connected graph of order 9 or 10.
#
#   ./run_census.sh                  order 10 (the default), 10 parallel workers, resumes automatically
#   ORDER=9 ./run_census.sh          order 9 (uses only the order-8 facts: M = Zhat at order <= 8)
#   JOBS=8 ./run_census.sh           number of parallel workers
#   PARTS="0 1" ./run_census.sh      only these chunks (a quick test; each chunk is 1/MOD of the graphs)
#   ./run_census.sh summary          print the summary of what has finished so far
#
# Steps: build the C programs, run selftest.py, generate the graphs with geng and deal them into MOD chunks,
# process each chunk (census/process_chunk.sh: four stages + re-verification of every certificate), and collect
# results/M<ORDER>.txt, results/M_lt_Zhat.txt and results/unresolved.txt.  Graphs left open (unresolved.txt) are
# settled afterwards by ./run_followup.sh.
# Needs: a C compiler, python3 (>= 3.9), nauty's geng.  Python packages are installed into .venv on first use.
set -euo pipefail
ROOT=$(cd "$(dirname "$0")" && pwd)
export ORDER=${ORDER:-10}
case "$ORDER" in
  10) export MOD=${MOD:-400} EXPECT=11716571 M_KNOWN_MAX=9 ;;
  9)  export MOD=${MOD:-40}  EXPECT=261080   M_KNOWN_MAX=8 ;;
  *)  echo "ORDER must be 9 or 10"; exit 1 ;;
esac
export SRC="$ROOT/census" OUT=${OUT:-"$ROOT/work/order$ORDER"}
JOBS=${JOBS:-10}

# Python environment (made once, in .venv)
if [ ! -x "$ROOT/.venv/bin/python3" ]; then
  echo "setting up the python environment in .venv ..."
  python3 -m venv "$ROOT/.venv"
  "$ROOT/.venv/bin/pip" install -q --upgrade pip
  "$ROOT/.venv/bin/pip" install -q -r "$ROOT/requirements.txt"
fi
export PATH="$ROOT/.venv/bin:$PATH"
mkdir -p "$OUT"
[ "${1:-}" = summary ] && { (cd "$OUT" && python3 "$SRC/collect_results.py"); exit 0; }

# nauty's geng (called nauty-geng on some Linux distributions)
GENG=$(command -v geng || command -v nauty-geng || true)
[ -n "$GENG" ] || { echo "geng not found: install nauty (macOS: brew install nauty; Debian/Ubuntu: apt install nauty)"; exit 1; }
export GENG

# C programs
mkdir -p "$SRC/bin"
[ "$SRC/bin/zero_forcing_bounds" -nt "$SRC/zero_forcing_bounds.c" ] || cc -O3 -o "$SRC/bin/zero_forcing_bounds" "$SRC/zero_forcing_bounds.c"
[ "$SRC/bin/zero_forcing_lib.so" -nt "$SRC/zero_forcing_lib.c" ]  || cc -O3 -shared -fPIC -o "$SRC/bin/zero_forcing_lib.so" "$SRC/zero_forcing_lib.c"

(cd "$SRC" && python3 selftest.py "$GENG") || { echo "self-test failed"; exit 1; }

# all connected graphs of the given order, dealt round-robin into MOD chunks
if [ ! -f "$OUT/chunks/done" ]; then
  echo "generating the connected graphs of order $ORDER and splitting them into $MOD chunks ..."
  rm -rf "$OUT/chunks"
  cnt=$("$GENG" -c -q "$ORDER" | python3 "$SRC/split_into_chunks.py" "$OUT/chunks" "$MOD")
  [ "$cnt" = "$EXPECT" ] || { echo "expected $EXPECT graphs, got $cnt"; exit 1; }
  echo "$MOD" > "$OUT/chunks/done"
fi
[ "$(cat "$OUT/chunks/done")" = "$MOD" ] || { echo "chunks were made with a different MOD; remove $OUT/chunks"; exit 1; }

# one thread per worker for numpy/scipy
export OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 VECLIB_MAXIMUM_THREADS=1
mkdir -p "$OUT/parts"
LIST=${PARTS:-$(seq 0 $((MOD - 1)))}
echo "order $ORDER: running $(echo $LIST | wc -w | tr -d ' ') chunks on $JOBS workers ($(ls "$OUT"/parts/*/done 2>/dev/null | wc -l | tr -d ' ') already done)"
printf '%s\n' $LIST | xargs -P "$JOBS" -I{} bash "$SRC/process_chunk.sh" {}
(cd "$OUT" && python3 "$SRC/collect_results.py")
