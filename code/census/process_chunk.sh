#!/usr/bin/env bash
# process_chunk.sh <k> -- process chunk k (OUT/chunks/k.g6) in OUT/parts/k.  Called by run_census.sh, which sets
# SRC, OUT and M_KNOWN_MAX.  Restartable: a chunk with a "done" marker is skipped; an unfinished one is redone.
set -euo pipefail
i=$1
d="$OUT/parts/$i"
[ -f "$d/done" ] && exit 0
rm -rf "$d"; mkdir -p "$d"; cd "$d"
export PYTHONPATH="$SRC"
"$SRC/bin/zero_forcing_bounds" < "$OUT/chunks/$i.g6" > g.ub                 # Z, Zhat, Zhat(G - v)
python3 "$SRC/stage1_formulas_deletion_gram.py" g.ub 0 1 2> A.log            # formulas, deletion bounds, Gram certificate
grep ' open$' g.ub.res0 > open.txt || true
python3 "$SRC/stage2_twin_aligned_fixedpoint.py" open.txt 0 1                # twin / aligned position / fixed-point proof
awk '$6=="deficient"||$6=="nonum"' open.txt.B0 > leftB.txt
python3 "$SRC/stage3_numerically_suggested.py" leftB.txt 0 1 > /dev/null     # numerically-suggested certificates
awk '$6=="deficient"||$6=="nonum"' leftB.txt.D0 > leftD.txt
python3 "$SRC/stage4_heavier_search.py" leftD.txt 0 1                        # heavier search for what is left
python3 "$SRC/finish_chunk.py"                                               # merge + re-verify every certificate
gzip -9 -f g.ub.cert0 open.txt.Bcert0 leftB.txt.Dcert0 leftD.txt.Ccert0
rm -f g.ub
touch done
echo "chunk $i done: $(cat summary.json)"
