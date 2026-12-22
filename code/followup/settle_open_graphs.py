"""settle_open_graphs.py -- settle the graphs the census left open (report, Section 9).

Input: unresolved.txt from the census, one line per graph:  graph6 Z Zhat UB LB.  For every graph in it the census
has LB = UB - 1 (a certified matrix of nullity UB - 1) and UB = Zhat, so M(G) is UB - 1 or UB.  With r = n - UB:

  1. Unique cover rule (unique_cover_rule.py).  If every loop configuration has a forcing set of size UB - 1 under the
     loop rule and the unique cover rule, then M(G) <= UB - 1, so M = UB - 1.                       -> 'cover'
  2. Otherwise, for every loop configuration L with Z(G, L) >= UB (the others cannot reach nullity UB), decide
     whether a complex symmetric matrix with graph G, loop set L and rank r exists.  All configurations of all graphs
     go into one pool of WORKERS processes.  Each configuration gets rounds of attempts with growing time limits
     (20 s, 120 s, 600 s); in each round the Schur complement form (schur_elimination.py, best pivot blocks first)
     and the extra-variable form (grobner_extra_variable.py, several trees) are tried.  Every form decides the same
     statement exactly over Q; Singular errors are never counted as answers.
       * all configurations UNIT -> no complex matrix of nullity UB, so M = UB - 1               -> 'grobner'
       * some configuration OPEN (no form finished)                                             -> 'open'
       * some configuration NONUNIT -> complex matrices of nullity UB exist; look for a rational
         one (rational_matrix.py).  If found, M = UB                                            -> 'rational'
         If not, the graph needs an argument over R (see real_obstruction_example.py)           -> 'needs-real'
  3. Lines of manual_results.txt (graph6 M method), e.g. the result of real_obstruction_example.py, are applied last.

Output (in OUTDIR): configurations.log (one line per configuration, read again on restart, so the run can be
stopped and resumed), followup.txt (graph6 Z Zhat M method), certificates.json (the rational matrices).
With --apply results/M10.txt, also writes results/M10_final.txt with the '?' entries replaced.
Usage: python3 settle_open_graphs.py unresolved.txt OUTDIR [--workers 4] [--apply results/M10.txt]
"""
import sys, os, json, time, argparse
from multiprocessing import Pool
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from grobner_bordered_minors import from_g6, zloop
import grobner_extra_variable as tt_form, schur_elimination as schur_form
from unique_cover_rule import zhat_rule
import rational_matrix

ROUNDS = [(20, 6, 4), (120, 6, 6), (600, 4, 8)]   # (seconds per attempt, Schur attempts, extra-variable attempts)

def solve(task):
    """decide one configuration; runs in a worker process inside its own scratch directory"""
    outdir, g6, r, Lbits = task
    n, E = from_g6(g6); L = int(Lbits, 2)
    wd = os.path.join(outdir, 'scratch', '%s_%s' % (g6.encode().hex(), Lbits)); os.makedirs(wd, exist_ok=True)
    cwd = os.getcwd(); os.chdir(wd); t0 = time.time(); res, via = 'OPEN', '-'
    try:
        sch = schur_form.attempts(n, E, L, r, max(k for _, k, _ in ROUNDS))
        var = tt_form.variants(n, E, L, r)
        for per, ks, kv in ROUNDS:
            for kind, x in [('schur', x) for x in sch[:ks]] + [('tt', x) for x in var[:kv]]:
                if kind == 'schur':
                    R, C, tree = x; got, _ = schur_form.run(schur_form.script(n, E, L, r, R, C, tree), per)
                    tag = 'schur R=%s C=%s' % (''.join(map(str, R)), ''.join(map(str, C)))
                else:
                    got, _ = tt_form.run(tt_form.script(n, E, L, r, x['tree'], x['R'], x['C'], x['alg'], x['norm']), per)
                    tag = 'extra-variable root=%d %s' % (x['root'], x['alg'])
                if got in ('UNIT', 'NONUNIT'):
                    res, via = got, '%s, limit %ds' % (tag, per)
                    return g6, Lbits, res, time.time() - t0, via
        return g6, Lbits, res, time.time() - t0, via
    finally:
        os.chdir(cwd)

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('unresolved'); ap.add_argument('outdir')
    ap.add_argument('--workers', type=int, default=4); ap.add_argument('--apply')
    a = ap.parse_args(); os.makedirs(a.outdir, exist_ok=True)
    rows = [l.split() for l in open(a.unresolved) if l.strip()]
    status = {}; tasks = []; need = {}
    for g6, z, zh, ub, lb in rows:
        n, E = from_g6(g6); ub, lb = int(ub), int(lb)
        if lb < ub - 1: status[g6] = (z, zh, '?', 'needs-lower-bound'); continue
        if zhat_rule(n, E, ub - 1)[0]:
            status[g6] = (z, zh, ub - 1, 'cover'); print(g6, 'settled by the unique cover rule: M =', ub - 1, flush=True); continue
        adj = [0] * n
        for x, y in E: adj[x] |= 1 << y; adj[y] |= 1 << x
        r = n - ub
        Ls = [bin(L)[2:].zfill(n) for L in range(1 << n) if zloop(n, adj, L) >= ub]
        need[g6] = (z, zh, ub, r, Ls)
        print(g6, 'Groebner computations: %d loop configurations at rank %d' % (len(Ls), r), flush=True)
    # answers from an earlier, interrupted run
    log = os.path.join(a.outdir, 'configurations.log'); known = {}
    if os.path.exists(log):
        for line in open(log):
            p = line.split()
            if len(p) >= 4 and p[3] in ('UNIT', 'NONUNIT'): known[(p[0], p[1])] = p[3]
    for g6, (z, zh, ub, r, Ls) in need.items():
        tasks += [(a.outdir, g6, r, Lb) for Lb in Ls if (g6, Lb) not in known]
    tasks.sort(key=lambda t: -t[3].count('1'))           # many loops (usually the slow ones) first
    print('configurations to compute: %d (%d already answered)' % (len(tasks), len(known)), flush=True)
    with open(log, 'a') as f, Pool(a.workers) as pool:
        for g6, Lb, res, t, via in pool.imap_unordered(solve, tasks):
            if res in ('UNIT', 'NONUNIT'): known[(g6, Lb)] = res
            line = '%s %s %d %s %.1f %s' % (g6, Lb, Lb.count('1'), res, t, via)
            f.write(line + '\n'); f.flush(); print(line, flush=True)
    certs = {}
    for g6, (z, zh, ub, r, Ls) in need.items():
        ans = [known.get((g6, Lb), 'OPEN') for Lb in Ls]
        if all(x == 'UNIT' for x in ans): status[g6] = (z, zh, ub - 1, 'grobner')
        elif 'NONUNIT' in ans:
            got = rational_matrix.find(g6, r, [Lb for Lb, x in zip(Ls, ans) if x == 'NONUNIT'])
            if got: status[g6] = (z, zh, ub, 'rational'); certs[g6] = got
            else: status[g6] = (z, zh, '?', 'needs-real')
        else: status[g6] = (z, zh, '?', 'open')
        print(g6, 'M =', status[g6][2], status[g6][3], flush=True)
    manual = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'manual_results.txt')
    if os.path.exists(manual):
        for line in open(manual):
            p = line.split('#')[0].split()
            if len(p) >= 3 and p[0] in status and status[p[0]][2] == '?':
                status[p[0]] = (status[p[0]][0], status[p[0]][1], int(p[1]), p[2])
    with open(os.path.join(a.outdir, 'followup.txt'), 'w') as f:
        for g6, (z, zh, m, how) in status.items(): f.write('%s %s %s %s %s\n' % (g6, z, zh, m, how))
    json.dump(certs, open(os.path.join(a.outdir, 'certificates.json'), 'w'), indent=1)
    if a.apply:
        out = a.apply.replace('.txt', '_final.txt')
        with open(a.apply) as fi, open(out, 'w') as fo:
            for line in fi:
                p = line.split()
                if p[3] == '?' and p[0] in status and status[p[0]][2] != '?':
                    line = '%s %s %s %s %s\n' % (p[0], p[1], p[2], status[p[0]][2], status[p[0]][3])
                fo.write(line)
        print('wrote', out)
    left = [g for g, s in status.items() if s[2] == '?']
    print('settled %d of %d; still open: %s' % (len(status) - len(left), len(status), ' '.join(left) or 'none'))

if __name__ == '__main__':
    main()
