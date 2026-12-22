"""check_results.py -- compare a finished run with the reference results in expected/.

Usage: python3 check_results.py 10 work/order10/results/M10_final.txt
       python3 check_results.py 9  work/order9/results/M9_final.txt
Checks: number of graphs, no '?' left, the counts by (Z - Zhat, Zhat - M), and the exact list of graphs with M < Zhat
(order 10), or every value of M (order 9, against expected/M9.txt).
"""
import sys, os, json
from collections import Counter
here = os.path.dirname(os.path.abspath(__file__))
order, fn = sys.argv[1], sys.argv[2]
exp = json.load(open(os.path.join(here, 'expected', 'summary.json')))['order' + order]
rows = [l.split() for l in open(fn)]
ok = True
def report(cond, msg):
    global ok
    print(('  OK    ' if cond else '  FAIL  ') + msg); ok = ok and cond
report(len(rows) == exp['graphs'], 'number of graphs: %d' % len(rows))
open_ = [r[0] for r in rows if r[3] == '?']
report(not open_, 'no open values (%d open)' % len(open_))
gaps = Counter('%d,%d' % (int(r[1]) - int(r[2]), int(r[2]) - int(r[3])) for r in rows if r[3] != '?')
report(dict(gaps) == exp['gaps_Z_minus_Zhat__Zhat_minus_M'], 'counts by (Z - Zhat, Zhat - M): %s' % dict(gaps))
if order == '10':
    mine = {r[0] for r in rows if r[3] != '?' and int(r[3]) < int(r[2])}
    ref = {l.split()[0] for l in open(os.path.join(here, 'expected', 'M_lt_Zhat_order10.txt'))}
    report(mine == ref, 'graphs with M < Zhat agree with expected/M_lt_Zhat_order10.txt (%d)' % len(mine))
else:
    ref = {l.split()[0]: l.split()[3] for l in open(os.path.join(here, 'expected', 'M9.txt'))}
    diff = [r[0] for r in rows if ref.get(r[0]) != r[3]]
    report(not diff, 'every value of M agrees with expected/M9.txt (%d differences)' % len(diff))
print('all checks passed' if ok else 'SOME CHECKS FAILED'); sys.exit(0 if ok else 1)
