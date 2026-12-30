"""Check the integer matrices in exact_matrices.txt.gz against the census. It shares no code with the programs in code/.

    python3 check_matrices.py

Run it in this folder. Each line of exact_matrices.txt.gz is  graph6 M n a_11 a_12 ... a_1n a_22 ... a_nn , the upper triangle of a
symmetric integer matrix. For each line the program checks that a_ij is nonzero exactly when ij is an edge (i != j), and that the
rank is at most n - M, so that the nullity is at least M. The rank comes from fraction-free elimination over the integers.

Then it reads M9.txt and the four files M10_part*.txt.gz, and checks that every graph with method kant or kantD has a matrix, and
that M is the same in both places for every matrix. Only the standard library is used, with exact integers.
"""
import sys, gzip


def edges(g):
    n = ord(g[0]) - 63
    bits = [(ord(c) - 63) >> (5 - k) & 1 for c in g[1:] for k in range(6)]
    e, t = set(), 0
    for j in range(n):
        for i in range(j):
            if bits[t]:
                e.add((i, j))
            t += 1
    return n, e


def rank(A):
    A = [row[:] for row in A]
    n, r, prev = len(A), 0, 1
    for c in range(n):
        p = next((i for i in range(r, n) if A[i][c]), None)
        if p is None:
            continue
        A[r], A[p] = A[p], A[r]
        a = A[r][c]
        for i in range(r + 1, n):
            b = A[i][c]
            for j in range(c + 1, n):
                q, rem = divmod(a * A[i][j] - b * A[r][j], prev)
                assert rem == 0
                A[i][j] = q
            A[i][c] = 0
        prev = a
        r += 1
    return r


def check(line):
    """graph6, M, and whether the matrix has this graph and nullity at least M."""
    t = line.split()
    g, M, n = t[0], int(t[1]), int(t[2])
    a = list(map(int, t[3:]))
    m, e = edges(g)
    if m != n or len(a) != n * (n + 1) // 2:
        return g, M, False
    A = [[0] * n for _ in range(n)]
    k = 0
    for i in range(n):
        for j in range(i, n):
            A[i][j] = A[j][i] = a[k]
            k += 1
    ok = all((A[i][j] != 0) == ((i, j) in e) for i in range(n) for j in range(i + 1, n))
    return g, M, ok and rank(A) <= n - M


if __name__ == '__main__':
    good, bad = {}, []
    for line in gzip.open('exact_matrices.txt.gz', 'rt'):
        g, M, ok = check(line)
        if ok:
            good[g] = M
        else:
            bad.append(g)
    print('%d matrices have the right graph and nullity, %d do not' % (len(good), len(bad)), bad[:5])
    missing, differ, seen = [], [], set()
    for f in ['M9.txt'] + ['M10_part%d.txt.gz' % i for i in range(4)]:
        needed = 0
        for line in gzip.open(f, 'rt') if f.endswith('.gz') else open(f):
            g, z, zh, M, method = line.split()
            if method in ('kant', 'kantD'):
                needed += 1
                if g not in good:
                    missing.append(g)
            if g in good:
                seen.add(g)
                if good[g] != int(M):
                    differ.append(g)
        print('%s: %d graphs with method kant or kantD' % (f, needed))
    print('%d of them have no matrix, %d values of M differ, %d matrices are for graphs not in the lists'
          % (len(missing), len(differ), len(good) - len(seen)), (missing + differ)[:5])
    sys.exit(1 if bad or missing or differ or len(seen) < len(good) else 0)
