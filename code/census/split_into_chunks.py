"""split_into_chunks.py -- deal graph6 lines from stdin round-robin into N files chunks/0.g6 ... chunks/N-1.g6, so
that every chunk is a uniform mix of the graphs and takes about the same time.  Prints the number of graphs.
Usage: geng -c -q 10 | python3 split_into_chunks.py chunks 400
"""
import sys, os
d, N = sys.argv[1], int(sys.argv[2])
os.makedirs(d, exist_ok=True)
buf = [[] for _ in range(N)]; k = 0
def flush():
    for i in range(N):
        if buf[i]:
            with open(f'{d}/{i}.g6', 'a') as f: f.writelines(buf[i])
            buf[i] = []
for line in sys.stdin:
    buf[k % N].append(line); k += 1
    if k % 500000 == 0: flush()
flush()
print(k)
