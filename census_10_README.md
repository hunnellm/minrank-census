# Maximum nullity of the connected graphs of order 10 — census output

`M10.txt` lists all 11,716,571 connected graphs of order 10 (the output of `geng -c 10`), one per line.
It is split into four gzip files (each under 25 MB) so it can be stored on GitHub:

| file | lines |
|---|---|
| `M10_part0.txt.gz` | 1 – 2,929,143 |
| `M10_part1.txt.gz` | 2,929,144 – 5,858,286 |
| `M10_part2.txt.gz` | 5,858,287 – 8,787,429 |
| `M10_part3.txt.gz` | 8,787,430 – 11,716,571 |

Each part is an independent gzip file of whole lines. To rebuild the full file:

```
gzip -dc M10_part0.txt.gz M10_part1.txt.gz M10_part2.txt.gz M10_part3.txt.gz > M10.txt
shasum -a 256 M10.txt      # compare with SHA256SUMS
```

## Line format

```
graph6   Z   Zhat   M   method
```

`Z` is the zero forcing number, `Zhat` the enhanced zero forcing number, `M` the maximum nullity, and `method` the step
of the census that settled it: `formula` (cut vertex / 2-separation formula), `gram` (integer matrix, plain search),
`del` (deletion bounds meet), `twin`, `twinC` (twins sharing a vector), `kant`, `kantD` (the census found a numerical solution, and
there is now an integer matrix in `exact_matrices.txt.gz`), `gram2` (vectors in special position), `structD` (copying the structure of a numerical solution), `cover`
(unique cover rule), `grobner` (Gröbner basis computation), `rational` (rational matrix found from a Gröbner basis computation).

Every graph has a value of `M`. The first run of the census left 23 graphs open, with `M` equal to `Zhat - 1` or `Zhat`, and they
were settled afterward. For 21 of them `M = Zhat - 1`, 4 by the cover rule and 17 by a Gröbner basis computation. For the other 2,
`I?b@aVoN?` and `ICQf@pS]?`, `M = Zhat` by a rational matrix. See `code/docs/census-workflow.pdf`.

## Other files

- `M_lt_Zhat.txt`: the 575 graphs of order 10 with `M < Zhat`, in the format above.
- `M9.txt`: the same data for all 261,080 connected graphs of order 9.
- `M9_lt_Zhat.txt`: the 5 graphs of order 9 with `M < Zhat`.
- `hardest.txt`: the 23 graphs that the first run left open. The columns are the graph6 string, `Z`, `Zhat`, and the upper and lower
  bounds for `M` from that run.
- `certificates_order9.tar.gz`: the certificates of order 9, from a run of `code` on 2026-12-22 that gave the values of `M` in
  `M9.txt`. The counts by method differ a little from `M9.txt`, because some of the searches are numerical. The file
  `followup_configurations.log` lists the Gröbner basis computations for `HEhbtjk`. This is one of the 2 graphs that the search left
  open. The other is `HFzf~z{`, which was settled by the cover rule.
- The certificates of order 10 are too large for the repository. They are in the release
  [certificates-order10](https://github.com/hunnellm/minrank-census/releases/tag/certificates-order10), as
  `certificates_order10.tar.gz` (456 MB, SHA-256 `2038fe3b5bbdfbaf7b3372f701edec43f382d47ff0b9e3bd5d15ccaa78e9b8b9`). They are from
  the first run of the census, so the 23 graphs in `hardest.txt` are marked `?` there. All other values agree with `M10.txt`.
- `exact_matrices.txt.gz`: a symmetric integer matrix with graph `G` and nullity at least `M(G)` for each of the 121,995 graphs with
  method `kant` or `kantD` in `M9.txt` and `M10.txt`. They were added on 2026-12-30, so none of the values depends on a numerical
  solution any more. A line is `graph6 M n a_11 a_12 ... a_1n a_22 ... a_nn`, the upper triangle of the matrix. The file has 122,474
  lines, because it also has the graphs with only a numerical solution in `certificates_order9.tar.gz`. Most of the matrices were found by solving
  linear equations with small integers, and the others by starting with a numerical solution.
- `rational_matrices.json`: an integer matrix of nullity `Zhat` for each of the 2 graphs with method `rational`.

## Code

The folder `code` has the programs that made these files, for orders 9 and 10, with its own README. The methods are described in
`code/docs/census-workflow.pdf`.

`check_matrices.py` checks every matrix in `exact_matrices.txt.gz` with exact integers, and that no graph with method `kant` or `kantD`
is without a matrix. Run `python3 check_matrices.py` in this folder. It takes about 20 seconds and needs only the standard library.

`verify_certificates.py` checks the certificates of the census. It shares no code with the programs in `code`. A certificate is
either an integer matrix, which is checked with exact integers, or a numerical solution, for which the program proves with exact
integers that there is a real matrix near it.

```
tar xzf certificates_order9.tar.gz
python3 verify_certificates.py parts
```

It takes a few seconds for order 9. For order 10, unpack `certificates_order10.tar.gz` in a different folder, because it also makes a
folder `parts`. Then the check takes about 8 minutes on 2 cores and needs numpy. All of the certificates pass: 76,067 integer matrices
and 721 numerical solutions for order 9, and 4,697,379 integer matrices and 121,317 numerical solutions for order 10. The program also
checks the folder `parts` that `code/run_census.sh` writes.

The values of `M` with method `formula` or `del` have no certificates. They come from the formulas for separations and from the values
for one order less.
