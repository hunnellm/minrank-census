# maxnullity-census

Code that determines the **maximum nullity M(G)** of every connected graph of order 9 and 10.

M(G) is the largest nullity of a real symmetric matrix whose off-diagonal nonzero pattern is the edge set of G
(the diagonal is free). The bounds used throughout are M(G) ≤ Ẑ(G) ≤ Z(G), where Z is the zero forcing number and
Ẑ the enhanced zero forcing number (zero forcing with loops, maximized over all loop configurations).

Results (computational):

| order | connected graphs | M = Ẑ = Z | Ẑ < Z (M = Ẑ) | M < Ẑ (Ẑ = Z) |
|---|---|---|---|---|
| 9 | 261,080 | 260,671 | 404 | 5 |
| 10 | 11,716,571 | 11,687,520 | 28,476 | 575 |

In particular Z − M ≤ 1 for every connected graph of order at most 10. The method is described in detail, with
examples, in [`docs/census-workflow.pdf`](docs/census-workflow.pdf).

## Requirements

- a C compiler (`cc`; on macOS from the Command Line Tools: `xcode-select --install`)
- Python ≥ 3.9 (numpy, scipy, networkx and sympy are installed automatically into `.venv`)
- nauty's `geng`: `brew install nauty` (macOS) or `sudo apt install nauty` (Debian/Ubuntu)
- for the follow-up only: Singular, `brew install singular` or `sudo apt install singular`

## Quick start

```sh
./run_census.sh                      # order 10: the census (restartable; 10 parallel workers)
./run_followup.sh                    # settle the graphs the census left open (needs Singular)
```

The result is `work/order10/results/M10_final.txt`: one line per graph, `graph6 Z Zhat M method`. Compare it with
the reference results:

```sh
.venv/bin/python3 check_results.py 10 work/order10/results/M10_final.txt
```

For a quick test (a few minutes), run only a few chunks: `PARTS="0 1" ./run_census.sh`.
For order 9: `ORDER=9 ./run_census.sh && ORDER=9 ./run_followup.sh`.
Other settings: `JOBS=8` (census workers), `WORKERS=2` (follow-up Singular jobs), `MOD=...` (number of chunks).
Progress of the census at any time: `./run_census.sh summary`.
On a Mac, keep the machine awake, e.g. `caffeinate -i ./run_census.sh > census.log 2>&1 &`.

## How long it takes

On the Mac Studio (Apple M4 Max) used for the census:

| step | time |
|---|---|
| setup, self-test, generating and splitting the 11.7 million graphs | about 5 minutes (estimated) |
| order-10 census, 10 workers (`run_census.sh`) | **4 h 40 min** (measured) |
| order-10 follow-up, 4 Singular jobs (`run_followup.sh`) | **about 10 hours** (estimated, likely 5–15 h) |
| order-9 census and follow-up | under 15 minutes (estimated) |
| **total, order 10 from scratch** | **about 15 hours** |

The follow-up estimate comes from the per-configuration times of the final method: most of the 5,419 loop
configurations take about a second, but a few with many looped vertices take minutes to an hour, and these dominate.
The actual follow-up took longer because it was developed while it ran (see the report, Section 9).

**Memory warning:** the Mac Studio crashed twice while running 10 and then 6 Singular jobs at once; 4 was stable.
`run_followup.sh` uses 4 by default.

## What the code does

### 1. The census (`run_census.sh`, folder `census/`)

The graphs are produced by `geng -c` and dealt into chunks. Each chunk goes through `census/process_chunk.sh`:

| step | file | what it does | method label |
|---|---|---|---|
| bounds | `zero_forcing_bounds.c` | Z(G), Ẑ(G) and Ẑ(G − v) for every v | |
| stage 1 | `stage1_formulas_deletion_gram.py` | upper bound UB = min(Ẑ, min_v M(G − v) + 1), lower bound max_v M(G − v) − 1; exact value from the cut vertex or 2-separation formula (`exact_formulas.py`); otherwise the plain search for a Gram certificate (`gram_certificates.py`) | `formula`, `del`, `gram` |
| stage 2 | `stage2_twin_aligned_fixedpoint.py` | twin certificates and the aligned-position search; numerical solution (`numerical_search.py`) plus fixed-point proof (`fixed_point_proof.py`) | `twin`, `gram2`, `kant` |
| stage 3 | `stage3_numerically_suggested.py` | 30 numerical solutions, each tried for a fixed-point proof and a numerically-suggested certificate (`numerically_suggested.py`) | `kantD`, `structD` |
| stage 4 | `stage4_heavier_search.py` | longer versions of the twin search and the fixed-point proof | `twinC`, `kantC` |
| check | `finish_chunk.py` | re-verifies every certificate with separate code; a value is accepted only if its certificate passes | |

A **Gram certificate** is an integer matrix A = VᵀDV (V integer r × n, D = diag(±1)) with graph G; then
rank A ≤ r, so M(G) ≥ n − r. A **fixed-point proof** shows, in exact rational arithmetic, that an exact real
solution exists near a numerical one. Graphs whose bounds do not meet are written to `results/unresolved.txt`
(23 at order 10, 2 at order 9), with M shown as `?`.

The order-10 census takes as known that M = Ẑ for every connected graph of order ≤ 9 except the five graphs listed
in `exact_formulas.KNOWN9`; these are exactly the results of the order-9 census. The order-9 census
(`ORDER=9`) uses only the order-8 facts (M = Ẑ for every connected graph of order ≤ 8).

### 2. The follow-up (`run_followup.sh`, folder `followup/`)

For each open graph, M is UB − 1 or UB. `settle_open_graphs.py` tries, in order:

| step | file | outcome | method label |
|---|---|---|---|
| unique cover rule | `unique_cover_rule.py` | if every loop configuration has a forcing set of size UB − 1 under the loop rule and the unique cover rule, M = UB − 1 | `cover` |
| Gröbner computations | `schur_elimination.py`, `grobner_extra_variable.py` (with helpers in `grobner_bordered_minors.py`) | for every loop configuration L with Z(G, L) ≥ UB: is there a complex symmetric matrix with graph G, loop set L and rank n − UB? If none (all unit ideals), M = UB − 1 | `grobner` |
| rational matrix | `rational_matrix.py` | if some ideal is not the unit ideal, look for a rational point; if found, an integer matrix of nullity UB proves M = UB | `rational` |
| real argument | `real_obstruction_example.py`, `manual_results.txt` | for ``ICzvbp}xo`` complex matrices of nullity 7 exist but real ones do not, so M = 6 | `grobner` |

Every Gröbner computation is exact over ℚ (Singular). Two equivalent forms of the same question are used: the
*extra-variable* form (bordered minors around a pivot block, with a variable t and t · (product of unknowns) = 1
instead of saturation) and the *Schur complement* form (with P = A[R, C] of monomial determinant m, rank r holds iff
m A[R̄, C̄] = A[R̄, C] adj(P) A[R, C̄], which removes the unknowns occurring only in A[R̄, C̄]). Each configuration gets
attempts with time limits of 20 s, then 120 s, then 600 s; a Singular error is never counted as an answer. The run
can be interrupted and restarted at any time (answers are kept in `followup/configurations.log`).

## Output

`work/order<N>/results/`:

- `M<N>.txt` — census output, `graph6 Z Zhat M method` for every graph, `?` where M is open
- `M<N>_final.txt` — the same with the follow-up results filled in (written by `run_followup.sh`)
- `M_lt_Zhat.txt` — graphs the census found with M < Ẑ (those settled by the follow-up are in `followup/followup.txt`)
- `unresolved.txt` — `graph6 Z Zhat UB LB` for the open graphs

`work/order<N>/followup/`: `followup.txt` (`graph6 Z Zhat M method`), `certificates.json` (the integer matrices for
`rational`), `configurations.log` (every loop configuration, its answer, time and which form settled it).

`work/order<N>/parts/<k>/`: per-chunk outputs, including the gzipped certificates (about 1 GB in total at order 10).

`expected/` contains reference results to compare with: the final `M9.txt`, the 575 order-10 graphs with M < Ẑ,
and the summary counts. The values of M must agree exactly. The split by method can differ slightly between
machines, because numerical searches are involved, but every value is certified either way.

## Notes

- The C code computes Z and Ẑ for graphs on at most 16 vertices. An earlier version skipped one of the 2ⁿ loop
  configurations; `census/selftest.py` checks the corrected version against brute force before every run.
- Several facts the code relies on are computational, not proved by hand: the classification of order 8
  (M = Ẑ for every connected graph of order ≤ 8), the order-9 census (which this code reproduces), and the
  correctness of Singular's Gröbner bases.
- Graph6 strings are in the labeling produced by `geng -c`.

## Reference

The report `docs/census-workflow.pdf` (LaTeX source `docs/census-workflow.tex`) explains each method with examples
and lists the references: the cut vertex formula (Barioli–Fallat–Hogben; Hsieh), the 2-separation formula
(van der Holst), the order-8 classification, nauty (McKay–Piperno), and House of Graphs.
