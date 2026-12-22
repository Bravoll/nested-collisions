# Collisions in Nested Random Partitions of a Finite Set

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25532483.svg)](https://doi.org/10.5281/zenodo.25532483)

Shaojun Lu and Lei Zhu · Preprint v1.0 · 22 December 2026

[Paper (PDF)](nested-collisions.pdf) · [LaTeX source](nested-collisions.tex) · [Paper DOI](https://doi.org/10.5281/zenodo.25532483) · [Verification script](verify_nested_collisions.py)

How much collision weight can a single random sequence of binary splits leave at the worst budget? For pairs, the minimax value first exceeds one at 50 labels. The exact value there is **876/875** when the budget is chosen before the history is observed.

## Reproduce the calculations

Use Python 3.10 or later with the standard library. The reference tables were generated with CPython 3.14.6. All inputs are mathematical parameters in the script. The computations are deterministic and require no network, external datasets, solver or random seed.

From the repository root, run

```sh
python verify_nested_collisions.py --check results
```

The command recomputes the results, checks the paper's finite certificates, and compares every field in seven CSV files. A successful run prints seven lines beginning with `Verified` and exits with status zero. Keep Python assertions enabled. To generate a fresh copy without touching the reference files, run

```sh
python verify_nested_collisions.py --export regenerated
```

Running the script without arguments prints a summary and performs the mathematical checks without reading any CSV files. The computations illustrate and verify specific steps. The paper supplies the general proofs.

## Exact results

| Paper | Table | How to read it |
| --- | --- | --- |
| §6, Theorem 2 | [histories.csv](results/histories.csv) | 149 stages across the three schedules. Split off the indicated larger part first, then halve a largest part as evenly as possible. Divide each integer F_k by n(n−1) for its normalized score. |
| §6, Theorem 2 | [mixture.csv](results/mixture.csv) | 50 normalized expected scores as reduced fractions. At n = 50, mix the schedules starting with 28 and 29 with probabilities 2/5 and 3/5. The maximum is 876/875 at k = 2 and 3. |
| §6, lower bound | [splits.csv](results/splits.csv) | All 1,200 ordered choices for the first two splits at n = 50. The second split replaces `split` by `left` and `right` while `keep` stays intact. The minima of `dual` (3F₂ + 2F₃) and `path_max` (max of F₂ and F₃) are 12,264 and 2,464. |
| §7, Theorem 6 | [signs.csv](results/signs.csv) | The seven integer comparisons with P = 100z and X = 100x. The sign sequence is −, +, +, +, −, −, −. Read the large differences as Python integers or text to preserve all digits. |

The enumeration uses 25 choices of the first larger size (25 through 49) and 48 second splits per choice. Both choices of which part to split and both child orders are kept, so symmetric cases repeat. If the budget can depend on the observed history, the value for the complete graph is 2,464/2,450 = 176/175.

## Numerical diagnostics

| Paper | Table | Calculation |
| --- | --- | --- |
| §4, Lemma 5 | [windows.csv](results/windows.csv) | 42 combinations of r = 2,…,8 and m in {1, 2, 3, 5, 16, 51}. Check positive weights and relative errors below 10⁻¹¹ in the weight identity and all equality-case scores. |
| §5, Eqs. (7)–(8) | [bounds.csv](results/bounds.csv) | For n in {50, 100, 1000, 10000}, take the maximum of 1 and all lower bounds for 1 ≤ m ≤ min(⌊n/2⌋, 100). Maximize the grid upper bound over all budgets. At n = 50 the floating-point lower estimate rounds to 1.000000000. |
| §7, Theorem 6 | [root.csv](results/root.csv) | Nested bisection with 48 iterations per search gives z* ≈ 0.26190489692, x* ≈ 0.57045700459 and 1/z* ≈ 3.8181798498. Both equations are checked at the computed root. |

CSV files include headers. Integer comparisons are exact. For floating-point fields, `--check` uses relative tolerance 1e-11 and absolute tolerance 1e-13 to allow for platform differences.

## Code license

The [MIT License](LICENSE-CODE) applies only to [verify_nested_collisions.py](verify_nested_collisions.py). The paper, its LaTeX source, the PDF, the CSV tables in `results/`, and other non-code materials are outside the scope of this license.

## Build and cite the paper

Run `tectonic nested-collisions.tex` in a fresh checkout with Tectonic installed. The first build may download TeX resources. No separate bibliography or figure files are required.

To cite the paper, use Shaojun Lu and Lei Zhu, *Collisions in Nested Random Partitions of a Finite Set*, preprint v1.0 (2026), [10.5281/zenodo.25532483](https://doi.org/10.5281/zenodo.25532483). To identify the exact calculations used in a replication, also record the Git commit hash.
