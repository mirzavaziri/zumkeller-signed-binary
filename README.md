# Deciding the Zumkeller property for even numbers

Archived version: [doi:10.5281/zenodo.25810622](https://doi.org/10.5281/zenodo.25810622).

A positive integer `n` is a **Zumkeller number** when its divisors can be split into two sets with equal sums
(OEIS A083207). Write `n = 2^a m` with `m` odd and `N = 2^(a+1) - 1`. Then `n` is Zumkeller exactly when

    sum over d | m of s_d * d = 0    for some odd integers s_d with |s_d| <= N,

and the signed binary digits of the `s_d` describe the two halves explicitly. This repository recomputes the
consequences of this reformulation from scratch, mostly against plain brute force: the head and tail
decomposition of `m`, the exact test for tails with two prime factors (a Frobenius-number condition decided by
a Euclidean-type first-hit search), the thresholds `A(m) <= Z(m) <= P(m)` (abundance, Zumkeller, practicality),
numbers `k = tau(d) sigma(d)` with `d | k`, and abundant Fibonacci numbers `F_12p`.

## What the script checks

`zumkeller_signed_binary.py` prints `PASS` or `FAIL` for each claim:

| claim | range checked (full run) |
|---|---|
| the decision procedure (head, tail, splitting off large primes, two- and three-prime tests, bounded knapsack) agrees with brute force | every even `n <= 12000`; all odd `m < 8000`, `1 <= a <= 5` |
| the signed binary criterion itself, and the bijection between subsets of divisors and coefficients `c_d in [0, N]` | even `n <= 4000` and `n <= 3000` |
| the `O(log q)` first-hit test for two-prime tails agrees with the `(i, j)` search, the lattice points and the knapsack | odd `L <= 89`, primes `L < q < r < 400` (92,937 triples); knapsack for `L <= 31`, primes `< 200` |
| Table 1 values: abundant `2^a qr` with `2^(a+1) < q < r`, the non-Zumkeller ones and the first pairs | `a = 1, ..., 8` in full |
| Table 2 values: `A`, `Z`, `P` for all odd non-square `m <= 200000`, by `omega(m)`; first examples 187, 42813, 88173; `Z - A` takes the values 0..9; all `A < Z < P` cases are `9qr` | complete |
| how each case is decided at `a = max(1, A(m))` (85.76%, 4.22%, 4.69%, 2.62%, 2.70%) | odd non-square `m <= 200000` |
| `2^a p^b` is Zumkeller iff `p < 2^(a+1)` and `b` is odd; `Z(9q)`; `748`; `2^2 * 11 * 17 * r` for primes `r > 1512`; the family `2^a p^2 r_1 ... r_k` | brute force on the small cases, `r < 6000` |
| numbers `d | tau(d) sigma(d)`: the first ten, the exceptional `d = 36498924`, all solutions even and practical, no odd solution | `d <= 10^6` |
| `F_372` and its factorization; the unitary divisors `144qr` and `144 * 613 * 1229 * 7369`; for every prime `7 <= p <= 5000` the exceptional set of 28 primes is reproduced (21 primes with a small prime of `F_12p / 144` to the first power, the others by the tail-abundance bound) | `p <= 5000` |

Not rerun here (too long, or a large search): the count of 572 abundant Fibonacci numbers `F_n` with
`n <= 3700`, the 149 solutions of `d | tau(d) sigma(d)` below `10^8`, the search for odd solutions below `10^10`,
and the 1,411 random three-prime cases.

Notes from the run:
- The stated inequality `(1 + log 12p)/(p - 2) < log(404/403)` holds from `p = 4831` on, not from `p = 4818`.
  This does not change anything, because every prime `p <= 5000` is treated by direct computation.
- The stated count of 184,289 two-prime cases is the number of triples with every `L` in `1..89`; the test is
  stated for odd `L`, so the script compares the 92,937 triples with odd `L`.
- The script finds 19,811 of the 20,000 cases `m < 8000`, `a <= 5` without the knapsack fallback, against a
  stated count of 19,801; every one of the 20,000 cases agrees with brute force.

## Running

```bash
python3 zumkeller_signed_binary.py           # all checks, about 30 seconds
python3 zumkeller_signed_binary.py --quick   # smaller ranges, a few seconds
python3 -m unittest discover -s tests        # unit tests (includes the quick run)
```

Python 3.8 or later, standard library only. The exit status is 0 exactly when every check passes. The output of
a full run is in `RESULTS.txt`.

## The game

The game ZumSplit at <https://zumsplit.arith.land> is built on these values: its two-pan levels, the signed
machine, the head-building levels, the Frobenius-line levels and its research room (Table 1 live, Table 2, the
Fibonacci numbers and the `tau sigma` numbers) all rely on the tests checked here.

## License: MIT

See `LICENSE`.
