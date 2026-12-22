# SPDX-License-Identifier: MIT
# See LICENSE-CODE for the full license text.
"""Reproduce the small certificates in nested-collisions.tex. Python 3.10+.

The finite certificates and the sign table use exact arithmetic. Bisection,
window identities and pair bounds are floating-point diagnostics.
"""
import argparse
import csv
from fractions import Fraction
from math import fsum, log, log1p, sqrt
from pathlib import Path


def numerator(parts):
    """n(n-1) times the normalized pair cost at the current stage."""
    return len(parts) * sum(b * (b - 1) for b in parts)


def history(n, first):
    parts = [first, n - first]
    costs = {1: n * (n - 1)}
    while True:
        largest = max(parts)
        assert largest <= 2 * min(parts) + 1
        assert sum(parts) == n
        k = len(parts)
        costs[k] = numerator(parts)
        assert 8 * costs[k] <= (3 * n - k) ** 2
        if largest == 1:
            return costs
        parts.remove(largest)
        parts.extend([largest // 2, (largest + 1) // 2])


def finite_certificates():
    schedules = {(n, b): history(n, b) for n, b in [(49, 28), (50, 28), (50, 29)]}
    expected = {
        (49, 28): [2352, 2352, 2256, 2330, 2208, 2156, 2064, 2106],
        (50, 28): [2436, 2478, 2336, 2430, 2328, 2296, 2144, 2196],
        (50, 29): [2464, 2436, 2368, 2400, 2292, 2254, 2176, 2160],
    }
    for (n, b), costs in schedules.items():
        row = [costs[k] for k in range(2, 10)]
        assert row == expected[n, b]
        print(f"n={n}, first={b}: k=2..9", row)
        assert max(costs[k] for k in range(10, n + 1)) <= n * (n - 1)
    assert max(schedules[49, 28].values()) == 49 * 48
    a, b = schedules[50, 28], schedules[50, 29]
    mix = {k: Fraction(2 * a[k] + 3 * b[k], 5 * 50 * 49) for k in a}
    assert max(mix.values()) == mix[2] == mix[3] == Fraction(876, 875)
    assert Fraction(max(b.values()), 50 * 49) == Fraction(176, 175)

    # Check *every* possible first two splits of 50, including both children.
    min_dual = min_path = 10**9
    minimizers = set()
    splits = []
    for large in range(25, 50):
        parts = (large, 50 - large)
        f2 = numerator(parts)
        for split, keep in (parts, parts[::-1]):
            for j in range(1, split):
                f3 = numerator((keep, j, split - j))
                dual = 3 * f2 + 2 * f3
                splits.append((large, split, keep, j, split-j, f2, f3, dual, max(f2, f3)))
                if dual < min_dual:
                    min_dual = dual
                    minimizers.clear()
                if dual == min_dual:
                    minimizers.add(large)
                min_path = min(min_path, max(f2, f3))
    assert min_dual == 12264 and minimizers == {28, 29}
    assert min_path == 2464
    assert len(splits) == 25 * 48
    print("Complete graph on 50 vertices: mixed 876/875, observed-history 176/175.")
    return schedules, mix, splits


def large_order_checks():
    # The signs in Theorem 6 are exact. Bisection below only locates the root.
    signs = []
    for k, p, x, sign in [(2, 26, 56, -1), (2, 27, 58, 1), (2, 26, 57, 1),
                          (3, 26, 43, 1), (2, 27, 57, -1), (3, 27, 43, -1),
                          (5, 26, 29, -1)]:
        delta = k**p * x**x * (100-p)**(100-p) - (x-p)**(x-p)*100**100
        assert sign * delta > 0
        signs.append((k, p, x, delta, (delta > 0) - (delta < 0)))

    def phi(k, z, x):
        def g(t):
            return t * log(t)
        return log(k) + (g(x) - g(x-z) + g(1-z)) / z

    def x2(z):
        lo, hi = .56, .58
        for _ in range(48):
            mid = (lo + hi) / 2
            if phi(2, z, mid) < 0:
                lo = mid
            else:
                hi = mid
        return (lo + hi) / 2

    lo, hi = .26, .27
    for _ in range(48):
        z = (lo + hi) / 2
        if phi(3, z, 1 - x2(z)) > 0:
            lo = z
        else:
            hi = z
    z = (lo + hi) / 2
    assert abs(phi(2, z, x2(z))) + abs(phi(3, z, 1-x2(z))) < 1e-12
    print(f"Large orders: z*={z:.11f}, x*={x2(z):.11f}, 1/z*={1/z:.10f}")
    return signs, [(z, x2(z), 1/z)]


def window_checks():
    # Stable finite differences by factoring (j+1)^p - j^p in integers.
    rows = []
    for r in range(2, 9):
        p = r - 1
        d = 1 - 2 ** (-p)
        for m in (1, 2, 3, 5, 16, 51):
            indices = range(m, 2 * m)
            terms = [(((j + 1) ** p - j ** p) / (j * (j + 1)) ** p) ** (1 / r)
                     for j in indices]
            total = fsum(terms)
            powers = [t ** (-p) for t in terms]
            alpha = [(powers[0] - 2 ** (-p) * powers[-1]) / d]
            alpha.extend((v - u) / d for u, v in zip(powers, powers[1:]))
            assert min(alpha) > 0
            weight_error = abs(fsum(w / k ** p for w, k in zip(alpha, indices)) / (total / d) - 1)
            assert weight_error < 1e-11
            masses = [t / total for t in terms]
            max_error = 0.0
            for i, k in enumerate(indices):
                score = fsum(x ** r * (2 ** (-p) if j < i else 1)
                             for j, x in enumerate(masses))
                max_error = max(max_error, abs(score * k ** p * total ** r / d - 1))
            assert max_error < 1e-11
            rows.append((r, m, total, min(alpha), weight_error, max_error))
    print("Floating checks of window identities for orders 2 through 8 passed.")
    return rows


def pair_bounds():
    rows = []
    ln2 = log(2)
    c = 1 / (2 * ln2 ** 2)
    print("n, window lower bound, shifted-grid upper bound")
    for n in (50, 100, 1000, 10000):
        # At each k, update the sum of squared masses for j=k,...,2k-1.
        power = [0.0] + [(log1p(1 / j) / ln2) ** 2 for j in range(1, 2 * n)]
        running = power[1]
        upper = 1.0
        for k in range(1, n + 1):
            if k > 1:
                running += power[2*k - 2] + power[2*k - 1] - power[k - 1]
            bound = (k * running - k / n + k*k / (4*n*n)) / (1 - 1/n)
            upper = max(upper, bound)
        lower = 1.0
        for m in range(1, min(n // 2, 100) + 1):
            total = fsum(1 / sqrt(j * (j + 1)) for j in range(m, 2*m))
            last = sqrt((2*m - 1) * 2*m)
            bound = (1 / (2 * total**2) - last / (2*n * total)) / (1 - 1/n)
            lower = max(lower, bound)
        assert lower < upper < c
        print(f"{n:>5d}  {lower:.9f}  {upper:.9f}")
        rows.append((n, lower, upper))
    return rows


def compute():
    schedules, mix, splits = finite_certificates()
    signs, root = large_order_checks()
    stages = [(n, b, k, f) for (n, b), costs in schedules.items() for k, f in costs.items()]
    mixed = [(k, v.numerator, v.denominator) for k, v in mix.items()]
    return {
        "histories": ("n,first_larger,k,F_k", stages),
        "mixture": ("k,numerator,denominator", mixed),
        "splits": ("first_larger,split,keep,left,right,F_2,F_3,dual,path_max", splits),
        "signs": ("k,100z,100x,integer_difference,sign", signs),
        "root": ("z_star,x_star,inverse_z_star", root),
        "windows": ("r,m,T,min_alpha,weight_error,max_score_error", window_checks()),
        "bounds": ("n,lower,upper", pair_bounds()),
    }


def compare(name, header, rows, path):
    # Exact integer columns, with tolerances only for floating-point diagnostics.
    from math import isclose
    with path.open(encoding="ascii", newline="") as f:
        reader = csv.reader(f)
        if next(reader, []) != header.split(","):
            raise ValueError(f"{name}: unexpected header")
        for line, (actual, saved) in enumerate(zip(rows, reader, strict=True), 2):
            for value, field in zip(actual, saved, strict=True):
                ok = (str(value) == field if isinstance(value, int)
                      else isclose(value, float(field), rel_tol=1e-11, abs_tol=1e-13))
                if not ok:
                    raise ValueError(f"{name} line {line}: computed {value}, stored {field}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Assertions required. Run without -O or PYTHONOPTIMIZE.")
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--export", type=Path, help="write computed CSV tables to a directory")
    mode.add_argument("--check", type=Path, help="compare computations to saved CSV tables")
    args = parser.parse_args()
    for name, (header, rows) in compute().items():
        if args.export:
            args.export.mkdir(parents=True, exist_ok=True)
            path = args.export / (name + ".csv")
            with path.open("w", encoding="ascii", newline="") as f:
                writer = csv.writer(f, lineterminator="\n")
                writer.writerow(header.split(","))
                writer.writerows(rows)
            print(f"Wrote {name}: {len(rows)} rows")
        if args.check:
            compare(name, header, rows, args.check / (name + ".csv"))
            print(f"Verified {name}: {len(rows)} rows")
