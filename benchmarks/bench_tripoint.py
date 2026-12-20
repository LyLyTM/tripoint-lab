"""Benchmark / exploration tables for tripoint-lab.

Run:  python3 benchmarks/bench_tripoint.py
Each table prints exact counts (brute-force oracle over F_q^n)
next to the paper's bounds.  Deterministic seeds throughout.
"""

import random
import statistics
import sys
import time
from collections import Counter
from math import gcd
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parent.parent))

from tripoint_lab.core import (  # noqa: E402
    GF,
    condition_iv,
    construct_star_partner,
    count_zeros,
    exponent_matrices,
    lambda_solution,
    mh_terms,
    normalized_error,
    prop311_bound,
    prop311_conditions,
    prop39_bound,
    prop39_identity,
    resolve_terms,
    singular_points,
    star_equivalent,
    theorem37_bound,
    theorem37_conditions,
    theorem57_bound,
    triangular_degree,
    triangular_terms,
    value_distribution,
)


def tri(field, coeffs, a, b, d):
    return resolve_terms(field, triangular_terms(coeffs, a, b, d))


def table(title):
    print(f"\n=== {title} ===")


def constructed_d(rng, q, e):
    """Exponent matrix guaranteed *-equivalent to diagonal degree e:
    d_ij = m_ij e (mod q-1) for upper-triangular U, unit diagonal."""
    q1 = q - 1
    u = [[0] * 3 for _ in range(3)]
    for i in range(3):
        u[i][i] = rng.choice([m for m in range(q1) if gcd(m, q1) == 1])
        for j in range(i + 1, 3):
            u[i][j] = rng.randrange(q1)
    d = [[0] * (i + 1) for i in range(3)]
    for j in range(3):
        for i in range(j + 1):
            v = (u[i][j] * e) % q1
            d[j][i] = v if v else q1
    return d


def main():
    t0 = time.time()

    table("1. Paper Examples 6.1-6.5: exact N, N*, conditions")
    f = GF(11)
    d = [[4], [2, 2], [2, 1, 1]]
    print("6.1 q=11 N", count_zeros(f, tri(f, [1, 1, 1], 1, 0, d), 3),
          theorem37_conditions(f, [1, 1, 1], 1, 0, d))
    f = GF(5)
    d = [[1], [1, 3], [2, 1, 1]]
    print("6.2 q=5 N", count_zeros(f, tri(f, [1, 1, 1], 1, 2, d), 3),
          "lambda", [str(v) for v in lambda_solution(d)],
          theorem37_conditions(f, [1, 1, 1], 1, 2, d))
    f = GF(13)
    d = [[2], [1, 3], [2, 2, 2]]
    print("6.3 q=13 N", count_zeros(f, tri(f, [1, 1, 1], 1, 1, d), 3),
          "lambda", [str(v) for v in lambda_solution(d)],
          theorem37_conditions(f, [1, 1, 1], 1, 1, d))
    f = GF(7)
    d = [[5], [5, 5], [20, 25, 5]]
    t_f, t_g = tri(f, [1, 1, 1], 1, 1, d), resolve_terms(
        f, mh_terms([1, 1, 1], 1, 1, [5, 5, 5], [1, 2, 1]))
    print("6.4 q=7 N(F),N(G),N*,star",
          count_zeros(f, t_f, 3), count_zeros(f, t_g, 3),
          count_zeros(f, t_f, 3, True), star_equivalent(f, t_f, t_g, 3))
    f = GF(2, 2)
    d = [[2], [1, 1], [3, 3, 3]]
    t_f, t_g = tri(f, [1, 1, 1], 1, 1, d), resolve_terms(
        f, mh_terms([1, 1, 1], 1, 1, [2, 4, 6], [2, 2, 2]))
    print("6.5 q=4 N(F),N(G),N*,star,cond(iv)",
          count_zeros(f, t_f, 3), count_zeros(f, t_g, 3),
          count_zeros(f, t_f, 3, True), star_equivalent(f, t_f, t_g, 3),
          condition_iv(d, 1))

    table("2. Example 6.1 across primes: N vs (q-1)^2 and (q+1)^2")
    d = [[4], [2, 2], [2, 1, 1]]
    for q in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        f = GF(q)
        n_zeros = count_zeros(f, tri(f, [1, 1, 1], 1, 0, d), 3)
        tag = ("(q-1)^2" if n_zeros == (q - 1) ** 2 else
               "(q+1)^2" if n_zeros == (q + 1) ** 2 else "?")
        print(f"q={q:3d} q mod 8={q % 8} N={n_zeros:5d} {tag}")

    table("3. Fixed F, varying prime q: error sign by q mod 4")
    d = [[2], [1, 3], [2, 1, 2]]
    for q in (5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47):
        f = GF(q)
        n_zeros = count_zeros(f, tri(f, [1, 1, 1], 1, 1, d), 3)
        print(f"q={q:3d} q mod 4={q % 4} N-q^2={n_zeros - q * q:5d} "
              f"normalized={normalized_error(n_zeros, q, 3):.3f}")

    table("4. Grid n=3, entries<=3, b in {0,1}: normalized error")
    for q in (5, 7, 11, 13):
        f = GF(q)
        errs, cond, tot, worst = [], 0, 0, None
        for d in exponent_matrices(3, 3):
            for b in (0, 1):
                n_zeros = count_zeros(f, tri(f, [1, 1, 1], 1, b, d), 3)
                err = normalized_error(n_zeros, q, 3)
                errs.append(err)
                tot += 1
                if worst is None or err > worst[0]:
                    worst = (err, d, b, n_zeros)
                if any(theorem37_conditions(f, [1, 1, 1], 1, b, d).values()):
                    cond += 1
        print(f"q={q:3d} mean={statistics.mean(errs):.3f} "
              f"max={max(errs):.3f} conditions {cond}/{tot} "
              f"worst d={worst[1]} b={worst[2]} N={worst[3]}")

    table("5. Condition coverage n=3, entries<=4, q=7, b in {0,1}")
    f = GF(7)
    counter = Counter()
    for d in exponent_matrices(3, 4):
        for b in (0, 1):
            cond = theorem37_conditions(f, [1, 1, 1], 1, b, d)
            counter[tuple(k for k, v in cond.items() if v)] += 1
    for key, cnt in counter.most_common():
        print(f"conditions {key or '()'}: {cnt}")
    lams = [lambda_solution(d) for d in exponent_matrices(3, 4)]
    print("lambda all >= 0:", sum(all(v >= 0 for v in lam) for lam in lams),
          "/", len(lams),
          "| sum lambda <= 1:",
          sum(sum(lam) <= 1 for lam in lams))

    table("6. Theorem 3.7 bound looseness (bound vs q^{n-1})")
    for q, big_d in [(13, 3), (13, 6), (13, 9), (47, 3), (47, 6),
                     (101, 3), (101, 6), (1009, 6)]:
        bound = theorem37_bound(q, 3, big_d)
        print(f"q={q:5d} D={big_d} bound={bound:12.0f} "
              f"bound/q^2={bound / q ** 2:9.1f}")

    table("7. n=2, Proposition 3.11, and the X_1^2+1 counterexample")
    for q in (7, 13, 19, 29):
        f = GF(q)
        d = [[2], [1, 1]]
        n_zeros = count_zeros(f, tri(f, [1, 1], 1, 1, d), 2)
        print(f"q={q:3d} F=X_1^2+1 (after cancellation) N={n_zeros:3d} "
              f"|N-q|={abs(n_zeros - q)} bound={prop311_bound(q, 2):.0f} "
              f"conditions={prop311_conditions(d, 1)}")
    f = GF(11)
    worst, checked, viol = 0.0, 0, 0
    for d in exponent_matrices(2, 5):
        for b in (0, 1):
            if not any(prop311_conditions(d, b).values()):
                continue
            checked += 1
            n_zeros = count_zeros(f, tri(f, [1, 1], 1, b, d), 2)
            ratio = abs(n_zeros - 11) / prop311_bound(
                11, triangular_degree(d))
            worst = max(worst, ratio)
            viol += ratio > 1
    print(f"q=11 grid entries<=5: {checked} cases satisfy Prop 3.11, "
          f"max |N-q|/bound={worst:.3f}, violations={viol}")

    table("8. *-equivalence transfer: N* equal, N almost never equal")
    rng = random.Random(7)
    for q in (11, 13, 17, 19):
        f = GF(q)
        diffs, equal_n = [], 0
        for _ in range(40):
            e = [rng.randint(2, 5)] * 3
            d = constructed_d(rng, q, e[0])
            w, _ = construct_star_partner(f, [1, 2, 3], 1, 1, d, e)
            t_f = tri(f, [1, 2, 3], 1, 1, d)
            t_g = resolve_terms(f, mh_terms([1, 2, 3], 1, 1, e, w))
            assert count_zeros(f, t_f, 3, True) == \
                count_zeros(f, t_g, 3, True)
            diff = abs(count_zeros(f, t_f, 3) - count_zeros(f, t_g, 3))
            diffs.append(diff)
            equal_n += diff == 0
        print(f"q={q:3d} 40 pairs: N equal {equal_n}/40, "
              f"max|N(F)-N(G)|={max(diffs)} ({max(diffs) / q:.2f} q), "
              f"mean={statistics.mean(diffs):.1f}")

    table("9. How rare is a *-partner for a random triangular F?")
    rng = random.Random(1)
    for q in (7, 11, 13, 17):
        f = GF(q)
        ok = 0
        for _ in range(200):
            d = [[rng.randint(1, 6) for _ in range(i + 1)]
                 for i in range(3)]
            e = [rng.randint(1, 6)] * 3
            ok += construct_star_partner(f, [1, 2, 3], 1, 1, d, e) \
                is not None
        print(f"q={q:3d} random (d, e): partner exists {ok}/200")

    table("10. Theorem 5.7(i) regime q >= 4e^2, b=0: ratio to bound")
    rng = random.Random(11)
    for q, e in [(17, 2), (19, 2), (23, 2), (29, 2), (37, 3), (41, 3)]:
        f = GF(q)
        ratios = []
        for _ in range(12):
            d = constructed_d(rng, q, e)
            n_zeros = count_zeros(f, tri(f, [1, 1, 1], 1, 0, d), 3)
            ratios.append(abs(n_zeros - q * q)
                          / theorem57_bound(q, 3, e, True))
        print(f"q={q:3d} e={e} bound={theorem57_bound(q, 3, e, True):7.0f} "
              f"q^2={q * q:5d} max ratio={max(ratios):.3f}")

    table("11. Sweeping the constant a: mean q^2 exact, variance, spike")
    for q, d, b in [(11, [[2], [1, 2], [1, 1, 2]], 1),
                    (13, [[3], [2, 3], [1, 2, 2]], 0)]:
        f = GF(q)
        counts = [count_zeros(f, tri(f, [1, 1, 1], a, b, d), 3)
                  for a in range(q)]
        print(f"q={q} N(a)={counts}")
        print(f"     mean={statistics.mean(counts):.1f} (q^2={q * q}) "
              f"variance={statistics.pvariance(counts):.1f} "
              f"var/q^2={statistics.pvariance(counts) / q ** 2:.2f}")
    f = GF(13)
    hist = value_distribution(f, tri(f, [1, 1, 1], 1, 1,
                                     [[2], [1, 3], [2, 1, 2]]), 3)
    print("value histogram q=13 (spike at a=1 from the x_1=0 plane):",
          [hist.get(v, 0) for v in range(13)])

    table("12. Existence: zeros of N itself at small q")
    for q in (5, 7):
        f = GF(q)
        zeros, tot, example = 0, 0, None
        for d in exponent_matrices(3, 3):
            for a in range(1, q):
                for b in range(q):
                    tot += 1
                    if count_zeros(f, tri(f, [1, 1, 1], a, b, d), 3) == 0:
                        zeros += 1
                        if example is None:
                            example = (d, a, b, theorem37_conditions(
                                f, [1, 1, 1], a, b, d))
        print(f"q={q} N=0 in {zeros}/{tot} cases; first example "
              f"d={example[0]} a={example[1]} b={example[2]} "
              f"conditions={example[3]}")

    table("13. Classic Markoff-Hurwitz sum X_i^2 + 1 = prod X_i")
    for n in (3, 4, 5):
        row = []
        for q in (5, 7, 11, 13, 17, 19, 23):
            if q ** n > 200000:
                continue
            f = GF(q)
            terms = resolve_terms(f, mh_terms([1] * n, 1, 1,
                                              [2] * n, [1] * n))
            n_zeros = count_zeros(f, terms, n)
            row.append(f"q={q}:N={n_zeros},"
                       f"norm={normalized_error(n_zeros, q, n):.3f}")
        print(f"n={n} " + "  ".join(row))

    table("14. Extension fields F_{{p^r}}, fixed F")
    d = [[2], [1, 3], [2, 1, 2]]
    for p, r in [(2, 2), (2, 3), (2, 4), (3, 2), (3, 3), (5, 2), (7, 2)]:
        f = GF(p, r)
        n_zeros = count_zeros(f, tri(f, [1, 1, 1], 1, 1, d), 3)
        print(f"F_{f.q:<3d} mod={f.mod} generator={f.generator} "
              f"N={n_zeros:5d} N-q^2={n_zeros - f.q ** 2:5d} "
              f"normalized={normalized_error(n_zeros, f.q, 3):.3f}")

    table("15. Proposition 3.9 identity, N* bound, singular points")
    rng = random.Random(5)
    f = GF(13)
    for _ in range(5):
        d = [[rng.randint(1, 4) for _ in range(i + 1)] for i in range(3)]
        b = rng.randint(0, 12)
        n_zeros, n_star, rhs = prop39_identity(f, [1, 2, 3], 1, b, d)
        terms = tri(f, [1, 2, 3], 1, b, d)
        print(f"d={d} b={b:2d} N={n_zeros:4d} N*={n_star:4d} "
              f"identity rhs={rhs:4d} "
              f"|N*-q^2|/Prop3.9bound="
              f"{abs(n_star - 169) / prop39_bound(13, 3, triangular_degree(d)):.4f} "
              f"singular={singular_points(f, terms, 3)}")

    print(f"\ntotal {time.time() - t0:.1f}s")


if __name__ == "__main__":
    main()
