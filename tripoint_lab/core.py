"""Exact point counts for generalized fully triangular and
Markoff-Hurwitz polynomials over finite fields.

Reference: M. Abdon, D. Oliveira, J. Capaverde, M. Perez,
M. Privitelli, "Point estimates for generalized fully triangular and
Markoff-Hurwitz equations over finite fields", arXiv:2612.27711
(submitted 17 Dec 2026).

Families (paper, eq. (1) and Section 4):

* Triangular:  F = a_1 T_1 + ... + a_n T_n + a - b X_1 ... X_n,
  T_i = X_1^{d_{1i}} ... X_i^{d_{ii}}, d_{ji} >= 1, a_i, a != 0.
* Markoff-Hurwitz (MH):  G = sum_i a_i X_i^{e_i} + a
  - b X_1^{w_1} ... X_n^{w_n}, all coefficients nonzero.

Everything is exact: fields F_{p^r} are built from an irreducible
polynomial over F_p, point counts come from two independent oracles
(brute-force enumeration and a distribution-convolution recursion),
the lambda system of Theorem 3.7(iv) is solved over the rationals,
and *-equivalence is checked by comparing kernels of augmented
degree matrices over Z_{q-1} by enumeration.  Only the bounds
themselves (which involve q^{n-3/2} and D^{13/3}) are floats.
"""

from fractions import Fraction
from itertools import product
from math import gcd, isqrt


# ---------------------------------------------------------------- fields

def _poly_mod_mul(f, g, mod, p):
    """Multiply polynomials over F_p (coeff lists, low degree first)."""
    if not f or not g:
        return []
    out = [0] * (len(f) + len(g) - 1)
    for i, c in enumerate(f):
        if c:
            for j, d in enumerate(g):
                out[i + j] = (out[i + j] + c * d) % p
    deg = len(mod) - 1
    for k in range(len(out) - 1, deg - 1, -1):
        c = out[k] % p
        if c:
            for j in range(deg + 1):
                out[k - deg + j] = (out[k - deg + j] - c * mod[j]) % p
    out = [c % p for c in out[:deg]]
    while out and out[-1] == 0:
        out.pop()
    return out


def _poly_mod_pow(f, e, mod, p):
    result = [1]
    base = f[:]
    while e:
        if e & 1:
            result = _poly_mod_mul(result, base, mod, p)
        base = _poly_mod_mul(base, base, mod, p)
        e >>= 1
    return result


def _is_irreducible(mod, p):
    """Rabin test for a monic polynomial over F_p."""
    r = len(mod) - 1
    if r == 1:
        return True
    x = [0, 1]
    # x^{p^r} == x (mod f)
    h = x
    for _ in range(r):
        h = _poly_mod_pow(h, p, mod, p)
    if h != x:
        return False
    # for each prime divisor s of r: gcd(x^{p^{r/s}} - x, f) == 1
    s = 2
    rr = r
    primes = []
    while s * s <= rr:
        if rr % s == 0:
            primes.append(s)
            while rr % s == 0:
                rr //= s
        s += 1
    if rr > 1:
        primes.append(rr)
    for s in primes:
        h = x
        for _ in range(r // s):
            h = _poly_mod_pow(h, p, mod, p)
        diff = h[:] + [0] * max(0, 2 - len(h))
        diff[1] = (diff[1] - 1) % p
        while diff and diff[-1] == 0:
            diff.pop()
        if _poly_gcd(diff, mod, p) not in ([], [1]):
            return False
    return True


def _poly_gcd(f, g, p):
    f, g = f[:], g[:]
    while g:
        # remainder of f modulo g
        r = f[:]
        inv_lead = pow(g[-1], -1, p)
        while len(r) >= len(g) and r:
            c = r[-1] * inv_lead % p
            k = len(r) - len(g)
            for j in range(len(g)):
                r[k + j] = (r[k + j] - c * g[j]) % p
            while r and r[-1] == 0:
                r.pop()
        f, g = g, r
    if f:
        inv = pow(f[-1], -1, p)
        f = [c * inv % p for c in f]
    return f


def find_irreducible(p, r):
    """First (lexicographic) monic irreducible of degree r over F_p."""
    if r == 1:
        return [0, 1]
    for coeffs in product(range(p), repeat=r):
        if coeffs[0] == 0:
            continue
        mod = list(coeffs) + [1]
        if _is_irreducible(mod, p):
            return mod
    raise ValueError("no irreducible polynomial found")


class GF:
    """The finite field F_{p^r}; elements are ints 0..q-1 in base p."""

    def __init__(self, p, r=1):
        self.p, self.r, self.q = p, r, p ** r
        self.mod = find_irreducible(p, r)
        self._digits = [
            tuple((x // p ** i) % p for i in range(r)) for x in range(self.q)
        ]
        self._add = [[self._add_raw(x, y) for y in range(self.q)]
                     for x in range(self.q)]
        self._mul = [[self._mul_raw(x, y) for y in range(self.q)]
                     for x in range(self.q)]
        self._neg = [self._add_raw(0, x, sign=-1) for x in range(self.q)]
        self._pow = {}
        # a generator of the multiplicative group, if we can find one
        self.generator = self._find_generator()

    def _add_raw(self, x, y, sign=1):
        p = self.p
        out = 0
        for i in range(self.r):
            d = (self._digits[x][i] + sign * self._digits[y][i]) % p
            out += d * p ** i
        return out

    def _mul_raw(self, x, y):
        if self.r == 1:
            return (x * y) % self.p
        f = list(self._digits[x])
        g = list(self._digits[y])
        h = _poly_mod_mul(f, g, self.mod, self.p)
        h += [0] * (self.r - len(h))
        return sum(c * self.p ** i for i, c in enumerate(h))

    def _find_generator(self):
        q1 = self.q - 1
        if q1 == 1:
            return 1
        facs = []
        m, s = q1, 2
        while s * s <= m:
            if m % s == 0:
                facs.append(s)
                while m % s == 0:
                    m //= s
            s += 1
        if m > 1:
            facs.append(m)
        for g in range(2, self.q):
            if all(self.power(g, q1 // s) != 1 for s in facs):
                return g
        return None

    def add(self, x, y):
        return self._add[x][y]

    def neg(self, x):
        return self._neg[x]

    def sub(self, x, y):
        return self._add[x][self._neg[y]]

    def mul(self, x, y):
        return self._mul[x][y]

    def power(self, x, e):
        if e == 0:
            return 1
        key = (x, e)
        v = self._pow.get(key)
        if v is None:
            v = 1
            base, ee = x, e
            while ee:
                if ee & 1:
                    v = self._mul[v][base]
                base = self._mul[base][base]
                ee >>= 1
            self._pow[key] = v
        return v

    def inv(self, x):
        if x == 0:
            raise ZeroDivisionError("0 has no inverse")
        return self.power(x, self.q - 2)

    def elements(self):
        return range(self.q)

    def nonzero(self):
        return range(1, self.q)

    def is_square(self, x):
        return x == 0 or self.power(x, (self.q - 1) // 2) == 1


# ------------------------------------------------------------ polynomials
# A polynomial is a list of (coefficient, exponent tuple) terms.

def triangular_terms(coeffs, a, b, d):
    """Terms of F = sum a_i T_i + a - b prod X_j.

    d[i] is the exponent list [d_{1,i+1}, ..., d_{i+1,i+1}] of T_{i+1}.
    Coefficients are field elements (ints); the caller owns the field.
    """
    n = len(coeffs)
    terms = []
    for i in range(n):
        exp = [0] * n
        for j in range(i + 1):
            exp[j] = d[i][j]
        terms.append((coeffs[i], tuple(exp)))
    terms.append((a, (0,) * n))
    if b:
        terms.append((("neg", b), (1,) * n))
    return terms


def mh_terms(coeffs, a, b, e, w):
    """Terms of G = sum a_i X_i^{e_i} + a - b prod X_i^{w_i}."""
    n = len(coeffs)
    terms = []
    for i in range(n):
        exp = [0] * n
        exp[i] = e[i]
        terms.append((coeffs[i], tuple(exp)))
    terms.append((a, (0,) * n))
    if b:
        terms.append((("neg", b), tuple(w)))
    return terms


def resolve_terms(field, terms):
    """Turn ('neg', b) markers into actual field coefficients."""
    out = []
    for c, exp in terms:
        if isinstance(c, tuple):
            c = field.neg(c[1])
        out.append((c % field.q, exp))
    return out


def evaluate(field, terms, x):
    total = 0
    for c, exp in terms:
        if c == 0:
            continue
        v = c
        for xi, ei in zip(x, exp):
            if ei:
                v = field.mul(v, field.power(xi, ei))
                if v == 0:
                    break
        total = field.add(total, v)
    return total


def _walk(field, terms, n, dom):
    """Yield F(x) for every x in dom^n, maintaining partial products
    of each monomial so shared prefixes are multiplied once."""
    # power tables per (variable, exponent)
    tables = {}
    for _, exp in terms:
        for j, e in enumerate(exp):
            if e and (j, e) not in tables:
                tables[(j, e)] = [field.power(x, e) for x in range(field.q)]
    coeffs = [c for c, _ in terms]
    exps = [exp for _, exp in terms]

    def rec(j, partials):
        if j == n:
            total = 0
            for c, v in zip(coeffs, partials):
                if c and v:
                    total = field.add(total, field.mul(c, v))
            yield total
            return
        for x in dom:
            new = []
            for v, exp in zip(partials, exps):
                e = exp[j]
                if e == 0 or v == 0:
                    new.append(v)
                else:
                    new.append(field.mul(v, tables[(j, e)][x]))
            yield from rec(j + 1, new)

    yield from rec(0, [1] * len(terms))


def count_zeros_bruteforce(field, terms, n, nonzero_only=False):
    """Oracle 1: enumerate F_q^n (or (F_q^*)^n)."""
    dom = list(field.nonzero() if nonzero_only else field.elements())
    return sum(1 for v in _walk(field, terms, n, dom) if v == 0)


def count_zeros_distribution(field, terms, n, nonzero_only=False):
    """Oracle 2: recursion over variables keeping the exact
    distribution of partial sums.  Terms are grouped by the largest
    variable index they involve, so each variable is substituted once.
    """
    dom = list(field.nonzero() if nonzero_only else field.elements())
    by_var = [[] for _ in range(n)]
    const = 0
    for c, exp in terms:
        top = -1
        for j, ej in enumerate(exp):
            if ej:
                top = j
        if top < 0:
            const = field.add(const, c)
        else:
            by_var[top].append((c, exp))

    # state: dict mapping (partial monomial prefix values...) -> counts.
    # Simpler exact state: distribution over (sum, tuple of x_j for
    # j < current) is too big; instead substitute variable by variable
    # and keep, for each assignment of earlier variables that still
    # matters, its multiplicity.  A variable x_j matters later only
    # through monomials; we keep the full prefix but merge equal
    # (sum, prefix) pairs -- still exact and independent of oracle 1's
    # flat enumeration order.
    states = {(const, ()): 1}
    for j in range(n):
        new = {}
        for (total, prefix), cnt in states.items():
            for xj in dom:
                t = total
                xs = prefix + (xj,)
                for c, exp in by_var[j]:
                    v = c
                    for k in range(j + 1):
                        if exp[k]:
                            v = field.mul(v, field.power(xs[k], exp[k]))
                            if v == 0:
                                break
                    t = field.add(t, v)
                key = (t, xs)
                new[key] = new.get(key, 0) + cnt
        states = new
    return sum(cnt for (total, _), cnt in states.items() if total == 0)


def count_zeros(field, terms, n, nonzero_only=False):
    return count_zeros_bruteforce(field, terms, n, nonzero_only)


def value_distribution(field, terms, n):
    """Exact histogram {value: number of x with F(x) = value}."""
    hist = {}
    for v in _walk(field, terms, n, list(field.elements())):
        hist[v] = hist.get(v, 0) + 1
    return hist


def diagonal_count(field, coeffs, a, e):
    """Exact N for a diagonal polynomial sum a_i X_i^{e_i} + a via
    convolution of one-variable value distributions."""
    dist = {a: 1}
    for c, ei in zip(coeffs, e):
        one = {}
        for x in field.elements():
            v = field.mul(c, field.power(x, ei))
            one[v] = one.get(v, 0) + 1
        new = {}
        for s, cs in dist.items():
            for v, cv in one.items():
                t = field.add(s, v)
                new[t] = new.get(t, 0) + cs * cv
        dist = new
    return dist.get(0, 0)


# ------------------------------------------------- Theorem 3.7 conditions

def triangular_degree(d):
    return max(sum(row) for row in d)


def lambda_solution(d):
    """Solve sum_{j>=i} lambda_j d_{ij} = 1 (Theorem 3.7(iv)) exactly.

    The system is upper triangular: lambda_n = 1/d_{nn}, then
    back-substitution.  Returns list of Fractions.
    """
    n = len(d)
    lam = [Fraction(0)] * n
    for i in range(n - 1, -1, -1):
        rest = sum((lam[j] * d[j][i] for j in range(i + 1, n)), Fraction(0))
        lam[i] = (1 - rest) / d[i][i]
    return lam


def condition_i(d, a_n, b):
    n = len(d)
    return triangular_degree(d) == n and a_n != b


def condition_ii(field, d):
    n = len(d)
    D = triangular_degree(d)
    if D <= n or n < 3:
        return False
    if any(d[i][i] % field.p == 0 for i in range(n)):
        return False
    top = [i for i in range(n) if sum(d[i]) == D]
    i0 = min(top)
    # gcd of the top monomials must be X_1 ... X_{i0+1}
    for j in range(n):
        g = None
        for i in top:
            e = d[i][j] if j <= i else 0
            g = e if g is None else min(g, e)
        want = 1 if j <= i0 else 0
        if g != want:
            return False
    return True


def condition_iii(d, b):
    if b != 0:
        return False
    g = 0
    for row in d:
        for v in row:
            g = gcd(g, v)
    return g == 1


def condition_iv(d, b):
    n = len(d)
    if b == 0:
        return False
    g = 0
    for i in range(n - 1):
        for v in d[i]:
            g = gcd(g, v)
    if g != 1:
        return False
    lam = lambda_solution(d)
    return all(v >= 0 for v in lam) and sum(lam) <= 1


def theorem37_conditions(field, coeffs, a, b, d):
    return {
        "i": condition_i(d, coeffs[-1], b),
        "ii": condition_ii(field, d),
        "iii": condition_iii(d, b),
        "iv": condition_iv(d, b),
    }


def theorem37_bound(q, n, D):
    return (D - 1) * (D - 2) * q ** (n - 1.5) + 5 * D ** (13 / 3) * q ** (n - 2)


def corollary38_bound(q, n, D):
    return 6 * D ** (13 / 3) * q ** (n - 1.5)


def prop311_bound(q, D):
    return (D - 1) * (D - 2) * q ** 0.5 + D + 1


def prop311_conditions(d, b):
    (d11,), (d12, d22) = d[0], d[1]
    i = b == 0 and gcd(gcd(d11, d12), d22) == 1
    ii = b != 0 and gcd(d12 - d11, d22) == 1 and d22 > 1
    return {"i": i, "ii": ii}


def prop39_bound(q, n, D):
    return ((n - 1) * (D - 1) * (D - 2) * q ** (n - 1.5)
            + (5 * (n - 1) * D ** (13 / 3) + D + (n - 2)) * q ** (n - 2))


def theorem57_bound(q, n, e, b_zero):
    if b_zero:
        return 2 * e ** n * q ** ((n - 1) / 2) + (4 * e + 1) * q ** (n - 2)
    return 7 * (2 * e) ** n * q ** (n / 2) + (4 * e + 1) * q ** (n - 2)


def normalized_error(N, q, n):
    """|N - q^{n-1}| / q^{n-3/2}: the scale of Theorem 3.7."""
    return abs(N - q ** (n - 1)) / q ** (n - 1.5)


# ------------------------------------------------------- *-equivalence

def augmented_matrix(terms, n):
    """Augmented degree matrix (Section 5.1): first row all ones."""
    rows = [[1] * len(terms)]
    for j in range(n):
        rows.append([exp[j] for _, exp in terms])
    return rows


def kernel_mod(matrix, modulus):
    """All v in (Z_modulus)^m with matrix v = 0, by enumeration."""
    m = len(matrix[0])
    out = set()
    for v in product(range(modulus), repeat=m):
        if all(sum(row[k] * v[k] for k in range(m)) % modulus == 0
               for row in matrix):
            out.add(v)
    return out


def star_equivalent(field, terms_f, terms_g, n):
    """Definition of *-equivalence: same coefficient vector (assumed
    by the caller, checked here) and same kernel mod q-1."""
    if [c for c, _ in terms_f] != [c for c, _ in terms_g]:
        return False
    mod = field.q - 1
    if mod == 1:
        return True
    return (kernel_mod(augmented_matrix(terms_f, n), mod)
            == kernel_mod(augmented_matrix(terms_g, n), mod))


def solve_congruence(coef, rhs, modulus):
    """All solutions m of coef*m = rhs (mod modulus)."""
    return [m for m in range(modulus) if (coef * m - rhs) % modulus == 0]


def construct_star_partner(field, coeffs, a, b, d, e):
    """Theorem 5.1 construction: given diagonal exponents e_j
    satisfying Remark 5.3 (1'), (2'), build w and the MH partner G
    that is totally *-equivalent to F.  Returns (w, U) or None.
    """
    q1 = field.q - 1
    n = len(coeffs)
    U = [[0] * n for _ in range(n)]
    for j in range(n):
        if gcd(d[j][j], q1) != gcd(e[j], q1):
            return None
        for i in range(j + 1):
            sols = solve_congruence(e[j], d[j][i], q1)
            if i == j:
                sols = [m for m in sols if gcd(m, q1) == 1]
            if not sols:
                return None
            U[i][j] = sols[0]
    # back-substitution U w = 1 (mod q-1); lift w_j to {1..q-1}
    w = [0] * n
    for i in range(n - 1, -1, -1):
        rest = sum(U[i][j] * w[j] for j in range(i + 1, n))
        rhs = (1 - rest) % q1
        sols = solve_congruence(U[i][i], rhs, q1)
        if not sols:
            return None
        w[i] = sols[0] if sols[0] != 0 else q1
    return w, U


def truncation_terms(field, coeffs, a, d, k):
    """F_k = sum_{j<=k} a_j T_j + a in k variables (Proposition 3.9)."""
    terms = []
    for i in range(k):
        exp = [0] * k
        for j in range(i + 1):
            exp[j] = d[i][j]
        terms.append((coeffs[i], tuple(exp)))
    terms.append((a, (0,) * k))
    return terms


def prop39_identity(field, coeffs, a, b, d):
    """Check N* = N - sum_{k<n} (q-1)^{n-k-1} N_k  (eq. (3))."""
    n = len(coeffs)
    q = field.q
    terms = resolve_terms(field, triangular_terms(coeffs, a, b, d))
    N = count_zeros(field, terms, n)
    Nstar = count_zeros(field, terms, n, nonzero_only=True)
    rhs = N
    for k in range(1, n):
        Nk = count_zeros(field, truncation_terms(field, coeffs, a, d, k), k)
        rhs -= (q - 1) ** (n - k - 1) * Nk
    return N, Nstar, rhs


def singular_points(field, terms, n):
    """Zeros where all partial derivatives vanish (formal derivative).
    Only meaningful as a count; used to probe the singular locus."""
    cnt = 0
    for x in product(field.elements(), repeat=n):
        if evaluate(field, terms, x) != 0:
            continue
        singular = True
        for j in range(n):
            deriv = []
            for c, exp in terms:
                if exp[j] == 0:
                    continue
                e2 = list(exp)
                coef = field.mul(c, exp[j] % field.q)
                e2[j] -= 1
                deriv.append((coef, tuple(e2)))
            if evaluate(field, deriv, x) != 0:
                singular = False
                break
        if singular:
            cnt += 1
    return cnt


def exponent_matrices(n, max_entry):
    """All triangular exponent matrices with entries in 1..max_entry.
    d[i] has length i+1."""
    slots = [(i, j) for i in range(n) for j in range(i + 1)]
    for vals in product(range(1, max_entry + 1), repeat=len(slots)):
        d = [[0] * (i + 1) for i in range(n)]
        for (i, j), v in zip(slots, vals):
            d[i][j] = v
        yield d


def is_prime(m):
    if m < 2:
        return False
    for s in range(2, isqrt(m) + 1):
        if m % s == 0:
            return False
    return True
