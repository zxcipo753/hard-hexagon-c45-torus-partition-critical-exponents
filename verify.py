#!/usr/bin/env python3
"""Finite checks for the hard-hexagon torus and correlation-length formulas.

Run with Python 3.8 or later. Only standard-library modules are used.
The first group uses exact arithmetic on identities and finite examples.
The second group uses numerical tolerances. Neither group proves the
analytic estimates or any infinite-volume limit.
"""

import cmath
from collections import defaultdict
from fractions import Fraction as Q
from itertools import product
from math import atanh, cos, cosh, exp, isfinite, isqrt, log, pi, sin, sqrt


def check(test, detail):
    if not test:
        raise ArithmeticError(detail)


# Z[exp(2 pi i / 90)] = Z[z]/Phi_30(z^3), degree 24.
class Root:
    def __init__(self, coeff):
        p = list(coeff) + [0] * max(0, 24 - len(coeff))
        while len(p) > 24:
            a = p.pop()
            j = len(p) - 24
            for i, c in ((0, 1), (3, 1), (9, -1), (12, -1), (15, -1), (21, 1)):
                p[j + i] -= a * c
        self.c = tuple(p)

    def __add__(self, y):
        if isinstance(y, int):
            y = Root([y])
        return Root([a + b for a, b in zip(self.c, y.c)])

    __radd__ = __add__

    def __neg__(self):
        return Root([-a for a in self.c])

    def __sub__(self, y):
        return self + (-y)

    def __rsub__(self, y):
        return (-self) + y

    def __mul__(self, y):
        if isinstance(y, int):
            return Root([a * y for a in self.c])
        ans = [0] * 47
        for i, a in enumerate(self.c):
            if a:
                for j, b in enumerate(y.c):
                    ans[i + j] += a * b
        return Root(ans)

    __rmul__ = __mul__

    def __bool__(self):
        return any(self.c)


def root(k):
    check(int(k) == k, "angle outside ring")
    return Root([0] * (int(k) % 90) + [1])


def contours():
    phi = root(9) + root(-9)
    check(not (phi * phi - phi - 1) and not (root(45) + 1), "cyclotomic constants")

    def equations(s, parity):
        a, ai = root(45 * s), root(-45 * s)
        w = root(15 * (1 - s) * parity)
        A, B = (phi, -1) if parity == 1 else (-1, phi)
        return (
            (A * phi + B) * (1 + w * a) - B * (w + a),
            (A + B * phi) * (1 - w) + A * (w * a - ai),
        )

    good = []
    for j in range(30):
        s = Q(j, 5)
        if not any(equations(s, 1)):
            check(not any(equations(s, 2)), "rotated contour")
            good.append(s)
    check(good == [1, Q(17, 5), Q(23, 5)], ("spin residues", good))
    for s in (Q(2, 3), Q(4, 3)):
        for parity in (1, 2):
            check(all(equations(s, parity)), "unexpected zero")
    print("PASS  exact one-strand contours in Q(zeta_90), both parities")


def mm(A, B, p):
    cols = list(zip(*B))
    return [[sum(x * y for x, y in zip(r, c)) % p for c in cols] for r in A]


def add(A, B, p, sign=1):
    return [[(a + sign * b) % p for a, b in zip(u, v)] for u, v in zip(A, B)]


def eye(n):
    return [[int(i == j) for j in range(n)] for i in range(n)]


def words(n, cycle=True):
    return [
        b
        for b in product((0, 1), repeat=n)
        if not any(a * c for a, c in zip(b, b[1:] + (b[:1] if cycle else ())))
    ]


def local_algebra():
    # Conjugate by diag(sqrt(phi)^(-number occupied)), so that the two
    # off-diagonals of e become -1/phi and -1. Entries in Z[phi].
    a, b = (1, 0), (0, 1)
    zero = (0, 0)

    def mul(x, y):
        j, k = x
        r, t = y
        return j * r + k * t, j * t + k * r + k * t

    def multiply(A, B):
        def dot(x, y):
            return tuple(map(sum, zip(*(mul(u, v) for u, v in zip(x, y)))))

        return [[dot(row, col) for col in zip(*B)] for row in A]

    def entry(x, y, i):
        if x[:i] + x[i + 1 :] != y[:i] + y[i + 1 :] or x[i - 1] != x[i + 1]:
            return zero
        if x[i - 1]:
            return b
        return ((a, (1, -1)), ((-1, 0), (-1, 1)))[x[i]][y[i]]

    for n in (4, 5):
        w = words(n, False)
        E = [[[entry(x, y, i) for y in w] for x in w] for i in range(1, n - 1)]
        for i, M in enumerate(E):
            check(
                multiply(M, M) == [[mul(b, x) for x in row] for row in M], "TL square"
            )
            for j, N in enumerate(E):
                if abs(i - j) == 1:
                    check(multiply(multiply(M, N), M) == M, "TL adjacent")
                if abs(i - j) > 1:
                    check(multiply(M, N) == multiply(N, M), "TL distant")
    print("PASS  exact Temperley-Lieb matrices on four- and five-bit paths")


def modular_tests(p, r):
    # r=sqrt(phi) mod a prime. s=tan(gamma*x)/sin(gamma), x=2-t.
    check(all(p % i for i in range(2, isqrt(p) + 1)), "prime")
    phi = r * r % p
    check((phi * phi - phi - 1) % p == 0, "field embedding")

    def inv(y):
        check(y % p != 0, "exceptional field sample")
        return pow(y, p - 2, p)

    half = inv(2)
    C = phi * half % p
    S2 = (1 - C * C) % p
    C2 = (2 * C * C - 1) % p
    s1 = inv(C)
    s2 = phi * inv(C2) % p

    def plus(s, t):
        return (s + t) * inv(1 - S2 * s * t) % p

    def gen(a, b, c, d):
        if b != c:
            return 0
        if b:
            return phi
        return ((1, -inv(r)), (-inv(r), inv(phi)))[a][d]

    patterns = [
        q
        for q in product((0, 1), repeat=4)
        if sum(q) <= 1 or q in ((1, 0, 0, 1), (0, 1, 1, 0))
    ]

    def table(s, divided=False):
        # sine ratios in (34), using sin(2 gamma - gamma*x).
        denom = (phi - C2 * s) % p
        factor = phi * inv(denom) % p
        if divided:
            rr = s * (1 + C * s) * inv(phi * denom**2) % p
            factor = factor * inv(rr - 1) % p
        return {
            q: factor * ((1 + C * s) * (q[0] == q[3]) - s * gen(*q)) % p
            for q in patterns
        }

    physical = table(s1)
    expected = [1, r, phi**2, phi**2, r, phi, 0]
    check(
        [
            physical[x]
            for x in sorted(
                patterns, key=lambda q: (sum(q), -8 * q[0] - 4 * q[1] - 2 * q[2] - q[3])
            )
        ]
        == [z % p for z in expected],
        "physical face",
    )
    # Rational slope derivative d/ds of W at the physical point.
    slope = {
        q: ((C * (q[0] == q[3]) - gen(*q)) * phi + C2 * physical[q])
        * inv(phi - C2 * s1)
        % p
        for q in patterns
    }
    check(slope[0, 1, 1, 0] != 0, "forbidden-diagonal derivative")

    def path_op(w, i, s=None):
        def f(x, y):
            if x[:i] + x[i + 1 :] != y[:i] + y[i + 1 :]:
                return 0
            E = gen(x[i], x[(i + 1) % len(x)], x[i - 1], y[i])
            return (
                (x == y) * (1 + C * s) - s * E if s is not None else C * (x == y) - E
            ) % p

        return [[f(x, y) for y in w] for x in w]

    u = words(4, False)
    for a, b in ((1, 3), (2, 7), (5, 13)):

        def yb(i, a, b):
            return mm(
                mm(path_op(u, i, a), path_op(u, 3 - i, plus(a, b)), p),
                path_op(u, i, b),
                p,
            )

        check(yb(1, a, b) == yb(2, b, a), "Yang-Baxter")

    def val(tabs, x, y):
        q = 1
        for j, f in enumerate(tabs):
            k = (j + 1) % len(x)
            q = q * f.get((x[j], x[k], y[j], y[k]), 0) % p
        return q

    for n in (3, 4, 5, 6):
        w = words(n)

        def matrix(tabs):
            return [[val(tabs, x, y) for y in w] for x in w]

        def Y(s):
            return matrix([table(j, True) for j in s])

        params = (11, 3, 7, 12, 8, 4)[:n]

        def shift(delta):
            return Y([plus(j, delta) for j in params])

        F = Y(params)
        check(mm(shift(s2), shift(-s2), p) == add(F, eye(len(w)), p), "unequal fusion")
        check(mm(shift(5), F, p) == mm(F, shift(5), p), "row commutation")
        i = 1
        swap = list(params)
        swap[i], swap[i + 1] = swap[i + 1], swap[i]
        A = path_op(w, i + 1, plus(params[i], -params[i + 1]))
        check(mm(A, F, p) == mm(Y(swap), A, p), "column exchange")
        D = []
        H = matrix([physical] * n)
        for j in (i, i + 1):
            tabs = [physical] * n
            tabs[j] = slope
            D.append(matrix(tabs))
        # d/d(delta) in units gamma/sin(gamma) is -(1+S2*s1**2)d/ds.
        fac = -(1 + S2 * s1 * s1)
        lhs = [[a * fac % p for a in row] for row in add(*D, p, -1)]
        J = path_op(w, i + 1)
        check(lhs == add(mm(J, H, p), mm(H, J, p), p, -1), "current (36)")
        for a, x in enumerate(w):
            for b, y in enumerate(w):
                legal = all(not (x[t] and (y[t] or y[t - 1])) for t in range(n))
                check(
                    H[a][b] == (pow(r, 5 * (sum(x) + sum(y)), p) if legal else 0),
                    "whole physical row",
                )

    def trace_power(A, n):
        B = eye(len(A))
        for _ in range(n):
            B = mm(B, A, p)
        return sum(r[i] for i, r in enumerate(B)) % p

    def shifted(n, alt, flip):
        w = words(n)
        t = 7
        halfshift = -inv(S2 * t) % p
        tabs = [
            table((t, halfshift)[(int(alt) * j + flip) % 2], True) for j in range(n)
        ]
        return [[val(tabs, x, y) for y in w] for x in w]

    def double(n, alt):
        return mm(shifted(n, alt, 0), shifted(n, alt, 1), p)

    check(
        trace_power(double(4, True), 3) == trace_power(double(6, True), 2),
        "rotated checkerboard torus",
    )
    for n, m in ((3, 4), (6, 4), (3, 6)):
        check(
            trace_power(double(n, False), m // 2)
            == trace_power(shifted(m, True, 0), n),
            "homogeneous-to-alternating torus",
        )
    check(
        trace_power(shifted(5, False, 0), 6) == trace_power(shifted(6, False, 0), 5),
        "uniform rotation (60)",
    )
    # Sum the 4 x 4 periodic insertion at a designated face first over
    # the four-site block and then against its legal exterior distribution.
    w = words(4)
    sums = defaultdict(lambda: [0, 0, 0])
    for rows in product(w, repeat=4):
        env = rows[0][2:] + rows[1][2:] + rows[2] + rows[3]
        rem = val([physical] * 4, rows[1], rows[2])
        rem = rem * val([physical] * 4, rows[2], rows[3]) % p
        rem = rem * val([physical] * 4, rows[3], rows[0]) % p
        rem = (
            rem
            * val([dict.fromkeys(patterns, 1)] + [physical] * 3, rows[0], rows[1])
            % p
        )
        if rem:
            q = rows[0][:2] + rows[1][:2]
            for t, factor in enumerate(
                (physical[q], slope[q], slope[q] if physical[q] else 0)
            ):
                sums[env][t] = (sums[env][t] + rem * factor) % p
    total, missing = 0, 0
    for original, derivative, allowed_only in sums.values():
        conditional = derivative * inv(original) % p
        total = (total + conditional * original) % p
        missing += derivative - allowed_only
    h = matrix([physical] * 4)
    one = matrix([slope] + [physical] * 3)
    comp = mm(mm(one, h, p), mm(h, h, p), p)
    check(total == sum(row[i] for i, row in enumerate(comp)) % p, "insertion vs trace")
    check(missing % p != 0, "omitted contact contribution")
    print(
        "PASS  mod %d: face, YB, unequal fusion, exchange, current, rotation, 4x4 contact"
        % p
    )


def reflection_checks():
    # Barycentric coordinates in the triangle x,y>=0, x+y<=l.
    # Weights in sixths, including the inverted central subtriangle.
    def wt(x, y, l):
        a = (x, y, l - x - y)
        return 0 if min(a) < 0 else (6, 3, 1)[a.count(0)]

    for l in range(1, 13):
        check(
            sum(wt(i, j, l) for i, j in product(range(l + 1), repeat=2)) == 3 * l * l,
            "fractional area",
        )
        for i, j in product(range(2 * l + 1), repeat=2):
            check(
                wt(i, j, 2 * l)
                == wt(i, j, l)
                + wt(i - l, j, l)
                + wt(i, j - l, l)
                + wt(l - i, l - j, l),
                "subdivision",
            )
    # Four independent bands, two words at a cut, all binary sign patterns.
    # Tr(B1 B2 B3 B4)^4 <= product Tr((B_i B_i^T)^2).
    # Use simple integer triangular weights to test the band norm inequality.
    w = words(3)

    def band(b):
        def weight(x, y):
            if any(y[i] * (x[i] + x[(i + 1) % 3]) for i in range(3)):
                return 0
            return 2 ** (sum(x) + sum(y)) * b ** (sum(x) + 2 * sum(y))

        return [[weight(x, y) for y in w] for x in w]

    def trace4(t):
        m = t[0]
        for u in t[1:]:
            m = [[sum(x * y for x, y in zip(r, c)) for c in zip(*u)] for r in m]
        return sum(row[i] for i, row in enumerate(m))

    for bands in product([band(b) for b in (1, 2, 3)], repeat=4):
        rhs = 1
        for m in bands:
            tr = list(zip(*m))
            rhs *= trace4([m, tr, m, tr])
        check(trace4(bands) ** 4 <= rhs, "band reflection inequality")
    print("PASS  triangular weights, dyadic subdivision and 81 finite band products")


def strip_checks():
    # p1^+ p1^- = p2, after division by constant end phases.
    def poly(*powers):
        ans = [root(0)]
        for j in powers:
            old, ans = ans, ans + [Root([])]
            for i, a in enumerate(old):
                ans[i + 1] = ans[i + 1] - root(j) * a
        return ans

    # Use X'=exp(i*pi/6)*exp(-x) for both p1 and p2.
    # Numerator/denominator exponents become 30,0 and -45,-15.
    left = poly(30 + 15, 30 - 15, -15)
    right = poly(15, -15, -45)
    check(all(not (x - y) for x, y in zip(left, right)), "single pole shift")
    # Phase quantization from (27), in units pi^2.
    residues = set()
    for sig, theta in product((1, -1), (0, Q(2, 3), Q(-2, 3))):
        a = (Q(1, 3) + 3 * theta**2 - Q(sig, 5)) * Q(15, 2)
        check(a.denominator == 1, "integral residue")
        j = 1 - (1 - int(a)) % 15
        residues.add(Q(1 - j, 15))
    check(residues == {0, Q(2, 15), Q(1, 3), Q(4, 5)}, "gap table")
    # Lag sum of trapezoidal weights agrees with Green-Kubo.
    for j in range(-9, 10):
        r = Q(j, 10)
        check(
            (1 + r) / 2 + (1 + r) ** 2 / (2 * (1 - r)) == (1 + r) / (1 - r),
            "variance rate",
        )
    print("PASS  pole shift, phase residues and trapezoidal lag weights")


NUMERATORS = ((1, 11, 19, 29), (7, 17, 13, 23), (3, 27), (9, 21))


def modular_characters():
    # Exact DFT on the numerator combinations without sqrt(2) factors.
    # Z[z]/Phi_60(z), z=exp(2 pi i/60).
    def reduce60(p):
        p = list(p) + [0] * max(0, 16 - len(p))
        while len(p) > 16:
            a = p.pop()
            j = len(p) - 16
            for d, b in ((0, 1), (2, 1), (6, -1), (8, -1), (10, -1), (14, 1)):
                p[j + d] -= a * b
        return tuple(p)

    def times(x, y):
        p = [0] * 31
        for i, a in enumerate(x):
            for j, b in enumerate(y):
                p[i + j] += a * b
        return reduce60(p)

    def linear(*terms):
        return tuple(sum(t) for t in zip(*terms))

    def mon(k):
        return reduce60([0] * (k % 60) + [1])

    def scale(a, x):
        return tuple(a * b for b in x)

    one, zero = mon(0), (0,) * 16
    f = linear(mon(6), mon(-6))
    f2 = times(f, f)
    check(f2 == linear(f, one), "phi in Q(zeta_60)")

    def dft(row, k):
        cols = NUMERATORS[row]
        return linear(
            *(
                scale((-1) ** j, linear(mon(v * k), mon(-v * k)))
                for j, v in enumerate(cols)
            )
        )

    diag = dft(0, 1)
    check(
        times(times(diag, diag), linear(one, f2)) == scale(20, one), "DFT normalization"
    )
    # Entries given as tuples (coefficient, exponent of phi).
    A, B = one, f
    neg = lambda x: scale(-1, x)
    twice = lambda x: scale(2, x)
    raw = [
        [A, B, twice(B), twice(A)],
        [B, neg(A), twice(neg(A)), twice(B)],
        [B, neg(A), A, neg(B)],
        [A, B, neg(B), neg(A)],
    ]
    D = (2, 2, -1, -1)
    norm = scale(3, linear(one, f2))
    # Twice the defect matrix in the unscaled character basis.
    target = [[0, 0, 0, 2], [0, 0, 2, 0], [0, 1, 1, 0], [1, 0, 0, 1]]
    for i, j in product(range(4), repeat=2):
        elem = linear(*(scale(D[k], times(raw[i][k], raw[k][j])) for k in range(4)))
        check(elem == scale(target[i][j], norm), "twisted S D S")
    residues = (-1, 11, 1, 19)
    for i in range(4):
        for k in range(31):
            val = zero
            for j, row in enumerate(NUMERATORS):
                if k in row:
                    val = scale((-1) ** row.index(k), times(diag, raw[i][j]))
            check(dft(i, k) == val, ("DFT", i, k))
        for k in NUMERATORS[i]:
            check((k * k - 5 - 4 * residues[i]) % 120 == 0, "T exponents")
    check(sum(residues) % 30 == 0, "quartic constant")
    for d in (1, 2, 3):
        for vals in product(residues, repeat=d):
            check(
                (sum(vals) % 5 != 0) if d != 2 else (sum(vals) % 2 == 0),
                "determinant obstruction",
            )
    # Both endpoint choices in (45). Test the algebra of the parity
    # calculation, not continuation or the analytic contour argument.
    grid = set()
    for sign, theta in product((1, -1), (0, Q(2, 3), Q(-2, 3))):
        small = Q(sign, 5) - (2 if sign < 0 else 0)
        residue = (Q(1, 3) + 3 * theta**2 - small) * Q(15, 2)
        check(residue.denominator == 1, "parity integrality")
        j = 1 - (1 - int(residue)) % 30
        grid.add(Q(1 - j, 30))
    check(grid == {0, Q(1, 15), Q(2, 5), Q(2, 3)}, "four weight families")
    print("PASS  exact mod-30 table arithmetic, 124 Fourier coefficients, T residues")


def paths(size):
    return [
        a
        for a in product(range(2), repeat=size)
        if all(i * j == 0 for i, j in zip(a, a[1:]))
    ]


def check_theta():
    # Return the j in a signed [x+j], or None if unsupported.
    def shift(i, s, t):
        if s[:i] != t[:i] or s[i + 1 :] != t[i + 1 :]:
            return None
        neighbors = s[i - 1] + s[i + 1]
        if neighbors:
            return 1 if neighbors == 1 else -1
        return (4 * s[i] - 2) if s[i] == t[i] else 0

    states = paths(4)
    table = {}
    for s, t in product(states, repeat=2):
        left, right = [], []
        for m, l in product(states, repeat=2):
            a, b, c = shift(1, s, m), shift(2, m, l), shift(1, l, t)
            if None not in (a, b, c):
                left.append((a, b, c))
            c, b, a = shift(2, s, m), shift(1, m, l), shift(2, l, t)
            if None not in (a, b, c):
                right.append((a, b, c))
        if s[::3] != t[::3]:
            check(not (left or right), "endpoint sectors")
            continue
        residues = {(a + b) % 5 for a, b, c in left + right}
        check(left and right and len(residues) == 1, (s, t, residues))
        table[s, t] = residues.pop()
        if table[s, t] == 0:
            check(left == right == [(0, 0, 1)], (s, t, left, right))
    check(len(table) == 18, "face coefficients")
    check(
        [st for st in table if not table[st]] == [((0, 1, 0, 0), (0, 0, 1, 0))],
        "exceptional coefficient",
    )
    expected = (
        (1, 3, 1, 1, 3, 1, 3, 0, 3),
        (4, 4, 1, 1),
        (4, 1, 4, 1),
        (2,),
    )
    for ends, target in zip(product(range(2), repeat=2), expected):
        sector = [w for w in states if w[::3] == ends]
        check(tuple(table[u, v] for u, v in product(sector, repeat=2)) == target, ends)
    print("PASS  18 theta multipliers and the exceptional coefficient")


def close(x, y, tol=1e-10):
    check(abs(x - y) <= tol * max(1, abs(x), abs(y)), (x, y, tol))


def exact():
    # Pairs a+b*w with w^2=-1-w, w=e^(2 pi i/3).
    def mul(x, y):
        a, b = x
        c, d = y
        return (a * c - b * d, a * d + b * c - b * d)

    roots = [(1, 0), (0, 1), (-1, -1)]
    for p, m in product(range(10), repeat=2):
        z = (1, 0)
        for _ in range(p):
            z = mul(z, roots[1])
        for _ in range(m):
            z = mul(z, roots[2])
        check((z == (1, 0)) == ((p - m) % 3 == 0), "winding")
        check(z != (1, 0) or p + m != 1, "single ordered zero")

    # For v=e^(i pi/6), v^3=i, v^4=v^2-1. Polynomials in v
    # are tuples of four coefficients in the integral cyclotomic ring.
    def plus(x, y):
        return tuple(a + b for a, b in zip(x, y))

    def neg(x):
        return tuple(-a for a in x)

    def cmul(x, y):
        a = [0] * 7
        for i, b in enumerate(x):
            for j, d in enumerate(y):
                a[i + j] += b * d
        for i in range(6, 3, -1):
            a[i - 2] += a[i]
            a[i - 4] -= a[i]
        return tuple(a[:4])

    one = (1, 0, 0, 0)
    v = (0, 1, 0, 0)
    powers = [one]
    for j in range(12):
        powers.append(cmul(powers[-1], v))
    check(powers[12] == one and powers[6] == neg(one), "root order")
    powers = powers[:12]

    def expand(factors):
        a = [one]
        for x, y in factors:
            b = [(0, 0, 0, 0)] * (len(a) + 1)
            for i, t in enumerate(a):
                b[i] = plus(b[i], cmul(t, x))
                b[i + 1] = plus(b[i + 1], cmul(t, y))
            a = b
        return a

    for b in (1, -1):

        def num(j, sign):
            return powers[-sign], powers[j]

        def den(j, sign):
            return neg(powers[sign]), powers[j]

        check(
            expand([num(2, b), num(-2, b), den(0, -b)])
            == expand([den(2, b), den(-2, b), num(0, -b)]),
            "strip factor fusion",
        )
        check(neg(powers[-2 * b]) == powers[4 * b % 12], "left limit")

    # The sum of squares of A, -A/2 +/- i sqrt(3) B/2,
    # divided by two, in Q[A,B]. Work with real and i sqrt(3) parts.
    lins = [(Q(1), Q(0)), (Q(-1, 2), Q(1, 2)), (Q(-1, 2), Q(-1, 2))]
    check(tuple(map(sum, zip(*lins))) == (0, 0), "linear cancellation")
    check(
        (
            sum(x * x for x, y in lins) / 2,
            sum(x * y for x, y in lins),
            -3 * sum(y * y for x, y in lins) / 2,
        )
        == (Q(3, 4), 0, -Q(3, 4)),
        "quadratic trace coefficient",
    )
    # Pairs a+b sqrt(5) for the first nome coefficients.
    c1, c2 = (Q(-1, 4), Q(1, 4)), (Q(-1, 4), Q(-1, 4))
    check(tuple(10 * (x - y) for x, y in zip(c1, c2)) == (0, 5), "activity")
    check(
        tuple(-2 * (i == 0) - 4 * c2[i] + 6 * c1[i] for i in range(2))
        == (Q(-5, 2), Q(5, 2)),
        "Cz slope",
    )
    # Second nome coefficient of log(C z) - rho log(z / z_c).
    # The coefficients of log [j] are -2 cos(2 pi j/5) - cos(4 pi j/5).
    f0 = (Q(-3), Q(0))
    f1 = tuple(-2 * x - y for x, y in zip(c1, c2))
    f2 = tuple(-2 * x - y for x, y in zip(c2, c1))
    z2 = tuple(5 * (x - y) for x, y in zip(f2, f1))
    rho_z2 = (z2[0] / 2 - z2[1] / 2, z2[1] / 2 - z2[0] / 10)
    check(
        tuple(x + 2 * y - 3 * w - h for x, y, w, h in zip(f0, f2, f1, rho_z2))
        == (Q(-5, 2), Q(0)),
        "regular pressure correction",
    )
    check(4 * Q(3, 4) == 3, "nearest Green images and mass prefactor")
    nu, be = Q(5, 6), Q(1, 9)
    check((1 + Q(1, 5) - Q(2, 3)) * Q(5, 24) == be, "eta product power")
    check(3 * 2 * nu * (2 * nu - 1) == Q(10, 3), "thermal prefactor")
    check(2 * (be - 1) - (2 * nu - 2) == -Q(13, 9), "susceptibility lower power")
    check(Q(9, 5) * be * be / Q(10, 3) == Q(1, 150), "susceptibility prefactor")
    check(Q(1, 150) * Q(10, 3) == Q(1, 45), "mixed derivative")
    print(
        "PASS exact  fusion, winding, trace cancellation, products and response coefficients"
    )


def tr(a):
    return sum(row[i] for i, row in enumerate(a))


def transpose(a):
    return list(zip(*a))


def multiply(a, b):
    bt = transpose(b)
    return [[sum(x * y for x, y in zip(row, col)) for col in bt] for row in a]


def power(a, n):
    check(n >= 1, "power")
    if n == 1:
        return a
    b = power(multiply(a, a), n // 2)
    return b if n % 2 == 0 else multiply(b, a)


def matrix(n, s, x, y, a, b, alt, scale=1):
    words = [
        w
        for w in product((0, 1), repeat=n)
        if all(w[i] * w[i - 1] == 0 for i in range(n))
    ]

    # top and bottom in homogeneous reading, left and right after rotation.
    def val(A, B):
        if any(e * f for e, f in zip(A, B)):
            return 0
        v = scale
        for i in range(n):
            j = (i + 1) % n
            if alt:
                v *= (x if i % 2 == 0 else y) ** A[i] * (y if i % 2 == 0 else x) ** B[i]
            else:
                v *= s ** (A[i] + B[i])
            l, r = (b, a) if alt and i % 2 else (a, b)
            v *= l ** (A[j] * B[i]) * r ** (B[j] * A[i])
        return v

    return [[val(A, B) for B in words] for A in words]


def rotation():
    # Independent test of orientation and redistribution of the half weights.
    # No integrability condition is needed for the raw rotation.
    for s, x, y, a, b in [(6, 4, 9, 2, 5), (10, 25, 4, 3, 1), (2, 1, 4, 1, 0)]:
        check(x * y == s * s, "gauge")
        for n, k in [(4, 6), (6, 4), (6, 6)]:
            p = matrix(n, s, x, y, a, b, False)
            q = matrix(k, s, x, y, a, b, True)
            check(
                tr(power(multiply(p, transpose(p)), k // 2)) == tr(power(q, n)),
                ("trace rotation", n, k, a, b),
            )
    print(
        "PASS exact  9 integer rectangular trace tests, including a forbidden diagonal"
    )


def dilog():
    # Pairs are coefficients of pi^2 and log(phi)^2.
    # Li2(-1/phi), Re Li2(phi) and the two end corrections.
    small = (-Q(1, 15), Q(1, 2))
    large = (Q(1, 6) - small[0], 1 - small[1])
    plus = (0, Q(1, 2))
    minus = (Q(1, 6), Q(1, 2))
    check(tuple(a - b for a, b in zip(plus, small)) == (Q(1, 15), 0), "positive end")
    check(tuple(a - b for a, b in zip(minus, large)) == (-Q(1, 15), 0), "nonreal end")
    check((2 * Q(1, 15) - 2 * Q(-1, 15)) / 2 == Q(2, 15), "cylinder gap")
    print("PASS exact  dilogarithm coefficient cancellation on both branches")


def filters():
    # W_i(p)=|1+u+u^2|^2=(1+2 cos(p-p_i))^2.
    # At a third root use 2 cos(p-p_i)=2 or -1, respectively.
    for mark, sector in product((0, 1, -1), repeat=2):
        x = 2 if mark == sector else -1
        check((1 + x) ** 2 == 9 * (mark == sector), "sector projection")
    for r, margin in ((Q(4, 15), Q(637, 675)), (Q(8, 5), Q(23, 75))):
        check(1 - r * (r + 1) / 6 == margin and margin > 0, "angular bound")
    for n in (3, 8, 21, 36):
        for r in (1, 2, 3, 4):
            w = [Q(j, n) ** r - Q(j - 1, n) ** r for j in range(1, n + 1)]
            check(min(w) > 0 and sum(w) == 1, "spectral weight normalization")
            check(
                all(sum(w[:j]) == Q(j, n) ** r for j in range(1, n + 1)), "cumulative"
            )
    print("PASS exact  filter values, angular margins, spectral-weight example")


# Numerical diagnostics
def filter_directions():
    # Check the center and inverse endpoint factors for the rotated filters
    # with nonhorizontal offsets. The second insertion is conjugated.
    for pstar in (0.0, 2 * pi / 3, -2 * pi / 3):
        for a, b in [(1, 0), (0, 1), (-1, 1), (-1, 0), (0, -1), (1, -1)]:
            for dp in (-0.02, 0, 0.03):
                lam = cmath.exp(-0.048 - 1j * pstar + 0.5j * dp)
                p = pstar + dp
                s, t = -3, 8
                u = cmath.exp(1j * (p * a - pstar * (a - b))) * lam**b
                bulk = cmath.exp(1j * (p * s - pstar * (s - t))) * lam**t
                val = (
                    bulk
                    * sum(u**j for j in range(3))
                    * sum(u ** (-j) for j in range(3))
                )
                raw = sum(
                    cmath.exp(
                        1j
                        * (p * (s + (j - i) * a) - pstar * (s - t + (j - i) * (a - b)))
                    )
                    * lam ** (t + (j - i) * b)
                    for i, j in product(range(3), repeat=2)
                )
                close(val, raw)
                close(bulk, cmath.exp(-0.048 * t + 1j * (s + t / 2) * dp))
    print("PASS float  center phases for all six bond orientations")


beta = pi / 6
c = sqrt(3) / 2


def theta(q, t):
    v = sin(pi * t / 5)
    for j in range(1, 34):
        w = q**j
        v *= 1 - 2 * w * cos(2 * pi * t / 5) + w * w
    return v


def height(T, x):
    return sum(atanh(c / cosh(x - j * T)) for j in range(-16, 17))


def tilted(q, k):
    u = 1.25
    p = lambda t: theta(q, t)
    F = p(2) / p(1)

    def r(t):
        return -p(t - 2) * p(t + 2) / (F * p(t) ** 2)

    s = F**2.5 * r(u)
    x = F**1.5 * (p(u - 2) / p(u)) ** 2
    y = F**1.5 * (p(u + 2) / p(u)) ** 2
    close(x * y, s * s)
    T = -5 * log(abs(q)) / 3
    return matrix(
        k, s, x, y, r(u + 2), r(u - 2), True, (exp(-height(T, 0)) / (1 - r(u))) ** k
    )


def solve_logs(q, k, phase, N=96):
    # Numerical periodic collocation of the alternating logarithm equation. Neither existence nor the
    # finite spectrum is assumed by the exact ring checks.
    T = -5 * log(abs(q)) / 3
    tiny = [exp(-k * height(T, T * j / N)) for j in range(N)]
    kernels = []
    for sign in (-1, 1):
        kernels.append(
            [
                sum(
                    cos(2 * pi * l * j / N)
                    / (2 * cosh((pi / 3) * 2 * pi * l / T) + sign)
                    for l in range(-N // 2, N // 2)
                )
                / N
                for j in range(N)
            ]
        )
    u, v = kernels
    z = [0j] * N
    for it in range(45):
        rhs = [
            cmath.log(1 + phase * x * cmath.exp(-y.conjugate()))
            for x, y in zip(tiny, z)
        ]
        new = [
            sum(u[i - j] * w.real + 1j * v[i - j] * w.imag for j, w in enumerate(rhs))
            for i in range(N)
        ]
        if max(abs(x - y) for x, y in zip(z, new)) < 2e-15:
            break
        z = new
    check(it < 44, "Fourier convergence")
    return new[0]


def spectra():
    # Independent checks of normality, the absolute normalization,
    # and the real and imaginary kernels against finite tensors.
    for q in (-0.075, 0.075, -0.045, 0.045):
        k = 6
        M = tilted(q, k)
        A = multiply(M, transpose(M))
        B = multiply(transpose(M), M)
        close(max(abs(x - y) for row, col in zip(A, B) for x, y in zip(row, col)), 0)
        phase = cmath.exp(2j * pi / 3)
        l0 = solve_logs(q, k, 1)
        l1 = solve_logs(q, k, phase) if q > 0 else None
        check(l0.real > 0 and abs(l0.imag) < 1e-13, "positive correction")
        if q > 0:
            check(l1.real < 0 and l1.imag > 0, "complex split")
        for n in (120, 121, 122):
            guess = cmath.exp(n * l0).real
            if q > 0:
                guess += 2 * (phase ** (n % 3) * cmath.exp(n * l1)).real
            exact = tr(power(M, n))
            close(exact, guess, 5e-9)
        print(
            "PASS float  q=%+.3f  log Perron %.10g  companion %s"
            % (q, l0.real, "%.9g%+.9gi" % (l1.real, l1.imag) if q > 0 else "absent")
        )


def green():
    def G(x, t, b):
        return 0.5 * log((cosh(x) + cos(t + b)) / (cosh(x) - cos(t - b)))

    for b in (-beta, beta):
        for x in (-2.1, 0.2, 1.7):
            close(G(x, 0, b), atanh(c / cosh(x)))
            dx = 1e-5
            close(
                (G(x, -pi / 2 + dx, b) - G(x, -pi / 2 - dx, b)) / (2 * dx),
                c / (cosh(x) + sin(b)),
                2e-9,
            )
    for T in (6.0, 10.0, 15.0, 20.0):
        m = exp(-T / 2)
        H = height(T, T / 2)
        close(H, min(height(T, T * i / 256) for i in range(257)))
        check(abs(H / m - 4 * c) < 10 * m * m, "midpoint Green asymptotic")
        for sign in (-1, 1):
            charges = [(j + 0.5, (-1) ** j * beta) for j in range(-5, 6)]
            if sign == 1:
                charges = [(j + 0.5, b) for j in range(-5, 6) for b in (-beta, beta)]
            target = 3 if sign == -1 else 6
            mass = sum(G(s * T, beta, b) for s, b in charges)
            check(
                isfinite(mass) and abs(mass / m - target) < 8 * m,
                ("physical Green asymptotic", mass / m, target),
            )
    print("PASS float  Green edge derivative, midpoint and physical asymptotics")


def critical_eigen(n, charge):
    # Compress the physical transfer to cyclic translation character
    # exp(2 pi i charge/3), keeping only compatible orbits.
    mask = (1 << n) - 1

    def rot(x):
        return ((x << 1) & mask) | (x >> (n - 1))

    visited = set()
    orbits = []
    z = ((1 + sqrt(5)) / 2) ** 5
    K = pi / 5 * sin(2 * pi / 5) ** 2 / sin(pi / 5) ** 3 * sqrt(3) / (2 * pi / 3)
    for x in range(1 << n):
        if x in visited or x & rot(x):
            continue
        orb = []
        y = x
        while y not in visited:
            orb.append(y)
            visited.add(y)
            y = rot(y)
        if len(orb) * charge % 3 == 0:
            orbits.append((x, orb, z ** (bin(x).count("1") / 2) / K ** (n / 2)))
    char = [cmath.exp(-2j * pi * charge * j / 3) for j in range(3)]
    A = []
    for x, orb, u in orbits:
        row = []
        for j0, (_, orbit, v) in enumerate(orbits):
            coeff = sum(
                char[j % 3] for j, y in enumerate(orbit) if not x & (y | rot(y))
            )
            if abs(coeff) > 1e-11:
                row.append((j0, coeff * u * v * sqrt(len(orb) / len(orbit))))
        A.append(row)
    # In this sector H^*=omega^(-charge) H. Remove the phase and
    # perform power iteration, including a residual test.
    phase = cmath.exp(-2j * pi * charge / 3)
    v = [complex(1 + cos(i)) for i in range(len(A))]
    for _ in range(300):
        w = [sum(val * v[j] for j, val in row) / phase for row in A]
        norm = sqrt(sum(abs(t) ** 2 for t in w))
        err = sqrt(sum(abs(x - y * norm) ** 2 for x, y in zip(w, v)))
        if err < 1e-12:
            break
        v = [t / norm for t in w]
    check(err < 1e-10, ("residual", n, charge, err))
    return n * log(norm) / c


def critical():
    previous = 1.0
    for n in (6, 12, 18):
        ground = critical_eigen(n, 0)
        charged = critical_eigen(n, 1)
        ratio = (ground - charged) / (2 * pi)
        check(
            ground > 0 > charged and abs(ratio - 2 / 15) < previous,
            ("critical ratio", n, ratio),
        )
        previous = abs(ratio - 2 / 15)
        print(
            "PASS float  n=%2d  normalized logs %+.9f %+.9f  ratio %.9f"
            % (n, ground, charged, ratio)
        )
    check(previous < 0.003, "finite example tolerance")


def quadrature():
    # Diagnostics only. Integral in (17) and the two kernel masses.
    def mid(f, lo, hi, n=40000):
        step = (hi - lo) / n
        return step * sum(f(lo + (j + 0.5) * step) for j in range(n))

    phi = (1 + sqrt(5)) / 2
    ell = log(phi)
    val = mid(lambda x: log(1 + exp(-x)), ell, 36) + ell**2 / 2
    check(abs(val - pi * pi / 15) < 2e-7, "dilog integral")
    for j, truth in ((2, 1), (1, 1 / 3)):

        def ratio(x):
            return (exp(j * x) - exp(-j * x)) / (exp(3 * x) - exp(-3 * x))

        check(abs(mid(ratio, -34, 34) * sqrt(3) / pi - truth) < 1e-9, "kernel integral")
    print(
        "FLOAT integral %.10f vs pi^2/15 %.10f, kernel masses 1 and 1/3"
        % (val, pi * pi / 15)
    )


def orbits(n):
    mask = (1 << n) - 1

    def rot(w):
        return ((w << 1) & mask) | (w >> (n - 1))

    used, ans = set(), []
    for w in range(1 << n):
        if w in used or (w & rot(w)):
            continue
        v, orb = w, []
        while v not in used:
            orb.append(v)
            used.add(v)
            v = rot(v)
        # For H(A,B), exclude A intersect R B. The forbidden mask
        # on the second argument is therefore A union R^{-1} A.
        ans.append((w, orb[-1] | w, bin(w).count("1"), orb))
    return ans


def spectral(n):
    # Character 1 and a nontrivial cubic character. Rayleigh iterations
    # use orthonormal cyclic orbit vectors; no dense full-row matrix.
    phi = (1 + sqrt(5)) / 2
    z = phi**5
    Kc = (
        (pi / 5)
        * (sin(2 * pi / 5) ** 2)
        / (sin(pi / 5) ** 3)
        / (2 * pi / (3 * sqrt(3)))
    )
    cube = complex(-0.5, sqrt(3) / 2)
    roots = (1, cube, cube.conjugate())
    basis = orbits(n)
    P, Qm = [], []
    for _, mask, k, a in basis:
        pos, twist = [], []
        for j, (_, _, l, b) in enumerate(basis):
            js = [r for r, bits in enumerate(b) if not (mask & bits)]
            if not js:
                continue
            weight = z ** ((k + l) / 2) * sqrt(len(a) / len(b)) * Kc ** (-n)
            pos.append((j, len(js) * weight))
            if len(b) % 3 == len(a) % 3 == 0:
                coeff = sum(roots[r % 3] for r in js)
                if abs(coeff) > 1.0e-12:
                    twist.append((j, coeff * weight))
        P.append(pos)
        Qm.append(twist)

    def top(A, tilt=0):
        weights = [exp(k * tilt / 2) for _, _, k, _ in basis]
        v = [1.0 / (1 + i) for i in range(len(A))]
        err = 1.0
        for _ in range(150):
            u = [x * w for x, w in zip(v, weights)]
            y = [w * sum(x * u[j] for j, x in row) for row, w in zip(A, weights)]
            mu = sum(a.conjugate() * b for a, b in zip(v, y))
            size = sqrt(sum(abs(b) ** 2 for b in y))
            err = sqrt(sum(abs(b - mu * a) ** 2 for a, b in zip(v, y)))
            if err < 5e-13:
                break
            v = [b / size for b in y]
        check(err < 1e-10, ("spectral residual", n, err))
        return size

    p, m = top(P), top(Qm)
    h = 0.002 * n ** (-6 / 5)
    susceptibility = n * (log(top(P, h)) + log(top(P, -h)) - 2 * log(p)) / 0.002**2
    amplitude = n * log(p)
    gap = n * log(p / m)
    check(0 < m < p and susceptibility > 0, "diagnostic signs")
    print("%4d  %11.8f  %11.8f  %11.8f" % (n, amplitude, gap, susceptibility))
    return amplitude, gap


def torus_diagnostic():
    def ch(z):
        def q(r):
            return cmath.exp(2j * pi * z * r)

        def theta(j):
            return sum(q((60 * l + j) ** 2 / 120) for l in range(-4, 5))

        eta = q(1 / 24)
        for k in range(1, 61):
            eta *= 1 - q(k)
        return [
            a * sum((-1) ** l * theta(j) for l, j in enumerate(row)) / eta
            for a, row in zip((1, 1, sqrt(2), sqrt(2)), NUMERATORS)
        ]

    def value(z):
        return sum(abs(a) ** 2 for a in ch(z))

    z0 = 0.5 + sqrt(3) * 0.5j
    for z in (z0, 0.27 + 0.79j, 0.04 + 1.51j):
        check(abs(value(-1 / z) - value(z)) < 1e-10, "S diagnostic")
        check(abs(value(1 + z) - value(z)) < 1e-10, "T diagnostic")
    g, kappa = pi / 5, 2 * pi / 3
    phi = (1 + sqrt(5)) / 2

    def ratio(delta):
        # Full row with the branch removable at t=1. Both diagonals
        # are allowed in this computation if their coefficient is nonzero.
        t = 1 + delta
        b = (pi / 3) / g if not delta else sin(pi * delta / 3) / sin(g * delta)
        pref = b * sin(g * t) ** 2 / (phi * sin(pi * t / 3) * sin(g * (t + 1)))
        ad = -sqrt(phi) * sin(g * (t - 2)) / sin(g * t)
        bc = phi * sin(g * (t + 2)) / sin(g * t)
        pa = sin(g * (t + 1)) / sin(g * t)
        pb = phi * sin(g * (t - 1)) / sin(g * t)
        return pref, ad * bc, pb / (bc * bc), pa / (ad * ad)

    def trace(n, delta, shear=0):
        obs = orbits(n)
        w = [b for item in obs for b in item[3]]

        def rot(b):
            return ((b << 1) & ((1 << n) - 1)) | (b >> (n - 1))

        pops = {x: bin(x).count("1") for x in w}
        pref, p, a, b = ratio(delta)
        row = []
        for x in w:
            col = []
            for j, y in enumerate(w):
                if x & y:
                    continue
                v = pref**n * p ** (pops[x] + pops[y])
                v *= a ** pops[x & rot(y)] * b ** pops[y & rot(x)]
                if v:
                    col.append((j, v))
            row.append(col)
        val = 0.0
        for rep, _, _, orbit in obs:
            ind = w.index(rep)
            tgt = w.index(orbit[shear % len(orbit)])
            v = [float(j == tgt) for j in range(len(w))]
            for _ in range(n):
                v = [sum(y * v[j] for j, y in col) for col in row]
            val += len(orbit) * v[ind]
        return val

    approx = []
    for n in (3, 6, 9, 12):
        approx.append(trace(n, 0))
    print(
        "FLOAT rhombic Z/K^(n^2) at n=3,6,9,12:", " ".join("%.8f" % x for x in approx)
    )
    print("      character sum %.8f" % value(z0))
    check(abs(approx[-1] - value(z0)) < 0.04, "torus diagnostic")
    # Vary all rows. At the origin the first derivative is n times the
    # single-row log derivative. Test (58) at a nonsymmetric aspect by
    # adding a 1/3 horizontal shear at n=9.
    eps = 1.0e-4

    def tilted(delta):
        return value(z0 * cmath.exp(1j * kappa * delta))

    shape = (log(tilted(eps)) - log(tilted(-eps))) / (2 * eps)
    check(abs(shape) < 1e-6, "sixfold shape stationarity")

    def sheared(delta):
        return value(1 / 3 + z0 * cmath.exp(1j * kappa * delta))

    response = (log(sheared(eps)) - log(sheared(-eps))) / (2 * eps)
    estimate = (log(trace(9, eps, 3)) - log(trace(9, -eps, 3))) / (2 * eps)
    check(abs(estimate - response) < 0.025, "shear response diagnostic")
    print(
        "FLOAT shape derivative, 1/3 shear: n=9 %.8f vs character %.8f"
        % (estimate, response)
    )


def chiral(n):
    """Rayleigh iteration in sector (62), using only cyclic row orbits."""
    eps = 1 if n % 3 == 1 else -1
    omega = cmath.exp(-2j * pi * eps / 3)
    # rotation character = exp(2 pi i k/n)
    check((2 - 2 * eps * n) % 3 == 0, "character integer")
    k = ((2 - 2 * eps * n) // 3) % n
    phi = (1 + sqrt(5)) / 2
    K = pi / 5 * sin(2 * pi / 5) ** 2 / sin(pi / 5) ** 3 / (2 * pi / (3 * sqrt(3)))
    basis = [t for t in orbits(n) if (len(t[3]) * k) % n == 0]
    phases = [cmath.exp(-2j * pi * k * r / n) for r in range(n)]
    A = []
    for _, mask, j, orb in basis:
        row = []
        for col, (_, _, l, bs) in enumerate(basis):
            coeff = sum(phases[b] for b, bits in enumerate(bs) if not (mask & bits))
            if abs(coeff) > 1e-10:
                row.append(
                    (
                        col,
                        coeff
                        * sqrt(len(orb) / len(bs))
                        * phi ** (2.5 * (j + l))
                        / K**n,
                    )
                )
        A.append(row)
    v = [1 / (1 + i) for i in range(len(A))]
    for _ in range(350):
        w = [sum(t * v[j] for j, t in row) for row in A]
        z = sum(a.conjugate() * b for a, b in zip(v, w))
        norm = sqrt(sum(abs(a) ** 2 for a in w))
        error = sqrt(sum(abs(a - b * z) ** 2 for a, b in zip(w, v)))
        if error < 1e-11:
            break
        v = [y / norm for y in w]
    check(error < 1e-10, ("chiral residual", n, error))
    arg = n * cmath.phase(z / omega)
    check(abs(arg - 2 * pi / 3) < 1.0e-7, ("chiral phase", n, arg))
    dimension = Q(1, 15) - n * log(abs(z)) / (pi * sqrt(3))
    print(
        "FLOAT twisted n=%2d   n arg(lambda/omega)=%.9f   x=%.8f" % (n, arg, dimension)
    )
    return dimension


def contour_diagnostic():
    """Contour integral (27) in the four eigenlines at n=3. Logs are
    continued from conjugate central values along the vertical segments.
    This independently tests (45) for these segments to numerical tolerance.
    """
    phi = (1 + sqrt(5)) / 2
    activity = phi**5
    cube = complex(-0.5, sqrt(3) / 2)
    theta = pi / 5
    kappa = 2 * pi / 3
    alpha = pi / 3

    def rr(t):
        return (
            -cmath.sin(theta * (t - 2))
            * cmath.sin(theta * (t + 2))
            / (phi * cmath.sin(theta * t) ** 2)
        )

    def fn(x, sector):
        t = 1.25 + 1j * x / kappa
        r = rr(t)
        if abs(sector) == 1:
            lam = (
                1 + activity + sector * sqrt((1 - activity) ** 2 + 12 * activity)
            ) / 2
            return (1 + (lam - 1) * r) / (r - 1) ** 3
        a, b = rr(t + 2), rr(t - 2)
        w = cube if sector == 2 else cube.conjugate()
        return activity * r * r * (b * w + a * w.conjugate()) / (r - 1) ** 3

    def dilog(z):
        if abs(z) > 1:
            return -pi * pi / 6 - cmath.log(-z) ** 2 / 2 - dilog(1 / z)
        acc = 0j
        term = z
        for j in range(1, 40001):
            acc += term / (j * j)
            if abs(term) / (j * j) < 1.0e-17:
                break
            term *= z
        return acc

    def test(x, sector, steps):
        vals = [
            fn(x + 1j * j * alpha / steps, sector) for j in range(-steps, steps + 1)
        ]
        v = vals[steps]
        L = [0j] * len(vals)
        L[steps] = cmath.log(v)
        for sign in (1, -1):
            for j in range(1, steps + 1):
                t = steps + sign * j
                inc = cmath.log(vals[t] / vals[t - sign])
                check(abs(inc.imag) < 0.5, "contour mesh")
                L[t] = L[t - sign] + inc
        T = [z.conjugate() for z in reversed(L)]
        b = L[steps] * T[0] + T[steps] * L[0]
        for j in range(steps):
            i = j + steps
            b += (L[j] + L[j + 1]) * (T[i + 1] - T[i]) / 2
            b += (T[j] + T[j + 1]) * (L[i + 1] - L[i]) / 2
        b -= 2 * (dilog(-v) + L[steps] * cmath.log(1 + v)).real
        # Compare to (27) evaluated at common end -1/phi or phi.
        normalized = b / (pi * pi)
        target = 0.2 if sector == 1 else -2.2
        delta = normalized - target
        return abs(delta - 4 * round(delta.real / 4))

    worst = 0
    for x, sector in product((0.2, 0.69, 1.7, 3.4), (1, -1, 2, -2)):
        worst = max(worst, test(x, sector, 2400))
    print(
        "FLOAT width-3 vertical contour, 16 checks mod 4 pi^2, worst error/pi^2 %.3g"
        % worst
    )
    check(worst < 1.0e-5, "vertical contour diagnostic")


def physical_diagnostic():
    print("FLOAT physical transfers, cubic-sector candidate and scaled susceptibility")
    print("   n   n log(PF)    n log(PF/Q)   B_n''(0)")
    sample = [spectral(n) for n in (3, 6, 9, 12, 15, 18)]
    truth = pi * sqrt(3) / 15
    check(abs(sample[-1][0] - truth) < 0.01, "amplitude diagnostic")
    print("Target amplitude %.8f. Cubic log gap limit %.8f." % (truth, 2 * truth))


def twisted_diagnostic():
    # The two residue classes have large finite-size corrections of
    # opposite signs. Check the direction of the finite sequences only.
    ds = {n: chiral(n) for n in (10, 11, 13, 14, 16, 17, 19, 20)}
    for start in (10, 11):
        errors = [abs(ds[start + 3 * i] - 2 / 3) for i in range(4)]
        check(all(b < a for a, b in zip(errors, errors[1:])), "twisted finite trend")


def main():
    print("Exact arithmetic and finite tensor tests")
    check_theta()
    contours()
    local_algebra()
    for prime, root_of_unity in ((65521, 10341), (100019, 18514)):
        modular_tests(prime, root_of_unity)
    reflection_checks()
    strip_checks()
    modular_characters()
    exact()
    rotation()
    dilog()
    filters()
    print("Numerical diagnostics")
    quadrature()
    contour_diagnostic()
    physical_diagnostic()
    torus_diagnostic()
    twisted_diagnostic()
    green()
    spectra()
    critical()
    filter_directions()
    print("PASS  All finite checks completed. The limits require analytic proofs.")


if __name__ == "__main__":
    main()
