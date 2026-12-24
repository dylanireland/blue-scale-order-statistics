"""Second program for the paper "The best linear unbiased estimator of a scale parameter can be negative".

Python 3.8 or later, no other packages.  Usage: python3 second_check.py
It shares no code with verify.py and finds the moments in other ways:
  laws with finitely many values: lists of samples and the covariance matrix of the order statistics (Lloyd's formula);
  mixtures of exponential laws: the integrals of products of powers of S = 1 - F, term by term;
  mixtures of uniform laws: piecewise polynomials.
The linear systems are solved with integers (fraction free elimination). Parts marked "floating point" are numerical.
"""
import json
import os
import random
from fractions import Fraction as Q
from itertools import product
from math import comb, erfc, factorial, gcd, log, sqrt

HERE = os.path.dirname(os.path.abspath(__file__))
with open(os.path.join(HERE, "examples.json")) as handle:
    EX = json.load(handle)


def exact_solution(matrix, rhs):
    """Fraction free elimination on integers, then back substitution."""
    rows = []
    for r, b in zip(matrix, rhs):
        m = 1
        for x in list(r) + [b]:
            d = Q(x).denominator
            m = m * d // gcd(m, d)
        rows.append([int(Q(x) * m) for x in list(r) + [b]])
    n, last = len(rows), 1
    for k in range(n):
        swap = next(r for r in range(k, n) if rows[r][k])
        rows[k], rows[swap] = rows[swap], rows[k]
        for i in range(k + 1, n):
            for j in range(k + 1, n + 1):
                rows[i][j] = (rows[i][j] * rows[k][k] - rows[i][k] * rows[k][j]) // last
            rows[i][k] = 0
        last = rows[k][k]
    out = [Q(0)] * n
    for k in reversed(range(n)):
        out[k] = (Q(rows[k][n]) - sum(rows[k][j] * out[j] for j in range(k + 1, n))) / rows[k][k]
    return out


def normalized(second, mean):
    c = exact_solution(second, mean)
    g = sum(x * y for x, y in zip(c, mean))
    assert 0 < g < 1
    return [x / g for x in c]


def rounded(text, value):
    digits = len(text.partition(".")[2])
    return abs(Q(text) - value) * 2 * 10 ** digits <= 1


# ---- Lloyd's formula: least variance of a'X with sum a = 0 and a'm = 1, for lists of samples
def lloyd(samples, N):
    total = sum(p for p, _ in samples)
    assert total == 1
    m = [sum(p * s[i] for p, s in samples) for i in range(N)]
    cov = [[sum(p * s[i] * s[j] for p, s in samples) - m[i] * m[j] for j in range(N)] for i in range(N)]
    big = [cov[i] + [Q(1), m[i]] for i in range(N)] + [[Q(1)] * N + [Q(0), Q(0)], m + [Q(0), Q(0)]]
    return exact_solution(big, [Q(0)] * (N + 1) + [Q(1)])[:N]


def grouped(values, probs, N):
    def rec(a, left):
        if a == len(values) - 1:
            yield probs[a] ** left / factorial(left), [values[a]] * left
            return
        for e in range(left + 1):
            for p, s in rec(a + 1, left - e):
                yield p * probs[a] ** e / factorial(e), [values[a]] * e + s
    return [(p * factorial(N), s) for p, s in rec(0, N)]


for ex in EX["discrete"]:
    N, values, probs = ex["N"], [Q(t) for t in ex["values"]], [Q(t) for t in ex["probabilities"]]
    if len(values) ** N < 10000:
        listing = {}
        for s in product(range(len(values)), repeat=N):
            p = Q(1)
            for a in s:
                p *= probs[a]
            key = tuple(sorted(values[a] for a in s))
            listing[key] = listing.get(key, 0) + p
        samples = [(p, list(s)) for s, p in listing.items()]
    else:
        samples = grouped(values, probs, N)
    a = lloyd(samples, N)
    w = [sum(a[i + 1:]) for i in range(N - 1)]
    assert sum(a) == 0
    assert [i + 1 for i in range(N - 1) if w[i] < 0] == ex["negative"]
    P = sum(p for p, s in samples if sum(x * y for x, y in zip(a, s)) < 0)
    if "exact_probability" in ex:
        assert P == Q(ex["exact_probability"])
    if "probability" in ex:
        assert rounded(ex["probability"], P)
    if "weights" in ex:
        assert all(rounded(t, x) for t, x in zip(ex["weights"], w))
    line = "values %s, N = %d: Lloyd's formula gives negative weights at %s, P(L<0) = %.6g" % (", ".join(ex["values"]), N, ex["negative"], P)
    if P > Q(1, 10):
        random.seed(174)
        cum = [float(sum(probs[:i + 1])) for i in range(len(probs))]
        fw = [float(x) for x in w]
        runs, hits = 20000, 0
        for _ in range(runs):
            s = sorted(values[next(i for i, c in enumerate(cum) if u <= c or i == len(cum) - 1)] for u in (random.random() for _ in range(N)))
            hits += sum(fw[i] * (s[i + 1] - s[i]) for i in range(N - 1)) < 0
        assert abs(hits / runs - float(P)) < 5 * sqrt(0.25 / runs)
        line += ", simulation %.3f" % (hits / runs)
    print(line)


# ---- mixtures of exponential laws: S^k is a sum of exponential functions, int int_{x<y} e^{-rx} e^{-sy} = 1/(s(r+s))
def by_integrals(N, parts):
    powers = [{Q(0): Q(1)}]
    for _ in range(N):
        new = {}
        for r, c in powers[-1].items():
            for w, mean in parts:
                key = r + 1 / mean
                new[key] = new.get(key, 0) + c * w
        powers.append(new)
    one = [None] + [sum(c / r for r, c in powers[k].items()) for k in range(1, N + 1)]
    two = {}
    for a in range(N):
        for b in range(1, N + 1 - a):
            two[a, b] = sum(c * d / (s * (r + s)) for r, c in powers[a].items() for s, d in powers[b].items())
    mean = [comb(N, i) * sum((-1) ** h * comb(i, h) * one[N - i + h] for h in range(i + 1)) for i in range(1, N)]
    second = [[Q(0)] * (N - 1) for _ in range(N - 1)]
    for i in range(1, N):
        second[i - 1][i - 1] = 2 * comb(N, i) * sum((-1) ** h * comb(i, h) * two[h, N - i] for h in range(i + 1))
        for j in range(i + 1, N):
            t = Q(0)
            for h in range(i + 1):
                for g in range(j - i + 1):
                    t += (-1) ** (h + g) * comb(i, h) * comb(j - i, g) * two[h + j - i - g, N - j + g]
            t *= factorial(N) // (factorial(i) * factorial(j - i) * factorial(N - j))
            second[i - 1][j - 1] = second[j - 1][i - 1] = t
    return mean, second


for ex in EX["exponential"]:
    N, parts = ex["N"], [(Q(a), Q(b)) for a, b in ex["components"]]
    parts.append((1 - sum(a for a, _ in parts), Q(1)))
    if N > 8:
        continue
    w = normalized(*by_integrals(N, parts)[::-1])
    assert [i + 1 for i in range(N - 1) if w[i] < 0] == ex["negative"]
    if "weights" in ex:
        assert all(rounded(t, x) for t, x in zip(ex["weights"], w))
    print("N = %d, %d exponential laws: integrals give negative weights at %s" % (N, len(parts), ex["negative"]))
count = 0
for eps, row in EX["table"].items():
    for N, T in row.items():
        if int(N) <= 8:
            for t in (T - 1, T):
                w = normalized(*by_integrals(int(N), [(1 - Q(eps), Q(1)), (Q(eps), Q(t))])[::-1])
                assert (min(w) < 0) == (t == T)
                count += 1
print("table: %d laws confirmed by integrals" % count)


# ---- mixtures of uniform laws on [-r, r]: F is linear between the breakpoints
def uniform_mixture(N, parts):
    points = sorted({r for _, r in parts} | {-r for _, r in parts})
    power_int = lambda k, lo, hi: (hi ** (k + 1) - lo ** (k + 1)) / (k + 1)

    def beta(a, b, lo, hi):
        return sum((-1) ** h * comb(b, h) * power_int(a + h, lo, hi) for h in range(b + 1))

    mean = [Q(0)] * (N - 1)
    second = [[Q(0)] * (N - 1) for _ in range(N - 1)]
    before = [Q(0)] * (N + 1)          # int F^k up to the left end of the interval
    f0 = Q(0)
    for u, v in zip(points, points[1:]):
        slope = sum(w / (2 * r) for w, r in parts if r >= max(abs(u), abs(v)))
        f1 = f0 + slope * (v - u)
        const = [before[k] - f0 ** (k + 1) / (slope * (k + 1)) for k in range(N + 1)]
        for i in range(1, N):
            mean[i - 1] += comb(N, i) * beta(i, N - i, f0, f1) / slope
            for j in range(i, N):
                t = Q(0)
                for h in range(j - i + 1):
                    k = i + h
                    t += (-1) ** h * comb(j - i, h) * (const[k] * beta(j - i - h, N - j, f0, f1) + beta(j + 1, N - j, f0, f1) / (slope * (k + 1)))
                ways = 2 * comb(N, i) if i == j else factorial(N) // (factorial(i) * factorial(j - i) * factorial(N - j))
                second[i - 1][j - 1] += ways * t / slope
        for k in range(N + 1):
            before[k] += power_int(k, f0, f1) / slope
        f0 = f1
    assert f0 == 1
    for i in range(N - 1):
        for j in range(i):
            second[i][j] = second[j][i]
    return mean, second


mean, second = uniform_mixture(5, [(Q(1), Q(1))])
assert mean == [Q(1, 3)] * 4 and second[0][0] == Q(4 * 2, 42) and second[0][3] == Q(4, 42)
for ex in EX["uniform"]:
    N, L, n, ratio = ex["N"], Q(ex["Lambda"]), ex["n"], ex["ratio"]
    parts = [(L / n / Q(ratio) ** j, Q(ratio) ** j) for j in range(1, n + 1)]
    parts.append((1 - sum(a for a, _ in parts), Q(1)))
    w = normalized(*uniform_mixture(N, parts)[::-1])
    assert w == w[::-1]
    assert [i + 1 for i in range(N - 1) if w[i] < 0] == ex["negative"]
    print("N = %d, %d uniform laws on intervals [-r,r]: negative weights at %s" % (N, n + 1, ex["negative"]))


# ---- part (c) of Theorem 1: base law with P(Y = 0) = 1 - 1/N, P(Y = 1) = 1/N
def staircase(N, steps):
    before = [Q(0)] * (2 * N)
    mean = [Q(0)] * (N - 1)
    second = [[Q(0)] * (N - 1) for _ in range(N - 1)]
    for length, f in steps:
        for i in range(1, N):
            mean[i - 1] += comb(N, i) * length * f ** i * (1 - f) ** (N - i)
            second[i - 1][i - 1] += comb(N, i) * length * (1 - f) ** (N - i) * (2 * before[i] + length * f ** i)
            for j in range(i + 1, N):
                t = sum((-1) ** h * comb(j - i, h) * f ** (j - i - h) * before[i + h] for h in range(j - i + 1))
                t *= length * (1 - f) ** (N - j) * (factorial(N) // (factorial(i) * factorial(j - i) * factorial(N - j)))
                second[i - 1][j - 1] += t
        for k in range(2 * N):
            before[k] += length * f ** k
    for i in range(N - 1):
        for j in range(i):
            second[i][j] = second[j][i]
    return mean, second


for ex in EX["two_values"]:
    N, L, n, ratio = ex["N"], Q(ex["Lambda"]), ex["n"], ex["ratio"]
    p = [L / n / Q(ratio) ** j for j in range(1, n + 1)]
    f = 1 - Q(1, N)
    steps = [(Q(1), f)]
    f += Q(1, N) * (1 - sum(p))
    x = Q(1)
    for j in range(1, n + 1):
        steps.append((Q(ratio) ** j - x, f))
        x = Q(ratio) ** j
        f += p[j - 1] / N
    assert f == 1
    w = normalized(*staircase(N, steps)[::-1])
    P = (1 - sum(p)) ** N * (1 - Q(1, N)) ** (N - 1)
    assert w[-1] < 0 and P * 2718 > 1000
    print("N = %d, law with %d values: last weight negative, P(L<0) >= %.5f" % (N, n + 2, P))

# ---- three observations, floating point: the integrals A, B, C, D of the mixture of a uniform and a cut Pareto law
q, p, top = 0.98, 0.02, 12
grid = [i / 3000 for i in range(3000)] + [10 ** (top * i / 24000) for i in range(24001)]
A = B = C = D = g1 = g2 = 0.0
for u, v in zip(grid, grid[1:]):
    x, h = (u + v) / 2, v - u
    s = 1 - q * x if x < 1 else p / x
    f = 1 - s
    m1, m2 = g1 + h * f / 2, g2 + h * f * f / 2
    A, B, C, D = A + h * f * s * s, B + h * f * f * s, C + h * s * s * m1, D + h * s * (f * m1 - m2)
    g1, g2 = g1 + h * f, g2 + h * f * f
b = {k: float(t) for k, t in EX["three_observations"].items()}
assert A > b["A"] - 1e-5 and B < b["B"] + 1e-5 and C < b["C"] + 1e-5 and D > b["D"] - 1e-5 and D * A > 1.1 * C * B
print("three observations, floating point: A = %.5f, B = %.5f, C = %.5f, D = %.5f, DA/(CB) = %.3f" % (A, B, C, D, D * A / (C * B)))

# ---- contaminated normal law, floating point: (1-eps) N(0,1) + eps N(0,tau^2)
for ex in EX["normal"]:
    N, eps, tau = ex["N"], ex["eps"], ex["tau"]
    R, unit = 700, 2 ** 60
    top = log(9 * tau + sqrt(81 * tau * tau + 1))
    step = 2 * top / (R - 1)
    before = [0] * (N + 1)
    mean = [0] * (N - 1)
    second = [[0] * (N - 1) for _ in range(N - 1)]
    for a in range(R):
        t = -top + a * step
        ex_, ey_ = 2.718281828459045 ** t, 2.718281828459045 ** -t
        x, width = (ex_ - ey_) / 2, int(step * (ex_ + ey_) / 2 * unit)
        f = int(((1 - eps) * erfc(-x / sqrt(2)) + eps * erfc(-x / tau / sqrt(2))) / 2 * unit)
        fp, sp = [1], [1]
        for _ in range(N):
            fp.append(fp[-1] * f)
            sp.append(sp[-1] * (unit - f))
        for k in range(N + 1):
            before[k] += width * fp[k]
        for i in range(1, N):
            mean[i - 1] += width * fp[i] * sp[N - i]
            for j in range(i, N):
                t2 = 0
                for h in range(j - i + 1):
                    t2 += (-1) ** h * comb(j - i, h) * fp[j - i - h] * (2 * before[i + h] - width * fp[i + h])
                second[i - 1][j - 1] += width * t2 * sp[N - j]
    mu = [comb(N, i + 1) * mean[i] / unit ** (N + 1) for i in range(N - 1)]
    mat = [[0.0] * (N - 1) for _ in range(N - 1)]
    for i in range(1, N):
        for j in range(i, N):
            ways = comb(N, i) if i == j else factorial(N) // (factorial(i) * factorial(j - i) * factorial(N - j)) / 2
            mat[i - 1][j - 1] = mat[j - 1][i - 1] = ways * (second[i - 1][j - 1] / unit ** (N + 2))
    a = [mat[i] + [mu[i]] for i in range(N - 1)]
    for k in range(N - 1):
        for i in range(k + 1, N - 1):
            f = a[i][k] / a[k][k]
            a[i] = [y - f * z for y, z in zip(a[i], a[k])]
    c = [0.0] * (N - 1)
    for k in reversed(range(N - 1)):
        c[k] = (a[k][-1] - sum(a[k][j] * c[j] for j in range(k + 1, N - 1))) / a[k][k]
    g = sum(y * z for y, z in zip(c, mu))
    w = [y / g for y in c]
    assert [i + 1 for i in range(N - 1) if w[i] < 0] == ex["negative"]
    assert abs(w[1] - ex["second_weight"]) < 2e-4
    print("contaminated normal law, N = %d, floating point: negative weights at %s, second weight %.4f" % (N, ex["negative"], w[1]))
print("CONFIRMED")
