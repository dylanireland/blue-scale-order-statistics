"""Checks for the paper "The best linear unbiased estimator of a scale parameter can be negative".

Python 3.8 or later, no other packages.  Usage: python3 verify.py
The laws and the numbers that are printed in the paper are in examples.json.

For a sample of size N from a law with finite variance let Z_1, ..., Z_(N-1) be the spacings, mu their means and
E = (E Z_i Z_j).  The weights of the BLUE of the scale parameter are a positive multiple of c = E^{-1} mu.
This program finds mu and E as follows.
  Laws with finitely many values: a spacing is the sum of the gaps between neighboring values that it covers.
  Mixtures of exponential laws: the observations are lives. Without memory, the time to the next death is an
  exponential variable whose rate is the sum of the rates of the lives that are left.
All decisions about signs use fractions, except where the word "decimals" appears (80 digits).
"""
import json
import os
import sys
from decimal import Decimal, getcontext
from fractions import Fraction as F
from math import comb, factorial

getcontext().prec = 80
DATA = json.load(open(os.path.join(os.path.dirname(os.path.abspath(__file__)), "examples.json")))


def check(ok, text):
    if not ok:
        print("ERROR:", text)
        sys.exit(1)


def solve(matrix, rhs):
    """Gauss elimination with pivots, for fractions and for decimals."""
    n = len(rhs)
    a = [list(matrix[i]) + [rhs[i]] for i in range(n)]
    for k in range(n):
        p = max(range(k, n), key=lambda r: abs(a[r][k]))
        a[k], a[p] = a[p], a[k]
        for r in range(k + 1, n):
            f = a[r][k] / a[k][k]
            if f:
                a[r] = [x - f * y for x, y in zip(a[r], a[k])]
    x = [None] * n
    for k in reversed(range(n)):
        x[k] = (a[k][n] - sum(a[k][j] * x[j] for j in range(k + 1, n))) / a[k][k]
    return x


def weights(mu, second):
    """Weights of the BLUE, scaled such that the estimator has mean 1 for theta_2 = 1, and its variance."""
    c = solve(second, mu)
    g = sum(x * y for x, y in zip(c, mu))
    check(0 < g < 1, "mu'c is not between 0 and 1")
    return [x / g for x in c], (1 - g) / g


def discrete_moments(values, probs, N):
    k = len(values) - 1
    gap = [values[i + 1] - values[i] for i in range(k)]
    low = [sum(probs[:i + 1]) for i in range(k)]
    check(sum(probs) == 1, "probabilities")
    mu = [sum(comb(N, i) * gap[a] * low[a] ** i * (1 - low[a]) ** (N - i) for a in range(k)) for i in range(1, N)]
    second = [[F(0)] * (N - 1) for _ in range(N - 1)]
    for i in range(1, N):
        for j in range(i, N):
            ways = comb(N, j) * comb(j, i)
            t = F(0)
            for a in range(k):
                if i == j:
                    t += gap[a] ** 2 * low[a] ** i * (1 - low[a]) ** (N - i)
                for b in range(a + 1, k):
                    t += (1 + (i == j)) * gap[a] * gap[b] * low[a] ** i * (low[b] - low[a]) ** (j - i) * (1 - low[b]) ** (N - j)
            second[i - 1][j - 1] = second[j - 1][i - 1] = ways * t
    return mu, second


def discrete_negative(values, probs, N, w):
    """P(L < 0), by going through the numbers of observations with each value."""
    total = F(0)
    last = len(values) - 1

    def go(a, left, pr, below, value):
        nonlocal total
        if a == last:
            if value < 0:
                total += pr * probs[a] ** left / factorial(left)
            return
        for e in range(left + 1):
            b = below + e
            step = w[b - 1] * (values[a + 1] - values[a]) if 1 <= b <= N - 1 else 0
            go(a + 1, left - e, pr * probs[a] ** e / factorial(e), b, value + step)

    go(0, N, F(factorial(N)), 0, F(0))
    return total


def mixture_moments(N, comps, num):
    """comps: list of (weight, mean) of exponential laws. The state is the number of living members of each component."""
    m = len(comps)
    weight = [num(a) for a, _ in comps]
    rate = [1 / num(b) for _, b in comps]
    layer = {}

    def fill(a, left, state, pr):
        if a == m - 1:
            layer[tuple(state + [left])] = pr * weight[a] ** left / factorial(left)
            return
        for e in range(left + 1):
            fill(a + 1, left - e, state + [e], pr * weight[a] ** e / factorial(e))

    fill(0, N, [], num(factorial(N)))
    total = {}

    def rho(s):
        if s not in total:
            total[s] = sum(e * r for e, r in zip(s, rate))
        return total[s]

    def step(old):
        new = {}
        for s, pr in old.items():
            for a in range(m):
                if s[a]:
                    t = s[:a] + (s[a] - 1,) + s[a + 1:]
                    new[t] = new.get(t, 0) + pr * s[a] * rate[a] / rho(s)
        return new

    mu = []
    second = [[None] * (N - 1) for _ in range(N - 1)]
    for i in range(N - 1):
        layer = step(layer)
        mu.append(sum(pr / rho(s) for s, pr in layer.items()))
        second[i][i] = sum(2 * pr / rho(s) ** 2 for s, pr in layer.items())
        now = {s: pr / rho(s) for s, pr in layer.items()}
        for j in range(i + 1, N - 1):
            now = step(now)
            second[i][j] = second[j][i] = sum(pr / rho(s) for s, pr in now.items())
    return mu, second


def mixture_negative(N, comps, w):
    """P(L < 0) in floating point. Given the order of the deaths the spacings are independent exponential variables."""
    m = len(comps)
    rate = [1 / float(b) for _, b in comps]
    w = [float(x) for x in w]
    neg = [i for i in range(N - 1) if w[i] < 0]
    total = 0.0

    def go(state, pr, means):
        nonlocal total
        if len(means) == N - 1:
            for i in neg:
                x = -means[i]
                t = pr
                for j, y in enumerate(means):
                    if j != i:
                        t *= x / (x + y)
                total += t
            return
        r = sum(e * q for e, q in zip(state, rate))
        for a in range(m):
            if state[a]:
                new = state[:a] + (state[a] - 1,) + state[a + 1:]
                go(new, pr * state[a] * rate[a] / r, means + [w[len(means)] / sum(e * q for e, q in zip(new, rate))])

    def fill(a, left, state, pr):
        if a == m - 1:
            go(tuple(state + [left]), pr * float(comps[a][0]) ** left / factorial(left), [])
            return
        for e in range(left + 1):
            fill(a + 1, left - e, state + [e], pr * float(comps[a][0]) ** e / factorial(e))

    fill(0, N, [], float(factorial(N)))
    return total


def ln10():
    """Two fractions that enclose ln 10 = 6 artanh(1/3) + 2 artanh(1/9)."""
    lo = hi = F(0)
    for factor, x in ((6, F(1, 3)), (2, F(1, 9))):
        s = sum(x ** (2 * k + 1) / (2 * k + 1) for k in range(20))
        lo += factor * s
        hi += factor * (s + x ** 41 / (41 * (1 - x * x)))
    return lo, hi


def same(printed, exact, text):
    """The printed decimal number is the exact one, rounded."""
    d = len(printed.split(".")[1]) if "." in printed else 0
    check(abs(F(printed) - F(exact)) <= F(1, 2 * 10 ** d), "%s: printed %s, exact %.8g" % (text, printed, float(exact)))


# 1. Known cases.
mu, second = mixture_moments(6, [(F(1), F(1))], F)
w, var = weights(mu, second)
check([x / w[-1] for x in w] == [5, 4, 3, 2, 1] and var == F(1, 5), "exponential law")
mu, second = discrete_moments([0, 3, 4], [F(1, 15), F(1, 15), F(13, 15)], 3)
check(mu == [F(926, 1125), F(94, 1125)] and second == [[F(3116, 1125), F(26, 375)], [F(26, 375), F(256, 1125)]], "Example 4.1 of Balakrishnan and Papadatos")
check(min(weights(mu, second)[0]) > 0, "Example 4.1 of Balakrishnan and Papadatos")
print("known cases: exponential law, example of Balakrishnan and Papadatos")

# 2. Three observations: X is uniform on [0,1] with probability q, otherwise min(1/U, 10^12).
q, p = F(49, 50), F(1, 50)
lo, hi = (12 * x for x in ln10())
A = q / 2 - 2 * q ** 2 / 3 + q ** 3 / 4
B = q ** 2 / 3 - q ** 3 / 4 + p * hi
C = q / 2 * (F(1, 3) - q / 2 + q ** 2 / 5) + p ** 2 * hi
D = p * lo * (q / 2 - q ** 2 / 3) - p ** 2 * q / 2 + q * p ** 2 * (lo ** 2 / 2 - lo + F(99, 100))
for name, x in zip("ABCD", (A, B, C, D)):
    same(DATA["three_observations"][name], x, "bound " + name)
check(D * A > C * B, "three observations")
print("three observations: A >= %.5f, B <= %.5f, C <= %.5f, D >= %.5f, DA/(CB) >= %.4f" % (A, B, C, D, D * A / (C * B)))

# 3. Laws with finitely many values.
for e in DATA["discrete"]:
    N, values, probs = e["N"], [F(x) for x in e["values"]], [F(x) for x in e["probabilities"]]
    mu, second = discrete_moments(values, probs, N)
    w, var = weights(mu, second)
    neg = [i + 1 for i in range(N - 1) if w[i] < 0]
    P = discrete_negative(values, probs, N, w)
    print("values %s, N = %d: negative weights at %s, P(L<0) = %.6g, Var L = %.4g" % (", ".join(e["values"]), N, neg, P, var))
    check(neg == e["negative"], "negative weights")
    if "weights" in e:
        for x, y in zip(e["weights"], w):
            same(x, y, "weight")
    if "exact_probability" in e:
        check(P == F(e["exact_probability"]), "P(L<0)")
    if "probability" in e:
        same(e["probability"], P, "P(L<0)")
    check(P <= var / (1 + var), "Cantelli")

# 4. Mixtures of exponential laws, single examples.
for e in DATA["exponential"]:
    N, comps = e["N"], [(F(a), F(b)) for a, b in e["components"]]
    comps = [(1 - sum(a for a, _ in comps), F(1))] + comps
    mu, second = mixture_moments(N, comps, F)
    w, var = weights(mu, second)
    neg = [i + 1 for i in range(N - 1) if w[i] < 0]
    line = "N = %d, exponential laws with the means %s: negative weights at %s" % (N, ", ".join("%.4g" % b for _, b in comps), neg)
    check(neg == e["negative"], "negative weights: " + line)
    if "weights" in e:
        for x, y in zip(e["weights"], w):
            same(x, y, "weight")
    if "probability" in e:
        P = mixture_negative(N, comps, w)
        line += ", P(L<0) = %.3g" % P
        check(("%.1e" % P) == e["probability"], "P(L<0) is %.4e" % P)
    print(line)

# 5. The table: smallest integer T with a negative weight for the mixture (1-eps) Exp(1) + eps Exp(mean T).
for eps, row in DATA["table"].items():
    eps = F(eps)
    for N, T in row.items():
        N = int(N)
        for t in range(2, T + 1):
            mu, second = mixture_moments(N, [(1 - eps, 1), (eps, t)], lambda x: Decimal(F(x).numerator) / F(x).denominator)
            w, _ = weights(mu, second)
            check((min(w) < 0) == (t == T), "table, eps %s, N %d, T %d" % (eps, N, t))
            check(min(abs(x) for x in w) > Decimal(10) ** -30, "table, decimals")
        if N <= 9:
            for t in (T - 1, T):
                mu, second = mixture_moments(N, [(1 - eps, F(1)), (eps, F(t))], F)
                w, _ = weights(mu, second)
                check((min(w) < 0) == (t == T), "table, exact")
print("table of thresholds: %d entries, decimals for all T, fractions for N <= 9" % sum(len(r) for r in DATA["table"].values()))

# 6. Two exponential laws, eps = d^4 and G = d^-9: the limit in the proof of Theorem 2.
for N in range(6, 11):
    d = F(1, 1000)
    eps, G = d ** 4, d ** -9
    mu, second = mixture_moments(N, [(1 - eps, F(1)), (eps, G)], F)
    c = solve(second, mu)
    i = N - 3
    value = c[i] * second[i][i] / (comb(N, 2) * eps ** 2 * G)
    limit = (1 - sum(F(4, r - 2) - F(1, r - 1) for r in range(5, N))) / (4 * (N - 4))
    check(c[i] < 0 and limit < 0 and abs(value - limit) < F(1, 10000), "limit in Theorem 2")
print("two exponential laws: limits confirmed for N = 6, ..., 10")

# 7. The triangular system in the proof of Theorem 3 for N = 216, gamma = 1/36, and the probability of the bulk.
N, g = 216, Decimal(1) / 36
x = [None]
for k in range(1, N):
    s = sum(comb(k, l) * g ** l * (1 - g) ** (k - l) * x[l] for l in range(1, k))
    x.append((1 + 2 * g ** k - 2 * s) / (1 + 8 * g ** k))
good = [k for k in range(1, N) if x[k] < 0]
P = F(sum(comb(N, k) for k in good), 2 ** N)
check(set(range(N // 4, 3 * N // 4 + 1)) <= set(good), "signs in Theorem 3")
check(P > F(999, 1000), "probability in Theorem 3")
print("N = 216: x_k < 0 for k = %d, ..., %d, limit of P(L<0) at least %.6f" % (good[0], good[-1], P))

# 8. Three selected order statistics, large samples.
pr, u, f = (F(1, 4), F(1, 2), F(19, 25)), (F(1, 4), F(1, 2), F(17, 20)), (1, 1, F(1, 10))
v = [[pr[min(i, j)] * (1 - pr[max(i, j)]) / (f[i] * f[j]) for j in range(3)] for i in range(3)]
s11, s12 = v[0][0] + v[1][1] - 2 * v[0][1], v[1][2] - v[1][1] - v[0][2] + v[0][1]
check(s11 == F(3, 16) and s12 == F(19, 40) and s11 * (u[2] - u[1]) - s12 * (u[1] - u[0]) == F(-17, 320), "selected order statistics")
print("three selected order statistics: confirmed")

# 9. Generalized Pareto laws: X = U^-t (0 < t < 1/2) or -U^t, all weights are positive and have the stated form.
for N in range(3, 9):
    for kappa in (F(-1, 100), F(-1, 5), F(-2, 5), F(-49, 100), F(1, 3), F(1), F(3)):
        sign = 1 if kappa < 0 else -1
        e1 = [F(l) / (l + kappa) for l in range(N, 0, -1)]
        e2 = [F(l) / (l + 2 * kappa) for l in range(N, 0, -1)]
        m, s = [F(1)], [F(1)]
        for a, b in zip(e1, e2):
            m.append(m[-1] * a)
            s.append(s[-1] * b)
        prod = [[s[min(i, j)] * m[max(i, j)] / m[min(i, j)] for j in range(N + 1)] for i in range(N + 1)]
        mu = [sign * (m[i + 1] - m[i]) for i in range(1, N)]
        second = [[prod[i + 1][j + 1] - prod[i + 1][j] - prod[i][j + 1] + prod[i][j] for j in range(1, N)] for i in range(1, N)]
        w, _ = weights(mu, second)
        form = [-sign * ((N - i + kappa) / (kappa * s[i + 1]) + sum(1 / s[j] for j in range(i + 2, N + 1))) for i in range(1, N)]
        check(min(w) > 0 and min(form) > 0 and all(a * form[0] == b * w[0] for a, b in zip(w, form)), "generalized Pareto law")
print("generalized Pareto laws: positive weights of the stated form")
print("CONFIRMED")
