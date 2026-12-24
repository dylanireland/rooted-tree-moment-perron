#!/usr/bin/env python3
"""Second program for the paper "Moment and Perron value of rooted trees: a conjecture of Ciardo and the sharp bound".

It shares no code with verify.py, follows the proof and never forms a matrix. A rooted tree is the tuple of its branches
at the root, and every branch is again such a tuple. So () is a single vertex. All numbers are floating point numbers.

1. The functions F and G of Section 3 at random points: Lemma 6, the inequality (9) and the estimate that proves Theorem 3.
2. All rooted trees with 2 to 12 vertices and 400 random ones with up to 90: Lemma 7 at every vertex and Theorem 4, with
   equality only for spiders with equal legs. For the trees with up to 9 vertices also the step along one edge in the
   proof of Lemma 7.
3. The largest mu/rho among ALL rooted trees with n vertices, for n = 2, ..., N, by a table over the number of edges and
   the moment, without a list of the trees: it belongs only to one tree, a spider whose legs differ in length by at most 1.
   For n = 2, ..., 19 this is the table of the paper (table.json).
4. The trees at the end of Section 5 with up to 10^12 vertices: mu/(rho sqrt(n-1)) tends to C.

Usage: python3 second_check.py [N], where N is 24 if it is not given (N = 30 takes some minutes).
Python 3.8 or later, no packages. The last line is CONFIRMED, or the program stops with an error.
"""
import json
import random
import sys
from math import cos, inf, pi, sin, sqrt, tan
from pathlib import Path


def need(ok, text, data=None):
    if not ok:
        print('ERROR in', text, data)
        sys.exit(1)


def F(s, th):
    return tan((s + 0.5) * th) - tan(th / 2)


def G(s, th):
    return F(s, th) / s


def G_slope(s, th):
    return G(s, th) * (th * tan((s + 0.5) * th) + th / tan(s * th) - 1 / s)


def close(x, y, eps=1e-9):
    return abs(x - y) <= eps * max(1, abs(x), abs(y))


# ---------------------------------------------------------------------------------------------------- 1. the functions
random.seed(20261224)
y0, step = 1.0, 0.25
while step > 1e-16:                                    # the root of 3 sin 2y = 2y between 1 and 1.5
    if 3 * sin(2 * (y0 + step)) > 2 * (y0 + step):
        y0 += step
    step /= 2
C = sqrt(y0 ** 3 / tan(y0))
need(all(sqrt(y ** 3 / tan(y)) <= C + 1e-15 for y in (i * 1e-4 for i in range(1, 15708))), 'maximum C')
print('y0 = %.10f, C = %.10f, 1/(y0 tan y0) = %.10f' % (y0, C, 1 / (y0 * tan(y0))))
for _ in range(100000):
    th = random.uniform(0.002, 1) * pi / 3
    b = pi / (2 * th) - 0.5
    s, r = sorted((random.uniform(0.001, 0.999) * b, random.uniform(0.001, 0.999) * b))
    t, X = tan(th / 2), (s + 0.5) * th
    need(close(F(s, th) * cos(X) * cos(th / 2), sin(s * th)), 'formula (7) for F', (th, s))
    if s + 1 < 0.999 * b:                              # one edge: from A = sin(th) F(s) to sin(th) F(s+1)
        lam = 2 - 2 * cos(th)
        need(close((1 / (1 - lam - sin(th) * F(s, th)) - 1) / sin(th), F(s + 1, th), 1e-7), 'step from s to s+1', (th, s))
    need(G_slope(s, th) < th * tan(X) * G(s, th), 'Lemma 6 (c)', (th, s))
    w = random.random()
    if r - s > 0.01 * b:
        need(G(s, th) < G(r, th), 'G grows', (th, s, r))
        if 0.05 < w < 0.95:
            need(G(w * s + (1 - w) * r, th) < w * G(s, th) + (1 - w) * G(r, th), 'G is convex', (th, s, r))
    E = s * (1 + 4 * random.random() ** 3)
    left, right = G(s, th) + (2 * E - s) * G_slope(s, th), th * (1 + (E * G(s, th) + t) ** 2)
    need(left <= right * (1 + 1e-9), 'inequality (9)', (th, s, E))
    need(close(G(s, th) + s * G_slope(s, th), th * (1 + (F(s, th) + t) ** 2), 1e-8), 'equality in (9)', (th, s))
    m = s * cos(1.5 * th) * cos(X) / (sin(th) * sin(s * th))          # n-1 as a real number with equality in (10)
    need(s * m * (2 - 2 * cos(th)) < sqrt(m * (s * th) ** 3 / tan(s * th)) <= C * sqrt(m) * (1 + 1e-12), 'Theorem 3', (th, s))
print('Lemma 6, (9) and the estimate for Theorem 3 hold at 100000 random points')


# --------------------------------------------------------------------------------------------------- 2. rooted trees
def forests(size, largest, first, known):
    """All multisets of trees with the given total size, built from trees with at most the given size."""
    if size == 0:
        yield ()
        return
    for k in range(min(size, largest), 0, -1):
        for i in range(first if k == largest else 0, len(known[k])):
            for rest in forests(size - k, k, i, known):
                yield (known[k][i],) + rest


def edges_and_moment(tree):
    e = m = 0
    for branch in tree:
        f, q = edges_and_moment(branch)
        e, m = e + f + 1, m + q + 2 * f + 1
    return e, m


def equal_legs(tree):
    """The length of the legs if the tree is a spider with equal legs, otherwise 0."""
    lengths = set()
    for branch in tree:
        l = 1
        while len(branch) == 1:
            branch, l = branch[0], l + 1
        lengths.add(0 if branch else l)
    return lengths.pop() if len(lengths) == 1 else 0


def climb(tree, th, record=None):
    """tan X(v) at the root v of the tree, where X(v) = (q(v)+1/2) th. The result is inf if X(c)+th >= pi/2 somewhere below v."""
    t, T = tan(th / 2), tan(th)
    z = t
    for branch in tree:
        x = climb(branch, th, record)
        if x * T >= 1:
            return inf
        z += (x + T) / (1 - x * T) - t
    if record is not None and tree:
        record.append((tree, z - t))
    return z


def angle(tree):
    """The angle th with 1/rho = 2 - 2 cos(th): the first one for which X + th = pi/2 at the root."""
    a, b = 0.0, pi / 3
    for _ in range(55):
        c = (a + b) / 2
        if climb(tree, c) * tan(c) < 1:
            a = c
        else:
            b = c
    return a


def bound(m, s):
    """The angle of Theorem 4 for m = n-1."""
    a, b = 0.0, pi / (2 * s + 1)
    for _ in range(55):
        c = (a + b) / 2
        if m * F(s, c) / s < 1 / tan(c) - tan(c / 2):
            a = c
        else:
            b = c
    return a


def test_tree(tree, along_edges):
    th, record = angle(tree), []
    climb(tree, th, record)
    for part, value in record:                         # Lemma 7 at every vertex that is not a leaf
        e, m = edges_and_moment(part)
        need(m <= e * e and (m / e + 0.5) * th < pi / 2, 'Lemma 7 (a)', part)
        quotient = value / (e * G(m / e, th))
        need(quotient > 1 - 1e-9 and (abs(quotient - 1) < 1e-9) == (equal_legs(part) > 0), 'Lemma 7 (b)', (part, quotient))
        if along_edges and part is not tree:           # H(x) <= F(q+x) along the edge above this vertex
            z = value + tan(th / 2)
            for i in range(11):
                x = i / 10
                E, D = e + x, m + 2 * e * x + x * x
                T = tan(x * th)
                need(E * G(D / E, th) <= ((z + T) / (1 - z * T) - tan(th / 2)) * (1 + 1e-9), 'step along an edge', (part, x))
    e, m = edges_and_moment(tree)
    quotient = sin(bound(e, m / e) / 2) / sin(th / 2)
    need(quotient > 1 - 1e-9 and (abs(quotient - 1) < 1e-9) == (equal_legs(tree) > 0), 'Theorem 4', (tree, quotient))
    need(m * (2 - 2 * cos(th)) < C * sqrt(e), 'Theorem 3', tree)


known = {1: [()]}
for n in range(2, 13):
    known[n] = list(forests(n - 1, n - 1, 0, known))
    for tree in known[n]:
        test_tree(tree, n <= 9)
print('Lemma 7 and Theorem 4 hold for all rooted trees with n vertices:', ', '.join('%d (n = %d)' % (len(known[n]), n) for n in range(2, 13)))
for _ in range(400):
    children = [[] for _ in range(random.randint(13, 90))]
    straight = random.random()
    for v in range(1, len(children)):
        children[v - 1 if random.random() < straight else random.randrange(v)].append(v)
    built = {}
    for v in range(len(children) - 1, -1, -1):
        built[v] = tuple(built[c] for c in children[v])
    test_tree(built[0], False)
print('the same for 400 random rooted trees with 13 to 90 vertices')


# ---------------------------------------------------------------------------------------- 3. the largest ratio for each n
def spider_value(legs):
    """1/rho for a spider with the given legs."""
    a, b = 0.0, pi / (2 * max(legs) + 1)
    for _ in range(60):
        c = (a + b) / 2
        if sum(F(l, c) for l in legs) < 1 / tan(c) - tan(c / 2):
            a = c
        else:
            b = c
    return 2 - 2 * cos(a)


def above(a, lam):
    """The number a(c) = phi(c)/phi(v) - 1 for a child c of v with A(c) = a."""
    return 1 / (1 - lam - a) - 1 if a < 1 - lam else inf


def least_sum(edges, moment, lam):
    """The least A(r) at lam over all rooted trees with these numbers of edges and this moment, inf if none is finite.
    A tree has e edges and moment e+2j. Its largest value of j is e(e-1)/2, and a branch with e edges has j >= e-1."""
    top = (moment - edges) // 2
    rows, costs = [[0.0]], [[]]
    for e in range(1, edges + 1):
        costs.append([above(a, lam) for a in rows[e - 1]])
        row = [inf] * (min(top, e * (e - 1) // 2) + 1)
        for f in range(1, e + 1):                      # one branch with f edges, and the rest of the tree
            rest = rows[e - f]
            for i, cost in enumerate(costs[f][:max(0, len(row) - f + 1)]):
                if cost < inf:
                    for j, a in enumerate(rest[:len(row) - i - f + 1], i + f - 1):
                        if cost + a < row[j]:
                            row[j] = cost + a
        rows.append(row)
    return rows[edges][top] if top < len(rows[edges]) else inf


def two_least_sums(edges, moment, lam):
    """The two least values of A(r) over DIFFERENT rooted trees. The kinds of branches are added one after the other, so
    that every tree is met once."""
    top = (moment - edges) // 2
    rows = [[[] for _ in range(min(top, e * (e - 1) // 2) + 1)] for e in range(edges + 1)]
    rows[0][0] = [0.0]
    for f in range(1, edges + 1):
        for i, pair in enumerate([list(p) for p in rows[f - 1]]):
            for cost in (above(a, lam) for a in pair):
                if cost < inf:
                    for e in range(f, edges + 1):
                        for j in range(i + f - 1, len(rows[e])):
                            if j - i - f + 1 < len(rows[e - f]) and rows[e - f][j - i - f + 1]:
                                rows[e][j] = sorted(rows[e][j] + [a + cost for a in rows[e - f][j - i - f + 1]])[:2]
    return (rows[edges][top] + [inf, inf])[:2]


LIMIT = int(sys.argv[1]) if len(sys.argv) > 1 else 24
table = {row['n']: row for row in json.loads(Path(__file__).with_name('table.json').read_text())}
for n in range(2, LIMIT + 1):
    m, best = n - 1, (0,)
    for k in range(1, n):
        legs = [m // k + 1] * (m % k) + [m // k] * (k - m % k)
        mu = sum(l * l for l in legs)
        best = max(best, (mu * spider_value(legs), mu, legs))
    ratio, record, legs = best
    margin = inf
    for mu in range(m, m * m + 1, 2):                  # a tree with mu/rho >= ratio has 1/rho >= ratio/mu, so A(r) <= 1-lam at lam = ratio/mu
        lam = ratio / mu
        if mu != record and lam < 1:
            margin = min(margin, least_sum(m, mu, lam) - (1 - lam))
    lam = ratio / record
    first, second = two_least_sums(m, record, lam)
    need(close(first, 1 - lam) and second > 1 - lam + 1e-6 and margin > 1e-6, 'largest ratio for n =', (n, legs, first, second, margin))
    if n in table:
        row = table[n]
        need(row['legs'] == legs and row['mu'] == record and close(row['ratio'], ratio) and close(row['rho'], 1 / lam), 'table.json', n)
    print('n = %2d: largest mu/rho = %.6f, legs %s, C sqrt(n-1) - mu/rho = %.4f' % (n, ratio, legs, C * sqrt(m) - ratio), flush=True)

# --------------------------------------------------------------------------------------------------------- 4. the limit
for e in range(2, 13):
    n = 10 ** e
    l = int(sqrt(n * y0 * tan(y0)))
    k = (n - 1) // l
    j = n - 1 - k * l
    a, b = 0.0, pi / (2 * l + 1)
    for _ in range(100):
        c = (a + b) / 2
        if k * F(l, c) + j * F(1, c) < 1 / tan(c) - tan(c / 2):
            a = c
        else:
            b = c
    value = (k * l * l + j) * 4 * sin(a / 2) ** 2 / sqrt(n - 1)
    need(0 < (C - value) * sqrt(n) < 1.5, 'the limit C', (n, value))
    print('n = 10^%d: %d legs of length %d and %d leaves, mu/(rho sqrt(n-1)) = %.8f, k/l = %.6f' % (e, k, l, j, value, k / l))
print('CONFIRMED')
