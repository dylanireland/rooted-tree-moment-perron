#!/usr/bin/env python3
"""Checks for the paper "Moment and Perron value of rooted trees: a conjecture of Ciardo and the sharp bound".

Everything here starts from the definitions. A rooted tree is a list "parent": the root is 0, parent[0] is -1, and
parent[v] < v for all other vertices. The moment mu is the sum of distance to the root times degree. The entry M[u][v] of
the bottleneck matrix is the number of vertices that the paths from u and from v to the root have in common, and rho is
its largest eigenvalue.

For a vector x of positive whole numbers, rho lies between the least and the largest of the fractions (Mx)[v]/x[v]. So the
inequalities in parts 1, 2, 4 and 5 are tested in whole numbers, without rounding. Floating point numbers only help to find x.

1. The trees S_l of Proposition 2, for l = 2, ..., 20 and l = 40, 80, 160: the ratio mu/rho is at least l/2.
2. All rooted trees with 2 to 12 vertices: mu < C sqrt(n-1) rho (Theorem 3).
3. The same trees: the lower bound of Theorem 4 for rho, with equality only for spiders with equal legs. In floating point
   arithmetic: the least distance from equality is 0.3 percent for the other trees.
4. The same trees: the largest ratio belongs only to the spider in the table of the paper (table.json). For the
   spiders with 13 to 19 vertices in the table the numbers are checked.
5. The trees at the end of Section 5 with up to 100000 vertices: mu/(rho sqrt(n-1)) comes close to C.
6. Section 7, for all rooted trees with 2 to 8 vertices, with fractions: Kemeny's constant from expected first passage times, the
   formula with the degrees and distances, the effect of a new leaf at the root, and Corollary 9.

Python 3.8 or later, no packages. The last line is CONFIRMED, or the program stops with an error.
"""
import json
import os
from fractions import Fraction
from math import cos, floor, log, pi, sin, sqrt, tan

NUMBER = {2: 1, 3: 2, 4: 4, 5: 9, 6: 20, 7: 48, 8: 115, 9: 286, 10: 719, 11: 1842, 12: 4766}      # known numbers of rooted trees
Y0 = 1.1394313300                                      # the root of sin 2y = 2y/3
C_SQUARED = Fraction(680896, 10 ** 6)                  # a little less than C^2, see main


def check(condition, *what):
    if not condition:
        raise SystemExit('ERROR: ' + ' '.join(map(str, what)))


def moment(parent):
    n = len(parent)
    distance, degree = [0] * n, [0] * n
    for v in range(1, n):
        distance[v] = distance[parent[v]] + 1
        degree[v] += 1
        degree[parent[v]] += 1
    return sum(d * g for d, g in zip(distance, degree))


def bottleneck(parent):
    paths = []
    for v in range(len(parent)):
        path = set()
        while v >= 0:
            path.add(v)
            v = parent[v]
        paths.append(path)
    return [[len(p & q) for q in paths] for p in paths]


def times_matrix(M):
    return lambda x: [sum(a * b for a, b in zip(row, x)) for row in M]


def times_tree(parent):
    """The same product without the matrix: add up x below every vertex, then add up these sums on the way to the root."""
    def product(x):
        s = x[:]
        for v in range(len(x) - 1, 0, -1):
            s[parent[v]] += s[v]
        for v in range(1, len(x)):
            s[v] += s[parent[v]]
        return s
    return product


def perron(product, n):
    """Two fractions with rho between them."""
    x = [1.0] * n
    for _ in range(2000):
        y = product(x)
        ratios = [a / b for a, b in zip(y, x)]
        top = max(y)
        x = [a / top for a in y]
        if max(ratios) - min(ratios) < 1e-12 * top:
            break
    x = [int(a * 10 ** 11) + 1 for a in x]
    ratios = [(a / b, a, b) for a, b in zip(product(x), x)]
    low, high = min(ratios)[0], max(ratios)[0]
    return (min(Fraction(a, b) for r, a, b in ratios if r <= low * (1 + 1e-14)),
            max(Fraction(a, b) for r, a, b in ratios if r >= high * (1 - 1e-14)))


def rooted_trees(n):
    """All rooted trees with n vertices, one of each kind, as lists of levels (Beyer and Hedetniemi)."""
    level = list(range(n))
    while True:
        last, parent = {}, []
        for v, d in enumerate(level):
            parent.append(last[d - 1] if d else -1)
            last[d] = v
        yield parent
        p = max((i for i in range(1, n) if level[i] > 1), default=0)
        if p == 0:
            return
        q = max(i for i in range(p) if level[i] == level[p] - 1)
        for i in range(p, n):
            level[i] = level[i - (p - q)]


def spider(legs):
    parent = [-1]
    for length in legs:
        above = 0
        for _ in range(length):
            parent.append(above)
            above = len(parent) - 1
    return parent


def legs_of(parent):
    """The lengths of the legs in decreasing order if the tree is a spider with its center at the root, otherwise None."""
    children = [0] * len(parent)
    length = [0] * len(parent)
    for v in range(len(parent) - 1, 0, -1):
        children[parent[v]] += 1
        length[parent[v]] = length[v] + 1
        if children[v] > 1:
            return None
    return sorted((length[v] + 1 for v in range(1, len(parent)) if parent[v] == 0), reverse=True)


def theorem4(n, mu):
    """The lower bound for rho in Theorem 4: solve its equation for the angle."""
    s = mu / (n - 1)
    a, b = 0.0, pi / (2 * s + 1)
    for _ in range(60):
        c = (a + b) / 2
        if (n - 1) * sin(c) * sin(s * c) < s * cos(1.5 * c) * cos((s + 0.5) * c):
            a = c
        else:
            b = c
    return 1 / (4 * sin(a / 2) ** 2)


def theorem3(n, mu, low):
    """mu < C sqrt(n-1) low, in whole numbers and with a number that is less than C."""
    return mu ** 2 < C_SQUARED * (n - 1) * low ** 2


def solve(A, b):
    """The solution of a system of linear equations, with fractions."""
    n = len(b)
    A = [row[:] + [c] for row, c in zip(A, b)]
    for i in range(n):
        k = next(k for k in range(i, n) if A[k][i] != 0)
        A[i], A[k] = A[k], A[i]
        A[i] = [a / A[i][i] for a in A[i]]
        for k in range(n):
            if k != i and A[k][i] != 0:
                A[k] = [a - A[k][i] * c for a, c in zip(A[k], A[i])]
    return [row[n] for row in A]


def kemeny(parent):
    """Kemeny's constant of the random walk on the tree, from expected first passage times and the stationary distribution."""
    n = len(parent)
    near = [[] for _ in parent]
    for v in range(1, n):
        near[v].append(parent[v])
        near[parent[v]].append(v)
    constant = [Fraction(0)] * n
    for target in range(n):                            # h[v] = 1 + mean of h over the neighbors of v, and h[target] = 0
        rest = [v for v in range(n) if v != target]
        A = [[Fraction(int(u == v)) - Fraction(int(u in near[v]), len(near[v])) for u in rest] for v in rest]
        for v, h in zip(rest, solve(A, [Fraction(1)] * (n - 1))):
            constant[v] += h * Fraction(len(near[target]), 2 * (n - 1))
    check(len(set(constant)) == 1, 'the constant depends on the start', parent)
    return constant[0]


def kemeny_formula(parent):
    """The sum of deg(x) deg(y) dist(x,y) over all ordered pairs, divided by 4(n-1)."""
    n, M = len(parent), bottleneck(parent)
    degree = [int(v > 0) for v in range(n)]
    for v in range(1, n):
        degree[parent[v]] += 1
    distance = [[M[u][u] + M[v][v] - 2 * M[u][v] for v in range(n)] for u in range(n)]
    return Fraction(sum(degree[u] * degree[v] * distance[u][v] for u in range(n) for v in range(n)), 4 * (n - 1))


def main():
    C = sqrt(Y0 ** 3 / tan(Y0))
    check(abs(sin(2 * Y0) - 2 * Y0 / 3) < 1e-9 and 0 < C ** 2 - float(C_SQUARED) < 1e-6, 'the constant C')
    print('C = %.6f' % C)
    with open(os.path.join(os.path.dirname(os.path.abspath(__file__)), 'table.json'), encoding='utf-8') as file:
        table = {row['n']: row for row in json.load(file)}

    for l in list(range(2, 21)) + [40, 80, 160]:
        tree = spider([l] * l)
        n, mu = len(tree), moment(tree)
        if l <= 5:
            x = list(range(1, n + 1))
            check(times_matrix(bottleneck(tree))(x) == times_tree(tree)(x), 'product with M', l)
        low, high = perron(times_tree(tree), n)
        check(n == l * l + 1 and mu == l ** 3 and 2 * low <= 3 * l * l + l + 2, 'Proposition 2', l)
        check(2 * mu >= l * high and theorem3(n, mu, low), 'ratio in Proposition 2', l)
        if l in (5, 10, 20, 40, 80, 160):
            print('S_%d: n = %d, mu/rho = %.4f, divided by ln n: %.4f' % (l, n, mu / high, mu / high / log(n)))

    bounds, least = {}, 9.0
    for n in sorted(NUMBER):
        number, results = 0, []
        for tree in rooted_trees(n):
            number += 1
            mu, legs = moment(tree), legs_of(tree)
            low, high = perron(times_matrix(bottleneck(tree)), n)
            check(high - low < Fraction(1, 10 ** 8), 'the bounds for rho are not close', tree)
            check(theorem3(n, mu, low), 'Theorem 3', tree)
            if (n, mu) not in bounds:
                bounds[n, mu] = theorem4(n, mu)
            quotient = float(low) / bounds[n, mu]
            if legs and len(set(legs)) == 1:
                check(abs(quotient - 1) < 1e-9, 'equality in Theorem 4', tree)
            else:
                check(quotient > 1.002, 'Theorem 4', tree)
                least = min(least, quotient)
            results.append((mu / low, mu / high, legs))
        check(number == NUMBER[n], 'number of rooted trees', n, number)
        results.sort(key=lambda r: r[0])
        row = table[n]
        check(results[-1][2] == row['legs'], 'record tree', n, results[-1][2])
        check(number == 1 or results[-2][0] < results[-1][1], 'second record tree', n)
        print('n = %2d: %4d rooted trees, largest mu/rho %.6f for legs %s, C sqrt(n-1) = %.6f'
              % (n, number, float(results[-1][0]), row['legs'], C * sqrt(n - 1)))
    print('least quotient of rho and the bound of Theorem 4 for trees that are no spiders with equal legs: %.6f' % least)

    for n, row in table.items():
        tree = spider(row['legs'])
        low, high = perron(times_matrix(bottleneck(tree)), n)
        check(len(tree) == n and moment(tree) == row['mu'] and theorem3(n, row['mu'], low), 'table', n)
        check(abs(row['rho'] - low) < 1e-9 * low and abs(row['ratio'] - row['mu'] / low) < 1e-9, 'numbers in the table', n)

    for e in range(2, 6):
        n = 10 ** e
        l = floor(sqrt(n * Y0 * tan(Y0)))
        k = (n - 1) // l
        tree = spider([l] * k + [1] * (n - 1 - k * l))
        low, high = perron(times_tree(tree), n)
        value = moment(tree) / float(high) / sqrt(n - 1)
        check(len(tree) == n and theorem3(n, moment(tree), low) and C - value < 1.5 / sqrt(n - 1), 'trees near C', n)
        print('n = %d, %d legs of length %d and %d leaves: mu/(rho sqrt(n-1)) = %.6f' % (n, k, l, n - 1 - k * l, value))

    for n in range(2, 9):
        for tree in rooted_trees(n):
            kappa, mu = kemeny(tree), moment(tree)
            low, high = perron(times_matrix(bottleneck(tree)), n)
            check(kappa == kemeny_formula(tree) < mu and theorem3(n, mu, low), 'Corollary 9', tree)
            check(n * kemeny_formula(tree + [0]) == (n - 1) * kappa + mu + n - Fraction(1, 2), 'new leaf', tree)
    for k in range(1, 9):
        for l in range(1, 9):
            tree = spider([l] * k)
            check(0 < moment(tree) - kemeny_formula(tree) <= 2 * l * l, 'spiders in Section 7', k, l)
    print("Kemeny's constant: formula, new leaf and Corollary 9 are right for all rooted trees with 2 to 8 vertices")
    print('CONFIRMED')


main()
