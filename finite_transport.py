"""Exact finite checks for the two coupling formulas.

The numerical LP is used to propose witnesses. The checks of the primal
and dual, and the shortest paths on the circle, use exact arithmetic.
Run without Python's -O flag. Requires NumPy and SciPy.
"""
from fractions import Fraction as F
from functools import reduce
from heapq import heappush, heappop
from itertools import combinations_with_replacement, product
from math import gcd, lcm
import os

for var in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
from scipy.optimize import linprog
from scipy.sparse import coo_matrix


def guess(x):
    return F(float(x)).limit_denominator(10**7)


def exact_vertex(multisets, cost, approx):
    """Recover exact prices by solving tight equalities with rational pivots.

    A small dual residual only chooses the order of candidate constraints.
    The full list of inequalities and the primal objective are checked later.
    """
    n = len(approx)
    order = sorted(range(len(cost)),
                   key=lambda i: abs(float(cost[i])-sum(approx[j] for j in multisets[i])))
    basis = {}
    for i in order:
        row = [F(0)]*(n+1)
        for j in multisets[i]:
            row[j] += 1
        row[n] = cost[i]
        for j in sorted(basis):
            a = row[j]
            if a:
                row = [u-a*v for u, v in zip(row, basis[j])]
        lead = next((j for j in range(n) if row[j]), None)
        if lead is not None:
            basis[lead] = [v/row[lead] for v in row]
        if len(basis) == n:
            break
    if len(basis) != n:
        raise ArithmeticError("dual equalities did not span the price space")
    prices = [F(0)]*n
    for j in range(n-1,-1,-1):
        prices[j] = basis[j][n]-sum(basis[j][k]*prices[k] for k in range(j+1,n))
    return prices


def solve_multisets(x, p, n, target):
    """Randomly permuted multisets give every attainable symmetric cost."""
    k = len(x)
    multisets = list(combinations_with_replacement(range(k), n))
    cols = [tuple(c.count(j) for j in range(k)) for c in multisets]
    cost = [abs(sum(x[i] for i in c)-target) for c in multisets]
    rhs = [n*t for t in p]
    r = linprog(np.array(cost, dtype=float), A_eq=np.array(cols).T,
                b_eq=np.array(rhs, dtype=float), method="highs-ds",
                options={"presolve": True})
    if not r.success:
        raise ArithmeticError(r.message)
    f = exact_vertex(multisets, cost, r.eqlin.marginals)
    w = {i: guess(r.x[i]) for i in np.flatnonzero(r.x)}
    assert all(t >= 0 for t in w.values()) and sum(w.values()) == 1
    assert all(sum(t*cols[i][j] for i, t in w.items()) == rhs[j]
               for j in range(k))
    assert all(sum(f[i] for i in c) <= v for c, v in zip(multisets, cost))
    a = sum(t*cost[i] for i, t in w.items())/n
    b = sum(t*s for t, s in zip(f, p))
    assert a == b
    return a, f, len(cost), len(w)


def grid(x, n, target):
    """Remove a common lattice spacing before constructing the cycle."""
    den = lcm(*(z.denominator for z in [*x, target]))
    xs = [int((v-x[0])*den) for v in x]
    u = int((target-n*x[0])*den)
    step = reduce(gcd, [*xs, u])
    xs, u = [v//step for v in xs], u//step
    radius = max(xs)
    q = 8*n*n*radius
    assert q > 0 and 0 <= u <= n*radius
    return q, [q//(2*n)+v for v in xs], q//2+u, F(step, den), radius


def shortest(q, moves):
    """Single-source Dijkstra. Distances are nonnegative integers."""
    d = [None]*q
    d[0] = 0
    heap = [(0, 0)]
    while heap:
        w, a = heappop(heap)
        if d[a] != w:
            continue
        for s, c in moves:
            j = (a+s) % q
            z = w+c
            if d[j] is None or z < d[j]:
                d[j] = z
                heappush(heap, (z, j))
    assert all(d[(a+s) % q] <= d[a] + c
               for s, c in moves for a in range(q))
    return d


def circle(x, p, n, target, f):
    q, support, end, unit, r = grid(x, n, target)
    if q > 240000:
        raise ArithmeticError("Choose a smaller verification grid")
    cost = [2*r-y/unit for y in f]
    assert min(cost) >= r
    scale = lcm(*(a.denominator for a in cost))
    moves = [(1, scale), (-1, scale)]
    moves.extend((z, int(c*scale)) for z, c in zip(support, cost))
    d = shortest(q, moves)
    assert d[end] == 2*n*r*scale
    assert all(d[z] == c*scale for z, c in zip(support, cost))
    return (F(d[end], n) - sum(t*d[z] for t, z in zip(p, support)))*unit/scale, q


def circle_lp(x, p, n, target):
    """Solve the translated-edge LP directly, without the multiset answer."""
    q, support, end, unit, _ = grid(x, n, target)
    assert q <= 1000
    obj = [F(0)]*q
    obj[end] -= F(1, n)
    for j, mass in zip(support, p):
        obj[j] += mass
    rows, cols, vals, rhs = [], [], [], []
    for j in range(q):
        for step in (-1, 1, *support):
            row = len(rhs)
            rows.extend([row, row])
            cols.extend([(j+step) % q, j])
            vals.extend([1, -1])
            if abs(step) == 1:
                rhs.append(1)
            else:
                rows.append(row)
                cols.append(step)
                vals.append(-1)
                rhs.append(0)
    A = coo_matrix((vals, (rows, cols)), shape=(len(rhs), q)).tocsr()
    r = linprog(np.array(obj, dtype=float), A_ub=A, b_ub=rhs,
                bounds=[(0, 0)]+[(0, None)]*(q-1), method="highs-ds")
    if not r.success:
        raise ArithmeticError(r.message)
    h = list(map(guess, r.x))
    assert h[0] == min(h) == 0
    assert all(abs(h[j-1]-h[j]) <= 1 for j in range(q))
    assert all(h[(i+j) % q] <= h[i]+h[j] for j in range(q) for i in support)
    return -sum(t*s for t, s in zip(obj, h))*unit


def digit_law(base, p, length):
    """Conditional means at a finite digit depth."""
    data = []
    for word in product((0, 1), repeat=length):
        x = p
        for digit in reversed(word):
            x = ((base-1)*digit+x)/base
        s = sum(word)
        data.append((x, p**s*(1-p)**(length-s)))
    x, mass = map(list, zip(*sorted(data)))
    assert sum(mass) == 1 and sum(y*t for y, t in zip(x, mass)) == p
    return x, mass


def bottom(x, mass, t):
    m = sum(q*y for q, y in zip(mass, x))
    acc = F(0)
    for y, q in zip(x, mass):
        use = min(t, q)
        acc += use*(m-y)
        t -= use
    assert t == 0
    return acc


def digit_test(base, p, n, length):
    x, prob = digit_law(base, p, length)
    answer, f, count, size = solve_multisets(x, prob, n, n*p)
    tail, mass = digit_law(base, p, length-1)
    alpha = (n*p) % 1
    u = alpha*(1-alpha)/n
    gains = ((1-p)*bottom(tail, mass, alpha-u/(1-p))
             + p*bottom(tail, mass, alpha+u/p))
    lower = 2*((base-1)*u-gains)/base
    assert answer >= lower
    if n <= base and n*p >= 1 and n*(1-p) >= 1 and alpha:
        assert answer > 0
    if not alpha:
        assert answer == 0
    if p == F(1, 2) and n % 2 and base >= n:
        assert answer == lower
    return answer, lower, count, size


def test_graph():
    examples = [
        ([0, 1], [1, 1]), ([0, 1, 2], [1, 1, 1]),
        ([0, 1, 3], [1, 2, 1]), ([0, 2, 3], [2, 3, 4]),
        ([0, 1, 2, 4], [1, 4, 1, 3]), ([0, 1, 4, 5, 6], [3, 1, 2, 5, 2]),
        ([0, 1, 3, 8, 9, 15], [1, 1, 1, 1, 1, 1])]
    edges = direct = total = 0
    for support, weights in examples:
        x = list(map(F, support))
        p = [F(a, sum(weights)) for a in weights]
        m = sum(t*v for t, v in zip(p, x))
        for n in (2, 3, 4, 5):
            for target in (n*m, F(n*x[-1], 2), F(n*x[-1], 3)):
                val, f, nc, _ = solve_multisets(x, p, n, target)
                alt, q = circle(x, p, n, target, f)
                assert val == alt
                edges += q*(len(support)+2)
                if q <= 1000:
                    assert circle_lp(x, p, n, target) == val
                    direct += 1
                total += 1
    print("Graph certificates", total, "arcs checked", edges,
          "direct graph LPs", direct)


def test_digits():
    num = distinct = 0
    for base in map(F, [3, 4, 5, 6, "5/2", "13/4"]):
        for p in map(F, ["1/2", "1/3", "1/4", "2/5", "3/16", "4/13"]):
            for n, length in ((2, 3), (3, 3), (4, 3), (5, 3), (3, 4)):
                opt, lb, count, terms = digit_test(base, p, n, length)
                num += 1
                distinct += count
                if p == F(1, 2) and n % 2 and n <= base and (
                        (n == 3 and length == 4) or n == 5):
                    print("fair", base, n, length, opt, lb, count, terms)
    print("Digit LPs", num, "multisets checked", distinct)


def extensions():
    from fair_coupling import fair, finite_error, score
    tested = total = matches = 0
    for n, base, j in [(3, F(149,50),4), (3, F(59,20),4), (3, F(3),5),
                       (5, F(9,2),4), (5, F(89,20),4), (7, F(13,2),3),
                       (9, F(33,4),3)]:
        opt, lower, count, terms = digit_test(base, F(1,2), n, j)
        assert opt == lower
        covered = score(base, n) >= 0 and j >= 4
        if covered:
            assert opt-fair(base,n) == finite_error(base,n,j)
            matches += 1
        print("extra", n, base, j, opt, "projection covered", covered)
        tested += 1
        total += count
    print("Extra digit LPs", tested, "multisets", total, "projection checks", matches)


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    test_graph()
    test_digits()
    extensions()
