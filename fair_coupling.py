"""Rational checks of the extremal fair coupling and the periodic quantiles."""
from fractions import Fraction as F


def g(b, t):
    """Sum the integral series by detecting a repeated rank."""
    total, weight = F(0), F(1)
    seen = {}
    while t not in seen:
        seen[t] = total, weight
        total += weight*(b-1)*min(t, 1-t)/(2*b)
        weight /= 2*b
        t = (2*t) % 1
    base, initial = seen[t]
    return base+(total-base)/(1-weight/initial)


def fair(b, n):
    a = F(n-1, 2*n)
    return (b-1)/(2*b*n)-2*g(b, a)/b


def check_splits(n):
    assert n >= 3 and n % 2 == 1
    m, l = (n+1)//2, (n-1)//2
    a, c = F(l, n), F(m, n)
    half = F(1, 2)
    # Each row must be uniform on its indicated rank interval.
    probs = [[(0, a/2, half), (a/2, a, half)],
             [(0, a/2, F(m-1, 2*m)), (a/2, half, half), (half, c, F(1, 2*m))]]
    for q, pieces in zip((a, c), probs):
        assert pieces[0][0] == 0 and pieces[-1][1] == q
        assert all(x[1] == y[0] for x, y in zip(pieces, pieces[1:]))
        assert all((hi-lo)/q == w for lo, hi, w in pieces)
        assert sum(w for _, _, w in pieces) == 1
    # In the second half, lower-rank probabilities sum to one.
    r1, r0 = (half-a)/(1-a), (half-a)/a
    assert r1 == F(1, n+1) and r0 == F(1, n-1)
    assert m*r1 + l*r0 == 1
    # In A choose at least l-1 additional rows with rank >= 1/8.
    assert (n-1)*(1-F(1,4)/a) == l-F(1,2)
    # In B exactly one row is below 1/2, and at least l-1 of the
    # others receive ranks >= 3/4 after the first common zero.
    high0 = max(F(0), (2*a-F(3,4))/(2*a-half))
    assert high0 == max(F(0), half-F(1,n-2))
    for zeros in (l-1, l):
        assert (n-1-zeros)*half + zeros*high0 >= l-1
    # Over all real b >= n the two inequalities below are weakest at b=n.
    assert 1-F(1, n) >= half
    last = F(n-1) if n >= 5 else F(2)+F(1, n)
    assert last*(1-F(1, n)) >= F(n, 2)
    assert g(F(n), a) == g(F(n), 1-a)


def score(b, n):
    return (n-1)*(2-1/b-1/b**2) - b*(n+1-b)


def cutoff(n):
    left, right = F(n-1), F(n)
    assert score(left, n) < 0 < score(right, n)
    for _ in range(42):
        mid = (left+right)/2
        if score(mid, n) >= 0:
            right = mid
        else:
            left = mid
    assert score(left, n) < 0 <= score(right, n)
    assert right - left == F(1, 2**42)
    assert left-(n-1) > 1/left
    assert 2*(1-1/left)*(1+F(n-3, 2)/left**2) > n+1-left
    assert fair(right, n) > 0
    return left, right


def finite_error(b, n, j):
    # The projection keeps the first j digits. For j >= 4
    # the finite and infinite couplings have the same signs.
    assert n % 2 and j >= 4 and score(b, n) >= 0
    rank = (2**(j-1)*F(n-1, 2*n)) % 1
    return 2*g(b, rank)/(b*(2*b)**(j-1))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    for n in range(3, 202, 2):
        check_splits(n)
        lo, hi = cutoff(n)
        if n in (3, 5, 7, 9, 11, 101, 201):
            print("order", n, "cutoff", format(float(hi), ".9f"),
                  "enclosure", lo, hi)
    print("Odd orders with both rank partitions checked", 100)
    for b in [F(3), F(13, 4), F(7, 2), F(4), F(5), F(6), F(7), F(10)]:
        assert fair(b, 3) == (b-1)*(2*b-5)/(6*b*(2*b-1))
        for n in range(3, min(10, int(b)+1), 2):
            delta = fair(b, n)
            assert delta > 0
            print("base", b, "order", n, "D", delta)
