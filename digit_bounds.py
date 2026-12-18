"""Exact bounds on constant-sum couplings of Bernoulli digit series.

Run with Python 3.10 or later. All decisions use integers or fractions.
The five columns form a partition. A surviving case is left undecided.
"""
from collections import Counter
from fractions import Fraction as F
from functools import lru_cache
from itertools import product
from math import gcd

KINDS = ("prefix", "rounding", "tail", "conditional", "undecided")


@lru_cache(maxsize=12000)
def interval(b, p, t, depth):
    """Enclose G(t) by expanding the quantile recursion along one branch."""
    if not (0 < p < 1 and 0 <= t <= 1 and depth >= 0):
        raise ValueError((p, t, depth))
    a, d = p.numerator, p.denominator
    x, y = t.numerator, t.denominator
    v, den = 0, y
    for _ in range(depth):
        v = b*d*v + (b-1)*min(a*x, (d-a)*(y-x))
        den *= b*d
        if d*x <= (d-a)*y:
            x, y = d*x, (d-a)*y
        else:
            x, y = d*x-(d-a)*y, a*y
    return F(v, den), F(d*v + min(a*x, (d-a)*(y-x)), d*den)


def direct(b, p, t, depth):
    """Enumerate all prefix intervals in quantile order, independently."""
    need = t
    lo = hi = F(0)
    for word in product((0, 1), repeat=depth):
        count = sum(word)
        mass = p**count*(1-p)**(depth-count)
        left = sum(F(digit*(b-1), b**i) for i, digit in enumerate(word, 1))
        used = min(mass, need)
        # For a cut prefix block keep either the mean or the most
        # favorable arrangement supported in its interval.
        lo += used*(p - left - p/b**depth)
        hi += used*(p - left) - max(F(0), used - mass*(1-p))/b**depth
        need -= used
        if need == 0:
            break
    assert need == 0
    return lo, hi


def residues(b, p, n):
    """All nonzero residues up to a return or the first repetition."""
    a, d = p.numerator, p.denominator
    r = (n*a) % d
    visited = {0}
    while r not in visited:
        visited.add(r)
        yield r
        r = (n*a + b*r) % d


def conditional(b, p, n, depth):
    t = (n*p) % 1
    s = t*(1-t)/n
    left, right = t-s/(1-p), t+s/p
    assert 0 <= left <= right <= 1
    low = interval(b, p, left, depth)
    high = interval(b, p, right, depth)
    return (b-1)*s, tuple((1-p)*x+p*y for x, y in zip(low, high))


def classify(b, p, n, depth=5, *, check=False):
    a, d = p.numerator, p.denominator
    residues_here = list(residues(b, p, n))
    sufficient = all(b*(d-r) <= (n-1)*a and b*r <= (n-1)*(d-a)
                     for r in residues_here)
    if any((b-1)*(d-r) > n*a or (b-1)*r > n*(d-a) for r in residues_here):
        assert not sufficient
        return "prefix"
    if sufficient and not check:
        return "rounding"
    for r in residues_here:
        t = F(r, d)
        if (b-1)*t*(1-t) > n*interval(b, p, t, depth)[1]:
            assert not sufficient
            return "tail"
    rhs, (_, bound) = conditional(b, p, n, depth)
    if rhs > bound:
        assert not sufficient
        return "conditional"
    return "rounding" if sufficient else "undecided"


def controls():
    count = 0
    for b in (3, 5, 10):
        for p in (F(1, 4), F(1, 3), F(1, 2), F(4, 7)):
            for depth in range(6):
                for j in range(17):
                    t = F(j, 16)
                    lo, hi = interval(b, p, t, depth)
                    assert (lo, hi) == direct(b, p, t, depth), (b, p, t, depth, lo, hi, direct(b,p,t,depth))
                    assert (lo, hi) == interval(b, 1-p, 1-t, depth)
                    nl, nh = interval(b, p, t, depth+1)
                    assert 0 <= lo <= nl <= nh <= hi
                    count += 1
    print("Independent quantile intervals, reflection and nesting", count)
    for b in range(3, 15):
        for n in range(2, 2*b+2):
            k = classify(b, F(1, 2), n, check=True)
            yes = n % 2 == 0 or n > b
            assert (k == "rounding") == yes and k != "undecided"
    print("Fair digit controls passed")


def scan():
    total = Counter()
    for b in range(3, 15):
        table = Counter()
        for d in range(2, 19):
            for a in range(1, d//2+1):
                if gcd(a, d) != 1:
                    continue
                p = F(a, d)
                for n in range(2, (b*d+a-1)//a+1):
                    k = classify(b, p, n, check=True)
                    assert classify(b, 1-p, n) == k
                    table[k] += 1
        print(b, *[table[k] for k in KINDS], sum(table.values()))
        total.update(table)
    print("all", *[total[k] for k in KINDS], sum(total.values()))


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    controls()
    print("base", *KINDS, "total")
    scan()
    for b, p, n in [(3, F(1, 3), 4), (3, F(3, 16), 4), (3, F(4, 13), 3)]:
        t = (n*p) % 1
        lhs, cond = conditional(b, p, n, 5)
        print("case", b, p, n, classify(b, p, n), "test value", lhs)
        print("tail interval", *interval(b, p, t, 5))
        print("conditional interval", *cond)
