"""Verify finite assignments for the conditional ranks of three fair rows."""
from fractions import Fraction as F
from math import comb

PLAN5 = (
    (0, 18, 2, 2),
    (0, 19, 1, 1),
    (1, 17, 4, 2),
    (1, 19, 2, 1),
    (2, 20, 0, 2),
    (2, 20, 1, 1),
    (3, 16, 3, 3),
    (4, 17, 4, 1),
    (4, 18, 0, 1),
    (4, 19, 5, 1),
    (5, 12, 9, 2),
    (5, 13, 9, 1),
    (6, 15, 8, 3),
    (7, 10, 10, 2),
    (7, 21, 1, 1),
    (8, 12, 6, 1),
    (8, 13, 5, 2),
    (9, 14, 7, 3),
    (10, 11, 6, 1),
    (11, 11, 6, 1),
)


def coefficients(indices, depth, origin):
    """Coefficients of the cleared sign polynomial at b=origin+t."""
    a = [0]*(depth+2)
    a[-1], a[-2] = 1, -4
    for index in indices:
        assert 0 <= index < 2**depth
        for i in range(depth):
            if (index >> i) & 1:
                a[i+1] += 2
                a[i] -= 2
    out = [sum(a[j]*comb(j,k)*origin**(j-k)
               for j in range(k, depth+2))
           for k in range(depth+2)]
    # Independent evaluation using the left endpoint of the cylinder.
    for offset in range(depth+2):
        b = origin+offset
        y = F(0)
        for index in indices:
            for j, u in enumerate(format(index, f"0{depth}b"), 1):
                if u == '1':
                    y += (b-1)/b**j
        assert b**depth*(2*y+b-4) == sum(v*offset**j for j,v in enumerate(out))
    return out


def prove(plan, depth, origin):
    d = 2**depth
    first = [0]*((2*d+2)//3)
    last = [0]*((d+2)//3)
    amounts = []
    for i,j,k,w in plan:
        assert all(type(m) is int and m >= 0 for m in (i,j,k,w))
        assert w > 0
        first[i] += w
        first[j] += w
        last[k] += w
        amounts.append(coefficients((i,j,k), depth, origin))
    assert sum(first) == 2*d and sum(last) == d
    assert first == [min(3,2*d-3*i) for i in range(len(first))]
    assert last == [min(3,d-3*i) for i in range(len(last))]
    minima = [min(col) for col in zip(*amounts)]
    assert min(minima) > 0
    print("depth", depth, "base", origin, "rows", len(plan))
    print("multiplicities", *first, "and", *last)
    print("coefficient minima", *minima)
    return minima


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run with assertions enabled")
    assert prove(PLAN5, 5, F(8,3))[0] == F(238,729)
