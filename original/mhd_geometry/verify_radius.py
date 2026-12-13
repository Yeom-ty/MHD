"""Closed-line stability radii. Exact rational bounds, Python >= 3.8."""
from fractions import Fraction as Q
from math import isqrt
from decimal import Decimal, localcontext, ROUND_CEILING


def radical(x):
    assert x >= 0
    d = 10**18
    k = isqrt(x.numerator * d * d // x.denominator)
    lo, hi = Q(k, d), Q(k+1, d)
    assert lo*lo <= x < hi*hi
    return lo, hi


def check(e, r):
    assert 0 < e < 1 and 0 < r <= e/2
    rho = e/2 + r
    assert 8*rho*rho < 1
    R = radical(1-4*rho*rho)[0]
    H = (1+R)/2
    Jlo, Jhi = radical(1-e*e)
    F = 2+(2+2*e*rho/H)/R
    D = F-4/Jhi
    G = (4+2/Jlo)*r
    C = rho*(1+2*rho/R)/H
    K = (1+rho/H)/R
    P = 1+4*rho*rho
    T = ((1-2*rho)+P*(1+C*C)/(1-2*rho))/(1-e) + 1+P*K*K+4*rho*K
    bound = T*(D+radical(D*D+4*G*G)[1])/4
    assert D >= 0
    assert bound < Q(47, 100)
    return [T, D, G, bound]


def up(x):
    with localcontext() as ctx:
        ctx.prec = 60
        ctx.rounding = ROUND_CEILING
        y = (Decimal(x.numerator) / Decimal(x.denominator)).quantize(Decimal('0.00000001'))
        assert Q(y) >= x
        return str(y)


if __name__ == '__main__':
    print('epsilon radius T_upper D_upper G_upper Lambda_upper')
    for de, dr in [(2,128), (4,48), (8,40), (16,32)]:
        e, r = Q(1,de), Q(1,dr)
        print(e, r, *map(up, check(e,r)))
    print('All Lambda < 47/100. Therefore 1 - 2 Lambda > 3/50.')
