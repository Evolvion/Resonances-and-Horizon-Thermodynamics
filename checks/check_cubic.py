"""Independent barrier-top check of the five-dimensional scalar inverse.

Use the derivatives of the tortoise-coordinate wave equation. All exact
examples use rational arithmetic, including U''' squared. The forward
calculation never forms the local parameters a, c, s, t of the inverse.
Run with python3 -B check_cubic.py.
"""
from fractions import Fraction as Q
from itertools import combinations, combinations_with_replacement
from math import comb, sqrt

from check_geometry import add, derivative, multiply, value
from check_poles import multiply as product_series, quotient
from checks import root


def shift(poly, center):
    """Polynomial at center+t as a jet through t**4."""
    return [sum(c*comb(j, k)*center**(j-k) for j, c in enumerate(poly) if j >= k)
            for k in range(5)]


def second_z(jet, g):
    """d_z^2 = G d_v^2 + G'/2 d_v with G=(dv/dz)^2=P^2/H."""
    return add(product_series(g, derivative(derivative(jet))),
               [t/2 for t in product_series(derivative(g), derivative(jet))])[:len(jet)-2]


def forward(m, h, vc):
    """Return Omega squared, u and X_N at three physical overtone labels.

    Use the second barrier correction in the wave coordinate z,
    with W=(H^(1/4))_zz / H^(1/4) - U. The formulas use L=ell+1.
    """
    p = shift([-4*m*m, 0, 4], vc)
    h = shift(h, vc)
    assert vc > m and h[0] > 0
    potential = quotient(p, h)
    g = quotient(product_series(p, p), h)
    uc = potential[0]
    assert abs(potential[1]) < 1.e-13
    second = second_z(potential, g)
    u2 = second[0]
    u3sq = g[0]*second[1]**2
    u4 = second_z(second, g)[0]
    u = -u2/(2*uc**2)
    assert u > 0
    w = (g[0]*(h[2]/(2*h[0])-3*h[1]**2/(16*h[0]**2))
         + g[1]*h[1]/(8*h[0])-uc)
    corrections = {}
    for j in (0, 1, 3):
        n2 = Q((2*j+1)**2, 4)
        e2 = w + u4*(Q(1, 4)+n2)/(8*u2) - u3sq*(7+60*n2)/(288*u2**2)
        corrections[j] = (e2/uc + u*n2)/2
    return uc, u, corrections


def invert(uc, u, first, second):
    """Only two labeled real corrections and the two spacings enter here."""
    i, xi = first
    j, xj = second
    ni, nj = Q((2*i+1)**2, 4), Q((2*j+1)**2, 4)
    a2 = (xi-xj)/(ni-nj)
    a0 = xi-a2*ni
    s, t = (4+2*a2+u)/6, 4*a0
    z = 7*s-5*t
    disc = z*z-32*(s-t)
    assert s > t and z > 0 and disc > 0
    vc, m2 = u*z/(32*uc), u**2*disc/(1024*uc**2)
    assert vc**2 > m2
    v = [-vc, 1]
    h = add([-4*m2/uc, 0, 4/uc],
            [u*x/uc for x in multiply(v, v)], multiply(8, v, v, v))
    return m2, vc, h


def rational_check(m, h, vc):
    """Certify stationarity and coefficient equality without taking roots."""
    p = vc**2-m**2
    assert 2*vc*value(h, vc) == p*value(derivative(h), vc)
    uc, u, values = forward(m, h, vc)
    assert all(isinstance(x, Q) for x in (uc, u, *values.values()))
    for first, second in combinations(values.items(), 2):
        m2, center, result = invert(uc, u, first, second)
        assert all(isinstance(x, Q) for x in (m2, center, *result[:3]))
        assert (m2, center, result) == (m**2, vc, h)
    return uc, u, values


def exact_examples():
    # y_c=1. The log derivative constraint fixes m in terms of b_i=1/(1+q_i).
    count = 0
    for b in combinations_with_replacement([Q(i, 10) for i in (7, 8, 9, 10)], 3):
        m = (1-1/(sum(b)-1))/2
        h = multiply(8, *[[m+1/x-1, 1] for x in b])
        uc, u, values = rational_check(m, h, 1-m)
        if all(x == 1 for x in b):
            assert uc == 1/(16*m) and u == 2
            assert values[0] == Q(1, 16) and values[1] == -Q(11, 16)
        count += 1
    # H/8 = 8(v^2-1)+v(v-3)^2 has one real root and a unique exterior peak.
    uc, u, _ = rational_check(Q(1), list(map(Q, (-64, 72, 16, 8))), Q(3))
    assert uc == Q(1, 16) and u == Q(3, 2)
    assert count == 20
    print(f"5D: {3*(count+1)} exact inversions, {count} charge triples and one other cubic.")


def asymmetric():
    m = .5
    offsets = (.3, 1.7, 4.2)
    h = multiply(8, *[[m+q, 1] for q in offsets])
    dh = derivative(h)
    vc = root(lambda v: 2*v*value(h, v)-(v*v-m*m)*value(dh, v), m, 30.)
    uc, u, x = forward(m, h, vc)
    m2, center, recovered = invert(uc, u, (0, x[0]), (1, x[1]))
    fitted = sqrt(m2)
    roots = [root(lambda v: value(recovered, v), lo, hi)
             for lo, hi in ((-1., -.5), (-3., -1.5), (-6., -4.))]
    qfit = [-v-fitted for v in roots]
    area_ratio = sqrt(value(recovered, fitted)/value(h, m))
    temp_ratio = fitted/(m*area_ratio)
    errors = [abs(fitted/m-1), abs(area_ratio-1), abs(temp_ratio-1), abs(center/vc-1)]
    errors.extend(abs(a/b-1) for a, b in zip(qfit, offsets))
    errors.extend(abs(a/b-1) for a, b in zip(recovered, h))
    assert max(errors) < 1.e-10
    print(f"5D: Omega={sqrt(uc):.12f}, u={u:.12f}, X_1/2={x[0]:.12f}, X_3/2={x[1]:.12f}")
    print(f"5D: m={fitted:.13f}, B={4*fitted:.13f}, offsets={qfit}, max relative error={max(errors):.3g}")


if __name__ == '__main__':
    exact_examples()
    asymmetric()
