"""Checks on the optical reconstruction and the exceptional norming threshold.

The vector actions are computed in sigma on a complex circle and in the
tortoise variable from the two absolute slopes. The double commutation
example is independently shot without using its solution formula.
"""
import cmath as cm
import math as m
from checks import trap


def schwarzschild_branches(u, gap):
    """d_-, d_+ for u=y^2(1-2y), y=1/R and gap=sqrt(1-27u)."""
    delta = (2/3)*m.asin(gap)
    a, b = 2*m.sin(delta/2)**2, m.sqrt(3)*m.sin(delta)
    left, right = (2-a+b)/6, (2-a-b)/6
    assert max(abs(y*y*(1-2*y)-u) for y in (left,right)) < 1.e-15
    return left*u*(b-a), right*u*(a+b)


def abel_integrals(E, count):
    """Return A[S0] and A[u D0] with both endpoint singularities removed."""
    ec = 1/27
    ds = (m.pi/2)/count
    total, reciprocal = [], []
    for j in range(count):
        theta = (j+.5)*ds
        v = m.sqrt(ec-E)*m.cos(theta)
        u = ec-v*v
        a, b = schwarzschild_branches(u, v/m.sqrt(ec))
        total.append(2*v*(a+b))
        reciprocal.append(2*v*u*(1/a+1/b))
    return ds*m.fsum(total), ds*m.fsum(reciprocal)


def branch_action(E, h, count=512):
    values = [abel_integrals(E+i*h, count) for i in (-2,-1,0,1,2)]
    a,b,c,d,e = [x for x,y in values]
    second = (-a+16*b-30*c+16*d-e)/(12*h**2)
    return second/24-values[2][1]/8


def vector_contour(E, radius=.9, count=1024):
    total = []
    for j in range(count):
        v = radius*cm.exp(2j*m.pi*j/count)
        sigma = m.acosh(2)+v
        sh, ch = cm.sinh(sigma), cm.cosh(sigma)
        r = 1+ch
        u = sh**2/r**4
        b = ch/(2*sh)-sh/r
        db = -0.5/sh**2-ch/r+(sh/r)**2
        q = 1-E/u
        dq = 4*b*E/u
        ddq = (4*db-16*b*b)*E/u
        vv = db+b*b-.25
        assert (-q/v**2).real > 0
        p0 = -1j*v*cm.sqrt(-q/v**2)
        p2 = (vv/2+ddq/(8*q)-5*dq*dq/(32*q*q))/p0
        total.append(-1j*m.pi*v*p2)
    return sum(total)/count


def check_optical():
    for E in (.025, .030, .034):
        contour = vector_contour(E)
        a = branch_action(E, 4.e-5)
        b = branch_action(E, 2.e-5)
        diff = max(abs(a-contour), abs(b-contour))
        print(f"Vector J2 at E={E:g}: circle {contour.real:.11g}, Abel {b:.11g}, "
              f"max error {diff:.3g}")
        assert diff < 2.e-8
    for gap in (.03, .4, .94):
        u = (1-gap*gap)/27
        a, b = schwarzschild_branches(u, gap)
        total, density = a+b, 1/a+1/b
        delta = m.sqrt(total**2-4*total/density)
        assert abs(2*a-total-delta) < 1.e-12
        assert abs(2*b-total+delta) < 1.e-12


def commutation(angular, lam, gamma, step, end=64.):
    """Propagate exp(-(L+lambda)*sigma) times Y/y and (Y/y)'.

    This uses only the deformed potential and the fixed comparison
    function y. The closed form for the transformed Y is not used.
    """
    s = 1.e-7
    a = angular+lam
    b = lam+.5
    k = (angular**2-lam**2-2*gamma)/4
    u, v = m.exp(-a*s)*(1+k*s*s), m.exp(-a*s)*2*k*s

    def rhs(s, u, v):
        t = m.tanh(s)
        logy = .5/t-b*t
        p = m.cosh(s)**(-2*lam)
        logd = gamma*t*p/(1+gamma*(1-p)/(2*lam))
        potential = -2*(2*logy*logd-logd**2)
        return v-a*u, (angular**2-lam**2+potential)*u-(2*logy+a)*v

    while s < end:
        h = min(.02*s, step, end-s)
        u1,v1 = rhs(s,u,v)
        u2,v2 = rhs(s+h/2,u+h*u1/2,v+h*v1/2)
        u3,v3 = rhs(s+h/2,u+h*u2/2,v+h*v2/2)
        u4,v4 = rhs(s+h,u+h*u3,v+h*v3)
        u += h/6*(u1+2*u2+2*u3+u4)
        v += h/6*(v1+2*v2+2*v3+v4)
        s += h
    return 2*angular*2**lam*u


def check_first_difference():
    """Recover the leading outer coefficient from the two branch equations.

    Use exact Taylor series in s=sqrt(u). On the inner branch, 2b=1/(s*l').
    On the outer branch, store s*r' to remove its simple pole.
    """
    from fractions import Fraction as F
    from check_geometry import add, multiply, derivative

    def sub(a, b):
        return add(a, multiply(-1, b))

    def inv(a):
        y = [F(1)/a[0]]
        for k in range(1, order+2):
            y.append(-sum(a[j]*y[k-j] for j in range(1, min(k+1, len(a))))/a[0])
        return y

    def compose(poly, arg):
        row = [0]
        for x in reversed(poly):
            row = add([x], multiply(row, arg))[:order+2]
        return row

    def inner(l, x):
        dx = compose(derivative(x), l)
        ddx = compose(derivative(derivative(x)), l)
        assert dx[0] == 0
        regular = add(multiply(p, ddx), multiply(p*p, dx, dx), [-(p-F(1, 2))**2])
        return add(multiply(derivative(l), regular), multiply(p, dx[1:]))

    def slopes(l, sr):
        return multiply([0, 0, 2], sub(inv(derivative(l)), [0]+inv(sr)))

    count = 0
    for order in (3, 5, 7, 9, 11):
        for p in (F(i, 2) for i in range(1, 7)):
            for c, d, g in ((F(2), F(1, 3), 0), (F(3, 2), 0, F(-2, 5)),
                            (F(5, 4), F(-3, 7), F(4, 9))):
                l1, sr1 = [0, c, 0, F(-1, 5)], [-1, F(2, 7), F(1, 3)]
                shift = [0]*order+[d, 0, F(1, 7)]
                l2 = add(l1, shift)
                sr2 = add(sr1, [0]+derivative(shift))
                x1 = [0, 0, F(2, 9), 0, F(-1, 5)]
                x2 = add(x1, [0]*(order-1)+[g, 0, F(2, 3)])
                ds = sub(slopes(l2, sr2), slopes(l1, sr1))
                assert not any(ds[:4])
                duu = [F(k*(k-2), 4)*ds[k] for k in range(4, order+2)]
                # Solve 12 Delta T + d_u^2 Delta S = 0 for Delta(r' D(r)).
                outer = add(sub(inner(l2, x2), inner(l1, x1)), multiply(F(1, 6), duu))
                # D_1(r_1)=s/3. Undo the outer slope before extracting the term.
                change = multiply(inv(sr2), sub([0]+outer, multiply([0, F(1, 3)], sub(sr2, sr1))))
                expected = order*(order**2-1)*d/(12*c*c)-(order-1)**2*p*c**(order-2)*g
                assert not any(change[:order-2]) and change[order-2] == expected
                count += 1
    print(f"First difference of the metric: {count} exact branch expansions passed.")


def check_norms():
    lam = .25
    def density(s):
        p = m.cosh(s)**(-2*lam)
        den = 1+gamma*(1-p)/(2*lam)
        return m.tanh(s)*p/den**2
    for gamma in (0., .5):
        val = trap(density, 0., 64., 160000)
        assert abs(val-1/(2*lam+gamma)) < 2.e-8
        print(f"lambda=1/4, gamma={gamma:g} squared norm={val:.10g}")
    for angular in (lam, .5, 1.5, 4.):
        vals = [commutation(angular, lam, gamma, step)
                for gamma in (0., .5) for step in (.004, .002)]
        print(f"  L={angular:g}, F(L)={vals[-1]:.11g}, spread={max(vals)-min(vals):.3g}")
        assert max(vals)-min(vals) < 1.e-8
        if angular == lam:
            assert max(map(abs, vals)) < 1.e-8
        else:
            assert min(vals) > 0
    for gamma in (0., .5):
        step = 1.e-4
        deriv = (commutation(lam+step,lam,gamma,.002)
                 - commutation(lam-step,lam,gamma,.002))/(2*step)
        assert abs(deriv-2**(-lam)) < 1.e-6
        print(f"  gamma={gamma:g}, F'(lambda)={deriv:.11g}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    check_optical()
    check_first_difference()
    check_norms()
