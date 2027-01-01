"""Independent contour and rational checks for the finite-order quartic inversion.

Run with Python 3.9+ and no third-party packages.  The contour calculation uses
the original sigma equation, not the polynomial normal form of quartic.tex.
"""
import cmath as cm
import math
from fractions import Fraction as F


def close(actual, expected, tolerance=3e-8):
    if abs(actual - expected) > tolerance * max(1, abs(expected)):
        raise ArithmeticError(f"{actual!r} differs from {expected!r}")


def orbit(m, charges):
    """Solve the stationarity equation for y=v+m, strictly outside y=2m."""
    def derivative(y):
        return 1 + y / (y - 2*m) - sum(y / (y + q) for q in charges)

    lo, hi = 2*m, 8*m + 4*max(charges)
    if derivative(hi) >= 0:
        raise ArithmeticError("No exterior bracket")
    for _ in range(90):
        mid = (lo + hi) / 2
        if derivative(mid) > 0:
            lo = mid
        else:
            hi = mid
    y = (lo+hi) / 2
    pc = y * (y - 2*m)
    omega2 = pc / math.prod(y + q for q in charges)
    curvature = -1/y**2 - 1/(y-2*m)**2 + sum(1/(y+q)**2 for q in charges)
    return math.acosh((y-m)/m), pc, omega2, -pc * curvature / 2


def geometry(m, charges, cubic):
    """Return orbit data and the value and two log derivatives of H."""
    if cubic is None:
        def stu(y):
            return (math.prod(y+q for q in charges),
                    sum(1/(y+q) for q in charges),
                    -sum(1/(y+q)**2 for q in charges))
        return orbit(m, charges), stu

    # Non-STU cases with m=3/4, v_c=5/4, P_c=Omega^2=u=d=1.
    # For -1/5 <= cubic <= 0, F is positive.  On -1/2 < w < 0
    # we have 2F+wF' > 0 and p' > 0.  On w >= 0 all coefficients
    # of (2F+wF')p-wFp' are positive.  Thus U has one critical point.
    if not (m == 0.75 and -0.2 <= cubic <= 0):
        raise ValueError("Unexpected monic quartic parameters")

    def quartic(y):
        w = y-2
        h = 1+2.5*w+2*w*w+cubic*w**3+w**4
        first = (2.5+4*w+3*cubic*w*w+4*w**3)/h
        return h, first, (4+6*cubic*w+12*w*w)/h-first**2

    return (math.acosh(5/3), 1., 1., 1.), quartic


def actions(m, orbit_data, polynomial, radius=0.235, steps=768):
    """Integrate Taylor coefficients in epsilon on a complex sigma circle.

    Return the first three nonconstant classical coefficients, the scalar
    second action and its first derivative, and the test Maxwell second action.
    """
    center, _, omega2, u = orbit_data
    terms = [[] for _ in range(6)]
    for i in range(steps):
        z = radius * cm.exp(2j * math.pi*i/steps)
        sig = center + z
        y = m*(1 + cm.cosh(sig))
        dy = m*cm.sinh(sig)
        d2y = y-m
        p = y*(y-2*m)
        h, first, second = polynomial(y)
        ratio = omega2*h/p
        slope = first - 1/y - 1/(y-2*m)
        curvature = 1/y**2 + 1/(y-2*m)**2 + second
        logder = dy*slope
        logder2 = d2y*slope + dy*dy*curvature
        qprime = -ratio*logder
        root = -1j*z*cm.sqrt((ratio-1)/(z*z))
        scalar_v = -m*m/(4*p)
        maxwell_v = -0.25 - logder2/4 + logder**2/16

        # The integrated second coefficient omits a total derivative.
        phase = qprime**2/(32*root**5)
        values = (
            -ratio/(2*root),
            -ratio**2/(8*root**3),
            -ratio**3/(16*root**5),
            scalar_v/(2*root) + phase,
            scalar_v*ratio/(4*root**3) + phase*(2 + 5*ratio/(2*root**2)),
            maxwell_v/(2*root) + phase,
        )
        for row, value in zip(terms, values):
            row.append(-1j*math.pi*z*value/steps)
    result = []
    for row in terms:
        close(math.fsum(x.imag for x in row), 0)
        result.append(math.fsum(x.real for x in row))
    close(result[0], -math.pi/(2*math.sqrt(u)))
    return result


def mode(coeff, n):
    """Solve the action identity at N=n+1/2, then take the square root."""
    a1, a2, a3, b0, b1, maxwell = coeff
    order = n + 0.5
    e1 = 1j*math.pi*order/a1
    e2 = -(a2*e1**2 + b0)/a1
    e3 = -(2*a2*e1*e2 + a3*e1**3 + b1*e1)/a1
    e2_m = -(a2*e1**2 + maxwell)/a1
    real = (e2/2 - e1**2/8).real
    imag = (e3/2 - e1*e2/4 + e1**3/16).imag/order
    return real, imag, (e2-e2_m).real


def recover_delta(u, first, second, damping):
    """Use only two real L^-1 coefficients and a single L^-2 damping term.

    The arguments are (overtone index, coefficient) pairs, with the
    damping coefficient divided by N and the frequency divided by Omega.
    """
    i, ai = first
    j, aj = second
    k, y = damping
    assert i != j
    ni, nj, nk = ((idx+0.5)**2 for idx in (i, j, k))
    a2 = (aj-ai)/(nj-ni)
    a0 = ai-ni*a2
    r = -2*a2-u
    s, t = 2*(1-r)/3, 16*a0
    cstar = 1-5*t+35*(4*s*t-s*s-t*t)/16
    kstar = 5*t-3*s+(35*s*s-70*s*t+15*t*t)/8
    intercept = -r*(t+2)+2*cstar+6*kstar+8*nk*(r*r-cstar)
    return (16*math.sqrt(u)*y-intercept)/(28+80*nk)


def check_exterior(name, m, charges, cubic=None):
    orbit_data, polynomial = geometry(m, charges, cubic)
    center, pc, omega2, u = orbit_data
    coeff = actions(m, orbit_data, polynomial)
    for x, y in zip(coeff, actions(m, orbit_data, polynomial, radius=0.31, steps=512)):
        close(x, y)
    a, b, dif = mode(coeff, 0)
    a_next, b_next, dif_next = mode(coeff, 1)
    close(dif, dif_next)
    a2, b2 = (a_next-a)/2, (b_next-b)/2
    a0, b0 = a-a2/4, b-b2/4
    a_high, b_high, _ = mode(coeff, 3)
    close(a_high, a0 + a2*3.5**2)
    close(b_high, b0 + b2*3.5**2)
    # Do not supply the withheld damping coefficients to the inversion.
    reals = [(0, a), (1, a_next), (3, a_high)]
    for i, first in enumerate(reals):
        second = reals[(i+1) % len(reals)]
        for damping in ((0, b), (1, b_next), (3, b_high)):
            sparse = recover_delta(u, first, second, damping)
            close(math.sqrt(u*sparse/omega2), m)
    if cubic is None and not any(charges):
        for x, y in zip((a0, a2, b0, b2),
                        (29/432, -5/36, 1415/15552-1/9, -235/3888)):
            close(x, y)
    r = -2*a2-u
    s, t = 2*(1-r)/3, 16*a0
    c0 = r*r-2*math.sqrt(u)*b2
    delta = (1-5*t + 35*(4*s*t-s*s-t*t)/16 - c0)/10
    recovered = math.sqrt(u*delta/omega2)
    close(recovered, m)
    k = 5*t-3*s+8*delta + (35*s*s-70*s*t+15*t*t)/8
    close(16*math.sqrt(u)*b0, -r*t+2*c0+6*k-2*r)

    # Reconstruct P_c with the second probe before using its true value.
    recovered_pc = recovered**2/(1+2*u-4*dif)
    close(recovered_pc, pc)
    d = omega2*recovered_pc/u
    x = 4*d - 2*(t-s)
    close((x+2*(t-s))*((3*s-t+2*x)**2-16*x), 64*delta*x)
    c = math.sqrt(1+delta/d)
    signed_a = (3*s-t+2*x)/(4*c)
    close(signed_a**2, x)
    if cubic is not None:
        close(signed_a, cubic)
    vc = c*math.sqrt(recovered_pc)
    close(vc, m*math.cosh(center))
    for v in (2*m, vc, 4*vc):
        w = (v-vc)/math.sqrt(recovered_pc)
        h = 1 + 2*c*w + w*w + u*w*w*(1+signed_a*w+d*w*w)
        close(recovered_pc*h/omega2, polynomial(v+m)[0])
    print(f"{name:20s} m = {recovered:.10g}    P_c = {recovered_pc:.10g}")


def check_ambiguity():
    """Exact rational brackets for two distinct positive-charge geometries."""
    # The first metric has v_c=17, m=8, P_c=225 and h=prod(1+z_i*w).
    z = [F(i, 75) for i in (44, 43, 42, 41)]
    h = [F(1)]
    for zi in z:
        h = [x+zi*y for x, y in zip(h+[0], [0]+h)]
    c, u = h[1]/2, h[2]-1
    a, d = h[3]/u, h[4]/u
    if c != F(17, 15) or u <= 0:
        raise ArithmeticError("Unexpected rational seed")
    s = 2*c*a+d-5*a*a/4
    t = 2*c*a+3*d-7*a*a/4
    deltas = []
    for alpha in (a, a+F(1, 10**10)):
        dd = (t-s)/2+alpha**2/4
        cc = (3*s-t+2*alpha**2)/(4*alpha)
        if not (dd > 0 and cc > 1 and alpha > 0):
            raise ArithmeticError("Nonphysical quartic")
        if (2*cc*alpha+dd-5*alpha**2/4, 2*cc*alpha+3*dd-7*alpha**2/4) != (s,t):
            raise ArithmeticError("Lower-order coefficients changed")

        def polynomial(w):
            return 1+2*cc*w+w*w+u*w*w*(1+alpha*w+dd*w*w)

        previous = None
        for wi in sorted(-1/zi for zi in z):
            lo, hi = wi-F(1, 100), wi+F(1, 100)
            if previous is not None and previous >= lo:
                raise ArithmeticError("Root intervals overlap")
            if polynomial(lo)*polynomial(hi) >= 0:
                raise ArithmeticError("Lost a real root")
            if not (hi+cc < 0 and (hi+cc)**2 > cc**2-1):
                raise ArithmeticError("Not a strictly positive charge")
            previous = hi
        deltas.append(dd*(cc**2-1))
    if deltas[0] == deltas[1]:
        raise ArithmeticError("Degenerate nonextremality check")
    print("Exact rational brackets certify distinct positive charges and unequal m.")


if __name__ == "__main__":
    for item in (
        ("Schwarzschild", 1., (0., 0., 0., 0.)),
        ("Reissner-Nordstrom", 0.5, (0.5, 0.5, 0.5, 0.5)),
        ("Kaluza-Klein", 0.5, (0., 0., 0., 3.)),
        ("Two nonzero", 1., (0., 0., 4., 4.)),
        ("Three nonzero", 5/(3*math.sqrt(3)),
         tuple(5/(3*math.sqrt(3))*q for q in (0., 8., 0.8, 0.8))),
        ("Four distinct", 0.7, (0.1, 0.4, 1.2, 4.)),
        ("Rational seed", 8., tuple(25*(45/i-1) for i in (44, 43, 42, 41))),
        ("Quartic a = 0", 0.75, (), 0.),
        ("Quartic a = -1/5", 0.75, (), -0.2),
    ):
        check_exterior(*item)
    check_ambiguity()
    print("Quartic comparisons passed, including 81 single-damping inversions.")
