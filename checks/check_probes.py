"""Independent normalization checks for probes.tex. Standard Python 3 only.

The static ODE is solved from the regular endpoint. At the outer endpoint
the growing amplitude is extracted by a Wronskian projection, including
near L=0 where a plain large-distance amplitude would fail. No files are
read or written. These tests are checks of formulas, not proofs of them.
"""

import cmath as cm
import math as m


def determinant(angular, nu, normalization, profile, step=0.005, edge=36.0):
    """Return D(L) using profile(sigma) = (eta, 2 eta'/eta).

    normalization = lim eta/sqrt(sigma), and nu is the asymptotic
    exponent of eta. Integrate Phi=normalization*Y/eta to remove the
    logarithmic singularity.
    """
    mu = angular**2 - nu**2

    def rhs(s, value, slope):
        return slope, mu*value - profile(s)[1]*slope

    s = step*0.001
    v, w = 1+mu*s*s/4, mu*s/2
    while s < edge:
        h = min(step, s/10, edge-s)
        a, b = rhs(s, v, w)
        c, d = rhs(s+h/2, v+h*a/2, w+h*b/2)
        e, f = rhs(s+h/2, v+h*c/2, w+h*d/2)
        g, k = rhs(s+h, v+h*e, w+h*f)
        v += h*(a+2*c+2*e+g)/6
        w += h*(b+2*d+2*f+k)/6
        s += h
    eta, log_slope = profile(edge)
    projected = (v+(w+v*log_slope/2)/angular)/2
    return m.sqrt(2*m.pi*angular)*m.exp(-angular*edge)*eta*projected/normalization


def derivative(fn, x, h=0.0002):
    return (fn(x-2*h) - 8*fn(x-h) + 8*fn(x+h) - fn(x+2*h))/(12*h)


def bisect(fun, lo, hi):
    flo = fun(lo)
    assert flo*fun(hi) <= 0
    for _ in range(84):
        mid = (lo+hi)/2
        fm = fun(mid)
        if fm == 0:
            return mid
        if flo*fm > 0:
            lo, flo = mid, fm
        else:
            hi = mid
    return (lo+hi)/2


def simpson(fun, a, b, steps):
    assert steps % 2 == 0
    h = (b-a)/steps
    interior = m.fsum((4 if j % 2 else 2)*fun(a+j*h)
                      for j in range(1, steps))
    return h*(fun(a)+fun(b)+interior)/3


def action_integral(sqrt_u, peak, steps=192):
    """Compute I by integrating J_0(p^2), p = sqrt(U_c) x^4."""
    omega = sqrt_u(peak)

    def integrand(x):
        if x == 0 or x == 1:
            return 0.
        p = omega*x**4
        a = bisect(lambda s: sqrt_u(s)-p, 0, peak)
        b = bisect(lambda s: sqrt_u(s)-p, peak, 52)

        def cut(theta):
            s = a + (b-a)*m.sin(theta/2)**2
            return (b-a)*m.sin(theta)*m.sqrt(max(0., 1-(p/sqrt_u(s))**2))/2

        return 4*omega*x**3*simpson(cut, 0., m.pi, 640)

    return 4/m.pi*simpson(integrand, 0., 1., steps)


def four_dimensional(name):
    """M=1. RN and KK use Q²=3/4. The deformation changes the lapse."""
    if name in ("Schwarzschild", "deformed"):
        eps = 0.3 if name == "deformed" else 0.
        length, kappa = 0.5, m.exp(eps)/4
        exact_i = m.expm1(eps)/(2*eps) if eps else 0.5

        def sqrt_u(s):
            g = 1/m.cosh(s/2)**2
            return m.tanh(s/2)*g*m.exp(eps*g)/2

        def profile(s):
            t, g = m.tanh(s/2), 1/m.cosh(s/2)**2
            return m.sqrt(sqrt_u(s)), 0.5*g/t - t - eps*t*g
    else:
        delta, q = 0.5, 3.
        length, kappa = delta/2, (2/9 if name == "RN" else 0.25)
        exact_i = 2/3

        def sqrt_u(s):
            y = delta*(1+m.cosh(s))
            r2 = (y+0.5)**2 if name == "RN" else m.sqrt(y**3*(y+q))
            return delta*m.sinh(s)/r2

        def profile(s):
            dy, y = delta*m.sinh(s), delta*(1+m.cosh(s))
            dr = dy/(y+0.5) if name == "RN" else dy*(3/y+1/(y+q))/4
            return m.sqrt(sqrt_u(s)), 1/m.tanh(s) - 2*dr

    peak = bisect(lambda s: profile(s)[1], 0.01, 7.)
    integral = action_integral(sqrt_u, peak)
    assert abs(integral-exact_i) < 1.e-7
    values = []
    for h in (0.006, 0.003):
        def det(angular):
            return determinant(angular, -0.5, m.sqrt(kappa), profile, step=h)
        assert abs(det(0.5)) < 1.e-12
        values.append(derivative(det, 0.5)**2)
    assert abs(values[0]-values[1]) < 3.e-8
    slope2 = values[-1]
    result = m.pi*length*integral**2/slope2
    assert abs(result/kappa-1) < 6.e-7
    if name in ("RN", "KK"):
        target = m.pi/2 if name == "RN" else 4*m.pi/9
        assert abs(slope2-target) < 5.e-9
    print(f"{name:14s} I={integral:.9f}  D'(1/2)^2={slope2:.10f}  "
          f"kappa={result:.9f}  target={kappa:.9f}")


def tangherlini(dimension, rh, eps=0.):
    """Optionally deform the Tangherlini lapse by exp(eps*(rh/R)^d)."""
    d = dimension-3
    nu = (d-2)/2
    length = rh*2**(-2/d)
    kappa = d*m.exp(eps)/(2*rh)
    bv = kappa*rh**(d-1)

    def profile(s):
        u = d*s/2
        radius = rh*m.cosh(u)**(2/d)
        deform = eps/m.cosh(u)**2
        return (m.sqrt(m.tanh(u)*m.exp(deform)*radius**(d-2)),
                d/m.sinh(2*u) + (d-2-d*deform)*m.tanh(u))

    def transmission(angular):
        return determinant(angular, nu, m.sqrt(bv), profile)**2

    if dimension == 5:
        estimates = [m.pi*l/(2*transmission(l)) for l in (1.e-3, 1.e-4, 1.e-5)]
        assert abs(estimates[-1]/bv-1) < 3.e-5
        observed = (10*estimates[-1]-estimates[-2])/9
        print("D=5 threshold estimates", *(f"{value:.9f}" for value in estimates))
    else:
        # Extrapolate from four nontrivial angular solutions, since the
        # equation for Phi at exactly nu has constant regular solution.
        h = 0.001
        center = (4*(transmission(nu+h)+transmission(nu-h))
                  - transmission(nu+2*h)-transmission(nu-2*h))/6
        observed = 2*m.pi*nu*length**(2*nu)/center
    assert abs(observed/bv-1) < 1.e-8
    print(f"D={dimension} Tangherlini  Rh={rh:g}  eps={eps:g}  "
          f"Bv={observed:.10f}  target={bv:.10f}")


def axial_schwarzschild():
    """The continued axial dipole has Z=1/r at L=3/2."""
    def profile(s):
        radius, dr = 1+m.cosh(s), m.sinh(s)
        return m.sqrt(dr)/radius**2, 1/m.tanh(s)-4*dr/radius

    slope = derivative(lambda l: determinant(l, -1.5, 0.25, profile,
                                               step=0.0015), 1.5)
    recovered = m.pi*0.5**3/(3*slope**2)
    assert abs(recovered-4) < 2.e-8
    print(f"Axial Schwarzschild  kappa*Rh^4={recovered:.9f}  target=4")



def orbit_coefficients(q2, kk, overtone, count=512):
    """Integrate the first two Riccati actions on a complex orbit circle."""
    delta = m.sqrt(1-q2)
    rc = (3+m.sqrt(9-8*q2))/2
    u = 1-2*q2/rc**2
    uc = (1-2/rc+q2/rc**2)/rc**2
    if kk:
        charges = (0., 0., 0., 2*q2/delta)
        t = (2-u)/3
        center = m.acosh(2/(1-t)-1)
    else:
        charges = (1-delta,)*4
        center = m.acosh((rc-1)/delta)

    jp, jpp, j2s, j2v = 0j, 0j, 0j, 0j
    for k in range(count):
        v = 0.18*cm.exp(2j*m.pi*k/count)
        s = center+v
        sh, ch = cm.sinh(s), cm.cosh(s)
        y, dy, ddy = delta*(1+ch), delta*sh, delta*ch
        rad4 = m.prod(y+c for c in charges)
        opt = dy**2/rad4
        dr = sum(dy/(y+c) for c in charges)/4
        ddr = sum(ddy/(y+c)-(dy/(y+c))**2 for c in charges)/4
        b, db = ch/(2*sh)-dr, -0.5/sh**2-ddr
        q = 1-uc/opt
        dq = 4*b*uc/opt
        ddq = (4*db-16*b**2)*uc/opt
        scalar = -0.25/sh**2
        vector = db+b**2-0.25
        p = -1j*v*cm.sqrt(-q/v**2)
        weight = -1j*m.pi*v/count
        correction = ddq/(8*q)-5*dq**2/(32*q**2)
        jp -= weight/(2*p*opt)
        jpp -= weight/(4*p**3*opt**2)
        j2s += weight*(scalar/2+correction)/p
        j2v += weight*(vector/2+correction)/p

    e1 = 1j*m.pi*(overtone+0.5)/jp
    assert abs(e1+1j*(2*overtone+1)*uc*m.sqrt(u)) < 1.e-11
    return tuple(-(jpp*e1**2/2+j2)/jp for j2 in (j2s, j2v))


def splitting(q2):
    rc = (3+m.sqrt(9-8*q2))/2
    u = 1-2*q2/rc**2
    uc = (1-2/rc+q2/rc**2)/rc**2
    target = 3*uc*(1-u)**2/(16*(2-u))
    for j in (0, 3):
        srn, vrn = orbit_coefficients(q2, False, j)
        skk, vkk = orbit_coefficients(q2, True, j)
        assert abs(skk-srn) < 1.e-10
        assert abs(vkk-vrn-target) < 1.e-10
    print(f"Q^2={q2:g}  vector e2(KK)-e2(RN)={(vkk-vrn).real:.11g}  "
          f"target={target:.11g}  (j=0,3)")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O to enable assertions.")
    for case in ("Schwarzschild", "RN", "KK", "deformed"):
        four_dimensional(case)
    tangherlini(5, 1.)
    tangherlini(5, 2.5, 0.3)
    tangherlini(6, 1.)
    tangherlini(6, 2.5)
    axial_schwarzschild()
    for charge_squared in (0., 0.3, 0.75, 0.9):
        splitting(charge_squared)
    print("All probe checks passed.")
