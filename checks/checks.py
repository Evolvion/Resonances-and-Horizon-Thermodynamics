"""Numerical cross-checks for the article, using only the Python standard library.

The contour and ODE integrations test the normalizations independently.
All comparisons use ordinary floating point unless explicitly using Fraction.
They are diagnostics. They do not prove existence of an all-orders expansion.
"""
import cmath as cm
import math as m
from fractions import Fraction as F
from pathlib import Path
import runpy


def root(fun, a, b):
    fa, fb = fun(a), fun(b)
    if fa * fb >= 0:
        raise ValueError("A strict sign-change bracket is required")
    for _ in range(95):
        mid = (a + b) / 2
        fm = fun(mid)
        if fm == 0:
            return mid
        if fa * fm > 0:
            a, fa = mid, fm
        else:
            b = mid
    return (a + b) / 2


def check_families():
    worst = 0.0
    count = 0
    for mass in (0.25, 1, 1.9, 5.0):
        for fraction in (0.0, 0.1, 0.4, 0.75, 0.9, 0.99, 0.9999):
            charge2 = mass**2 * fraction
            gap = m.sqrt(mass**2 - charge2)
            offset, q = 2 * gap, 2 * charge2 / gap
            for kk in (False, True):
                shifts = [offset] * 3 + [offset + q] if kk else [mass + gap] * 4

                def log_slope(x):
                    return 1/x + 1/(x+offset) - sum(1/(x+t) for t in shifts)

                x = root(log_slope, 1.e-12, 12 * (mass + q + offset))
                poly = x * (x + offset)
                omega = m.sqrt(poly / m.prod(x+t for t in shifts))
                curvature = -1/x**2 - 1/(x+offset)**2 + sum(1/(x+t)**2 for t in shifts)
                u = -poly * curvature / 2
                predicted = (1+u) * m.sqrt(2*u-1) / (12*m.sqrt(3)*omega)
                worst = max(worst, abs(predicted / (gap/2) - 1))
                count += 1
    assert worst < 2.e-10
    print(f"RN/KK: {count} direct orbit inversions, max relative error {worst:.3g}")
    first = (F(1), F(1), F(1, 2), F(1, 2))
    second = (F(1), F(1, 3), F(5, 6), F(5, 6))
    for v in (first, second):
        assert sum(v) == 3 and sum(x*x for x in v) == F(5, 2)
        assert (5 - sum(x*x for x in v))/4 == F(5, 8)
    ratio = m.prod(second)/m.prod(first)
    assert ratio == F(25, 27)
    print("STU: common u=5/8 and exact squared product ratio", ratio)
    q2, lam = 0.75, 0.03
    h = 2 * m.sqrt(1 - q2)
    q = 4*q2/h

    def poly(r):
        return r*r - 2*r + q2 - lam*r**4/3

    def derivative(r):
        return 2*r - 2 - 4*lam*r**3/3

    inner = root(poly, 0, 1)
    di, beta = -derivative(inner), 2*lam*inner**2/3
    rates = []
    for r in (root(poly, 1, 3), root(poly, 3, m.sqrt(3/lam))):
        y = h / (beta + di/(r-inner))
        assert abs(y*y - h*y - lam*y**3*(y+q)/3) < 1.e-11
        rate = (2*y - h - lam*y*y*(4*y + 3*q)/3) / derivative(r)
        assert abs(rate - h*di/(di+beta*(r-inner))**2) < 1.e-12
        rates.append(rate)
    assert 0 < rates[1] < rates[0] < 1
    print(f"de Sitter: event and cosmological ratios {rates[0]:.10f}, {rates[1]:.10f}")


def rn_action(q2, j=0, radius=0.19, count=1024):
    """Compute J0', J0'' and J2 around the double turning point, M=1."""
    delta = m.sqrt(1-q2)
    rc = (3 + m.sqrt(9-8*q2))/2
    center = m.acosh((rc-1)/delta)
    ec = (1-2/rc+q2/rc**2)/rc**2
    integrals = [0j, 0j, 0j]
    for k in range(count):
        v = radius * cm.exp(2j*m.pi*k/count)
        s = center + v
        r = 1 + delta*cm.cosh(s)
        dr = delta*cm.sinh(s)
        potential = (dr/r**2)**2
        ratio = ec / potential
        q = 1 - ratio
        b = 4*dr/r - 2/cm.tanh(s)
        db = 4*((r-1)/r - dr**2/r**2) + 2/cm.sinh(s)**2
        dq = -b*ratio
        ddq = -ratio*(db + b*b)
        static = -0.25/cm.sinh(s)**2
        p = -1j*v*cm.sqrt(-q/(v*v))
        entries = (-1/(2*p*potential), -1/(4*p**3*potential**2),
                   (static/2 + ddq/(8*q) - 5*dq**2/(32*q**2))/p)
        for i, value in enumerate(entries):
            integrals[i] -= 1j*m.pi*v*value/count
    slope, curvature, j2 = [x.real for x in integrals]
    e1 = 1j*m.pi*(j+0.5)/slope
    e2 = -(curvature*e1**2/2 + j2)/slope
    return ec, e1, e2.real


def rn_mode(q2, ell, j, depth):
    """Globlek (3), (5), (6), scalar, RN, M=1. Use moderate ell only."""
    gap = m.sqrt(1-q2)
    mp = (1-q2/2)/gap
    rc = (3 + m.sqrt(9-8*q2))/2
    orb = m.sqrt(1-2/rc+q2/rc**2)/rc
    damping = orb*m.sqrt(1-2*q2/rc**2)

    def residual(w):
        a, b, c = 2*w, 2*w*mp, 2*w
        ab, ac, bc = 1j*(a+b), 1j*(a+c), 1j*(b+c)
        kappa, total = 2*gap*w, a + b + c
        linear = 2*(1j*(kappa + total) - 1)
        b0 = (a*b + b*c + a*c + (kappa + 1j)*total + 1j*kappa - 1
              + (8-2*q2)*w*w - ell*(ell+1))
        tail = 0j
        for n in range(depth, 0, -1):
            tail = n*(n-ab)*(n-ac)*(n-bc)/(b0 + n*(linear-2*n) - tail)
        return b0 - tail

    z = (ell + 0.5)*orb - 1j*(j + 0.5)*damping
    for _ in range(28):
        step = 1.e-6
        slope = (residual(z + step) - residual(z - step))/(2*step)
        diff = residual(z)/slope
        z -= diff
        if abs(diff) < 2.e-14:
            break
    assert abs(z.real - (ell + 0.5)*orb) < 0.2
    assert abs(z.imag + (j + 0.5)*damping) < 0.05
    return z


def check_poles():
    print("RN at M=1. q^2, j, predicted e2, observed Re(e2) at ell=12,24,48")
    for q2 in (0.0, 0.75):
        for j in (0, 1):
            ec, e1, e2 = rn_action(q2, j)
            assert abs(e2 - rn_action(q2, j, radius=0.24)[2]) < 1.e-10
            values = []
            for ell in (12, 24, 48):
                angular = ell + 0.5
                freq = rn_mode(q2, ell, j, 240)
                assert abs(freq - rn_mode(q2, ell, j, 360)) < 5.e-9
                values.append((freq**2 - angular**2*ec - angular*e1).real)
            print(f"{q2:4.2f} {j} {e2: .10f}", *(f"{v: .10f}" for v in values))
            assert abs(values[-1] - e2) < abs(values[0] - e2)/10
            assert abs(values[-1] - e2) < 1.5e-5


def trap(fun, a, b, steps):
    spacing = (b-a)/steps
    interior = m.fsum(fun(a+i*spacing) for i in range(1, steps))
    return spacing * (interior + (fun(a) + fun(b))/2)


def conformal_v(s, eps):
    """Static V for the conformal Schwarzschild metric in the appendix."""
    t = cm.tanh(s/2)
    g = 1/cm.cosh(s/2)**2
    return g*g*(-1/(16*t*t) - eps + eps**2*t*t)


def exact_limits(eps):
    # On a displaced line, t=tanh(s/2) goes from -1 to 1 above zero.
    # Integrate even Laurent monomials by their rational primitives.
    j2 = 5/24 - 2*eps/3 + 2*eps**2/15
    coeff = {-4: 1/256, -2: eps/8, 0: 7*eps**2/8, 2: -2*eps**3, 4: eps**4}
    moment = 4*m.fsum(value*(-1)**k*m.comb(3,k)/(power+2*k+1)
                      for power, value in coeff.items() for k in range(4))
    return j2, -moment/16 - 1/360


def action_limits(energy, eps, shift, steps=16000):
    """Real classical integral, and two independent shifted contour integrals."""
    def u(x):
        return m.tanh(x/2)**2/(4*m.cosh(x/2)**4)

    lo = root(lambda x: u(x)-energy, 0, 1)
    hi = root(lambda x: u(x)-energy, 1, 50)

    def cut(t):
        # Flatten the square-root endpoints before applying quadrature.
        x = lo + (hi-lo)*m.sin(t/2)**2
        return (hi-lo)*m.sin(t)*m.sqrt(max(0., 1-energy/u(x)))/2

    j0 = trap(cut, 0, m.pi, steps)
    length = 2/m.e*m.exp(-j0)/m.sqrt(energy)
    edge = hi + 36
    dx = edge / steps
    j2_samples, j4_samples = [], []
    for i in range(steps):
        s = dx*(i+0.5) + 1j*shift
        t = cm.tanh(s/2)
        g = 1/cm.cosh(s/2)**2
        a = 2*t-g/t
        da = 2*g + g*g/(2*t*t)
        ratio = 4*energy/(t*t*g*g)
        q, dq, ddq = 1-ratio, -a*ratio, -ratio*(a*a + da)
        p0 = cm.sqrt(q)
        p2 = (conformal_v(s, eps)/2 + ddq/(8*q) - 5*dq*dq/(32*q*q))/p0
        # The remaining term in p4 is the derivative of -p3/(2 p0).
        j2_samples.append(p2.real)
        j4_samples.append((-p2*p2/(2*p0)).real)
    return length, dx*m.fsum(j2_samples), dx*m.fsum(j4_samples)


def displaced_transmission(eps, shift, steps=18000, edge=23., angular=0.5):
    """Shoot from the right with the decaying exponential divided out."""
    dx = -2*edge/steps
    w, z = 1., 0.

    def rhs(s, value, slope):
        return slope, 2*angular*slope + conformal_v(s, eps)*value

    for j in range(steps):
        s = edge + j*dx + 1j*shift
        a, b = rhs(s, w, z)
        c, d = rhs(s+dx/2, w+a*dx/2, z+b*dx/2)
        e, f = rhs(s+dx/2, w+c*dx/2, z+d*dx/2)
        g, h = rhs(s+dx, w+e*dx, z+f*dx)
        w += dx*(a+2*c+2*e+g)/6
        z += dx*(b+2*d+2*f+h)/6
    return w-z/(2*angular)


def check_limits():
    print("Conformal examples. eps, E, length estimate, J2, J4")
    for eps in (0., 0.2, -0.125):
        j2_target, j4_target = exact_limits(eps)
        for energy in (1.e-4, 1.e-8, 1.e-12):
            length, j2, j4 = action_limits(energy, eps, 0.37)
            print(f"{eps: .3f} {energy:.0e} {length:.10f} {j2: .10f} {j4: .10f}")
        assert abs(length-0.5) < 6.e-6
        assert abs(j2-j2_target) < 1.e-9 and abs(j4-j4_target) < 1.e-9
        _, j2_alt, j4_alt = action_limits(energy, eps, 0.55, steps=8000)
        assert max(abs(j2-j2_alt), abs(j4-j4_alt)) < 2.e-10
        transmission = displaced_transmission(eps, 0.37)
        target = m.pi/2*m.exp(-2*eps)
        alternate = displaced_transmission(eps, 0.55, steps=12000)
        assert max(abs(transmission-target), abs(alternate-target)) < 1.e-9
        print(f"limits {j2_target: .10f} {j4_target: .10f}, "
              f"a_s(1/2)={transmission.real:.10f}, B={m.pi/2/transmission.real:.10f}")


def high_degree(eps, ell, scale=0.075, edge=20.):
    """Solve the real static equation with horizon value one.

    y=exp(-ell*sigma)*Phi, v=exp(-ell*sigma)*Phi'/ell. Rescaling
    keeps the growing solution finite even for very large ell.
    """
    s = 1.e-7/ell
    c = ell*(ell+1)/4
    y, v = m.exp(-ell*s)*(1+c*s*s), m.exp(-ell*s)*2*c*s/ell

    def rhs(sigma, yy, vv):
        t = m.tanh(sigma/2)
        log_deriv = 1/m.tanh(sigma) - 2*eps*t*(1-t*t)
        return ell*(vv-yy), (ell+1)*yy-(ell+log_deriv)*vv

    while s < edge:
        h = min(scale*s, scale/ell, edge-s)
        a, b = rhs(s, y, v)
        c, d = rhs(s+h/2, y+a*h/2, v+b*h/2)
        e, f = rhs(s+h/2, y+c*h/2, v+d*h/2)
        g, k = rhs(s+h, y+e*h, v+f*h)
        y += h*(a+2*c+2*e+g)/6
        v += h*(b+2*d+2*f+k)/6
        s += h
    angular = ell+0.5
    log_h = -ell*m.log(2)-m.log(y)
    return m.exp(log_h/angular), m.pi*angular*y*y


def check_high_degree():
    print("Static transfer at eps=0.2. ell, inferred C, B using exact C, B from two degrees")
    for ell in (4, 16, 64, 256):
        length, product = high_degree(0.2, ell)
        alternate = high_degree(0.2, ell, scale=0.04)[1]
        assert abs(product-alternate) < 3.e-6
        second, _ = high_degree(0.2, 2*ell, scale=0.04)
        p, q = ell+0.5, 2*ell+0.5
        h1 = p*m.log(length) - m.log(2*m.pi*p)/2
        h2 = q*m.log(second) - m.log(2*m.pi*q)/2
        pair = m.exp(2*(p*h2-q*h1)/ell)
        print(f"{ell:3d} {length:.8f} {product:.8f} {pair:.8f}")
    assert abs(length-0.5) < 0.008
    assert abs(product - m.exp(0.4)) < 0.002
    assert abs(pair - m.exp(0.4)) < 0.0001
    # In four dimensions the general gamma factor reduces to 4/[(2ell+1)!!]^2.
    for ell in range(10):
        angular = ell+0.5
        factor = m.pi*2**(1-2*angular)/m.gamma(angular+1)**2
        expected = 4/m.prod(range(1,2*ell+2,2))**2
        assert m.isclose(factor, expected, rel_tol=1.e-13)


def magnetic_transmission(rh, q2, k, shift, edge, step, angular=0.5):
    """Compute a_s(L) on Im sigma = shift without using B or C_infty.

    Use r''=P_r/2 to continue the geometry from the horizon. Tabulate V
    at half steps for a separate, right-to-left Jost integration.
    """
    def accel(r):
        return r-1+2*k/r**5

    def advance(r, v, h):
        a = accel(r)
        u = v+h*a/2
        b = accel(r+h*v/2)
        w = v+h*b/2
        c = accel(r+h*u/2)
        y = v+h*c
        d = accel(r+h*w)
        return r+h*(v+2*u+2*w+y)/6, v+h*(a+2*b+2*c+d)/6

    assert 0 < shift < 1 and edge > 0 and step > 0
    count = round(edge/step)
    assert m.isclose(count*step, edge)
    vertical = m.ceil(2*shift/step)
    r, v = rh, 0.
    for _ in range(vertical):
        r, v = advance(r, v, 1j*shift/vertical)
    assert r.imag == 0 and v.real == 0
    right = []
    for j in range(2*count+1):
        if j:
            r, v = advance(r, v, step/2)
        p = r*r-2*r+q2-k/r**4
        assert abs(v*v-p) < 1.e-9*max(1, abs(p))
        # V=P_rr/4-P_r^2/(16P)-1/4. Combine terms before division
        # to avoid cancellation at large radius.
        diff = q2-1-k/r**4-4*k*(r-1)/r**5-4*k*k/r**10
        right.append(diff/(4*p)-5*k/r**6)
    # Evenness and reality give V(-x+i*shift) = conjugate(V(x+i*shift)).
    samples = right[::-1]+[z.conjugate() for z in right[1:]]
    h = -step
    w, z = 1., 0.
    for j in range(0, 4*count, 2):
        # w = exp(L*sigma) f_+, z = w', z' = 2L*z + V*w.
        a, b = z, 2*angular*z+samples[j]*w
        c = z+h*b/2
        d = 2*angular*c+samples[j+1]*(w+h*a/2)
        e = z+h*d/2
        f = 2*angular*e+samples[j+1]*(w+h*c/2)
        g = z+h*f
        last = 2*angular*g+samples[j+2]*(w+h*e)
        w += h*(a+2*c+2*e+g)/6
        z += h*(b+2*d+2*f+last)/6
    return w-z/(2*angular)


def magnetic_regular(rh, k, length, angular, step, edge=34.):
    """Real static solution at the horizon, independent of the displaced Jost data."""
    ell = angular - 0.5
    lam = ell*(ell+1)
    horizon = rh-1+2*k/rh**5
    # r'' = r-1+2k/r^5. Build r and the regular Phi through sigma^6.
    a1, a2 = 1-10*k/rh**6, 60*k/rh**7
    r4 = a1*horizon/24
    r6 = (a1*r4+a2*horizon**2/8)/30
    d1 = 8*r4/horizon
    d3 = 24*r6/horizon-32*(r4/horizon)**2
    u2 = lam/4
    u4 = (lam-2*d1)*u2/16
    u6 = ((lam-4*d1)*u4-2*d3*u2)/36
    t = .02
    y = m.exp(-ell*t)*(1+u2*t*t+u4*t**4+u6*t**6)
    z = m.exp(-ell*t)*(2*u2*t+4*u4*t**3+6*u6*t**5)-ell*y
    state = (rh+horizon*t**2/2+r4*t**4+r6*t**6, horizon*t+4*r4*t**3+6*r6*t**5, y, z)

    def rhs(r, v, y, z):
        # y = exp(-ell*sigma) Phi. v = dr/dsigma is positive on the mesh.
        a = r-1+2*k/r**5
        return v, a, z, ell*(1-a/v)*y-(2*ell+a/v)*z

    def shift(state, slope, h):
        return tuple(v+h*d for v, d in zip(state, slope))

    steps = round((edge-t)/step)
    assert m.isclose(steps*step, edge-t)
    for _ in range(steps):
        a = rhs(*state)
        b = rhs(*shift(state, a, step/2))
        c = rhs(*shift(state, b, step/2))
        d = rhs(*shift(state, c, step))
        state = tuple(v+step*(i+2*j+2*l+n)/6 for v,i,j,l,n in zip(state,a,b,c,d))
    assert abs(state[0]*m.exp(-edge)-length) < 1.e-11
    return 2*m.pi*angular*length*state[2]**2/horizon


def check_magnetic(gamma):
    """M=1, Q²=3/4. Regularize the horizon integral."""
    q2 = 0.75
    k = gamma*q2*q2/10
    rh = root(lambda r: r*r-2*r+q2-k/r**4, 1.4, 1.6)
    horizon = rh-1+2*k/rh**5
    # r = rh/(1-t²), t in [0,1]. Compute sigma - log(r/rh) directly.
    def difference(t):
        s = 1 - t*t
        # P/r² = t²*(1-s*A). Rationalize 2*(1/sqrt(1-s*A)-t)/s at t=1.
        a = q2/rh**2 - k/rh**6*sum(s**i for i in range(5))
        f = m.sqrt(1-s*a)
        return 2*(1+t*t*a)/(f*(1+t*f))

    # Simpson estimates from nested trapezoidal sums, independent of the wave.
    integrals = [trap(difference, 0, 1, n) for n in (1000, 2000, 4000)]
    estimates = [rh*m.exp(-(4*b-a)/3) for a,b in zip(integrals, integrals[1:])]
    assert abs(estimates[0] - estimates[1]) < 1.e-12
    length = estimates[-1]
    gx = gamma*q2/(2*rh**4)
    assert 0 <= gx < .441
    critical = (1+m.sqrt(11/40))**4/(3*q2)
    assert 2.40003 < critical < 2.40004
    assert (gx < 1/6) == (gamma < critical)
    # Hold the other inputs fixed when varying the height, endpoint or mesh.
    grids = ((.40, 18., .002), (.30, 18., .002), (.40, 16., .002), (.40, 18., .001))
    values = [magnetic_transmission(rh, q2, k, *grid) for grid in grids]
    error = max(abs(m.pi*length/a-horizon) for a in values)
    spread = max(abs(a-b) for a in values for b in values)
    assert max(error, spread, *(abs(a.imag) for a in values)) < 1.e-10
    if gamma == 0:
        assert abs(length-.25) < 1.e-12
        assert max(abs(a-m.pi/2) for a in values) < 1.e-10
    else:
        assert 2*length < horizon and all(0 < a.real < m.pi/2 for a in values)
    # The independent density formula tests the horizon factor in Theorem 5.
    xi = 2*horizon/rh
    assert 0 < xi < 1 and abs(xi-(1-q2/rh**2+5*k/rh**6)) < 1.e-13
    print(f"gamma={gamma:g} r_h={rh:.10f}, B={horizon:.10f}, "
          f"2C_infty={2*length:.10f}, B/(2C_infty)-1={horizon/(2*length)-1:.9g}, "
          f"gamma X_h={gx:.9g}")
    print(f"  a_s(1/2)={values[-1].real:.12f}, B from wave={m.pi*length/values[-1].real:.12f}, "
          f"Xi={xi:.10f}, max B error={error:.3g}, max contour spread={spread:.3g}")
    if gamma in (2., 7.):
        for angular in (1.5, 2.5):
            errors = []
            for step in (.002, .001):
                real = magnetic_regular(rh, k, length, angular, step)
                wave = magnetic_transmission(rh, q2, k, .4, 18., step, angular)
                errors.append(abs(wave-real))
            assert errors[1] < errors[0] < 2.e-9 and errors[1] < 1.e-10
            print(f"  L={angular:g}, contour={wave.real:.14f}, regular={real:.14f}, "
                  f"discrepancies={errors[0]:.3g}, {errors[1]:.3g}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that the comparison assertions are enabled.")
    check_families()
    check_poles()
    check_limits()
    check_high_degree()
    for gamma in (0., .1, 2., 7.):
        check_magnetic(gamma)
    for name in ("poles", "probes", "quartic", "cubic", "low_degree",
                 "geometry", "static", "metric", "scattering"):
        print(f"\nChecking {name}", flush=True)
        runpy.run_path(str(Path(__file__).with_name(f"check_{name}.py")), run_name="__main__")
    print("All comparisons passed.")
