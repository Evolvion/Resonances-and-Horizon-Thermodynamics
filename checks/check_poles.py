"""Independent pole and action checks. Run with python3 -B check_poles.py.

Only Python's standard library and the adjacent checks.py are needed.
The pole calculation knows the orbit and the radial continued fraction,
but uses no action coefficients. The action calculation knows the
Riccati recursion, but uses no measured frequencies.

M = 1, scalar in four dimensions. All tolerances are diagnostic, not
rigorous bounds on truncation or on the quasinormal frequencies.
"""

import cmath
import math
from decimal import Decimal as D, localcontext
from itertools import product

from checks import action_limits, rn_mode, root


def orbit(q2):
    """Return (U_c, Omega_c, lambda_c) in the current decimal context."""
    rc = (3 + (9 - 8*q2).sqrt()) / 2
    ec = (1 - 2/rc + q2/rc**2)/rc**2
    return ec, ec.sqrt(), (ec*(1 - 2*q2/rc**2)).sqrt()


def divide(a, b):
    """Complex division on pairs of Decimal numbers."""
    ar, ai = a
    br, bi = b
    norm = br*br + bi*bi
    return (ar*br + ai*bi)/norm, (ai*br - ar*bi)/norm


def pole(q2, ell, j, depth, digits):
    """Reissner-Nordstrom with M=1 in the general flavor recurrence."""
    with localcontext() as ctx:
        ctx.prec = digits
        gap = (1-q2).sqrt()
        mp = (1-q2/2)/gap
        _, omega_c, damping = orbit(q2)
        return flavor_pole(gap, 7-q2, (D(2), D(2), 2*mp), ell, j, depth,
                           digits, omega_c, damping)


def flavor_pole(m, k0, lengths, ell, j, depth, digits, omega_c, damping):
    """Globlek (5)-(6) with mu_i=omega*lengths[i] and kappa=2*m*omega.

    Set t = -i omega. Evaluate B_0 - N_1/(B_1 - N_2/(...)) backwards
    with N_(depth+1) omitted. The orbit data only seed/check the root.
    All input parameters except the integer labels and limits are Decimal.
    Return (Re omega, Im omega).
    """
    with localcontext() as ctx:
        ctx.prec = digits
        b, p, q = lengths
        a, c, d = p+q, q+b, b+p
        s1, s2 = b+p+q, b*p+p*q+b*q
        b1 = 2*m + s1
        b2 = m*m + k0 + 2*m*s1 + s2
        b0 = 1 + ell*(ell+1)

        def residual(t):
            x, y = t
            ar, ai = a*x, a*y
            cr, ci = c*x, c*y
            dr, di = d*x, d*y
            ur, ui = -b2*(x*x-y*y)-b0, -2*b2*x*y
            vr, vi = -b1*x, -b1*y
            tail_r = tail_i = D(0)
            for n in range(depth, 0, -1):
                u, v, w = n+ar, n+cr, n+dr
                rr, ri = u*v-ai*ci, u*ci+v*ai
                num = n*(rr*w-ri*di), n*(ri*w+rr*di)
                den = (ur+(2*n+1)*vr-2*n*(n+1)-tail_r,
                       ui+(2*n+1)*vi-tail_i)
                tail_r, tail_i = divide(num, den)
            return ur+vr-tail_r, ui+vi-tail_i

        x, y = -(j+D("0.5"))*damping, -(ell+D("0.5"))*omega_c
        prev = x+D("1e-6"), y
        fr, fi = residual(prev)
        for _ in range(40):
            gr, gi = residual((x, y))
            sr, si = divide((gr, gi), (gr-fr, gi-fi))
            dr, di = x-prev[0], y-prev[1]
            dx, dy = sr*dr-si*di, sr*di+si*dr
            prev, fr, fi = (x, y), gr, gi
            x, y = x-dx, y-dy
            if max(abs(dx), abs(dy)) < D("1e-32"):
                assert max(map(abs, residual((x, y)))) < D("1e-25")
                assert abs(x+(j+D("0.5"))*damping) < damping/3
                assert abs(y+(ell+D("0.5"))*omega_c) < omega_c/2
                return -y, x
    raise ArithmeticError(f"Secant iteration failed at {lengths=}, {ell=}, {j=}")


def multiply(a, b):
    """Multiply two Taylor polynomials through their common degree."""
    return [sum(a[i]*b[k-i] for i in range(k+1))
            for k in range(min(len(a), len(b)))]


def quotient(a, b):
    out = []
    for k in range(min(len(a), len(b))):
        out.append((a[k]-sum(b[k-i]*out[i] for i in range(k)))/b[0])
    return out


# Coefficients in hbar, energy increment and sigma increment, respectively.
# The derivative term relates equal total orders with strictly smaller hbar
# degree. All terms below are thus available before solving for the next one.
RECURRENCE = []
for r, k, s in product(range(5), repeat=3):
    if 0 < r+k+s <= 4:
        pairs = []
        for i, l, b in product(range(r+1), range(k+1), range(s+1)):
            if (i, l, b) not in ((0, 0, 0), (r, k, s)):
                pairs.append(((i, l, b), (r-i, k-l, s-b)))
        RECURRENCE.append(((r, k, s), pairs))


def local_series(sigma, v, energy, gap, eps, quartic=None):
    """Evaluate the full differential Riccati recursion at a contour node."""
    c, s = cmath.cosh(sigma), cmath.sinh(sigma)
    cosh = [c, s, c/2, s/6, c/24]
    sinh = [s, c, s/2, c/6, s/24]
    sinh2 = multiply(sinh, sinh)
    if quartic is None:
        radius = [gap*x for x in cosh]
        radius[0] += 1
        r2 = multiply(radius, radius)
        h = multiply(r2, r2)
    else:
        # H(x) in ascending powers of x=m(cosh(sigma)-1).
        x = [gap*z for z in cosh]
        x[0] -= gap
        h = [0]*5
        for coef in reversed(quartic):
            h = multiply(h, x)
            h[0] += coef
    inv_u = quotient(h, [gap**2*x for x in sinh2])
    static = quotient([-0.25, 0, 0], sinh2)
    if eps:
        # Conformal Schwarzschild with v = sech^2(sigma/2).
        assert gap == 1
        g = quotient([2, 0, 0], [1+c, s, c/2])
        factor = [-eps+eps**2*(1-g[0]), -eps**2*g[1], -eps**2*g[2]]
        change = multiply(multiply(g, g), factor)
        static = [a+b for a, b in zip(static, change)]

    # q(sigma+ds,E+dE) = 1 - (E+dE)/U(sigma+ds).
    q = [-energy*x for x in inv_u]
    q[0] += 1
    # Counterclockwise circle with p_0 positive on the upper lip.
    # Check that the argument for the principal root stays in Re > 0.
    radicand = -q[0]/v**2
    assert radicand.real > 0
    p0 = -1j*v*cmath.sqrt(radicand)
    p = {(0, 0, 0): p0}
    source = {(0, 0): q, (0, 1): [-x for x in inv_u], (2, 0): static}
    for idx, pairs in RECURRENCE:
        r, k, s = idx
        value = source[r, k][s] if (r, k) in source else 0
        if r:
            value -= (s+1)*p[r-1, k, s+1]
        value -= sum(p[a]*p[b] for a, b in pairs)
        p[idx] = value/(2*p0)
    return p


def actions(q2, radius, count, energy=None, eps=0.0, example=None, phase=0.0):
    """Coefficients of (E-energy)^k in J_r, including factorial divisors."""
    gap = math.sqrt(1-q2)
    rc = (3+math.sqrt(9-8*q2))/2
    center = math.acosh((rc-1)/gap)
    if energy is None:
        energy = float(orbit(D(str(q2)))[0])
    quartic = None
    if example is not None:
        gap, center, energy, quartic = example
    assert 0 < radius < center
    samples = {(r, k): [] for r in (0, 2, 4) for k in range(5-r)}
    for index in range(count):
        v = radius*cmath.exp(2j*math.pi*(index+phase)/count)
        p = local_series(center+v, v, energy, gap, eps, quartic)
        for (r, k), row in samples.items():
            row.append(-1j*math.pi*v*p[r, k, 0])
    answer = {}
    for key, row in samples.items():
        real = math.fsum(z.real for z in row)/count
        imag = math.fsum(z.imag for z in row)/count
        assert abs(imag) < 1e-10*max(1, abs(real)), (
            key, real, imag, q2, radius, count, phase)
        answer[key] = real
    return answer


def predict(a, j):
    """Match J_0(E)+h^2 J_2(E)+h^4 J_4(E) to i*pi*h*(j+1/2)."""
    slope = a[0, 1]
    e1 = 1j*math.pi*(j+0.5)/slope
    e2 = -(a[0, 2]*e1**2+a[2, 0])/slope
    e3 = -(2*a[0, 2]*e1*e2+a[0, 3]*e1**3+a[2, 1]*e1)/slope
    e4 = -(a[0, 2]*(2*e1*e3+e2**2)+3*a[0, 3]*e1**2*e2
           + a[0, 4]*e1**4 + a[2, 1]*e2 + a[2, 2]*e1**2 + a[4, 0])/slope
    assert e1.real == e2.imag == e3.real == e4.imag == 0
    return e1.imag, e2.real, e3.imag, e4.real


def fit(rows):
    """Extract four real coefficients from three poles and the exact U_c.

    Fit independent quadratics in x = L^(-2) to Im(omega^2)/L and
    Re(omega^2)-U_c L^2. The two intercepts give Im e1 and Re e2.
    The two slopes give Im e3 and Re e4. No lower-order predictions
    from the action enter this fit.
    """
    assert len(rows) == 3
    out = [D(0)]*4
    for i, (x, odd, even) in enumerate(rows):
        a, b = rows[(i+1) % 3][0], rows[(i+2) % 3][0]
        den = (x-a)*(x-b)
        for k, y in enumerate((odd, even)):
            out[k] += a*b*y/den
            out[k+2] -= (a+b)*y/den
    return tuple(map(float, out))


def schwarzschild_residue():
    """Exact coefficient of (E-1/27)^2 in J2/pi from an areal-radius residue."""
    from fractions import Fraction as F
    from check_geometry import add, derivative, multiply as mul

    def power(base, exponent):
        # x = r-3. Match base * y' = exponent * base' * y through degree 6.
        assert base[0] == 1 or isinstance(exponent, int)
        out = [F(base[0])**int(exponent)]
        for n in range(1, 7):
            total = sum(((exponent+1)*k-n)*base[k]*out[n-k]
                        for k in range(1, min(n+1, len(base))))
            out.append(total/(n*base[0]))
        return out

    def second(poly):
        return derivative(derivative(poly))

    # Q = (P-E H)/P^2, P-H/27 = -x^2 D. At E=1/27, 1/sqrt(Q) = i h/x.
    p, h4 = [3, 4, 1], mul(*([[3, 1]]*4))
    d = mul(-1, add(p, mul(-F(1, 27), h4))[2:])
    h, a = mul(p, power(d, F(-1, 2))), mul(h4, power(d, -1))
    w = add(mul(-F(1, 4), power(p, -1)), mul(-1, power(p, -2)))
    q0 = mul([0, 0, -1], d, power(p, -2))
    t = mul(h4, power(p, -2))
    # Modulo a total derivative, p2 = W/(2 sqrt(Q)) + Q''/(48 Q^(3/2)).
    value = (F(3, 16)*mul(w, h, a, a)[4]
             - F(5, 128)*mul(h, h, h, second(q0), a, a)[6]
             - F(1, 32)*mul(h, h, h, second(t), a)[4])
    assert value == F(-595, 9216)
    return value


def check_frequencies():
    ells = (8, 16, 32, 64, 128)
    errors = [[0.0]*4 for _ in range(len(ells)-2)]
    residuals = [[0.0]*2 for _ in ells]
    max_radius = max_mesh = max_double = 0.0
    max_shift = max_j22 = max_reference = 0.0
    exact = schwarzschild_residue()
    max_depth = max_precision = D(0)
    print("q^2  j   Im e1          Re e2          Im e3          Re e4")
    for charge in ("0", "0.75"):
        q2 = D(charge)
        ec = orbit(q2)[0]
        # At radius 0.50 the (2,2) samples have mean absolute size > 3e5.
        # Larger circles reduce cancellation while staying inside the same
        # branch. Keep the imaginary-part test and vary the grid origin.
        a = actions(float(q2), 0.90, 512)
        coarse = actions(float(q2), 0.90, 256)
        alt = actions(float(q2), 1.00, 512)
        shifted = actions(float(q2), 0.90, 512, phase=1/16)
        j22 = [row[2, 2] for row in (a, coarse, alt, shifted)]
        max_j22 = max(max_j22, max(j22)-min(j22))
        if q2 == 0:
            max_reference = max(abs(x-float(exact)*math.pi) for x in j22)
        for j in (0, 1, 2):
            target = predict(a, j)
            other = predict(alt, j)
            max_radius = max(max_radius, *(abs(x-y) for x, y in zip(target, other)))
            max_mesh = max(max_mesh, *(abs(x-y) for x, y in zip(target, predict(coarse, j))))
            max_shift = max(max_shift, *(abs(x-y) for x, y in zip(target, predict(shifted, j))))
            rows = []
            for idx, ell in enumerate(ells):
                L = ell+D("0.5")
                x, y = pole(q2, ell, j, depth=240, digits=56)
                w, z = pole(q2, ell, j, depth=240, digits=76)
                u, v = pole(q2, ell, j, depth=480, digits=76)
                max_precision = max(max_precision, abs(x-w), abs(y-z))
                max_depth = max(max_depth, abs(w-u), abs(z-v))
                if ell == 16:
                    w = rn_mode(float(q2), ell, j, 360)
                    max_double = max(max_double, abs(complex(u, v)-w))
                rows.append((1/L**2, 2*u*v/L, u*u-v*v-ec*L**2))
                # Direct complex remainder in omega^2, without any fitting.
                c1, c2, c3, c4 = map(D, target)
                re = u*u-v*v-ec*L**2-c2-c4/L**2
                im = 2*u*v-c1*L-c3/L
                for i, val in enumerate((re, im)):
                    residuals[idx][i] = max(residuals[idx][i], float(abs(val)))
            print(f"{charge:>4} {j} " + " ".join(f"{z: .11f}" for z in target))
            for start in range(len(rows)-2):
                empirical = fit(rows[start:start+3])
                for i, (x, y) in enumerate(zip(empirical, target)):
                    errors[start][i] = max(errors[start][i], abs(x-y))
                if start == len(rows)-3:
                    print("   fit " + " ".join(f"{z: .11f}" for z in empirical))
    print("Maximum absolute errors over both geometries and three overtones")
    for start, row in enumerate(errors):
        print(f"{ells[start:start+3]!s:>16}  " + "  ".join(f"{e:.4e}" for e in row))
    print("ell   max |Re remainder|   max |Im remainder| in omega^2 through e4")
    for ell, (re, im) in zip(ells, residuals):
        print(f"{ell:3}   {re:.4e}           {im:.4e}")
    print(f"Changing contour radius: {max_radius:.4e}, mesh: {max_mesh:.4e}, "
          f"grid origin: {max_shift:.4e}")
    print(f"J2 quadratic coefficient: max spread {max_j22:.4e}, "
          f"max Schwarzschild error against ({exact}) pi {max_reference:.4e}")
    print(f"Max component of delta omega from depth: {max_depth:.4e}, precision: {max_precision:.4e}")
    print(f"Double precision Newton comparison at ell=16: {max_double:.4e}")
    assert max(max_radius, max_mesh, max_shift) < 1e-10 and max_double < 1e-9
    assert max(max_j22, max_reference) < 1e-10
    assert max(max_depth, max_precision) < D("1e-20")
    for (r1, i1), (r2, i2) in zip(residuals, residuals[1:]):
        assert r2 < r1/8 and i2 < i1/5
    for i, tol in enumerate((1e-9, 1e-9, 1e-6, 1e-6)):
        assert errors[-1][i] < tol
        assert errors[-1][i] < errors[1][i]/5 < errors[0][i]/25


def check_deformation():
    """Compare full p4 on a circle with the shifted integral modulo a derivative."""
    worst = 0.0
    center = math.acosh(2)
    print("Positive E, epsilon, J2, J4, maximum discrepancy")

    def potential(s):
        return math.tanh(s/2)**2/(4*math.cosh(s/2)**4)

    for energy in (0.025, 0.030):
        left = root(lambda s: potential(s)-energy, 0, center)
        right = root(lambda s: potential(s)-energy, center, 8)
        assert center-0.90 < left < center < right < center+0.90
        for eps in (0.0, 0.2):
            results = []
            for radius, count in ((0.90, 512), (1.00, 1024)):
                a = actions(0., radius, count, energy, eps)
                results.append((a[2, 0], a[4, 0]))
            for shift, count in ((0.37, 8000), (0.55, 16000)):
                _, j2, j4 = action_limits(energy, eps, shift, count)
                results.append((j2, j4))
            diff = max(max(row)-min(row) for row in zip(*results))
            worst = max(worst, diff)
            print(f"{energy:.3f} {eps:.1f} {j2: .11f} {j4: .11f} {diff:.3e}")
    assert worst < 1e-10


def check_quartic_partners():
    """Compare coefficients through e4 without using the permutation identity."""
    from check_geometry import quartic, value, derivative, multiply as full_product
    from check_quartic import recover_delta, close

    def peak(m, h):
        dh = derivative(h)
        def critical(x):
            return 2*(x+m)*value(h, x)-x*(x+2*m)*value(dh, x)
        return root(critical, 0., 100.)

    def spectrum(m, h):
        x = peak(m, h)
        uc = x*(x+2*m)/value(h, x)
        spec = (m, math.acosh(1+x/m), uc, h)
        # Scale the contour with the distance to the horizon pole. Compare
        # two radii and grids for every geometry, including the controls.
        a = actions(0., 0.80*spec[1], 768, example=spec)
        alt = actions(0., 0.75*spec[1], 512, example=spec, phase=1/16)
        for key in a:
            assert abs(a[key]-alt[key]) < 1e-10*max(1, abs(a[key])), (
                key, a[key], alt[key], m, h)
        return (uc,) + predict(a, 0) + predict(a, 1)
    rn = spectrum(.5, full_product(*([[1.5, 1]]*4)))
    kk = spectrum(.5, full_product(*([[1., 1]]*3), [4., 1]))
    control = spectrum(.5, full_product(*([[1., 1]]*3), [3., 1]))
    assert abs(rn[0]-control[0]) > 1.e-3
    diff = max(abs(a-b) for a,b in zip(rn,kk))
    print(f"RN/KK: Uc={rn[0]:.10g}, control={control[0]:.10g}, max difference {diff:.4g}")
    assert diff < 1.e-10
    for lengths, k0 in (((6, 7, 8), 55), ((8, 9, 10), 84),
                        ((2, 2, 3), 10), ((2, 2, 2), 7)):
        metrics = [quartic(*(lengths[j:]+lengths[:j]), k0) for j in range(3)]
        trio = [spectrum(1., h) for h in metrics]
        diff = max(max(row)-min(row) for row in zip(*trio))
        print(f"Triple k0={k0}: Uc={trio[0][0]:.10g}, max difference {diff:.4g}")
        assert diff < 1.e-10
        # Form the cubic using only the two real corrections and j=0 damping.
        uc, e1, e2, e3, _, _, e2_next, _, _ = trio[0]
        u = (e1/uc)**2
        a = (e2/uc+u/4)/2
        a_next = (e2_next/uc+9*u/4)/2
        damping = e3/uc+math.sqrt(u)*a
        delta = recover_delta(u, (0, a), (1, a_next), (0, damping))
        close(math.sqrt(u*delta/uc), 1.)
        s = 2*(1+a_next-a+u)/3
        t = 16*(a-(a_next-a)/8)
        b = 3*s-t
        predicted = full_product([2*(t-s), 1], [b*b, 4*b-16, 4])
        predicted[1] -= 64*delta
        # Independently obtain a^2 from the cubic Taylor coefficient of each
        # H. Compare polynomial coefficients to avoid splitting repeated roots.
        factors = []
        for h in metrics:
            x = peak(1., h)
            pc = x*(x+2)
            omega2 = pc/value(h, x)
            curvature = (omega2*value(derivative(derivative(h)), x)/2-1)
            signed = (h[3]+4*x*h[4])*omega2*math.sqrt(pc)/curvature
            factors.append([-signed**2, 1])
        for actual, expected in zip(predicted, full_product(4, *factors)):
            close(actual, expected)
    print("Cubic coefficients checked for three, two and one distinct metrics.")
    data = []
    for m, charges in ((1., (0.,0.,4.,4.)), (5/(3*math.sqrt(3)), (0.,8.,.8,.8))):
        data.append(spectrum(m, full_product(*[[m*(2+q),1] for q in charges])))
    assert max(abs(x-y) for x,y in zip(*[a[:2] for a in data])) < 1.e-11
    assert abs(data[0][2]-data[1][2]) > 3.e-5
    print("STU examples with equal orbit data, e2(0):", *(f"{a[2]:.12g}" for a in data))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so comparison assertions are enabled.")
    with localcontext() as ctx:
        ctx.prec = 70
        check_frequencies()
        check_deformation()
        check_quartic_partners()
    print("All pole and contour comparisons passed.")
