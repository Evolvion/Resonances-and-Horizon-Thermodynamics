"""Small-degree diagnostic for the 4D inversion, with no supplied fit parameters.

Use the radial continued fraction to generate poles, then pass only their
indexed real and imaginary parts to a separate polynomial extrapolation.
Uses Decimal throughout the fit.  Python 3.9+, no third-party packages.
"""
from decimal import Decimal as D, localcontext
from math import prod

from check_geometry import derivative, multiply, quartic, value
from check_poles import flavor_pole
from check_quartic import recover_delta
from checks import root, rn_mode


def seed(m, h):
    """Orbit estimates used only to locate and label continued-fraction roots."""
    dh = derivative(h)
    x = root(lambda x: 2*(x+m)*value(h, x)-x*(x+2*m)*value(dh, x), 0., 100.)
    uc = x*(x+2*m)/value(h, x)
    u = uc*value(derivative(dh), x)/2-1
    return D(uc).sqrt(), D(uc*u).sqrt()


def fit(nodes, values):
    """Lagrange interpolation at zero, returning the intercept and slope."""
    intercept = slope = D(0)
    for i, x in enumerate(nodes):
        others = nodes[:i]+nodes[i+1:]
        term = values[i]*prod(y/(y-x) for y in others)
        intercept += term
        slope -= term*sum(1/y for y in others)
    return intercept, slope


def estimate(ells, data, validate=False):
    """Inputs in order: Re omega(j=0), Re omega(j=1), Im omega(j=0)."""
    count = len(ells)
    assert len(data) == 3*count
    angular = [D(e)+D('0.5') for e in ells]
    nodes = [1/L**2 for L in angular]
    omega, real0 = fit(nodes, [x/L for x, L in zip(data[:count], angular)])
    _, real1 = fit(nodes, [x/L for x, L in zip(data[count:2*count], angular)])
    damping, imag0 = fit(nodes, [-2*x for x in data[2*count:]])
    q = damping/omega
    u = q*q
    x0, x1, y0 = real0/omega, real1/omega, -imag0/omega
    r = x0-x1-u
    s, t = 2*(1-r)/3, 18*x0-2*x1
    cstar = 1-5*t+35*(4*s*t-s*s-t*t)/16
    kstar = 5*t-3*s+(35*s*s-70*s*t+15*t*t)/8
    # The j=0 damping equation has denominator 48.
    delta = (16*q*y0+r*(t+2)-2*cstar-6*kstar-2*(r*r-cstar))/48
    if validate:
        alt = recover_delta(float(u), (0, float(x0)), (1, float(x1)), (0, float(y0)))
        assert abs(float(delta)-alt) < 1.e-13
    assert min(omega, damping, delta) > 0
    return q*delta.sqrt()/omega


def sensitivity(ells, data, step):
    """Approximate componentwise relative condition number and its direction."""
    result = estimate(ells, data)
    gradient = []
    for i, v in enumerate(data):
        plus, minus = data.copy(), data.copy()
        plus[i], minus[i] = v*(1+step), v*(1-step)
        gradient.append((estimate(ells, plus)-estimate(ells, minus))/(2*step*result))
    # A common frequency dilation multiplies the inferred m by its inverse.
    assert abs(sum(gradient)+1) < D('1e-10')
    size = sum(map(abs, gradient))
    # Check that a simultaneous error in the signs of the gradient attains it.
    perturbed = [v*(1+step.copy_sign(g)) for v, g in zip(data, gradient)]
    observed = (estimate(ells, perturbed)/result-1)/step
    assert abs(observed/size-1) < D('1e-6')
    ppm = D("1e-6")
    shifted = [v*(1+ppm.copy_sign(g)) for v, g in zip(data, gradient)]
    return size, estimate(ells, shifted)/result-1


def run():
    configs = (
        ('RN', D('0.5'), D('6.25'), (2, 2, D('2.5')), multiply(*([[1.5, 1]]*4))),
        ('STU', D(1), D(84), (8, 9, 10), quartic(8, 9, 10, 84)),
        ('DEC', D(1), D(55), (6, 7, 8), quartic(6, 7, 8, 55)),
    )
    depth_error = prec_error = D(0)
    for name, m, k0, lengths, h in configs:
        om, lam = seed(float(m), h)
        params = tuple(map(D, lengths))
        for ells in ((2, 3, 4, 5), (7, 10, 13, 16)):
            samples = {}
            for ell in ells:
                for j in (0, 1):
                    args = m, k0, params, ell, j
                    base = flavor_pole(*args, 400, 56, om, lam)
                    high = flavor_pole(*args, 400, 76, om, lam)
                    deep = flavor_pole(*args, 800, 76, om, lam)
                    prec_error = max(prec_error, *(abs(a-b) for a, b in zip(base, high)))
                    depth_error = max(depth_error, *(abs(a-b) for a, b in zip(high, deep)))
                    if name == 'RN':
                        assert abs(complex(*deep)-rn_mode(.75, ell, j, 600)) < 1.e-10
                    samples[ell, j] = deep
            values = [samples[e, j][i] for j, i in ((0, 0), (1, 0), (0, 1)) for e in ells]
            fitted = estimate(ells, values, validate=True)
            error = abs(fitted/m-1)
            chi, drift = sensitivity(ells, values, D('1e-16'))
            alt, drift2 = sensitivity(ells, values, D('1e-20'))
            assert abs(alt/chi-1) < D('1e-14')
            assert drift == drift2
            assert error < (D('7e-5') if ells[0] == 2 else D('1.3e-7'))
            print(f"{name:4s} {ells}: B={fitted:.13f}, relative bias={error:.6e}, chi={chi:.8f}, shift (ppm test)={100*drift:.6f}%")
    assert depth_error < D("1e-15") and prec_error < D("1e-45")
    print(f"Maximum pole changes with depth {depth_error:.3e}, precision {prec_error:.3e}")


if __name__ == '__main__':
    with localcontext() as ctx:
        ctx.prec = 70
        run()
