"""Independent real-frequency fluxes for the quartic and conformal examples.

Work throughout in units m=1, C_infty=1/2, in the sigma coordinate.
For Y''=(L^2+V-omega^2/U)Y, remove the known endpoint waves and
integrate the log-amplitude and its derivative to sigma=1. The left
and right solutions have nonzero flux at real omega>0. Evaluating a
Wronskian avoids subtraction of almost equal reflected and incident flux.
"""
import cmath
from math import ceil, comb, cosh, exp, expm1, log, pi, prod, sinh, sqrt, tanh

from checks import high_degree


def propagate(step, start, end, coefficients, slope, amplitude):
    """RK4 for a'=w, w'=A+B*w-w^2, a the complex log-amplitude."""
    n = max(1, ceil(abs(end-start)/step))
    dt = (end-start)/n
    for j in range(n):
        x = start + j*dt
        a, b = coefficients(x)
        ac, bc = coefficients(x+dt/2)
        ad, bd = coefficients(x+dt)
        w1 = slope
        k1 = a+w1*(b-w1)
        w2 = slope+dt*k1/2
        k2 = ac+w2*(bc-w2)
        w3 = slope+dt*k2/2
        k3 = ac+w3*(bc-w3)
        w4 = slope+dt*k3
        k4 = ad+w4*(bd-w4)
        slope += dt/6*(k1+2*k2+2*k3+k4)
        amplitude += dt/6*(w1+2*w2+2*w3+w4)
    return slope, amplitude


def static(s, eps):
    return -0.25/sinh(s)**2 + (eps**2*tanh(s/2)**2-eps)/cosh(s/2)**4


def v_coeff(j, eps):
    """Coefficient of exp(-j*sigma) in V, via tanh(sigma/2)=(1-y)/(1+y)."""
    def binomial(k, n):
        return (-1)**n*comb(k+n-1, n) if n >= 0 else 0
    return (-(j//2) if j%2 == 0 else 0) - 16*eps*binomial(4, j-2) + (
        16*eps**2*(binomial(6, j-2)-2*binomial(6, j-3)+binomial(6, j-4)))


def log_wronskian(b, p, q, k0, ell, omega, eps=0., step=.001, far=60., order=20):
    """Left amplitude is sqrt(sigma) sigma^(ct), right r^(-nu) exp(-tr).

    Only the Schwarzschild optical profile is used with nonzero eps.
    At the right, r=exp(sigma)/2 is an asymptotic radius, not the
    Schwarzschild areal coordinate. All estimates use the physical flux.
    """
    if eps and (b, p, q, k0) != (2, 2, 2, 7):
        raise ValueError("This conformal example uses the Schwarzschild seed.")
    C, d, c, e = .5, k0+.5, p+q, p-q
    L, t = ell+.5, -1j*omega

    def left(x):
        s = exp(x)
        X = cosh(s)
        optical = (X*X+2*b*X+k0+c*c/(4*sinh(s/2)**2)-e*e/(2*(X+1)))
        return 0.25+s*s*(L*L+static(s, eps)+t*t*optical), 0.

    wl, al = propagate(step, -22., 0., left, t*c, -22*t*c)
    wl += .5  # Convert back from log(sigma) and put back sqrt(sigma).

    # Recursively normalize the outgoing logarithmic derivative. If
    # a=log(Y r^nu exp(tr)), w=a', the coefficients of w are determined
    # successively from w'=A+2(tr+nu)w-w^2, starting with w_0=0.
    R = far/omega
    nu = .5+b*t
    coeff = [0.]
    for j in range(order):
        if j == 0:
            source = L*L-nu*nu+t*t*d
        else:
            optical = (2*b*C*(j == 1) + C*C*(j == 2)
                       + j*(c*c-(-1)**(j-1)*e*e))
            source = v_coeff(j, eps) + t*t*optical
        quadratic = sum(coeff[a]*coeff[j-a] for a in range(1, j))
        coeff.append((quadratic-source-(j+2*nu)*coeff[j])/(2*t*C))
    w = sum(v*(C/R)**j for j, v in enumerate(coeff))
    a = -sum(v*(C/R)**j/j for j, v in enumerate(coeff) if j)

    def right(s):
        r, X = C*exp(s), cosh(s)
        residual = (d+2*b*C*exp(-s)+C*C*exp(-2*s)
                    +c*c/(2*(X-1))-e*e/(2*(X+1)))
        return L*L+static(s, eps)-nu*nu+t*t*residual, 2*(t*r+nu)

    wr, ar = propagate(step, log(R/C), 1., right, w, a)
    r = C*exp(1.)
    wr -= nu+t*r
    ar -= nu*log(r)+t*r
    return cmath.log(wl-wr)+al+ar


def probability(parameters, ell, omega, eps=0., **kw):
    _, p, q, _ = parameters
    logw = log_wronskian(*parameters, ell, omega, eps, **kw)
    result = 4*omega**2*(p+q)*exp(-2*logw.real)
    assert 0 < result <= 1+1.e-10
    return result


def compare_triple():
    choices = ((6, 7, 8, 55), (7, 8, 6, 55), (8, 6, 7, 55))
    maximum = 0.
    for ell, omega in ((0, .015), (1, .07), (2, .155), (2, .213)):
        values, weighted = [], []
        for config in choices:
            _, p, q, _ = config
            raw = probability(config, ell, omega)
            other = probability(config, ell, omega, step=.0005, far=72., order=18)
            maximum = max(maximum, abs(raw/other-1))
            values.append(raw)
            weighted.append(raw/(-expm1(-2*pi*(p+q)*omega)))
        maximum = max(maximum, max(weighted)/min(weighted)-1)
        print(f"b=6,7,8  ell={ell}  omega={omega:g}   Gamma:",
              *(f"{v:.12g}" for v in values), f" weighted={weighted[0]:.12g}")
    print(f"Max relative mesh/boundary change and within-triple spread: {maximum:.3g}")
    assert maximum < 3.e-9


def check_thresholds():
    seed = (2, 2, 2, 7)
    worst = 0.
    for eps in (0., .2, -.125):
        radius2 = 4*exp(2*eps)
        transfer = [1.] + [high_degree(eps, ell, .008, edge=30.)[0]**(ell+.5) for ell in (1, 2)]
        if not eps:
            assert max(abs(x-y) for x, y in zip(transfer, (1., 1., 2/3))) < 1.e-9
        print(f"eps={eps:g} H_1={transfer[1]:.10g} H_2={transfer[2]:.10g}")
        print("omega  Gamma_l  Gamma_l/leading  H_1 and H_2 relative errors from ratios")
        for omega in (.04, .02, .01, .005):
            raw, ratios, errors = [], [], []
            for ell in range(3):
                g = probability(seed, ell, omega, eps)
                g2 = probability(seed, ell, omega, eps, step=.0005, far=72., order=18)
                worst = max(worst, abs(g/g2-1))
                factorial = prod(range(1, 2*ell+2, 2))
                leading = 4*radius2*transfer[ell]**2*omega**(2*ell+2)/factorial**2
                raw.append(g)
                ratios.append(g/leading)
                if ell:
                    errors.append(factorial*sqrt(g/raw[0])/omega**ell/transfer[ell]-1)
            print(f"{omega:.3f}", *(f"{x:.8g}" for x in raw+ratios+errors))
        assert max(abs(x-1) for x in ratios) < .04
        assert max(map(abs, errors)) < .001
    print(f"Max relative mesh/boundary change in the threshold tests: {worst:.3g}")
    assert worst < 3.e-9


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    compare_triple()
    check_thresholds()
