"""Static inverse tests independent of the continued-fraction computations."""
from fractions import Fraction as F
import math as m
from checks import displaced_transmission, high_degree, exact_limits


def laurent_product(*args):
    out = {0: F(1)}
    for poly in args:
        terms = {}
        for i, x in out.items():
            for j, y in poly.items():
                terms[i+j] = terms.get(i+j, 0) + x*y
        out = terms
    return out


def moments(eps):
    """Integrate even Laurent polynomials from -1 to 1 above zero."""
    def integrate(poly):
        assert all(k % 2 == 0 for k in poly)
        return sum(2*c/(k+1) for k, c in poly.items())
    g = {0: F(1), 2: F(-1)}
    w = {-2: F(-1, 16), 0: -eps, 2: eps**2}
    # V=g^2 w and V'=g^2(-2tw+g w_t/2), t=tanh(sigma/2), g=1-t^2.
    derivative = laurent_product({1: -2}, w)
    for k, c in w.items():
        derivative[k-1] = derivative.get(k-1, 0) + k*c/2
        derivative[k+1] = derivative.get(k+1, 0) - k*c/2
    k1 = integrate(laurent_product(g,w))
    k2 = -integrate(laurent_product(g,g,g,w,w))/4
    k3 = (2*integrate(laurent_product(g,g,g,g,g,w,w,w))
          + integrate(laurent_product(g,g,g,derivative,derivative)))/16
    return k1, k2, k3


def check_trace():
    for frac in (F(0), F(1,5), F(-1,8)):
        eps = float(frac)
        k1, k2, k3 = moments(frac)
        j2, j4 = exact_limits(eps)
        assert abs(float(k1)/2+1/12-j2) < 1.e-14
        assert abs(float(k2)/2-1/360-j4) < 1.e-14
        if not eps:
            assert (k1, k2, k3) == (F(1,4), F(-1,96), F(1,320))
        print(f"eps={eps:g}  K1,K2,K3 = {float(k1):.12g}, "
              f"{float(k2):.12g}, {float(k3):.12g}")
        err, residuals = 0., []
        for L in (.5, 1.5, 2.5, 4., 8., 12., 16.):
            a = displaced_transmission(eps, .37, steps=24000, angular=L)
            a2 = displaced_transmission(eps, .55, steps=35000, angular=L)
            err = max(err, abs(a-a2))
            if L == .5:
                d2 = m.pi/2*m.exp(-2*eps)
            else:
                d2 = high_degree(eps, L-.5, scale=.0075, edge=30.)[1]*m.exp(-2*eps)
            err = max(err, abs(a-d2))
            if eps == 0.:
                exact = L*(m.gamma(L)/m.gamma(L+.5))**2
                err = max(err, abs(exact-d2), abs(a-exact))
            if L in (4., 8., 16.):
                remainder = m.log(a2.real)-k1/L-k2/L**3-k3/L**5
                residuals.append(abs(remainder))
            print(f"  L={L:4.1f} a_s={a.real:.12g} D^2={d2:.12g}")
        print(f"  max determinant and mesh discrepancy: {err:.3g}")
        print("  absolute trace remainders at L=4,8,16:",
              *(f"{v:.6g}" for v in residuals))
        assert err < 1.e-8
        assert all(75 < x/y < 170 for x,y in zip(residuals, residuals[1:]))


def check_extrapolation():
    """Exact static Schwarzschild transfers H_l=2^l/binom(2l,l)."""
    def data(j):
        return m.log(2**j/m.comb(2*j, j)) - .5*m.log(2*m.pi*(j+.5))
    def pair(j):
        p, q = j+.5, 2*j+.5
        return 2*(p*data(2*j)-q*data(j))/j, 1/p+1/q
    print("ell   log error from two degrees  from three degrees")
    for ell in (4, 8, 16, 32, 64):
        v, c = pair(ell)
        w, d = pair(2*ell)
        corr = (c*w-d*v)/(c-d)
        assert abs(v-c/4) < .03/ell**3 and abs(corr) < .02/ell**3
        print(f"{ell:3d}       {v:.10g}     {corr:.10g}")


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    check_trace()
    check_extrapolation()
