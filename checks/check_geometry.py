"""Exact exterior inequalities, quartic charges and inverse-width coefficients.

All polynomial lists use ascending powers. The rational checks certify the
finite inequalities stated in the paper. A separate mesh scan evaluates the
actual transformed stress tensor as a diagnostic of the sign conventions.
"""
from fractions import Fraction as F
from itertools import product
import math
from checks import root


def multiply(*factors):
    out = [1]
    for poly in factors:
        if isinstance(poly, (int, F)):
            out = [poly*x for x in out]
            continue
        row = [0]*(len(out)+len(poly)-1)
        for i, x in enumerate(out):
            for j, y in enumerate(poly):
                row[i+j] += x*y
        out = row
    return out


def add(*polys):
    return [sum(a[i] for a in polys if i < len(a))
            for i in range(max(map(len, polys)))]


def derivative(poly):
    return [i*poly[i] for i in range(1, len(poly))]


def value(poly, x):
    return sum(c*x**i for i, c in enumerate(poly))


def quartic(b, p, q, k0):
    """Expand H=P/U directly from the partial fractions, with m=1."""
    x = [1, 1]  # X=x+1
    return add(multiply([0, 2, 1], add(multiply(x, x), multiply(2*b, x), [k0])),
               multiply(2*p*q, x), [p*p+q*q])


def discriminant(poly):
    e, d, c, b, a = poly
    i = 12*a*e - 3*b*d + c*c
    j = 72*a*c*e + 9*b*c*d - 27*a*d*d - 27*b*b*e - 2*c**3
    return F(4*i**3-j**2, 27)


def check_triples():
    brackets = [(-9, -7, -4, -3, -2),
                (-14, -6, F(-7, 2), F(-5, 2), -2),
                (-16, -5, -3, F(-5, 2), -2)]
    for j in range(3):
        h = quartic(8+j, 8+(j+1)%3, 8+(j+2)%3, 84)
        assert h[0] == (19-j)**2
        assert all((-1)**i * value(h, x) > 0 for i, x in enumerate(brackets[j]))
    data = [([225,248,96,16,1], [11712,8832,2256,192,0], 32),
            ([196,236,102,18,1], [7152,11616,6720,1680,156], 84),
            ([169,228,108,20,1], [9936,17376,11184,3168,336], 144)]
    for j, (poly, coeff, minimum) in enumerate(data):
        h = quartic(6+j, 6+(j+1)%3, 6+(j+2)%3, 55)
        assert h == poly and discriminant(h) == -110336
        v, p = derivative(h), [0, 2, 1]
        a = add(multiply(3, v, v), multiply(-4, h, derivative(v)))
        b = add(multiply(4, h, h), multiply(-1, derivative(multiply(p,v)), h),
                multiply(p, v, v))
        assert a[:5] == coeff and min(coeff) >= 0 and not any(a[5:])
        assert min(b[:7]) == minimum > 0 and not any(b[7:])
    print("Both triples: 12 strict root brackets and 3 exact stress certificates.")


def check_width():
    """Revert s^2=y^2(1-2My+Q^2 y^2) by coefficient matching."""
    for mass in (F(1), F(5, 2), F(1, 8)):
        for q2 in (F(0), F(3, 4), F(15, 2)):
            y = [0, 1]
            for j in range(2, 6):
                f = add([1], multiply(-2*mass, y), multiply(q2, y, y))
                a = multiply(y, y, f)
                y.append(-F(a[j+1] if j+1 < len(a) else 0, 2))
            assert y[2] == mass and 2*y[3] == 5*mass**2-q2
            assert 8*y[5] == 7*(33*mass**4 - 18*mass**2*q2 + q2*q2)
            a, x = 2*y[3], mass**2
            assert 8*y[5] == 7*(-32*x*x+8*a*x+a*a)
    print("Inversion of the magnetic width: 9 exact series through degree 5.")


def check_flavor_width():
    """Solve both endpoint equations formally through degree 4 with Fractions.

    At the outer end use Y=y/s and solve Y^2=s^2/U with y=sY.
    At the inner end solve for sigma as a power series in s.
    """
    def mul(*args):
        return multiply(*args)[:5]

    def powers(z, n):
        out = [[1]]
        for _ in range(n):
            out.append(mul(out[-1], z))
        return out

    def coefficient(v, j):
        return v[j] if j < len(v) else 0

    def outer(y, m, k, b, p, q):
        # y=2 exp(-sigma)/m, so v*y=1+m^2*y^2/4. Use the actual poles.
        my = mul(m/2, y)
        t = add([1], mul(my,my))
        plus = [i+1 for i in range(3)]
        poles = add(*[mul(plus[i]*((p+q)**2-(-1)**i*(p-q)**2), z)
                      for i, z in enumerate(powers(my, 2))])
        return add(mul(t,t),mul(2*b,t,y),mul(k,y,y),mul(m/2,y,y,y,poles))

    def width(m, k, b, p, q):
        Y = [1]
        for j in range(1,5):
            y = mul([0,1], Y)
            residual = add(outer(y,m,k,b,p,q), mul(-1,Y,Y))
            Y.append(F(coefficient(residual,j), 2))
        w = powers(add(Y, [-1]), 4)
        logarithm = add(*[mul(F((-1)**(j-1), j), w[j]) for j in range(1,5)])
        # Expanding (sigma/s)^2=sigma^2/U on the inner branch, use
        # sigma^2 / (2(cosh(sigma)-1)) = 1 - sigma^2/12 + ...
        c = p+q
        constant = m*m+2*m*b+k-c*c/12-(p-q)**2/4
        inner = [0,c,0,c*constant/2,0]
        return add(logarithm, inner)[1:5]

    count = 0
    for m, k, tri in ((1,55,(6,7,8)), (1,84,(8,9,10)), (1,7,(2,2,2)),
                      (F(1,2),F(11,2),(2,2,F(5,2))),
                      (F(7,3),F(8,9),(F(2,3),F(7,8),F(11,10)))):
        m, k = F(m), F(k)
        for j in range(3):
            b, p, q = map(F,tri[j:]+tri[:j])
            s1, a2, a3, a4 = width(m, k, b, p, q)
            d = 2*a2
            assert s1 == b+p+q and k == d-m*m/2
            r3 = a3-s1*(m*m+k)/2+s1**3/6
            r4 = a4-d**2/4-m**4/32-m*m*s1**2/2
            det = m*(s1+3*m/2)
            s2 = (2*m*r3+r4/2)/det
            s3 = ((m+s1/2)*r4+m*m*r3)/det
            assert s2 == b*p+b*q+p*q and s3 == b*p*q
            count += 1
    print(f"Flavor classification: {count} exact width inversions including repeated roots.")


def check_peak_cubic():
    """Formal identities in the peak coordinate. No global admissibility assumption."""
    def from_local(m, z, inv_height, rho2, a):
        # a here is the coefficient a of F(w) divided by sqrt(P_c).
        pc = z*z-m*m
        base = [-inv_height*m*m, 0, inv_height]
        factor = [rho2-rho2*a*z+z*z, rho2*a-2*z, 1]
        h = add(base, multiply([-z, 1], [-z, 1], factor))
        s = 2*z*a+pc/rho2-5*a*a*pc/4
        t = 2*z*a+3*pc/rho2-7*a*a*pc/4
        c = rho2*(7*s-5*t)/8-m*m
        y = z*z
        assert h[3]/2 == c/z-z and h[2] == inv_height+rho2-6*c
        assert (y-m*m)*((y+c)**2-rho2*y)+(t-s)*rho2**2*y/2 == 0
        assert h == add(base, multiply([-z, 1], [-z, 1], [rho2-y-2*c, 2*c/z, 1]))
        # Compare the two cubics including their scale at four distinct points.
        for point in (F(-2), F(0), F(1), F(3)):
            x = 4*(point-m*m)/rho2-2*(t-s)
            old = (x+2*(t-s))*((3*s-t+2*x)**2-16*x)-64*m*m*x/rho2
            new = (point-m*m)*((point+c)**2-rho2*point)+(t-s)*rho2**2*point/2
            assert old*rho2**3 == 256*new
        return s, t, c, h

    count = 0
    for m, gap, inv_height, rho2, a in product(
            (F(1,2), F(1), F(7,3)), (F(1,2), F(1), F(3,2)),
            (F(2), F(19)), (F(1), F(8), F(25)), (F(-3), F(0), F(3,2), F(4))):
        from_local(m, m+gap, inv_height, rho2, a)
        count += 1
    assert count == 216
    print(f"Peak factorization and affine cubic change: {count} rational inputs.")

    count = 0
    for m, z1, z2, z3 in product(
            (F(1), F(1,2), F(2)), (F(5,2), F(3), F(4)), (F(5,2), F(3), F(5)),
            (F(-1,4), F(-1,3), F(0), F(1,2), F(2), F(5))):
        c = z1*z2*z3/m
        rho2 = z1*z1+z2*z2+z3*z3+2*c-m*m
        assert rho2 > 0
        same = set()
        for x, y in ((z1, z2), (z2, z1)):
            s, t, recovered, h = from_local(m, x, F(83), rho2, 2*(x+c/x)/rho2)
            assert recovered == c
            b, p, q = y*z3/m-x, x*z3/m-y, x*y/m-z3
            k0 = h[2]+m*m
            assert p+q > 0
            assert h == add(multiply([-m*m, 0, 1], [k0, 2*b, 1]),
                            [m*m*(p*p+q*q), 2*m*p*q])
            assert value(h, m) == m*m*(p+q)**2 and value(h, -m) == m*m*(p-q)**2
            same.add((s, t, k0))
        assert len(same) == 1
        count += 1
    assert count == 162
    print(f"Signed exchanges: {count} exact checks including repeated and zero roots.")


def check_stationary():
    """Evaluate G, G' and G'' from their partial fractions after signed exchanges."""
    count = 0
    grid = tuple(F(i, 3) for i in range(-10, 16))
    for m, gap, v, w in product((F(1), F(2), F(1,2)), (F(1,2), F(2), F(5)), grid, grid):
        if v+w <= 0:
            continue
        coords = [m+gap, v, w]
        bval = [coords[(j+1)%3]*coords[(j+2)%3]/m-coords[j] for j in range(3)]
        c, s2 = math.prod(coords)/m, sum(x*x for x in coords)
        for i in range(3):
            b, p, q = bval[i:]+bval[:i]
            if p+q <= 0:
                continue
            x, y, z = coords[i:]+coords[:i]
            assert x > m
            assert y+z == m*(p+q)/(x-m) and y-z == -m*(p-q)/(x+m)
            plus, minus = m*(p+q)**2/2, m*(p-q)**2/2
            g = x*x+2*b*x+plus/(x-m)-minus/(x+m)  # G minus k0
            dg = 2*x+2*b-plus/(x-m)**2+minus/(x+m)**2
            ddg = 2+2*plus/(x-m)**3-2*minus/(x+m)**3
            assert dg == 0 and g == 4*c-s2
            assert (x*x-m*m)*ddg/2 == s2+2*c-m*m
            count += 1
    assert count == 8647
    print(f"Stationary point identities from signed partial fractions: {count} exact checks.")


def smooth_seed():
    h, q2 = F(59, 50), F(999, 1000)
    k = h**4*(h**2-2*h+q2)
    c0, c1 = F(2016, 1000), F(2017, 1000)
    return h, q2, k, c0, c1


def smooth_bounds():
    """Two rational majorants on every closed subinterval of 0 <= w <= 1."""
    h, q2, k, c0, c1 = smooth_seed()

    def static(r):
        return r*r-2*r+q2-k/r**4

    def photon(r):
        return r*r-3*r+2*q2-4*k/r**4

    def scaled_lapse(r):
        return r**6*static(r)

    assert h > 1 and k > 0 and static(h) == 0
    assert 2-80*k/h**6 > 0 and photon(h) < 0 and photon(c0) < 0 < photon(c1)
    gx = 5*k/(q2*h**4)
    assert gx == F(157, 999) < F(1, 6)
    assert (1-6*gx)/(1-2*gx) == F(57, 685) > 0
    loss = 1-F(36, 37)**2
    assert loss == F(73, 1369) > F(533, 10000)
    radial, transverse = [], []
    assert 2*q2*h**4-10*k > 0
    for j in range(200):
        v, w = F(j, 200), F(j+1, 200)
        lo, hi = c0*(1-w)+h*w, c1*(1-v)+h*v
        y = 4/w-4
        den = sum(y**i/math.factorial(i) for i in range(5))
        p = 1/(9*(c0-h)*w**2*den)
        z = (4-2*w)/((c1-h)*w**2)
        a = 6*hi**6*(hi-1)+12*k*hi
        b = scaled_lapse(hi)
        radial.append((a*p+6*b*p*p)/(2*q2*h**4-10*k))
        transverse.append((max(0, a-4*scaled_lapse(lo)*z)*p+6*b*p*p)/(10*k))
    return radial, transverse


def check_smooth():
    radial, transverse = smooth_bounds()
    h, q2, k, c0, c1 = map(float, smooth_seed())
    gx, loss = 5*k/(q2*h**4), 1-(36/37)**2
    for label, bounds, limit, index in (("radial", radial, F(378, 1000), 134),
                                         ("transverse", transverse, F(949, 1000), 185)):
        assert max(bounds) < limit and bounds.index(max(bounds)) == index
        print(f"200 exact {label} bounds: max {float(max(bounds)):.12f} at index {index}.")
    print(f"Seed chi >= {float((1-6*gx)/(1-2*gx)):.9f}, area decrease {float(loss):.8%}.")

    # Separate direct evaluation using all components of the mixed Hessian.
    def static(r):
        return r*r-2*r+q2-k/r**4

    def photon(r):
        return r*r-3*r+2*q2-4*k/r**4

    c = root(photon, float(c0), float(c1))
    minima = [math.inf]*4
    for j in range(10001):
        w = j/10000
        r = c-(c-h)*w
        f = static(r)/r**2
        df = 2/r**2-2*q2/r**3+6*k/r**7
        bump = math.exp(4-4/w)/36 if w else 0.
        u = 1+bump
        du = -4*bump/((c-h)*w**2) if w else 0.
        ddu = -du*(4/w**2-2/w)/(c-h) if w else 0.
        rho = q2/r**4-5*k/r**8
        pt = q2/r**4-15*k/r**8
        hessian = [df*du/2, f*ddu+df*du/2, f*du/r]
        box = sum(hessian)+hessian[2]
        gt, gr, ga = [u*u*g + 2*u*(v-box)+3*f*du**2
                      for g, v in zip((-rho, -rho, pt), hessian)]
        margins = [-gt+gr, -gt-gr, -gt+ga, -gt-ga]
        minima = [min(old, r**8*val) for old, val in zip(minima, margins)]
    assert min(minima) > -1.e-10
    print("10001-point direct stress scan, minima scaled by r^8:",
          " ".join(f"{x:.8g}" for x in minima))


if __name__ == "__main__":
    if not __debug__:
        raise SystemExit("Run without -O so that assertions are enabled.")
    check_triples()
    check_width()
    check_flavor_width()
    check_peak_cubic()
    check_stationary()
    check_smooth()
