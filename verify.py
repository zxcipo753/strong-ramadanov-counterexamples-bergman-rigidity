#!/usr/bin/env python3
"""Finite identities in the accompanying manuscript. Standard library only."""
import argparse
from fractions import Fraction as Q
from itertools import product
from math import factorial as fac, comb, prod


def need(ok, why):
    if not ok:
        raise ArithmeticError(why)


# Dense jets in increasing degree, over the rationals or a polynomial ring.
def mul(a, b):
    return [sum(a[j]*b[i-j] for j in range(i+1)) for i in range(len(a))]


def power(a, n):
    if n == 0:
        return [Q(1)] + [Q(0)]*(len(a)-1)
    if n == 1:
        return a
    t = power(a, n//2)
    u = mul(t, t)
    return mul(u, a) if n % 2 else u


def direct(m, B, free=Q(0)):
    """Solve (11), including a possible supplied coefficient beyond resonance."""
    d = m+1
    L = len(B)-1
    y = [Q(0), Q(1)] + [Q(0)]*L

    def value(a):
        p = [(i+1)*a[i+1] for i in range(L+1)]
        v = [(i+1)*p[i+1] for i in range(L)] + [Q(0)]
        r = [u-w for u, w in zip(mul(p, p), mul(a[:-1], v))]
        return mul(power(p, m-1), r)

    res = None
    for i in range(1, L+1):
        lhs = value(y)
        if i <= d:
            need(lhs[:i] == B[:i], 'lower jet')
        z = y[:]
        z[i+1] += 1
        slope = (i+1)*(d-i)
        need(value(z)[i]-lhs[i] == slope, ('slope', m, i))
        if i != d:
            y[i+1] = (B[i]-lhs[i])/slope
        else:
            res = B[i]-lhs[i]
            y[i+1] = free
    return res, y


def inverse(m, b, h):
    """Independent inverse-coordinate computation using exponential modes."""
    d = m+1
    weights = {}
    for a, t in [(m-1, h), (b, 1/h)]:
        part = {2*j-a: Q(comb(a, j), 2**a)*(1-t)**j*(1+t)**(a-j)
                for j in range(a+1)}
        joined = {}
        for i, v in (weights or {0: Q(1)}).items():
            for j, w in part.items():
                joined[i+j] = joined.get(i+j, 0)+v*w
        weights = joined
    need(sum(weights.values()) == 1, 'constant term')
    exp = {i: [Q(1)] for i in weights}
    s, H, deriv = [Q(0), Q(1)], [Q(1)], [Q(1)]
    for j in range(1, d+1):
        for a, v in exp.items():
            v.append(a*sum(i*s[i]*v[j-i] for i in range(1, j+1))/j)
        g = sum(weights[a]*v[j] for a, v in exp.items())
        if j < d:
            H.append(d*g/(d-j))
            # H D' = -H' D/d, D = s'.
            deriv.append(sum(((1-Q(1, d))*i-j)*H[i]*deriv[j-i]
                             for i in range(1, j+1))/j)
            s.append(deriv[j]/(j+1))
    return g


def target(m, b, h, c=1):
    u = h*h
    if b == 0:
        return {1: Q(0), 2: -h*(u-c)/4, 3: -2*u*(u-c)/27,
                4: h*(u-c)*(37*u-36*c)/256,
                5: 2*u*(u-c)*(123*u-125*c)/3125,
                6: -h*(u-c)*(18899*u*u-37228*u*c+18225*c*c)/186624}[m]
    poly = {
        (2, 1): -(u-1)**2*(u+1)/4,
        (4, 1): (u-1)**2*(333*u**3-93*u**2-93*u-179)/2304,
        (4, 3): (u-1)**2*(u+1)*(37*u**2-70*u+37)/256,
        (6, 1): -(u-1)**2*(2362375*u**5-3193325*u**4+191270*u**3
                              +191270*u**2-229069*u+729319)/23328000,
        (8, 3): (u-1)*(78279133121*u**8-330471899618*u**7
                         +498680010430*u**6-280392683018*u**5
                         +12654032218*u**3+20843972066*u**2
                         +6572459410*u-9613244769)/1007052390400
    }[m, b]
    return poly/h**(m+1)


def resonances():
    for m, b in [(i, 0) for i in range(1, 7)]+[(2, 1), (4, 1), (4, 3),
                                                (6, 1), (8, 3)]:
        # h^(m+1) times each residual is a polynomial in h^2 of degree <= m+1.
        for node in range(1, m+3):
            h = Q(node)

            def jet(a, c):
                return [(-a if j % 2 else Q(1))*c**(j//2)/fac(j)
                        for j in range(m+2)]

            for c in ([1, 0, -1] if b == 0 else [1]):
                B = mul(power(jet(h, c), m-1), power(jet(1/h, c), b))
                g, y = direct(m, B)
                need(g == target(m, b, h, c), ('resonance', m, b, c, h, g))
                if c == 1:
                    need(g == inverse(m, b, h), ('inverse', m, b, h))
                if (m, b, c) == (5, 0, 1):
                    u = h*h
                    need(y[2:7] == [-2*h/5, (25-9*u)/150, -8*h**3/375,
                                    -(7*u+25)*(17*u-25)/75000,
                                    h*(11619*u**2-23750*u+11875)/562500],
                         'displayed quadric jet')
    u = Q(125, 123)
    need(u > 1 and u/(u-1) == Q(125, 2) and 123*u == 125, 'round root')
    need(18899-37228+18225 < 0 and 37798 > 37228, 'second round family')
    need(333-93-93-179 < 0 and 999-186-93 > 0, 'projective root')
    need(70**2 < 4*37**2, 'projective line factor')
    print('PASS  Direct and inverse resonances, round m=1..6 and projective tests.')
    print('PASS  Flat and trigonometric tests, direct jets and root signs.')


def log_test():
    """Use the derivative formulation in (16), independently of (19)."""
    delta = Q(123, 125)
    b = [(-1)**j*delta**(j//2)/fac(j) for j in range(8)]
    expected = -Q(74016, 390625)
    for A in [Q(0), Q(1), Q(-2, 3)]:
        g, y = direct(5, power(b, 4), A)
        need(g == 0, 'scaled resonance')
        a = y[1:]
        need(a == [1, -Q(2, 5), Q(13, 125), -Q(8, 375), Q(1501, 468750),
                   -Q(527, 1171875), A, Q(4, 5)*A-Q(15542, 341796875)],
             'scaled coefficients')
        # For k=1, f is proportional to (x*b^3*a)'/b.
        v = mul(power(b, 3), a)
        jet = []
        for j in range(8):
            jet.append((j+1)*v[j]-sum(b[i]*jet[j-i] for i in range(1, j+1)))
        Z = [jet[i]*fac(i) for i in range(8)]
        scale = mul(a, mul(b, b))
        slope = mul(a, mul(b, [(i+1)*b[i+1] for i in range(7)]+[Q(0)]))
        need(Z == [1]+[fac(i+1)*scale[i]+fac(i)*slope[i-1] for i in range(1, 8)],
             'Laplace normalization')
        P = [Q(1)]
        for j in range(1, 8):
            P.append((-delta if j == 2 else Q(0))
                     - sum(Z[i]*P[j-i] for i in range(1, j+1)))
        need(P[7]-P[6] == expected, 'Bergman trace')
    print('PASS  N=6 log trace, P[7]-P[6] = -74016/390625, free jet cancels.')


# Differential polynomials over Q. A monomial is a sorted tuple of indices of
# the factors f^(i). There are no jet truncations or numerical substitutions.
class Poly:
    def __init__(self, data):
        if isinstance(data, dict):
            self.c = {m: Q(v) for m, v in data.items() if v}
        elif isinstance(data, Poly):
            self.c = data.c
        else:
            if isinstance(data, float):
                raise TypeError('inexact scalar')
            self.c = {(): Q(data)} if data else {}

    def __add__(self, other):
        out = self.c.copy()
        for m, v in Poly(other).c.items():
            out[m] = out.get(m, 0)+v
        return Poly(out)

    __radd__ = __add__

    def __neg__(self):
        return Poly({m: -v for m, v in self.c.items()})

    def __sub__(self, other):
        return self+(-other)

    def __rsub__(self, other):
        return -self+other

    def __mul__(self, other):
        terms = Poly(other).c
        out = {}
        for u, a in self.c.items():
            for v, b in terms.items():
                m = tuple(sorted(u+v))
                out[m] = out.get(m, 0)+a*b
        return Poly(out)

    __rmul__ = __mul__

    def __truediv__(self, n):
        return self*Q(1, n)

    def __pow__(self, n):
        need(n >= 0, 'negative exponent')
        a = Poly(1)
        for _ in range(n):
            a *= self
        return a

    def partial(self, i):
        out = {}
        for m, v in self.c.items():
            if i in m:
                j = m.index(i)
                out[m[:j]+m[j+1:]] = v*m.count(i)
        return Poly(out)

    def diff(self):
        out = {}
        for m, v in self.c.items():
            for j, a in enumerate(m):
                mm = tuple(sorted(m[:j]+(a+1,)+m[j+1:]))
                out[mm] = out.get(mm, 0)+v
        return Poly(out)

    def zero(self, label):
        need(not self.c, (label, list(self.c.items())[:3]))

    # Coefficient extraction and substitution for the multivariate checks.
    def name(self):
        ((key, val),) = self.c.items()
        need(len(key) == 1 and val == 1, "expected an indeterminate")
        return key[0]

    def d(self, *variables):
        out = self
        for var in variables:
            out = out.partial(var.name())
        return out

    def uses_only(self, *variables):
        names = {v.name() for v in variables}
        return all(set(term) <= names for term in self.c)

    def coeff(self, var, degree=1):
        i = var.name()
        return Poly({tuple(j for j in term if j != i): value
                     for term, value in self.c.items() if term.count(i) == degree})

    def degree(self, var):
        i = var.name()
        return max((term.count(i) for term in self.c), default=-1)

    def sub(self, values):
        """Simultaneous substitution, including nonconstant polynomials."""
        image = {v.name(): Poly(a) for v, a in values.items()}
        result = Poly(0)
        for term, value in self.c.items():
            if any(i in image and not image[i].c for i in term):
                continue
            rest = tuple(i for i in term if i not in image)
            item = Poly({rest: value})
            for i in term:
                if i in image:
                    item *= image[i]
            result += item
        return result

    def scalar(self):
        need(self.uses_only(), "expected scalar")
        return self.c.get((), Q(0))


def total_derivative(poly, label):
    """Construct a primitive by eliminating each highest derivative linearly."""
    rest, prim = poly, Poly(0)
    while rest.c:
        j = max((m[-1] if m else -1) for m in rest.c)
        need(j >= 1, label)
        a = {}
        for m, coeff in rest.c.items():
            if m and m[-1] == j:
                need(m.count(j) == 1, ('nonlinear leading jet', label))
                n = m[:-1]+(j-1,)
                a[n] = coeff/n.count(j-1)
        inc = Poly(a)
        rest -= inc.diff()
        prim += inc
    (prim.diff()-poly).zero(label)
    # An f' times polynomial in f'' in the primitive can grow at infinity.
    # Expand f''=2+O(p^-3) first. All remaining powers must decay.
    r = Poly({(2,): 1})
    expanded = Poly(0)
    for m, c in prim.c.items():
        base = tuple(i for i in m if i != 2)
        expanded += Poly({base: c})*(r+2)**m.count(2)
    for m in expanded.c:
        need(sum((2-i if i < 2 else -1-i) for i in m) < 0,
             ('primitive at infinity', label, m))


def annulus_pullback():
    """Check the logarithmic chart and (51) independently of the recurrence."""
    # Formal variables. The first two are x and P_0 o L. In the radial
    # two-by-two block let (A,B,C) = (P_xx,P_xq,P_qq) and y=P_q.
    x, p0, A, B, C, y, S, T = (Poly({(i,): 1}) for i in range(8))
    # DL=diag(z,1,...,1). Only the base row and conjugate column
    # change in the active Hermitian block. Use independent conjugates.
    z, zb, Bbar = (Poly({(i,): 1}) for i in (9, 10, 11))
    det0 = A*C-B*Bbar
    detL = (z*zb*A)*C-(z*B)*(zb*Bbar)
    (detL-z*zb*det0).zero('active Hermitian block under pullback')
    for k in range(1, 5):
        d, c = k+2, Q(k, k+2)
        # log |det DL|^2 = x, for L(zeta,w)=(exp(zeta),w).
        # An affine correction leaves all mixed Hessian entries unchanged.
        shift = x/d
        pulled = x+d*p0
        (pulled-d*(p0+shift)).zero(('annular Jacobian', k))
        need((pulled-d*(p0-shift)).c == (2*x).c, ('wrong-sign control', k))

        # Differentiate P+c*q along y at fixed x, clearing q_y=1/C.
        # For G=P-y*q, C*G_xx=C*A-B^2 by implicit differentiation.
        exp_value = y**(k-1)*(A*C-B**2)
        lhs_times_C = (d*y+k)*exp_value
        rhs_times_C = d*(y+c)*y**(k-1)*(C*A-B*B)
        (lhs_times_C-rhs_times_C).zero(('Legendre determinant (51)', k))

        # Independent exact solution F=sin x. S=sin x, T=exp q, D=S-T.
        # v_+ o L=exp(x/d)*D. Check the log determinant in Euclidean
        # coordinates, then check that P=-log D on the cover.
        D = S-T
        logD = Poly({(8,): 1})
        euclidean = -x/d-logD
        (-d*logD-x-d*euclidean).zero(('sine Euclidean potential', k))
        (euclidean+shift+logD).zero(('sine chart', k))
        # D^2 times the active Hessian has diagonal entries below and
        # off-diagonal -T*cos(x). Clear D^(k+3) in the radial PDE.
        xx = S*D+(1-S**2)
        qq = T*D+T**2
        xq_squared = T**2*(1-S**2)
        (T**(k-1)*(xx*qq-xq_squared)-T**k*D).zero(('sine PDE', k))
        # y=T/D, T=S*y/(1+y). The exponential in (51) is
        # y^k*(1+y)^2/S^2 and G_xx=(1+y)/S^2. Clear S^2.
        lhs = (y**k*(1+y)**2).partial(5)
        rhs = d*(y+c)*y**(k-1)*(1+y)
        (lhs-rhs).zero(('sine Legendre identity (51)', k))
    print('PASS  Annular pullback +x/d, wrong-sign control, sine PDE and (51), k=1..4.')


def annulus_expansion(k, b, lap, r, J):
    """Substitute the computed jets back into (51) with no logarithm recursion."""
    d, c = k+2, Q(k, k+2)
    # t=1/y. Exponent after removing log(f*y^d), through t^(d-1).
    g = [Poly(0)]+b[1:]
    ell = [Poly(0)]*d
    ell[1] = Poly(-k)  # the derivative of log(y) contributes -d*c/y
    for j in range(1, d):
        ell[j] += d*(1+j)*g[j]
        if j+1 < d:
            ell[j+1] += k*j*g[j]
    # Exponentiate by ordinary multiplication, then differentiate in y.
    term = [Poly(1)]+[Poly(0)]*(d-1)
    exp = term[:]
    for i in range(1, d):
        term = [v/i for v in mul(term, ell)]
        exp = [v+w for v, w in zip(exp, term)]
    # Right side divided by d*f*y^(d-1) is (1+c*t)*G_xx/(f*y).
    profile = [Poly(1), (r+k)/d]+[lap(v) for v in g[1:]]
    for j in range(d):
        rhs = profile[j]+(c*profile[j-1] if j else 0)
        ((d-j)*exp[j]-d*rhs).zero(('(51) coefficient', k, j))
    # The derivative on the left has no y^(-1) coefficient. The test
    # identifies its required residual, not its vanishing on arbitrary jets.
    (profile[d]+c*profile[d-1]-lap(J)).zero(('(51) resonance', k))


def hartogs():
    annulus_pullback()
    f, h, r, v, z, w = (Poly({(i,): 1}) for i in range(6))
    lap = lambda a: (f*a.diff()).diff()
    Y, Z, e = lap(r), f*v**2, r-2
    B = [None, e**2, Q(9, 2)*Z+27*e**2+2*e**3,
         40*Y**2+120*(r+4)*Z+3*e**2*(5*r**2+92*r+756),
         f*Y.diff()**2+(5*r+28)*Y**2+Q(16, 5)*Z*Y
         +(208*r**2+2128*r+5712)*Z/25
         +(288*r**5+6720*r**4+64720*r**3+327360*r**2)/625]
    for k, scale in enumerate([0, -72, 5184, -1152000, 1036800]):
        if not k:
            continue
        d = k+2
        c = Q(k, d)
        b = [None]
        E = [Poly(1), (r+2*k)/(k+1)]
        for j in range(1, d):
            if j >= 2:
                E.append(d*(lap(b[j-1])+c*(lap(b[j-2]) if j > 2
                                            else (r+k)/d))/(d-j))
            # Take the logarithm by its power series about 1.
            a = E[j]
            row = E[:j+1]
            row[0] = Poly(0)
            for i in range(2, j+1):
                row = [sum((row[n-z0]*E[z0] for z0 in range(1, n+1)),
                           Poly(0)) for n in range(j+1)]
                a += (-1)**(i+1)*row[j]/i
            b.append((a/d-c*((j-1)*b[j-1] if j > 1 else -1))/(j+1))
        J = b[k+1]+c*b[k]
        annulus_expansion(k, b, lap, r, J)
        need(max(max(m, default=-1) for m in B[k].c) <= k+1, 'Euler order')
        EL = Poly(0)
        for i in range(k+1, -1, -1):
            EL = B[k].partial(i)-EL.diff()
        (scale*f*J.diff()+(f**2*EL).diff()).zero(('Euler identity', k))
        if k == 1:
            (72*J-2*Y+r**2-4).zero('first profile')
        if k == 2:
            (EL-Q(9, 2)*v**2-(54*e+6*e**2-9*Y).diff().diff()).zero('second profile')
    pos3 = 560*Z+40*(f*z-r*e/2)**2+e**2*(55*r**2+868*r+6804)/3
    total_derivative(B[3]-pos3, 'third profile')
    mid = (3*f**2*w**2+(2*r+56)*f*z**2-Q(13, 5)*h*v**3
           +(108*r**2+1428*r+5712)*v**2/25)
    pos4 = (3*(f*w+h*z/2-7*r*v/12)**2+56*f*z**2
            +Q(3, 4)*(h*z+Q(67, 90)*r*v)**2
            +Q(1, 5400)*(23311*r**2+308448*r+1233792)*v**2)
    total_derivative(B[4].partial(0)-mid, 'fourth profile reduction')
    total_derivative(mid-pos4, 'fourth profile squares')
    need(868**2 < 4*55*6804 and 308448**2 < 4*23311*1233792, 'positive quadratics')
    print('PASS  Hartogs k=1..4, Legendre recurrence, Euler identities, primitives and squares.')


def cubic():
    """Compare the actual three by three border with the normal Legendre series."""
    reference = {2: -Q(175, 12), 3: -Q(6125, 72), 4: -Q(3501927, 6400),
                 5: -Q(210485429, 56250)}
    for n in range(2, 11):
        d = n+1
        # V = s sum a_j s^j r^(-1/d-3j). Evaluate all derivatives at r=1.
        a = [Q(1)]+[Q(0)]*d
        ex = [-Q(1, d)-3*j for j in range(d+1)]

        def border():
            def shifted(v):
                return [Q(0)]+v[:-1]
            v = shifted(a)
            s = [(j+1)*b for j, b in enumerate(a)]
            vs = [(j+1)*s[j+1] for j in range(d)]+[Q(0)]
            r = shifted([x*y for x, y in zip(a, ex)])
            rr = shifted([x*y*(y-1) for x, y in zip(a, ex)])
            rs = [x*y for x, y in zip(s, ex)]
            A = [[v, s, r], [s, vs, rs], [r, rs, [x-y for x, y in zip(rr, s)]]]
            val = [Q(0)]*(d+1)
            for j in range(3):
                for eps in [1, -1]:
                    term = mul(A[0][j], mul(A[1][(j+eps) % 3], A[2][(j-eps) % 3]))
                    val = [x+eps*y for x, y in zip(val, term)]
            return mul(power(s, n-2), val)

        for j in range(1, d):
            a[j] = -border()[j]/((j+1)*(d-j))
        det = border()
        need(det[:d] == [1]+[0]*(d-1), ('cubic normalization', n))
        a[d] = Q(17, 13)
        need(det == border(), ('free jet', n))
        # Independent sign recurrence from (62), coefficients at r=1.
        E, L = [Q(1)], [Q(0)]
        for j in range(1, d):
            prev = -Q(1, d) if j == 1 else 3*(j-1)*(3*j-2)*L[-1]/(d*j)
            E.append(d*prev/(d-j))
            L.append(E[j]-sum((i*L[i]*E[j-i] for i in range(1, j)), Q(0))/j)
            need(E[j] < 0 and L[j] < 0, ('cubic sign', n, j))
        value = 3*(d-1)*(3*d-2)*L[-1]/(d*d)
        need(value == det[d] < 0, ('cubic obstruction', n, value))
        if n in reference:
            need(value == reference[n], ('printed cubic coefficient', n))
    print('PASS  Cubic model n=2..10, direct border and Legendre residuals.')


def interpolate(values):
    """Recover monomial coefficients from the forward differences at 0."""
    row = list(values)
    p = [Q(0)]*len(row)
    basis = [Q(1)]
    for j in range(len(row)):
        for i, a in enumerate(basis):
            p[i] += row[0]*a
        row = [b-a for a, b in zip(row, row[1:])]
        basis = [(b-j*a)/(j+1)
                 for a, b in zip(basis+[Q(0)], [Q(0)]+basis)]
    return trim(p)


def trim(v):
    while v and not v[-1]:
        v.pop()
    return v


def coprime(p, q):
    while q:
        r = p[:]
        while len(r) >= len(q):
            c = r[-1]/q[-1]
            shift = len(r)-len(q)
            for i, v in enumerate(q):
                r[i+shift] -= v*c
            trim(r)
        p, q = q, r
    return len(p) == 1


def log_gcd():
    """Exclude simultaneous vanishing of the zeroth and first jets over Q[A]."""
    delta = Q(123, 125)
    last_k = 15
    M = last_k+7
    b = [(-1)**j*delta**(j//2)/fac(j) for j in range(M+1)]
    b2 = mul(b, b)
    xbbprime = [i*coef/2 for i, coef in enumerate(b2)]
    rows = {k: ([], []) for k in range(1, last_k+1)}
    for node in range(M//6+2):
        res, y = direct(5, power(b, 4), Q(node))
        need(res == 0, 'resonance at all interpolation nodes')
        Ak = power(b, 3)
        a_power = power(b, 0)
        for k in rows:
            Ak = mul(Ak, y[1:])
            a_power = mul(a_power, y[1:])
            # If a=T/(alpha*s), b=S/S(0), then the normalized f jet is
            # ((x^k b^3 a^k)'/b)/x^(k-1), evaluated in x=h*s.
            jet, P = [], []
            for j in range(k+8):
                jet.append((k+j)*Ak[j]-sum(b[i]*jet[j-i] for i in range(1, j+1)))
            Z = [v*fac(k+j-1)/fac(k) for j, v in enumerate(jet)]
            need(Z[0] == 1, 'normalized leading coefficient')
            # Independently form (19) before the integration by parts.
            scale, slope = mul(a_power, b2), mul(a_power, xbbprime)
            raw = [(fac(k+j)*scale[j]+fac(k+j-1)*slope[j])/fac(k)
                   for j in range(k+8)]
            need(Z == raw, ('two moment formulas', k, node))
            for j in range(k+8):
                num = Q(1) if j == 0 else (-delta if j == 2 else Q(0))
                P.append(num-sum(Z[i]*P[j-i] for i in range(1, j+1)))
            rows[k][0].append(P[k+6]-P[k+5])
            rows[k][1].append(P[k+7]-delta*P[k+5])
    # k -> (shift, exponent, floors of the three coefficients in Section 7).
    signs = {8: (54, 6, (2, 0, 16)), 9: (52, 8, (1, -2, 10)),
             10: (52, 9, (6, -4, 22)), 11: (52, 11, (3, -3, 3))}
    for k, (r, s) in rows.items():
        p, q = interpolate(r), interpolate(s)
        need(len(p) <= (k+6)//6+1 and len(q) <= (k+7)//6+1, ('degree bound', k))
        deg_u = 0 if k == 1 else 1 if k <= 5 else 2 if k <= 11 else 3
        need((len(p)-1, len(q)-1) == (deg_u, (k+7)//6), ('degrees', k))
        need(coprime(p, q), ('common zero possible', k))
        if k in signs:
            mu, e, floors = signs[k]
            # The trace is a strictly negative multiple of U_k=p.
            need(p[2] > 0 and p[1]**2 < 4*p[0]*p[2], ('trace sign', k))
            scale = Q(1, 10**6)
            a = p[2]*scale**2
            b1 = p[1]*scale+2*mu*a
            c = p[0]+mu*scale*p[1]+mu**2*a
            need(tuple(t//10**e for t in (a, b1, c)) == floors, ('sign table', k))
    print('PASS  N=6..20, rational gcd excludes simultaneous trace and slope zeros.')
    print('PASS  N=13..16, negative traces by exact quadratic discriminants.')


def polynomial(m, b):
    """Ascending coefficients of h^(m+1) G_(m+1), u=h^2."""
    d = m+1
    out = [Q(0)]*(d+1)
    basis = [Q(1)]
    for i in range(1, d+2):
        h, u = Q(i), Q(i*i)
        val = h**d*inverse(m, b, h)
        correction = (val-sum(c*u**j for j, c in enumerate(out)))
        correction /= sum(c*u**j for j, c in enumerate(basis))
        for j, c in enumerate(basis):
            out[j] += correction*c
        basis = [y-u*x for x, y in zip(basis+[Q(0)], [Q(0)]+basis)]
    return out


def shifted_cases():
    for m, b, zeros, den, coeffs in [
            (6, 1, 2, -23328000,
             [51840, -234144, 5228880, 11041720, 8618550, 2362375]),
            (8, 3, 1, 1007052390400,
             [-3448220160, -10731084672, -13014769600, -557621216,
              -8740426800, 155408942360, 377192440492, 295761165350, 78279133121])]:
        a = polynomial(m, b)
        shifted = [den*sum(a[j]*comb(j, i) for j in range(i, len(a)))
                   for i in range(len(a))]
        need(shifted == [0]*zeros+coeffs, 'shifted polynomial')
    need(234144**2 < 4*51840*5228880, 'complex projective three-space')
    print('PASS  Shifted projective polynomials and sign test.')


def show_polynomial(m, b):
    if m < 1 or b < 0:
        raise SystemExit('Require m >= 1, b >= 0.')
    coeffs = polynomial(m, b)
    print('A(r) = sinh(r)^{} cosh(r)^{}, u = coth(R)^2'.format(m-1, b))
    print('Ascending coefficients of h^{} G_{} in u:'.format(m+1, m+1))
    print('['+', '.join(str(t) for t in coeffs)+']')


def ambient():
    """Direct six-coordinate determinant, positive defining function convention."""
    # Use the polynomial engine with independent formal variables instead of
    # differential jets. Rotate to (a,ib,0,...), and use (z,iy) as coordinates.
    # w and wb are independent values of the holomorphic fiber term and its
    # conjugate. T,U,V are value and first two derivatives of t(arcosh(u)).
    a, b, w, wb, T, U, V = (Poly({(i,): 1}) for i in range(7))
    P, L = a**2-b**2, a**2+b**2
    A, e = [a, b], [a, -b]
    # The first and mixed derivatives of u carry denominators P^2 and P^3.
    g = [P*A[i]-L*e[i] for i in range(2)]
    w1 = [P**2*t for t in e]

    def entry(i, j):
        z = int(i == j)*P**2-P*(A[i]*e[j]+e[i]*A[j])+L*e[i]*e[j]
        return V*g[i]*g[j]+P*U*z-P**4*w1[i]*w1[j]

    B = [[P**4*(T-w*wb)]+[P**2*U*g[j]-P**4*w*w1[j] for j in range(2)]]
    B.extend([[P**2*U*g[i]-P**4*wb*w1[i]]+[entry(i, j) for j in range(2)]
              for i in range(2)])
    det = sum(eps*B[0][i]*B[1][(i+eps) % 3]*B[2][(i-eps) % 3]
              for i in range(3) for eps in [1, -1])
    # Four inactive axes contribute U^4/P^4. The scaled border gives P^12.
    target = P**14*((L**2-P**2)*(U**2-T*V)-P*L*T*U)
    (det-target).zero('ambient positive determinant')
    print('PASS  Direct Euclidean determinant in six coordinates over Q[a,b,w,wb,T,U,V].')


def constant_curvature():
    """Specialize (40) at constant curvature, and compare with (58)."""
    for k in range(1, 17):
        d = k+2
        c = Q(k, d)

        def at(r):
            E = [Q(1), (r+2*k)/(k+1), (r+k)/d]+[Q(0)]*k
            L = [Q(0)]
            b = [None]
            for j in range(1, d):
                L.append(E[j]-sum((i*L[i]*E[j-i] for i in range(1, j)), Q(0))/j)
                b.append((L[j]/d-c*((j-1)*b[j-1] if j > 1 else -1))/(j+1))
            C = [Q(1)]
            for j in range(1, k+1):
                C.append(-sum(E[i]*C[j-i] for i in range(1, j+1)))
            return b[k+1]+c*b[k], C[k]

        base = at(Q(2))[0]
        # Identity in R of degree at most k+1.
        for m in range(k+2):
            r = Q(4*m, k+1)-2
            val, coeff = at(r)
            need(val-base == (r-2)*coeff/(d*(k+1))**2, ('constant profile', k, r))
            if k >= 2:
                need((-1)**k*coeff > 0, ('sample sign', k, r))
    print('PASS  Constant-curvature identity over Q[R] for k=1..16.')


# Collapsing fibers over a planar base. All variables in this part
# are independent, except where a substitution is made explicitly.
def variables(names):
    return tuple(Poly({(s,): 1}) for s in names.split())


w, u, v, q, Z, Y, X = variables("w u v q Z Y x")
T = variables("T0 T1 T2 T3 T4 T5")
origin = dict.fromkeys((w,) + T, 0)


def identity(expr, label):
    Poly(expr).zero(label)


def matmul(A, B):
    return [[sum(x*y for x, y in zip(row, col)) for col in zip(*B)] for row in A]


def det2(A):
    return A[0][0]*A[1][1] - A[0][1]*A[1][0]


def determinant_check():
    # Multiply the second row and column by the fiber radius before expanding.
    g, phi, phib, p, Fss, Fz, Fb, d, c = variables("g phi phib p Fss Fsz Fsb DeltaF c")
    block = [[g*(c+p+d)+Fss*phi*phib+Fz*phib+Fb*phi, Fz+Fss*phi],
             [Fb+Fss*phib, Fss]]
    identity(det2(block) - g*(p+c+d)*Fss + Fz*Fb, "fiber Hessian")
    def matrix(names):
        a, b, c, d = variables(names)
        return [[a, b], [c, d]]
    A = matrix("a0 a1 a2 a3")
    Ab = matrix("b0 b1 b2 b3")
    M = matrix("m0 m1 m2 m3")
    B = matmul(matmul(A, M), list(zip(*Ab)))
    identity(det2(B)-det2(M)*det2(A)*det2(Ab), "Wronskian")
    print("PASS  Base/fiber determinant and Hermitian determinant identities.")


def exp_by_partitions(log, j):
    """Coefficient of degree j by multiplicities of parts, without a log recurrence."""
    def expand_part(i, remaining):
        if remaining == 0:
            return Poly(1)
        if i == 0:
            return Poly(0)
        return sum(log[i]**count * expand_part(i-1, remaining-count*i)/fac(count)
                   for count in range(remaining//i+1))
    return expand_part(j, j)


def coefficients(k):
    m = k+2
    a, c = Q(k, m), 1-w/m
    ell, C, e, h, log = [Poly(0)], [Poly(0)], [Poly(1)], [Poly(0)], [Poly(0)]
    B, lam = variables("B lam")
    for j in range(1, m):
        log.append(-m*((j+1)*B + a*(j-1)*ell[j-1] + (a if j == 1 else 0)))
        ej = exp_by_partitions(log, j)
        rhs = m*({1:a+c, 2:a*c}.get(j, 0) - (T[j-1] if j >= 2 else 0))
        eq = (m-j)*ej-rhs
        identity(eq.d(B) + m*(j+1)*(m-j), "indicial slope")
        lj = -eq.sub({B:0})/eq.d(B).scalar()
        log[j] = log[j].sub({B:lj})
        ell.append(lj)
        e.append(ej.sub({B:lj}))
        h.append(e[j]-sum((i*h[i]*e[j-i] for i in range(1,j)), Poly(0))/j)
        identity(log[j]-h[-1], ("log recursion", k, j))
        C.append(lj + a*ell[-2])
        identity(lj.sub(origin)-Q((-1)**j, j*(j+1)), ("ball solution", k, j))
    identity(C[-1].sub(origin), ("collapse constant", k))
    if k == 4:
        t1, t2, t3, t4 = T[1:5]
        identity(4050000*C[4] - (
            151875*t1**2 + (8100*w**2-114750*w+442500)*t1
            + (54000*w-450000)*t2 + 405000*t3
            + 54*w**4-1140*w**3+8375*w**2-22500*w-22500), "C4")
        identity(20250000*C[5] - (
            (253125*w-2362500)*t1**2 + 1687500*t1*t2
            + (6750*w**3-137250*w**2+960000*w-2425000)*t1
            + (45000*w**2-652500*w+2625000)*t2
            + (337500*w-2925000)*t3 + 3375000*t4
            + 36*w**5-990*w**4+10525*w**3-52500*w**2+112500*w), "C5")
    lin = [Poly(0)]
    for j in range(1, k+2):
        term = C[j].d(w) + sum(C[j].d(T[i])*lam*lin[i] for i in range(1, j))
        lin.append(term.sub(origin))
    identity(lin[-1]*fac(m)**2-prod(lam-i*(i+1) for i in range(1, k+1)),
             ("linear factors", k))
    return C


def lap(f):
    need(f.uses_only(w, u), "chain rule inputs")
    return f.d(w)*u+f.d(u)*v+f.d(w,w)*q+2*f.d(w,u)*Y+f.d(u,u)*Z


def integrated(k, C):
    # Transfer the two highest Laplacians by self-adjointness.
    expr = w*(C[-1]-C[-1].sub(origin))
    for i in range(k, 2, -1):
        a = expr.coeff(T[i])
        need(expr.degree(T[i]) == 1, "linear in highest Laplacian")
        if i == 3:
            identity(a-(w/5 if k == 3 else u/60+w**2/60-13*w/90), "T3 weight")
        expr = expr.sub({T[i]:0})+lap(a)*C[i]
    t1 = lap(C[1])
    t2 = lap(C[2].sub({T[1]:t1}))
    expr = expr.sub({T[2]:t2,T[1]:t1})
    need(expr.uses_only(w,u,v,q,Y,Z), "all Laplacians substituted")
    if k == 1:
        identity(72*expr-w*(2*u+w**2-4*w), "dimension two equation")
        return
    # Move v only when weighted by a(w)+b(w)u. Keep q*v intact.
    f = expr.coeff(v).sub({q:0})
    a, b = f.sub({u:0}), f.d(u)
    need(a.uses_only(w) and b.uses_only(w), "v multipliers")
    expr = expr-f*v+a.d(w)*u**2+a.d(w,w)*u*q-b*Z-b.d(w)*u*Y
    f = expr.coeff(Y)
    a, b = f.sub({u:0}), f.d(u)
    need(a.uses_only(w) and b.uses_only(w), "Y multipliers")
    expr = expr-f*Y-a*u**2-a.d(w)*u*q-(b*u**3+b.d(w)*u**2*q)/2
    f = expr.sub({q:0,Z:0,v:0}).coeff(u)
    need(f.uses_only(w), "u multiplier")
    return (expr-f*u-f.d(w)*q).sub({w:2-X})*{2:5184,3:-1152000,4:648000000}[k]


def sturm_check(f, x):
    """Prove positivity on [0,15] via the signed remainder sequence."""
    need(f.uses_only(x), "univariate input")
    seq = [f, f.d(x)]
    while True:
        r, b = seq[-2:]
        j = b.degree(x)
        while r.degree(x) >= j:
            i = r.degree(x)
            r -= (r.coeff(x, i).scalar()/b.coeff(x, j).scalar())*x**(i-j)*b
        if not r.c:
            break
        seq.append(-r)
    def variations(t):
        vals = [p.sub({x:t}).scalar() for p in seq]
        need(vals[0] > 0, "positive endpoint")
        nz = [a for a in vals if a]
        return sum(a*b < 0 for a,b in zip(nz,nz[1:]))
    need(variations(0) == variations(15), "Sturm count")


def curvature_check():
    x = X
    W = 2-x
    D = 36960*x**3+305040*x**2+640320*x+83520
    P = 1152*x**4+22464*x**3+174368*x**2+676096*x+1352192
    I = {
        2:9*u**2+(12+30*x)*q+(4*x**2+23*x+46)*W**2,
        3:80*Z+(720+440*x)*u**2-280*u*q+(780*x**2+2496*x+528)*q
          +(45*x**3+522*x**2+2268*x+4536)*W**2,
        4:1250*v**2+4500*q*v+4000*q**2+6125*u**3+(30000+10000*x)*Z
          +(29150*x**2+168900*x+180600)*u**2-(36900*x+107200)*u*q+D*q+P*W**2}
    for k in range(1,5):
        expr = integrated(k, coefficients(k))
        if k>1:
            identity(expr-I[k], ("integrated equation",k))
        print(f"PASS  N={k+1}, exponential series, ball jets, linear factors and energy.")
    A2=4*x**2+23*x+46-Q(196,9)
    identity(I[2]+28*(W*u+q) - (9*(u+Q(14,9)*W)**2+(40+30*x)*q+A2*W**2),
             "dimension three square")
    need(A2.sub({x:-Q(4,3)}).scalar()==Q(2,3) and A2.d(x).sub({x:-Q(4,3)}).scalar()>0,
         "dimension three lower bound")
    def bochner(A):
        return A*u**2+A*x*q-3*A.d(x)*u*q+A.d(x,x)*q**2
    identity(I[3]-bochner(Q(280,3)*x)-(
        80*Z+(720+(440-Q(280,3))*x)*u**2
        +((780-Q(280,3))*x**2+2496*x+528)*q
        +(45*x**3+522*x**2+2268*x+4536)*W**2), "dimension four")
    A,b,L=10000-25*x*x,-75650*x-3750*x*x,54500-2250*x
    G=50550+137650*x-Q(16675,2)*x**2
    square=1250*(v+Q(9,5)*q+Q(49,10)*W*u)**2
    energy=square+bochner(A)+L*Z+2*(-b*u*u+b.d(x)*u*q)+(D-x*A)*q+G*u**2+P*W**2
    identity(I[4]+6125*(2*W*(Z+u*v)-u**3)-energy,"dimension five completion")
    det = L*(D-x*A)-b*b
    identity(det-(-97278750*x**4+761967500*x**3+9483537500*x**2
                  +34164520000*x+4551840000), "displayed determinant")
    identity(det.sub({x:15})-297719171250, "right endpoint")
    for p in [A,L,G,det,P]:
        sturm_check(p,x)
    identity(lap(w*u+u**2)-(u**2+w*v+2*Y+2*u*v+2*Z), "full chain rule")
    print("PASS  Energy decompositions and exact root counts on [0,15].")


def moments_check():
    # Independent low-dimensional examples for section moments.
    for n in range(2,6):
        for alpha in product(range(3),repeat=n):
            I=Q(prod(map(fac,alpha)),fac(n+sum(alpha)))
            for i,a in enumerate(alpha):
                beta=alpha[:i]+alpha[i+1:]
                m=n-1+sum(beta)
                need(Q(prod(map(fac,beta)),prod(range(a+1,a+m+2)))==I,
                     "simplex moments")
                for j in range(n-1):
                    for l in range(n-1):
                        add=[b+int(r==j)+int(r==l) for r,b in enumerate(beta)]
                        ratio=Q(prod(map(fac,add))*fac(m-1),
                                prod(map(fac,beta))*fac(m+1))
                        need(ratio==Q((beta[j]+1)*(beta[l]+1+int(j==l)),m*(m+1)),
                             "cross-section derivative")
    s, y = variables("s y")
    for roots in [(1,4,9),(1,2,5,6),(1,3,4,9,11)]:
        def residue(r):
            return Q(1,prod(t-r for t in roots if t!=r))
        identity(sum(residue(r)*prod(s+t for t in roots if t!=r) for r in roots)-1,
                 "partial fractions, denominators cleared")
        m = len(roots)-1
        f = sum(residue(r)*(1-y)**(r-1) for r in roots)
        gap = sum(roots)-(m+1)*(m+2)//2
        identity(f.coeff(y,m)-Q(1,fac(m)), "order of vanishing")
        identity(f.coeff(y,m+1)+Q(gap,fac(m+1)), "sum of roots")
        for p in [2,3,5,7]:
            for L in [1,2,3]:
                count = sum((r+a)%p**h == 0 for a in range(p**L)
                            for h in range(1,L+1) for r in roots)
                need(count == len(roots)*sum(p**(L-h) for h in range(1,L+1)),
                     "finite shift average")
    print("PASS  Finite moment, Mellin residue and prime-shift examples.")


def local_scalar_check():
    """Expand the original equation in tau=-s with one and two real directions."""
    x, y = variables("X Y")
    for curved in (False, True):
        if curved:
            G = (1+x**2+2*y**2)**2
            W = 5+x**2-2*y**2
            directions, factor = (x,y), Q(1,4)
            free = 9+x*y+x**4+y**3
        else:
            h = (1+2*y)*(1-y)
            G = h**3
            W = 2+G.d(y,y)-9*h*h.d(y)**2
            directions, factor = (y,), Q(1)
            free = 7+3*y**2

        def delta(p):
            return factor*G*sum(p.d(t,t) for t in directions)

        identity(G*(W-2)-delta(G)+factor*sum(G.d(t)**2 for t in directions),
                 "curvature from inverse metric")
        if curved:
            dw = delta(W)
            cross = W.d(x)*dw.d(y)-W.d(y)*dw.d(x)
            identity(cross.sub({x:Q(1,3),y:Q(1,5)})+Q(4288,3375), "nonparallel gradients")

        for k in range(1,5):
            m = k+2
            f = [Poly(0)]*(m+1)

            def residual(j):
                # Coefficients of tau F_s, tau^2 F_ss, and tau(F_s+c+Delta F).
                A = [Poly(1)]+[-i*f[i] for i in range(1,j+1)]
                D = [Poly(1)]+[i*(i-1)*f[i] for i in range(1,j+1)]
                B = A[:]
                B[1] += 1-W/m
                for i in range(2,j+1):
                    B[i] += delta(f[i-1])
                left = mul(B,D)
                for t in directions:
                    dA = [a.d(t) for a in A[:j]]
                    for i, value in enumerate(mul(dA,dA)):
                        left[i+1] -= factor*G*value
                for _ in range(k-1):
                    left = mul(left,A)
                exponent = [m*a for a in f]
                exponent[1] -= k
                rhs = [Poly(1)]
                for r in range(1,j+1):
                    rhs.append(sum(i*exponent[i]*rhs[r-i] for i in range(1,r+1))/r)
                return left[j]-rhs[j]

            for j in range(1,m):
                f[j] = residual(j)/((j+1)*(m-j))
            C = coefficients(k)
            subs = {w:W}
            for i in range(1,k+2):
                subs[T[i]] = delta(C[i].sub(subs))
            r = residual(m)
            f[m] = free
            need(f[m].c and r.c, "nonzero free jet and test residual")
            identity(r-residual(m), ("free jet cancellation",curved,k))
            identity(r+subs[T[k+1]], ("direct vs Legendre residual",curved,k))
            if curved and k in (1,4):
                value = {1:Q(1,12),4:-Q(19531,103680000)}[k]
                identity(r.sub({x:0,y:0})-value, "two-direction origin")
    print("PASS  Direct and Legendre residuals on two nonconstant metrics, k=1..4.")


def matrix_check():
    lam, t, m = variables("lam t m")
    for n in range(1,10):
        freqs = list(range(-n,n+1,2))
        need(sum(j*j for j in freqs)==n*(n+1)*(n+2)//3, "frequency square sum")
        need(sum(range(n+1))==n*(n+1)//2, "ball pole sum")
        for annulus in (False,True):
            # Clear the poles. For sin^n put lambda=i*t, cancelling i^n.
            poles = freqs if annulus else [-j for j in range(n+1)]
            transform = sum(comb(n,j)*(-1)**(n-j if annulus else j)*
                            prod(lam-z for z in poles if z!=pole)
                            for j,pole in enumerate(poles))
            identity(transform-fac(n)*(2**n if annulus else 1),
                     ("spherical transform",n,annulus))
    a,b,c,d,e,f,g,h = variables("a b c d e f g h")
    U, V = [[a,b],[c,d]], [[e,f],[g,h]]
    N = [[int(i==j)+t*(m+1)*U[i][j]+t**2*(m+1)*(m+2)*(V[i][j]-m*int(i==j)/6)
          for j in range(2)] for i in range(2)]
    det = det2(N)
    coef = det.coeff(t,2)-det.coeff(t)**2/2
    tr = a*a+d*d+2*b*c
    expected = ((m+1)*tr/2-2*m*(m+1)*(m+2)/6+(m+1)*(m+2)*(e+h-tr/2))
    identity(coef-expected, "matrix log coefficient")
    length, dot = a*a+b*b, c*e+d*f
    left = (length+dot)**2-(a*(c-e)+b*(d-f))**2-length+e*e+f*f
    lower = length*(4*dot-(1-length)-c*c-d*d)+dot**2+(1-length)*(e*e+f*f)
    identity(left-lower-(a*(d-f)-b*(c-e))**2, "conormal test")
    print("PASS  Spherical transforms, spectral sums, matrix log and conormal algebra.")


def reciprocal(series):
    """Reciprocal of an ordinary power series with nonzero constant term."""
    out = [Q(1)/series[0]]
    for i in range(1,len(series)):
        out.append(-sum(series[j]*out[i-j] for j in range(1,i+1))/series[0])
    return out


def regression_examples():
    # I(a,0) is the Laplace transform at a of exp(-s)*tanh(s/2).
    y = [Q((-1)**i,fac(i)) for i in range(6)]
    plus, minus = y[:], [-c for c in y]
    plus[0] += 1
    minus[0] += 1
    t = mul(y,mul(minus,reciprocal(plus)))
    need(t[0] == 0, "linear collapse")
    need(reciprocal([fac(j)*t[j] for j in range(1,6)]) == [2,4,3,0,-Q(3,2)],
         "first negative coefficient skipped")
    # A=(1-y)R(y/10). Degree zero sees the ordinary beta moment alone.
    lam, y = variables("lam y")
    def R(f):
        return [[1+f*f,f],[f,Poly(1)]]
    M = R(y/10)
    identity(det2(M)-1, "constant determinant")
    A, B = R(Q(1,20)), R(Q(1,30))
    identity(matmul(A,B)[0][1]-matmul(B,A)[0][1]-Q(1,36000), "moving axes")

    def beta_entry(p, n, order):
        # Integral of y^(lambda-1) (1-y)^n p(y), after removing lambda^(-n-1).
        total = [Q(0)]*(order+1)
        for i in range(p.degree(y)+1):
            scale = p.coeff(y,i).scalar()*fac(n)
            term = [scale]+[Q(0)]*order
            for j in range(i,i+n+1):
                term = mul(term,[Q((-j)**h) for h in range(order+1)])
            total = [x+z for x,z in zip(total,term)]
        return total

    need(reciprocal(beta_entry(det2(M),2,5)) == [Q(1,2),Q(3,2),1,0,0,0],
         "scalar inverse")
    a,b,d = (beta_entry(p,3,9) for p in (M[0][0],M[0][1],M[1][1]))
    inv11 = mul(d,reciprocal([x-z for x,z in zip(mul(a,d),mul(b,b))]))
    for p,expected in [(1,Q(698,375)),(2,-Q(394417,31250)),(5,Q(9023683172,1171875))]:
        poly = prod((lam-j for j in range(1,p)),start=Poly(1))
        need(sum(poly.coeff(lam,j).scalar()*inv11[5+j] for j in range(p))==expected,
             ("matrix inverse Laurent coefficient",p))
    print("PASS  Skipped inverse power and rotating, determinant-preserving shear.")


def quadric_check():
    """Direct Taylor elimination in Q[h] with truncated jets."""
    h, = variables("h")
    answers={2:-h*(h**2-1)/4, 3:-2*h**2*(h**2-1)/27,
             4:h*(h**2-1)*(37*h**2-36)/256,
             5:2*h**2*(h**2-1)*(123*h**2-125)/3125}
    for d in range(2,6):
        N=d+2
        def mul(A,B):
            return [sum(A[j]*B[r-j] for j in range(r+1)) for r in range(N)]
        def deriv(A):
            return [i*A[i] for i in range(1,len(A))]+[0]
        def lhs(A):
            t=deriv(A)
            L=[b-c for b,c in zip(mul(t,t),mul(A,deriv(t)))]
            for _ in range(d-1):
                L=mul(L,t)
            return L
        g=[(Poly(1) if i%2==0 else -h)/fac(i) for i in range(N)]
        rhs=[1]+[0]*(N-1)
        for _ in range(d-1):
            rhs=mul(rhs,g)
        y=[0,1]+[0]*(N-1)
        for j in range(1,d+2):
            L=lhs(y)
            for i in range(j):
                identity(L[i]-rhs[i], ("lower jets",d,j,i))
            r=rhs[j]-L[j]
            z=y[:]
            z[j+1]+=1
            slope=(j+1)*(d+1-j)
            identity(lhs(z)[j]-L[j]-slope,("quadric slope",d,j))
            if slope:
                y[j+1]=r/slope
        identity(r-answers[d],("quadric residual",d))
    need(Q(125,123)>1 and 123*Q(125,123)==125,"quadric compatible root")
    print("PASS  Round-quadric residuals in dimensions 2 through 5.")


def linear_family_check():
    """Check the linearization by first-order pairs at k+1 nodes (degree <= k)."""
    for k in range(1,21):
        m=k+2
        a=Q(k,m)
        for lam in range(k+1):
            e, de = [Q(1)], [Q(0)]
            h, dh = [Q(0)], [Q(0)]
            dl=[Q(0)]
            dC=Q(0)
            for j in range(1,m):
                e.append(Q(m,m-j)*({1:a+1,2:a}.get(j,0)))
                de.append(Q(m,m-j)*({1:-Q(1,m),2:-a/m}.get(j,0)-lam*dC))
                h.append(e[-1]-sum((Q(i,j)*h[i]*e[j-i] for i in range(1,j)),Q(0)))
                dh.append(de[-1]-sum((Q(i,j)*(h[i]*de[j-i]+dh[i]*e[j-i])
                                       for i in range(1,j)),Q(0)))
                dl.append(-(dh[-1]/m+a*(j-1)*dl[-1])/(j+1))
                dC=dl[-1]+a*dl[-2]
            need(dC==Q(prod(lam-i*(i+1) for i in range(1,k+1)),fac(m)**2),
                 ("factorization",k,lam))
    print("PASS  Linear response in fiber dimensions 1 through 20.")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--density', nargs=2, type=int, metavar=('M', 'B'),
                        help='print the general radial polynomial for (M,B)')
    opts = parser.parse_args()
    if opts.density is not None:
        show_polynomial(*opts.density)
        return
    resonances()
    shifted_cases()
    ambient()
    log_test()
    log_gcd()
    hartogs()
    cubic()
    constant_curvature()
    determinant_check()
    curvature_check()
    moments_check()
    local_scalar_check()
    matrix_check()
    regression_examples()
    quadric_check()
    linear_family_check()
    print('Finite algebra only. Analytic and geometric proofs are in the text.')


if __name__ == '__main__':
    main()
