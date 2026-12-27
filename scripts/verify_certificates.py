"""Vertical-Sato-Tate-Murmurations v1.1.1. Standard library only. Run with python -B."""
from cmath import exp
from collections import Counter
from fractions import Fraction as F
from functools import cache
from math import asin, cos, pi, prod, sin, sqrt, ceil, floor, gcd, isqrt, tau


@cache
def units(q):
    return {x: pow(x, -1, q) for x in range(q) if gcd(x, q) == 1}


@cache
def roots(q):
    return [exp(1j * tau * x / q) for x in range(q)]


@cache
def hyper(s, y):
    z, inv = roots(s), units(s)
    return sum(z[(x + t + y * ix * it) % s]
               for x, ix in inv.items() for t, it in inv.items()) / s


def poisson():
    counts = Counter()
    worst = 0
    for q in range(2, 51):
        z, inv = roots(q), units(q)
        for b in sorted({1, 2, 6, -3, q, -q, 4, 5, 10, 12}):
            g = gcd(q, b)
            s, u = q // g, b // g
            L = next(v for v in (4, 9, 25, 49) if gcd(v, q) == 1)
            p = 53
            # No lifting: start with the original unit sieve, including its zeros.
            table = [sum(z[(b * (x * pow(L * l, -1, q) + p**3 * ix)) % q]
                         for x, ix in inv.items()) / q if l in inv else 0j
                     for l in range(q)]
            terms = {1: 1}
            for r in range(2, g + 1):
                if g % r == 0 and s % r and len(units(r)) == r - 1:
                    terms.update({a * r: -mu for a, mu in terms.items()})
            eta = len(inv) / (g * len(units(s)))
            bad = False
            for j in range(q):
                actual = sum(t * z[j * l % q] for l, t in enumerate(table)) / q
                pieces = {a: eta * mu / (a * s) * hyper(
                    s, (j * a // g * u**2 * pow(L * a, -1, s) * p**3) % s)
                    for a, mu in terms.items() if j * a % g == 0}
                err = abs(actual - sum(pieces.values()))
                worst = max(worst, err)
                assert err < 2e-12, (q, b, L, j, err)
                bad |= abs(actual - pieces.get(1, 0)) > 2e-12
                counts["frequencies"] += 1
            if len(terms) == 1:
                assert not bad
            counts["groups"] += 1
            counts["missing_prime"] += len(terms) > 1
            counts["original_failed"] += bad
            counts["s=1"] += s == 1
    # q=6, b=2, L=1, p=5. Evaluate the two real traces in Q(zeta_3) exactly.
    def kernel(l, q):
        hist = Counter((x*pow(l, -1, q) + 5**3*ix) % 3 for x, ix in units(q).items())
        assert hist[1] == hist[2]
        return F(hist[0]-hist[1], q)

    original = sum(kernel(l, 6) for l in units(6))/6
    reduced = sum(kernel(l, 3) for l in units(3))/3
    assert original == F(1, 36) and reduced/2 == F(1, 18)
    assert 0 < counts["original_failed"] == counts["missing_prime"]
    print("Witness q=6 actual", original, "uncorrected", reduced/2)
    print("Poisson", dict(counts), "repaired_max_error", f"{worst:.3g}")


def divide(a, b):
    # Coefficients in ascending order. Monic division over Z.
    rem = list(a)
    quot = [0] * (len(a) - len(b) + 1)
    for i in reversed(range(len(quot))):
        quot[i] = rem[i + len(b) - 1]
        if quot[i]:
            for j, c in enumerate(b):
                rem[i+j] -= quot[i]*c
    return quot, rem


@cache
def cyclotomic(q):
    poly = [-1] + [0]*(q-1) + [1]
    for d in range(1, q):
        if q % d == 0:
            poly, rem = divide(poly, cyclotomic(d))
            assert not any(rem)
    return poly


@cache
def hyper_hist(s, param):
    hist = [0]*s
    for x, a in units(s).items():
        for y, b in units(s).items():
            hist[(x+y+param*a*b) % s] += 1
    return hist


def fourier():
    # Both sides multiplied by q^2. Compare in Z[z]/Phi_q, no complex rounding.
    cases = frequencies = missing = failed = trivial = 0
    for q in [*range(1, 37), 40, 42, 45, 48, 54, 60, 63, 64, 72, 75, 90, 105, 108, 120]:
        inv = units(q)
        for b in sorted({1, -2, 3, -6, 12, q, q//2, -q//3} - {0}):
            g = gcd(b, q)
            s, u = q//g, b//g
            L = next(n for n in [4, 9, 25, 49, 121] if gcd(n, q) == 1)
            p = 127 if b < 0 else 131
            if (q, b) == (6, -2):
                L, p = 1, 5
            rows = [(l, [(b*(x*il*pow(L, -1, q)+p**3*ix)) % q
                         for x, ix in inv.items()]) for l, il in inv.items()]
            divs = [(1, 1)]
            for ell in range(2, q+1):
                if q % ell == 0 and s % ell and all(ell % r for r in range(2, isqrt(ell)+1)):
                    divs += [(ell*a, -mu) for a, mu in divs]
            bad = False
            for j in range(q):
                diff = [0]*q
                for l, row in rows:
                    for x in row:
                        diff[(x+j*l) % q] += 1
                for a, mu in divs:
                    if j*a % g == 0:
                        h = j*a//g
                        param = h*u*u*pow(L*a, -1, s)*p**3 % s
                        factor, rem = divmod(g*len(inv), a*len(units(s)))
                        assert not rem
                        for r, v in enumerate(hyper_hist(s, param)):
                            diff[g*r] -= mu*factor*v
                    if a == 1:
                        bad |= any(divide(diff, cyclotomic(q))[1])
                assert not any(divide(diff, cyclotomic(q))[1]), (q, b, j)
                frequencies += 1
            assert bad == (len(divs) > 1)
            cases += 1
            trivial += s == 1
            missing += len(divs) > 1
            failed += bad
    assert (cases, frequencies, trivial, missing, failed) == (384, 13066, 63, 166, 166)
    print("exact sieved Poisson groups/frequencies/s=1/extra sieve/old failures",
          cases, frequencies, trivial, missing, failed)


def local():
    checks = 0
    for ell, top in [(2, 9), (3, 6), (5, 4), (7, 3)]:
        for N, p in [(5, 3), (7, 5), (11, 7), (13, 11)]:
            if N*p % ell == 0:
                continue
            for r in range(min(40, 1+isqrt(4*p**3//N))):
                delta = (r*N)**2-4*p**3*N
                prev = 1
                for j in range(1, top+1):
                    q = ell**j
                    count = sum((x*x-r*N*x+p**3*N) % q == 0 for x in range(q))
                    value = count-prev
                    prev = value
                    rhs = 0
                    for b in range(j//2+1):
                        e = ell**b
                        D, rem = divmod(delta, e**2)
                        if rem or D % 4 not in (0, 1):
                            continue
                        if D % ell == 0:
                            chi = 0
                        elif ell == 2:
                            chi = 1 if D % 8 == 1 else -1
                        else:
                            chi = 1 if pow(D, (ell-1)//2, ell) == 1 else -1
                        rhs += e*chi**(j-2*b)
                    assert value == rhs, (ell, N, p, r, j)
                    checks += 1
    assert checks == 885
    print("local root series incl. 2-adic orders", checks)


def degeneracy():
    counts = Counter()
    for B, L in ((F(1, 2), 1), (F(5, 3), 3), (3, 1), (4, 6), (7, 2)):
        for shell in (1, 2):
            H = shell * L * B
            cut = floor(16 * H * B**2)
            for t in (1, 5, 7, 35, 77, max(1, cut), cut + 1, cut + 101):
                us = [u for u in range(-floor(2*B), floor(2*B)+1)
                      if u and gcd(u, t) == 1]
                for center in (0, F(1, 2), 10**30 + F(1, 3), -10**23 - F(5, 7)):
                    hs = range(ceil(center-H), floor(center+H)+1)
                    buckets = Counter(h*u*u % t for u in us for h in hs)
                    actual = sum(n*n for n in buckets.values())
                    assert actual >= len(hs)*len(us)
                    if t <= cut:
                        cap = len(us)**2 * len(hs) * (1 + floor(2*H/t))
                        assert actual <= cap, (B, H, t, center)
                        counts["small"] += 1
                    else:
                        total = 0
                        for u in us:
                            for v in us:
                                values = Counter((h*u*u - k*v*v) for h in hs for k in hs
                                                 if (h*u*u - k*v*v) % t == 0)
                                step = (max(abs(u), abs(v)) // gcd(u, v))**2
                                assert len(values) <= 1 and sum(values.values()) <= 1 + floor(2*H/step)
                                total += sum(values.values())
                                counts["pairs"] += 1
                        assert total == actual <= 80 * B * H
                        counts["large"] += 1
    print("Degeneracy", dict(counts))


@cache
def hurwitz(D):
    """Unsigned middle coefficient, reflect only the strict interior."""
    sixths = 0
    for b in range(D % 2, isqrt(D // 3) + 1, 2):
        ac = (b*b + D) // 4
        for a in range(max(1, b), isqrt(ac) + 1):
            if ac % a:
                continue
            c = ac // a
            if b == 0 and a == c:
                sixths += 3
            elif b == a == c:
                sixths += 2
            else:
                sixths += 6 if b in (0, a) or a == c else 12
    return F(sixths, 6)


def eta(k, N, n):
    """Logarithmic derivative of eta(z)^k eta(Nz)^k, with k*(N+1)=24."""
    assert k * (N + 1) == 24
    weights = [0] * n
    for step in range(1, n):
        for j in range(step, n, step):
            weights[j] += k * step * (1 + (step % N == 0))
    a = [1]
    for j in range(1, n):
        coeff, rem = divmod(-sum(weights[i]*a[j-i] for i in range(1, j+1)), j)
        assert rem == 0
        a.append(coeff)
    return a


def traces():
    # Moments of the semicircle kernel against x^(2j) are Catalan(j)/4^j.
    for k, coefs in ((2, [1]), (4, [1, -4]), (6, [1, -12, 16])):
        assert sum(c*m for c, m in zip(coefs, (1, F(1, 4), F(1, 8)))) == (k == 2)
    for k, N, p, top in ((2, 11, 3, 5), (4, 5, 3, 7), (6, 3, 5, 5)):
        coefficients = eta(k, N, p**top)
        iota = int(k == 2)
        row = []
        for m in range(1, top+1, 2):
            n, j = p**m, m//2
            raw = G = primitive = F(0)
            for r in range(isqrt((4*n-1)//N)+1):
                D = 4*n*N - (r*N)**2
                x2 = F(r*r*N, 4*n)
                weight = {2: F(1), 4: 1-4*x2, 6: 1-12*x2+16*x2*x2}[k]
                if not r:
                    weight /= 2
                raw += weight * hurwitz(D)
                if r % p:
                    primitive += weight * hurwitz(D)
                scale = 1
                while D % (p*p) == 0:
                    scale *= p
                    D //= p*p
                symbol = pow(-D, (p-1)//2, p)
                assert symbol == int(r != 0)
                G += weight * scale * hurwitz(D) * F(p-symbol, p)
            Z = hurwitz(4*p*N)/2
            trace = raw - iota*sum(p**i for i in range(m+1))
            assert trace == (p*(G-iota*n) + iota-Z)/(p-1)
            assert trace * n**(k//2-1) == coefficients[n-1], (k, N, p, m)
            if m > 1:
                assert trace-p*previous == primitive+Z-iota*(1+n)
            row.append(coefficients[n-1])
            previous = trace
        print("Fricke", (k, N, p), row)


def exponents():
    # X, v, w and d costs are tracked additively as powers of X.
    for j in range(1, 41):
        K, H = j+1, 2*j+2
        Y = 2*j+F(j, K)
        for f in (0, j, j+1):
            size = min(j+2, H-f)
            for term in (H-f, f+K*(H-Y)):
                e = -2 + size*(1-F(1, 2*K)) - Y/2 + F(term, 2*K)
                assert e <= 0
                if (f == 0 and term == H) or (f == j and term == H):
                    assert e == 0
    for m in range(3, 44, 2):
        for beta in (F(0), F(1, 8), F(1, 3), F(1, 2), F(59, 100), F(599, 1000)):
            bound = F(2, 3)-F(10, 9)*beta
            for theta in (F(0), bound/2, bound, F(2, 3)):
                T = 1+theta/2
                L = 1-3*beta/4+T/4
                err = -F(3, 8)+5*beta/8+9*theta/16
                assert theta/2 + (T+beta)/4-L/2 == theta/2+L/2-1+beta == err
                cut = (1-beta)/2
                assert L >= 2*cut
                assert theta/2+max(-cut, beta-F(2, 3)) <= err
                assert (err <= 0) == (theta <= bound)
                assert (1+(1+theta)/m)/4 < 1-beta
                # First trace with p up to X^(5/9), H=X^h, R_s=X^a.
                h, p = 1-beta, (1+theta)/m
                a = (h-(1+p)/4)*F(2, 5)
                L0 = a+(1+p)/2
                assert 0 < a <= h/2 and p <= F(5, 9)
                assert a+L0/2-h == (1+p)/2-L0 == -a
                assert beta-F(2, 3) < 0 and (p-1)/2 < 0
                assert (err == 0) == (theta == bound)
    for gamma in (F(1, 35), F(1, 13), F(1, 12)):
        for w in (F(0), gamma, 2*gamma):
            D = 2*gamma-w
            base = -F(1, 4)+5*gamma/4+3*w/4
            old = base+F(1, 6)+5*D/6
            assert old == (35*gamma-1-w)/12
            new = base+max(D, gamma/2+D/2)
            assert new <= (13*gamma-1)/4
            if not w:
                assert new == (13*gamma-1)/4
        assert ((13*gamma-1)/4 <= 0) == (gamma <= F(1, 13))
        assert -F(1, 2)+5*gamma/2 < 0
    assert F(1, 2)-F(1, 13) == F(11, 26)
    assert F(2, 3)-F(10, 27) == F(8, 27)
    assert sum(F(1, 3**b) for b in range(2)) == F(4, 3)
    assert F(1, 4)+F(19, 25)-1 == F(1, 100)
    assert 1+F(3, 2)*(F(1, 4)-1) == -F(1, 8)
    for a in (F(1, 600), F(1, 528)):
        for gamma in (F(0), a/2, a):
            large = 12*a+(gamma+12*a)/2+max(12*a/24, gamma/8)-F(1, 24)
            assert large <= -3*a
            assert (large == -3*a) == (a == gamma == F(1, 528))
            assert max(-12*a, gamma-13*a, -F(1, 2)+11*a) <= -12*a
            assert F(19, 100)-F(1, 4)+gamma/2+5*a/4 <= -3*a
            assert -F(1, 2)+gamma/2+2*a < gamma-a
    print("exponents j=1..40, odd m=3..43, log 1/35 -> 1/13, power 1/528")


def short_sieve():
    count = 0
    for u in (7, 13, 22, 31, 43):
        X = u**6
        for H in (u**3, u**4, u**5, X):
            cut = isqrt(H)
            split = max(cut, u*u)
            def multiples(d):
                return (X+H)//(d*d) - (X-1)//(d*d)
            direct = sum(multiples(d) for d in range(cut+1, isqrt(X+H)+1))
            first = sum(multiples(d) for d in range(cut+1, split+1))
            second = sum(max(0, isqrt((X+H)//n)-max(split, isqrt((X-1)//n)))
                         for n in range(1, (X+H)//(split+1)**2+1))
            assert first+second == direct <= 6*(cut+u*u)
            count += 1
    assert count == 20
    print("short-window square sieve decompositions", count)


def stationary():
    # Leading Hankel amplitude times compact test weight, after x=y*t.
    # Compare y differentiation before and after one exact integration by parts.
    # Check the removable quotient and its derivative over Q on both branches.
    for a in (F(2, 3), F(1), F(7, 5)):
        for b in (F(2, 3), F(1), F(7, 5)):
            c = a*a*(a+2*b)/((a+b)*(a*a+a*b+b*b))
            R = (a*a-b*b)*c
            dR = c+R*(2/a+1/(a+2*b)-1/(a+b)-(2*a+b)/(a*a+a*b+b*b))/(2*a)
            for sign in (-1, 1):
                slope = sign*(b**-3-a**-3)
                assert R*slope == sign*(2/a+a*a/b**3-3/b)
                assert dR*slope+R*sign*3/(2*a**5) == slope
            if a == b:
                assert R == 0 and dR == F(1, 2)
    worst = 0
    for z in (4, 16, 64, 256):
        for t0 in (0.8, 1.0, 1.2):
            mu = t0**-1.5
            for y in (0.85, 1.0, 1.15):
                n = 8192
                direct = reduced = value = 0j
                for i in range(n):
                    t = 0.5+(i+0.5)/n
                    a, b = sqrt(t), sqrt(t0)
                    phase = 2/a+mu*t-3/b
                    ratio = (t-t0)*a*a*(a+2*b)/((a+b)*(a*a+a*b+b*b))
                    assert abs(phase-ratio*(mu-t**-1.5)) < 4e-15
                    # derivative of ratio using a=sqrt(t)
                    c = a*a*(a+2*b)/((a+b)*(a*a+a*b+b*b))
                    dr = c+ratio*(2/a+1/(a+2*b)-1/(a+b)-(2*a+b)/(a*a+a*b+b*b))/(2*a)
                    bump = 1-4*(t-1)**2
                    w = t**0.75*bump**6/sqrt(y)
                    dw = 0.75*w/t-48*t**0.75*(t-1)*bump**5/sqrt(y)
                    osc = exp(1j*tau*z*y*phase)*sqrt(z)/n
                    value += osc*w
                    direct += osc*w*(-0.5/y+1j*tau*z*phase)
                    reduced += osc*(-0.5*w-dr*w-ratio*dw)/y
                worst = max(worst, abs(direct-reduced))
                assert abs(value) < 3 and abs(reduced) < 6
    assert worst < 1e-9
    print("demodulated derivative model, max IBP difference", f"{worst:.3g}")



def sharp():
    # For r=1, coefficients are in ascending powers of t^2.
    def integral(poly, lo=0, hi=1):
        return sum(c*F(hi**(2*i+1)-lo**(2*i+1), 2*i+1) for i, c in enumerate(poly))

    def square(poly):
        out = [F(0)]*(2*len(poly)-1)
        for i, a in enumerate(poly):
            for j, b in enumerate(poly):
                out[i+j] += a*b
        return out

    ordinary = [F(5, 32), -F(15, 32)]
    assert integral(ordinary) == 0 and -24*integral([0]+ordinary) == 1
    assert integral(square(ordinary)) == F(5, 256)

    # Angular extremizer = polynomial * sqrt(1-t^2)/pi.
    # Moments of t^(2i) sqrt(1-t^2) dt divided by pi, via beta recursion.
    moments = [F(1, 4)]
    for i in range(2):
        moments.append(moments[-1]*F(2*i+1, 2*i+4))

    def semicircle(poly):
        assert len(poly) <= len(moments)
        return sum(c*m for c, m in zip(poly, moments))

    angular = [F(2, 3), -F(8, 3)]
    assert semicircle(angular) == 0 and -24*semicircle([0]+angular) == 1
    sq = square(angular)
    assert semicircle(sq) == F(1, 9)  # weighted energy times pi
    assert integral(sq)-integral([0]+sq) == F(8, 35)  # ordinary times pi^2

    mid = F(1, 2)
    poly = [-mid**2, 1]
    assert 24*(integral(poly, mid, 1)-integral(poly, 0, mid)) == 6
    assert 24*mid/2 == 6  # midrange bound for twice the first norm
    for h in (mid, F(1, 4), F(1, 30), F(1, 1000)):
        c = 1/(24*h*(1-h))
        for r in (F(1), F(-86, 65)):
            height = r*c
            assert height*(integral([1], 0, h)-integral([1], 1-h, 1)) == 0
            diff = integral([0, 1], 1-h, 1)-integral([0, 1], 0, h)
            assert diff == h*(1-h) and 24*height*diff == r
            assert 4*abs(height)*h == abs(r)/(6*(1-h))
            if h == mid:
                assert abs(height) == abs(r)/6
    print("Exact sharp constants: sqrt(5)/16, 1/(3 sqrt(pi)), 1/6, 1/6")


@cache
def factors(n):
    return tuple(d for d in range(2, n + 1) if n % d == 0 and
                 all(d % a for a in range(2, isqrt(d) + 1)))


def squarefree(n):
    return prod(factors(n)) == n


def legendre_symbol(x, l):
    a = pow(x, (l-1)//2, l)
    return -1 if a == l-1 else a


@cache
def genus(N):
    primes = factors(N)
    e2 = prod(1 if l == 2 else 1+legendre_symbol(-1, l) for l in primes)
    e3 = prod(0 if l == 2 else 1+legendre_symbol(-3, l) for l in primes)
    num = 12 + prod(l+1 for l in primes) - 3*e2 - 4*e3 - 6*2**len(primes)
    assert num % 12 == 0
    return num // 12


@cache
def newdim(N):
    return genus(N) - sum(2**len(factors(N//d))*newdim(d)
                          for d in range(1, N) if N % d == 0)


def multiply(A, B):
    BT = list(zip(*B))
    return [[sum(x*y for x, y in zip(row, col)) for col in BT] for row in A]


def trace(A):
    return sum(a[i] for i, a in enumerate(A))


def manin(N, p, order=7):
    """Weight 2, squarefree N. Anti-invariants for z -> -conj(z).
    The boundary is zero in this component. Old pairs have zero Fricke trace.
    Rows represent images of basis vectors. No Hurwitz numbers are used here.
    """
    assert squarefree(N) and N % p
    dim = genus(N)
    if not dim:
        return [0]*(order+1)
    idx = {}
    reps = []
    for c in range(1, N+1):
        if N % c:
            continue
        for d in range(1, N//c+1):
            # Last row (c,d') primitive with d' = d mod N/c.
            v = d
            while gcd(c, v) > 1:
                v += N//c
            idx[c, d % (N//c)] = len(reps)
            reps.append((c, v))

    @cache
    def symbol(c, d):
        g = gcd(c, N)
        q = N//g
        return idx[g, d*pow(c//g, -1, q) % q]

    # Eliminate the two Manin relations and the star relation over Q.
    pivots = {}
    for i, (c, d) in enumerate(reps):
        assert symbol(c, d) == i
        for relation in [(i, symbol(-c, d)), (i, symbol(d, -c)),
                         (i, symbol(d, -c-d), symbol(-c-d, c))]:
            v = {j: F(a) for j, a in Counter(relation).items()}
            while v:
                j = min(v)
                scale = v[j]
                if j not in pivots:
                    pivots[j] = {t: a/scale for t, a in v.items()}
                    break
                for t, a in pivots[j].items():
                    w = v.get(t, 0) - scale*a
                    if w:
                        v[t] = w
                    else:
                        v.pop(t, None)
    free = [i for i in range(len(reps)) if i not in pivots]
    assert len(free) == dim
    I = [[int(i == j) for j in range(dim)] for i in range(dim)]
    table = dict(zip(free, I))
    for i in sorted(pivots, reverse=True):
        coords = [-sum(a*table[t][j] for t, a in pivots[i].items() if i != t)
                  for j in range(dim)]
        table[i] = [int(a) if a.denominator == 1 else a for a in coords]

    def path(x, y, dest, sign):
        # Continued fractions for {infinity, x/y}. Consecutive determinants alternate.
        u, v, orient = 1, 0, -1
        while y:
            a, r = divmod(x, y)
            x, y = y, r
            u, v = v, u+a*v
            row = table[symbol((orient*v) % N, u % N)]
            for j, z in enumerate(row):
                dest[j] += sign*z
            orient = -orient

    W, T = [], []
    for i in free:
        c, d = reps[i]
        a = pow(d, -1, c)
        b = (a*d-1)//c
        w, t = [0]*dim, [0]*dim
        for x, y, sign in [(a, c, 1), (b, d, -1)]:
            path(-y, N*x, w, sign)
            path(p*x, y, t, sign)
            for r in range(p):
                path(x+r*y, p*y, t, sign)
        W.append(w)
        T.append(t)
    assert multiply(W, W) == I and multiply(W, T) == multiply(T, W)
    prev, cur = W, multiply(W, T)
    out = [-trace(prev), -trace(cur)]
    for _ in range(2, order+1):
        nxt = multiply(cur, T)
        for i in range(dim):
            for j in range(dim):
                nxt[i][j] -= p*prev[i][j]
        prev, cur = cur, nxt
        out.append(-trace(cur))
    assert all(a.denominator == 1 for a in out)
    return list(map(int, out))


def psi(t):
    return -8/(3*pi)*(1-t*t)**1.5


def primitive(t):
    return -(t*sqrt(1-t*t)*(5-2*t*t)+3*asin(t))/(3*pi)


def kernel(m, theta):
    return 2/pi*(sin((m+2)*theta)/(m+2)-sin(m*theta)/m)


def cdf_checks():
    # Whole squarefree newspace [11,22] at 13 has six nonzero 1D levels.
    p = 13
    ns = [n for n in range(11, 23) if squarefree(n) and n % p and newdim(n)]
    assert all(newdim(n) == 1 for n in ns)
    s = [manin(n, p) for n in ns]
    v = [row[1] for row in s]
    assert v == [4, -4, -2, -2, -4, -2]
    b = sum(v)
    assert b != 0
    # For odd n, store U_n(v/(2 sqrt(p)))*sqrt(p) exactly.
    ratios = {}
    for x in v:
        u0, u1 = 1, x
        for j in range(1, 42):
            if j % 2:
                ratios[j] = ratios.get(j, 0)+F(u1, b*p**(j//2))
            u0, u1 = u1, x*u1-p*u0
    for j in (1, 3, 5, 7):
        assert ratios[j] == F(sum(row[j] for row in s), b*p**(j//2))
    assert ratios[1] == 1
    ratios[1] = 0
    # Convert Legendre P_l to U_j with exact rational arithmetic.
    polys = [[F(1)], [F(0), F(1, 2)]]
    for l in range(1, 41):
        z = [F(0)]*(l+2)
        for j, a in enumerate(polys[l]):
            z[j+1] += a*F(2*l+1, 2*l+2)
            if j:
                z[j-1] += a*F(2*l+1, 2*l+2)
        for j, a in enumerate(polys[l-1]):
            z[j] -= a*F(l, l+1)
        polys.append(z)
    d = [sum(c*ratios.get(j, 0) for j, c in enumerate(row)) for row in polys]
    assert d[3] == F(5, 16)*ratios[3]
    lower2 = sum((d[l-1]-d[l+1])**2/(2*l+1) for l in range(2, 41, 2))
    assert lower2 >= F(5, 256)*ratios[3]**2

    # Midpoint CDF exactly at and between all jumps, in units of 1/(2 sqrt(p)).
    def Fmid(t):
        return sum(F(2*(x < t)+(x == t), 2) for x in v)

    for t in range(-7, 8):
        val = Fmid(t)+Fmid(-t)-len(v)
        assert val == sum(F(2*(x < -t)+(x == -t)-2*(x > t)-(x == t), 2) for x in v)
        assert val == -sum(F((1 if x > 0 else -1)*(2*(abs(x) > abs(t))
                                                      +(abs(x) == abs(t))), 2)
                           for x in v if x)

    atoms = [(abs(x)/(2*sqrt(p)), -(1 if x > 0 else -1)*sqrt(p)/b)
             for x in v if x]
    gram = (sum(a*c*min(u,t) for u,a in atoms for t,c in atoms)
            - 2*sum(a*primitive(u) for u,a in atoms) + 1024/(315*pi*pi))
    points = sorted({0, 1, *(u for u, _ in atoms)})
    sup = area = l2 = weighted = dual = 0.
    for x, y in zip(points, points[1:]):
        level = sum(a for u,a in atoms if u >= y)
        sup = max(sup, abs(level-psi(x)), abs(level-psi(y)))
        area += level*(y-x)
        l2 += level**2*(y-x)-2*level*(primitive(y)-primitive(x))
        # Exact in elementary functions for dt/sqrt(1-t^2), t=sin(z).
        def sixth(z):
            return (10*z+7.5*sin(2*z)+1.5*sin(4*z)+sin(6*z)/6)/32
        c = 8/(3*pi)
        weighted += (level**2*(asin(y)-asin(x))
                     + 2*level*c*((y-x)-(y**3-x**3)/3)
                     + c*c*(sixth(asin(y))-sixth(asin(x))))
        cut = [x, y]
        if psi(x) < level < psi(y):
            cut.insert(1, sqrt(1-(-level/c)**(2/3)))
        dual += 2*sum(abs(level*(z-u)-primitive(z)+primitive(u))
                      for u,z in zip(cut, cut[1:]))
    l2 += 1024/(315*pi*pi)
    assert abs(area+0.5) < 1e-14 and abs(gram-l2) < 1e-14
    assert 0 < lower2 < l2 <= weighted and sqrt(l2) <= sup
    r = abs(float(ratios[3]))
    assert ratios[3] == F(-86, 65)
    assert min(sup, dual) >= r/6 and weighted >= r*r/(9*pi)
    assert dual <= 2*sqrt(l2)
    # Positive-frequency partial energies and a deterministic tail bound.
    V = len(v)*sqrt(p)/abs(b)+8/(3*pi)
    trig = 0.
    for n in range(1, 20002, 2):
        diff = 2*sqrt(p)/b*sum(cos(n*(pi/2-asin(x/(2*sqrt(p))))) for x in v)
        diff -= (n == 1)-(n == 3)
        if n <= 41:
            assert abs(diff-(ratios[n]-ratios.get(n-2, 0))) < 1e-12
        trig += diff**2/(pi*n*n)
    assert 0 <= weighted-trig <= 4*V**2/(pi*20001)
    for i in range(101):
        theta = i*pi/100
        assert abs(kernel(1, theta)-psi(cos(theta))) < 1e-14
        for m in (1, 3, 5, 7):
            assert abs(kernel(m, theta)) <= 2/pi*(1/m+1/(m+2))+1e-14
    print("PASS CDF p=13 levels", ns, "w*a_p", v)
    print("r3,r5,r7", *(str(ratios[m]) for m in (3, 5, 7)))
    print("sup, L2, V*W1, E2(40), E2, weighted E2(20001), weighted E2")
    print(*(round(z, 10) for z in (sup, sqrt(l2), dual, float(lower2), l2, trig, weighted)))



if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required. Run without -O.")
    poisson()
    fourier()
    local()
    degeneracy()
    traces()
    exponents()
    short_sieve()
    stationary()
    sharp()
    cdf_checks()
    print("PASS - 0 failures")
