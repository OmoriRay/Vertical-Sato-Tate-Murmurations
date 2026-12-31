"""Exact v5.0.0 certificates. Standard library only, run with python -B."""
from fractions import Fraction as F
from math import comb, isqrt
from pathlib import Path

from verify_v3 import chebyshev


def fixed_prime():
    p = 3
    local = 1 + F(p, p+1) / (p*p-1)
    ratio = F(p*p, p*p-1) / local
    assert local == F(35, 32) and ratio == F(36, 35) != 1
    for m in range(3, 102, 2):
        n = p**m
        x = 8*n
        assert F(n, x) == F(1, 8) and 4*n < x
    print("Fixed prime: 36/35, 50 odd orders")


def sine_identity(scale=2, sign=-1):
    # w = p^(-1/2), s = sin(x). Differentiate the odd sine series
    # sum sin((2j+1)x) w^(2j+1)/(2j+1). Its derivative is the
    # imaginary part of exp(ix)/(1-w^2 exp(2ix)). Rationalize using
    # cos^2(x)=1-s^2. Compare to (1/2) atan(N/D) by the chain rule.
    # Both numerator and denominator differences have bidegree <= (4,4)
    # in (w,s), so a 5 by 5 grid certifies polynomial identities.
    for i in range(5):
        w = F(i, 6)
        for j in range(5):
            s = F(j, 4)
            real = 1-w*w*(1-2*s*s)
            imag_coeff = -2*w*w*s  # imaginary part divided by cos(x)
            num = s*real - (1-s*s)*imag_coeff
            den = real**2 + (1-s*s)*imag_coeff**2
            n, d = scale*s*w, 1+sign*w*w
            assert (scale*s*d - n*2*sign*w)/2 == num
            assert d*d + n*n == den
            if not w:
                assert n == 0 and d == 1  # common integration constant


def traces():
    for p in (3, 5, 7, 11, 101):
        previous = F(0)
        for j in range(51):
            # Zero index of the Hurwitz sum, normalized by the first trace.
            ratio = F(p**(j+1)-1, (p-1)*p**j)
            assert ratio-previous == F(1, p**j)
            previous = ratio
            n = p**(2*j+1)
            correction = ((p*n-1)//(p-1) - (p+1)*(p**(j+1)-1)//(p-1))
            assert correction == (p+1)*sum(p**(2*b)-p**b for b in range(j+1))
            assert 0 <= F(correction, n) < F(p, p-1)
            if j:
                assert abs(F(correction, n)-1) <= F(2, p)
        assert F(2, 5*(p-1))**2 < F(3, 16)  # fixed-p tail vs pi ||E_inf||_1
    print("Sine derivative: 25 interpolation nodes, 255 trace ratios and corrections")


def obstruction(sign=1, half=2):
    # Synthetic (S_1,S_m) pairs: zero average, neither ratio small.
    rows = ((2, -2), (1, 2))
    mean = F(sum(y for x, y in rows), sum(x for x, y in rows))
    assert min(F(y, x) for x, y in rows) <= mean == 0 < min(abs(F(y, x)) for x, y in rows)
    for m in range(5, 44, 2):
        n = m-1
        # Model a_i=1 below m, a_m=0. Integrate F=2 sin(mx)/(pi m)
        # using moments of sqrt(1-t^2) dt / pi on [0,1].
        u, t = chebyshev(2, n), chebyshev(1, n)
        beta = [F(1, 4)]
        for j in range(n):
            beta.append(beta[-1]*F(2*j+1, 2*j+4))
        moments = [F(2*sign, m)*sum(u[2*i]*beta[i+j] for i in range(n//2+1))
                   for j in range(n//2+1)]
        assert not any(moments[:-1])
        witness = moments[-1]*u[-1]
        assert witness == F(1, half*m)
        legendre = moments[-1]*F(comb(2*n, n), 2**n)
        assert legendre**2*(2*n+1) == F(comb(2*m, m)**2, 16**m*(2*m-1))
        assert 4*witness**2 == F(1, m*m)  # pi times angular bound squared
        assert moments[-1]*t[-1] == F(1, 4*m)
    print("Signed selection and half-interval pairings: 20 odd orders")


def atan_bounds(x, terms):
    total = sum(F((-1)**j, (2*j+1)*x**(2*j+1)) for j in range(terms))
    other = total + F((-1)**terms, (2*terms+1)*x**(2*terms+1))
    return min(total, other), max(total, other)


def pi_bounds():
    # Machin: 0 < 4 atan(1/5)-atan(1/239) < 4/5 < pi/2.
    t = F(1, 5)
    for _ in range(2):
        t = 2*t/(1-t*t)
    u = F(1, 239)
    assert (t-u)/(1+t*u) == 1
    a, b = atan_bounds(5, 10)
    c, d = atan_bounds(239, 3)
    lo = F(3141592653589, 10**12)
    hi = lo + F(1, 10**12)
    assert lo < 16*a-4*d < 16*b-4*c < hi
    return lo, hi


def discrepancy(pi_lo, pi_hi, tilt=F(8, 3), transport=2):
    # pi E_inf = (a+b x) sqrt(1-x), x=t^2. Square and integrate in dt.
    a, b = tilt-2, -tilt
    coeff = (a*a, 2*a*b-a*a, b*b-2*a*b, -b*b)
    l2 = sum(c/(2*i+1) for i, c in enumerate(coeff))
    # Extrema of the square on [0,1]: endpoints, zero and stationary point.
    root, critical = -a/b, (2*b-a)/(3*b)
    assert 0 < root < critical < 1
    sup = max((1-x)*(a+b*x)**2 for x in (0, root, critical, 1))
    # Primitive a t (1-t^2)^(3/2), zero at both endpoints.
    assert b == -4*a
    cost = (transport*2*a)**2 * root * (1-root)**3
    squares = (l2, sup, cost)
    assert squares == (F(8, 35), F(2, 3)**2, F(3, 4))
    for value, digits, old in zip(squares, (152181, 212207, 275664),
                                  (F(5, 256), F(1, 36), F(1, 36))):
        lo, hi = value/pi_hi**2, value/pi_lo**2
        assert old < lo
        assert F(2*digits-1, 2000000)**2 < lo < hi < F(2*digits+1, 2000000)**2
    print("Discrepancy: 3 exact squares, strict improvements and six-place rounding")


def threshold(pi_lo, pi_hi):
    y, scale = 10**6, 10**18
    prime = bytearray([1])*(y+1)
    for p in range(2, isqrt(y)+1):
        if prime[p]:
            prime[p*p::p] = bytes(1+(y-p*p)//p)
    lo = hi = scale
    count = 0
    for p in range(2, y+1):
        if prime[p]:
            count += 1
            d = (p+1)*(p*p-1)
            assert d > p**3
            lo += lo*p//d
            hi += (hi*p+d-1)//d
    assert count == 78498
    assert (lo, hi) == (1450032047085204476, 1450032047085282974)
    # d-p^3=p(p-1)-1>0 also beyond y. Compare the omitted factors
    # with n^2/((n-1)(n+1)), whose product from y+1 tends to (y+1)/y.
    lower = (F(lo, scale)/pi_hi)**2
    upper = (F(hi*(y+1), scale*y)/pi_lo)**2
    assert F(213037, 10**6) < lower < upper < F(213038, 10**6) < F(1, 4)
    print("Threshold:", count, "primes, 0.213037 < v_* < 0.213038")


# Match each assertion within its own result or proof. Each second string
# is a deliberately false variant used only in memory.
FORMULAS = (
    ("individual", r"p^L\le N^{1-\eta}", r"p^L\le N^{1+\eta}"),
    ("ratios", r"\sum_{b=0}^j p^{-b}", r"\sum_{b=0}^j p^b"),
    ("ratios", r"O_\eta(\iota N^{-\eta/4})", r"O_\eta(N^{-1})"),
    ("psip", r"-\frac{\sqrt p}{\pi}", r"-\frac{2\sqrt p}{\pi}"),
    ("psip", r"\frac{2\sqrt p\sqrt{1-t^2}}{p-1}", r"\frac{2\sqrt p\sqrt{1-t^2}}{p+1}"),
    ("psip", r"-\frac2\pi\sqrt{1-t^2}", r"-\frac1\pi\sqrt{1-t^2}"),
    ("projected", r"\|\Pi_L D_N-\Psi_p\|_\infty", r"\|D_N-\Psi_p\|_\infty"),
    ("oddseries", r"p^{-j}\frac{\sin((2j+1)x)}{2j+1}", r"p^{-j}\sin((2j+1)x)"),
    ("obstruction", r"b>1/(3-4\beta)", r"b>1/(3-2\beta)"),
    ("obstruction", r"\theta=\frac1{m-1}", r"\theta=\frac1m"),
    ("witness", r"\int_0^1(D_N-\Psi_{\rm tr})U_{m-1}\,dt\ge\frac{1-o(1)}{2m}",
     r"\int_0^1(D_N-\Psi_{\rm tr})U_{m-1}\,dt\ge\frac{1-o(1)}m"),
    ("witness", r"\frac{\binom{2m}{m}}{4^m\sqrt{2m-1}}", r"\frac1m"),
    ("witness", r"\|F\|_{2,a}&\ge\frac1{m\sqrt\pi}", r"\|F\|_{2,a}&\ge\frac1m"),
    ("witness", r"\|F\|_\infty&\ge\frac1{2m}", r"\|F\|_\infty&\ge\frac1m"),
    ("witness", r"\|F\|_1&\ge\frac1{4m}", r"\|F\|_1&\ge\frac1{2m}"),
    ("witness", r"$L\ge m$ eventually", r"$L\ge m-1$ eventually"),
    ("witness", r"$1\le L<m$", r"$1\le L\le m$"),
    ("witness", r"0<\eps<1/(2m)", r"0<\eps<1/m"),
    ("witness", r"a_m(N)\le M_m/M_1", r"|a_m(N)|\le M_m/M_1"),
    ("witness", r"\ind_{i=1}-a_i+a_{i-2}", r"\ind_{i=1}+a_i-a_{i-2}"),
    ("witness", r"$P(x)\ge3$ be nondecreasing", r"$P(x)\ge3$ be arbitrary"),
    ("witness", r"\log P(x)=o(\log x)", r"\log P(x)=O(\log x)"),
    ("raw", r"\frac{\sqrt{8/35}}{\pi}", r"\frac{\sqrt{8/33}}{\pi}"),
    ("raw", r"\frac{2}{3\pi}", r"\frac{1}{3\pi}"),
    ("raw", r"\frac{\sqrt3}{2\pi}", r"\frac{\sqrt3}{4\pi}"),
    ("fullproduct", r"v\to v_0>0$ and $p\to\infty", r"v\to v_0>0$ and $X\to\infty"),
    ("fixedprime", r"\frac{9}{8c_3(0)}=\frac{36}{35}\ne1", r"\frac{9}{8c_3(0)}=1"),
    ("threshold", r"0<\beta<3/4", r"0\le\beta<3/4"),
    ("threshold", r"p\to\infty", r"X\to\infty"),
    ("crossing", r"1-\frac{\pi\sqrt{v_0}}{C(0)}", r"1+\frac{\pi\sqrt{v_0}}{C(0)}"),
    ("crossing", r"0.213037<v_*=\left(\frac{C(0)}{\pi}\right)^2<0.213038", "0<v_*<1/4"),
    ("crossing", r"1450032047085204476=l\le SP_Y\le h=1450032047085282974", "l=h"),
    ("largeprime", r"X^{\gamma/2-1/24}(X/\ell)^{3/8}", r"X^{\gamma/2-1/24}(X/\ell)^{1/8}"),
)


def must_fail(check, *args):
    try:
        check(*args)
    except AssertionError:
        return
    raise AssertionError(("surviving mutation", check.__name__, args))


def manuscript():
    tex = (Path(__file__).resolve().parents[1]/"paper/main.tex").read_text("ascii")
    source = "".join(line.split("%")[0] for line in tex.splitlines())

    def validate(text):
        for label, formula, _ in FORMULAS:
            part = text.split(r"\label{" + label + "}", 1)[1].split(r"\subsection", 1)[0]
            assert formula in part, (label, formula)

    validate(source)
    for _, formula, mutant in FORMULAS:
        must_fail(validate, source.replace(formula, mutant))
    print("Rejected manuscript mutations:", len(FORMULAS), "arithmetic controls: 6")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required. Run without -O.")
    fixed_prime()
    sine_identity()
    traces()
    obstruction()
    must_fail(obstruction, -1)
    must_fail(obstruction, 1, 1)
    pi = pi_bounds()
    discrepancy(*pi)
    threshold(*pi)
    must_fail(sine_identity, 1)
    must_fail(sine_identity, 2, 1)
    must_fail(discrepancy, *pi, F(7, 3))
    must_fail(discrepancy, *pi, F(8, 3), 1)
    manuscript()
    print("PASS v4 exact identities and rational enclosures")
