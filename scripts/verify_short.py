"""Exact v6.0.0 short-interval checks. Run with python -B."""
from fractions import Fraction as F
from pathlib import Path


RHO, QUARTER = F(5, 24), F(1, 4)


def sieve(left=F(13, 48), right=F(7, 24), cutoff=RHO):
    # All terms are affine in z and nondecreasing in h, so use h=1/4.
    h = QUARTER
    assert 0 < left < right < F(1, 2)
    assert h / 2 <= RHO
    for z in (F(0), left):
        delta, third, fourth = h - 2*z, 1 - 5*z, 1 - 6*z
        assert max(z + fourth/10, z + (delta + third)/7,
                   z + delta/3, (delta - third)/3) <= RHO

    rows = []
    for z in (left, right):
        delta, q = h - 2*z, 1 - 4*z
        assert q <= 0 <= z + q and z + 2*delta < 0
        rows.append((43*z/54 + 4*q/27, 4*z/5 + 4*q/25, 9*z/10 + 4*delta/15,
                     12*z/13 + 4*delta/13, 6*z/7 + 2*q/7, z + q,
                     z + (q + delta)/4, q + 5*(z + delta)/2))
    maxima = tuple(map(max, zip(*rows)))
    assert max(maxima) <= RHO
    assert maxima == (F(269, 1296), F(31, 150), F(25, 144), F(1, 6),
                      RHO, F(3, 16), F(17, 96), F(-13, 96))

    # Last block has no upper z restriction. Its last cost decreases in z.
    assert right > h  # H/U = o(1)
    assert cutoff <= RHO and 1 - 4*cutoff <= RHO
    assert h + F(1, 3) - 5*right/3 + 4*(right - cutoff)/3 <= RHO
    # Clear denominators in G_a. Four nodes determine the cubic in u/a.
    for x in range(1, 5):
        assert (2*x-1)*(x+1)**2 - (2*x+3)*x**2 == -1
    # Exponents in the order X, U, H, a. Multiply span by the
    # number of intervals and divide by the spacing of alternate starts.
    intervals = (1, -4, 0, 3)
    span = (-1, 4, 1, -3)
    spacing = (F(-1, 3), F(5, 3), 0, F(-1, 3))
    assert tuple(i+s-d for i, s, d in zip(intervals, span, spacing)) == (
        F(1, 3), F(-5, 3), 1, F(1, 3))


def thresholds(h):
    baseline = max(h/2, QUARTER)
    rho = min(baseline, RHO + max(0, h - QUARTER))
    return min(h, 2*(h-baseline)), min(h, 2*(h-rho))


def balances(power=F(1, 2), mode=15):
    # Exponent of each dyadic d block after summing over d, in H and d.
    assert (-power, 1-2+2*power) == (power-1, 1-2*power) == (-F(1, 2), 0)
    # Piecewise affine breakpoints for rho and both decay bounds.
    for h in (RHO, QUARTER, F(7, 24), F(1, 2), F(1)):
        base, bound = thresholds(h)
        assert base == min(h, 2*h-F(1, 2))
        assert base <= bound <= h
        if h <= QUARTER:
            assert bound == F(19, 12) - 2*(1-h)
        if h >= QUARTER:
            assert (10*h-4)/9 < base
        # First moment at the sign threshold, T_1 <= const X^(2/3).
        assert F(2, 3)*F(3, 35) - 2*h/7 <= -F(1, 420)
    # For b=3+t the denominator minus 8b is 2t^2+9t+10.
    # Equality at three nodes certifies the quadratic identity.
    for t in range(3):
        b = 3+t
        assert 2*b*b+5*b+1-8*b == 2*t*t+9*t+10
    assert thresholds(RHO)[1] == 0
    assert thresholds(QUARTER) == (0, F(1, 12))
    assert mode >= 5 and mode % 2 == 1
    theta = F(1, mode-1)
    assert theta < thresholds(QUARTER)[1] == F(1, mode-3)
    beta = 1-RHO-theta/2
    assert beta == F(127, 168) and thresholds(1-beta)[1] == theta
    assert (1+theta)/mode == theta <= F(2, 3)
    # v <= X, m >= 3 and the largest allowed first-moment prime.
    assert (1+F(1))/3 == F(2, 3) and (F(2, 3)-1)/2 == -F(1, 6)


# Each formula is anchored in its own part of the argument.
FORMULAS = {
    "quarter": (
        (r"\rho=\min\{\rho_0,5/24+(h-1/4)_+\}", "5/24", "1/5"),
        (r"U\lambda_4^{1/10}", "1/10", "1/9"),
        (r"U(\delta\lambda_3)^{1/7}", "1/7", "1/6"),
        (r"13/48\le z\le7/24", "13/48", "1/4"),
        (r"U\delta^2=4X^{2h-3z}", "-3z", "-2z"),
        (r"U^{43/54}q^{4/27}+U^{4/5}q^{4/25}", "4/27", "4/25"),
        (r"U^{9/10}\delta^{4/15}+U^{12/13}\delta^{4/13}", "4/15", "4/13"),
        (r"U^{6/7}q^{2/7}+Uq+U(q\delta)^{1/4}+q(U\delta)^{5/2}", "5/2", "3/2"),
        (r"=-\frac{Xa^3}{u^2(u+a)^2}", "a^3", "a^2"),
        (r"(2u-a)f(u)-(2u+3a)f(u+a)", "+3a", "+2a"),
        (r"R=c_0(U^4/X)^{1/3}", "U^4", "U^5"),
        (r"HU^4/(Xa^3)", "HU^4", "HU^3"),
        (r"(U^5/(Xa))^{1/3}", "1/3", "1/2"),
        (r"A=U/X^{5/24}", "5/24", "1/5"),
        (r"X(A/U)^4+HX^{1/3}U^{-5/3}A^{4/3}", "-5/3", "-4/3"),
    ),
    "ql": (
        (r"|L(1/2+it,\chi_{D_0})|", "1/2", "1"),
        (r"(|D_0|(2+|t|))^\eps", "+|t|", ""),
        (r"p\le X^{2/3}", "2/3", "3/4"),
        (r"1\le v=p^m/X\le X", "p^m/X", "p/X"),
        (r"E=\sqrt v(H^{-1/2}+B+n^{-1/2})+p^{-j-1}", "-j-1", "-j"),
        (r"0<\theta<\min\{h,2(h-\rho)\}", "2(h", "3(h"),
        (r"(e,Np)=1", "Np", "N"),
        (r"(l,p)=1", "=1", "=p"),
        (r"(d,ep)=1", "ep", "e"),
        (r"\prod_{\ell\mid pg/e}", "pg/e", "g/e"),
        (r"\Re s=-1/2", "-1/2", "1/2"),
        (r"-s^{-1}\int_0^\infty H_0'(x)x^s", "-s", "s"),
        (r"X^\eps L^{-1/2}", "-1/2", "-1/3"),
        (r"d\le\sqrt Y", r"\sqrt Y", "Y"),
        (r"Y=H", "=H", "=X"),
        (r"L_d=Y/d^2", "d^2", "d"),
        (r"\frac{d_Sp^2}{p^2-1}", "-1", "+1"),
        (r"\frac{d_SpC^{[p]}(0)}{\pi(p+1)}", "+1", "-1"),
        (r"\iota\sqrt{p/X}", "p/X", "X/p"),
    ),
    "qlselect": (
        (r"\frac1{m-1}<\min\{c,h,2(h-\rho)\}", "<", r"\le"),
        (r"\beta<19/24-1/(2(m-1))", "19/24", "3/4"),
        (r"a_m\le M_m/M_1", "a_m", "|a_m|"),
        (r"T_1^{3/35}H^{-2/7}", "3/35", "3/25"),
    ),
}


def reject(check, *args):
    try:
        check(*args)
    except AssertionError:
        return
    raise AssertionError(f"Surviving mutation in {check.__name__}")


def manuscript():
    source = (Path(__file__).resolve().parents[1]/"paper/main.tex").read_text("ascii")
    section = source.split(r"\label{hybrid}", 1)[1].split(r"\section{", 1)[0]
    section = " ".join(line.partition("%")[0].strip() for line in section.splitlines())
    total = 0
    for label, tests in FORMULAS.items():
        part = section.split(r"\label{" + label + "}", 1)[1].split(r"\subsection", 1)[0]

        def validate(text):
            for formula, _, _ in tests:
                assert formula in text, (label, formula)

        validate(part)
        for formula, old, new in tests:
            reject(validate, part.replace(formula, formula.replace(old, new)))
            total += 1
    readme = (Path(__file__).resolve().parents[1]/"README.md").read_text("ascii")
    for text, formula, old, new in (
        (source, r"The sign change holds unconditionally for $0<\beta<19/24$.", "19/24", "4/5"),
        (section, r"\frac{2w-3a}{(2w-3a,4a)}", "4a", "2a"),
        (section, r"dF(u)-(b+d)F(u+b)+bF(u+b+d)", "-(b+d)", "+(b+d)"),
        (section, r"\prod_{\ell\mid pg/e}(1-\chi_{D_0}(\ell)\ell^{-1-s})", "1-", "1+"),
        (section, r"Proposition~\ref{threshold} holds for $0<\beta<19/24$.", "19/24", "4/5"),
        (readme, "0 < beta < 19/24 unconditionally", "19/24", "4/5"),
        (readme, "0 < theta < 19/12 - 2 beta", "19/12", "20/12"),
        (readme, "Under the same hybrid Lindelof assumption, Corollary 11.3", "hybrid", "no"),
        (readme, "theta < 1/12, so m = 15 works for c > 1/14", "15", "13"),
    ):
        def verify_fragment(candidate):
            assert formula in candidate, formula
        verify_fragment(text)
        reject(verify_fragment, text.replace(formula, formula.replace(old, new)))
        total += 1
    return total


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required. Run without -O.")
    sieve()
    balances()
    reject(sieve, F(1, 4))
    reject(sieve, F(13, 48), F(2, 7))
    reject(sieve, F(13, 48), F(7, 24), F(1, 5))
    reject(balances, F(1, 3))
    reject(balances, F(1, 2), 13)
    print("PASS short intervals: exact blocks, balances, strict thresholds,",
          manuscript(), "manuscript and README mutations and 5 arithmetic controls")
