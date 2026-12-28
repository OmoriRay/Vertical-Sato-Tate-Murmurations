"""Exact v3.0.0 checks. Run from any directory with python -B."""
from collections import Counter
from fractions import Fraction as F
from math import ceil, comb, floor, gcd, isqrt, lcm
from pathlib import Path


def chebyshev(first, n):
    """Ascending coefficients from the three-term recurrence."""
    prev, cur = [1], [0, first]
    for _ in range(1, n):
        prev, cur = cur, [2*x-y for x, y in zip([0]+cur, prev+[0, 0])]
    return cur


def energies():
    for m in range(3, 44, 2):
        n = m-1
        u, t = chebyshev(2, n), chebyshev(1, n)
        du = [j*c for j, c in enumerate(chebyshev(2, m)) if j]
        assert du[-1] == 2*m*u[-1] == 4*m*t[-1]
        # Rodrigues' formula, integrated against the actual derivative.
        p = [F(0)]*(n+1)
        for i in range(n//2, n+1):
            p[2*i-n] = F((-1)**(n-i)*comb(n, i)*comb(2*i, n), 2**n)

        def pairing(q):
            return sum(a*F(b, i+j+1) for i, a in enumerate(p)
                       for j, b in enumerate(q) if a and b)

        assert pairing(p) == F(1, 2*m-1)
        assert pairing(du)*comb(2*m, m) == 4**m
        assert pairing(p)/pairing(du)**2 == F(comb(2*m, m)**2, 16**m*(2*m-1))
        # Integrate the angular extremizer by the beta recursion in t.
        beta = [F(1, 4)]
        for j in range(n):
            beta.append(beta[-1]*F(2*j+1, 2*j+4))
        assert sum(a*b*beta[(i+j)//2] for i, a in enumerate(u)
                   for j, b in enumerate(du) if a*b) == F(m, 2)
        assert sum(a*b*beta[(i+j)//2] for i, a in enumerate(u)
                   for j, b in enumerate(u) if a*b)*F(4, m*m) == F(1, m*m)
        modes = range(3, m+1, 2)
        S = m*(m+1)*(m+2)//6-1
        assert sum(F(i*i, S) for i in modes) == 1
        assert sum((F(i*i, S)/i)**2 for i in modes) == F(1, S)
        # Sum ((z+1/z)/2)^j z^n over the 2n roots of unity.
        def moment(j):
            return sum(F(comb(j, k), 2**j) for k in range(j+1)
                       if (n+j-2*k) % (2*n) == 0)

        assert all(moment(j) == 0 for j in range(n))
        assert sum(c*moment(j) for j, c in enumerate(t)) == 1
        assert sum(c*moment(j) for j, c in enumerate(du)) == 4*m
        # A rational dilation and uniform convolution preserve lower zeros.
        h = F(1, m)
        smoothed = [sum(comb(j, i)*moment(i)*(1-h)**i*h**(j-i)/(j-i+1)
                        for i in range(j % 2, j+1, 2)) for j in range(n+1)]
        assert not any(smoothed[:-1])
        assert sum(c*x for c, x in zip(du, smoothed)) == 4*m*(1-h)**n
    print("Sharp ordinary, angular, uniform and transport identities: 21 orders")


def character_split():
    count = 0
    for q in (3, 5, 7, 11, 13, 17, 19):
        def chi(x):
            return {0: 0, 1: 1, q-1: -1}[pow(x, (q-1)//2, q)]

        for two in (1, 4, 8):
            for a in range(two):
                shift = a*pow(two, -1, q) % q
                for start in (-13, 0, 12):
                    for length in (1, 2, q-1, q, 3*q+1):
                        direct = sum(chi(a+two*j) for j in range(start, start+length))
                        other = sum(chi(j) for j in range(start+shift, start+shift+length))
                        assert direct == chi(two)*other
                        count += 1
    print("Odd character translations including mod 8 classes:", count)
    return count


def short_windows():
    cases = 0
    for u in (2, 3, 4, 5, 7):
        for X in (u**8, u**8+11):
            for H in (u*u, u*u+3, u**3, u**4, u**6, X):
                cut = isqrt(H)
                end = max(cut, u**3)
                direct = sum((X+H)//(d*d)-(X-1)//(d*d)
                             for d in range(cut+1, isqrt(X+H)+1))
                small = sum((X+H)//(d*d)-(X-1)//(d*d) for d in range(cut+1, u*u+1))
                middle = sum(sum(X <= a*d*d <= X+H
                                 for a in range(X//(d*d), (X+H)//(d*d)+1))
                             for d in range(max(cut, u*u)+1, end+1))
                large = sum(max(0, isqrt((X+H)//a)-max(end, isqrt((X-1)//a)))
                            for a in range(1, (X+H)//(end+1)**2+1))
                assert small+middle+large == direct
                cases += 1
    for i in range(24, 37):
        d = F(i, 96)
        K = (4*d-1)/3
        assert K >= 0 and d-K == (1+K)/2-d == (1-d)/3
        assert max(d-K, 2*d-F(1, 2)) <= F(1, 4)
    print("Square divisor partitions and derivative balances:", cases, 13)
    return cases+13


def intervals():
    count = 0
    for b in range(3, 101):
        for beta in (F(0), F(1, 3), F(3, 5), F(2, 3), F(7, 10),
                     F(74, 100), F(3, 4)-F(1, 4*b), F(3, 4)):
            h = 1-beta
            limit = (6*b-2-8*b*beta)/(2*b*b+5*b+1)
            assert (limit > 0) == (b*(3-4*beta) > 1)
            if b == 3:
                assert limit == (8-12*beta)/17
            if b == 10 and beta == F(7, 10):
                assert limit == F(2, 251)
            for theta in (F(0), F(2, 3), limit, limit-F(1, 101), limit+F(1, 101)):
                T = 1+theta/2
                L = T*(b+1)/(b*(b+2))+2*b*h/(b+2)
                tail = theta/2+T*(b+1)/(2*b*b)-L/b
                completion = theta/2+L/2-h
                assert tail == completion == (theta-limit)*(2*b*b+5*b+1)/(4*b*(b+2))
                assert (tail < 0) == (theta < limit)
                if theta >= 0:
                    assert L >= h
                    assert theta/2+max(-h/2, F(1, 4)-h) <= completion
                    assert theta/2+max(-h/2, F(1, 4)-h) <= -F(3, 8)+5*beta/8+9*theta/16
                count += 1
    assert F(7, 9)*F(3, 35)-F(1, 14) == -F(1, 210)
    print("Burgess cutoffs, sieve, first trace and strict endpoints:", count)
    return count


def cutoff():
    for j in range(1, 101):
        optimum = F(2*j, 3*j+2) if j % 2 == 0 else F(2*j+1, 3*j+3)
        # Derive the two affine costs from the raw dual moment at F=1.
        for delta in (F(-1, 1000), F(0), F(1, 1000)):
            Y = 2*j+optimum+delta
            M = 2*j+2-Y
            costs = []
            for k in range(1, 4*j+4):
                moment = max(2*j+2, k*M)+k*M-2*k*(j+1)
                costs.append(-2+(j+2)*(1-F(1, 2*k))+moment/(2*k))
            assert (min(costs) > 0) == (delta < 0)
            assert (min(costs) == 0) == (delta == 0)
            if j == 2 and not delta:
                assert Y == F(9, 2) and costs.index(0)+1 == 4
    print("Cutoff optimality and two-sided perturbations: 300 cases")


def joint_counts():
    """Compare projected rows with line counts at distinct real centers."""
    counts = Counter()
    for D in (2, 3, 4):
        for B in (1, 2):
            for c in (1, 6):
                for e in {gcd(c, d) for d in range(D, 2*D)}:
                    ds = [d for d in range(D, 2*D) if gcd(c, d) == e]
                    C = c//e
                    assert all(lcm(c, d*d) == C*d*d for d in ds)
                    H = C*D*D*B
                    for t in (11, 13*17, 2**23):
                        if gcd(t, c) > 1:
                            continue
                        for center in (F(0), F(10**23, 7), -F(57, 11)):
                            rows = Counter()
                            groups = {}
                            for d in ds:
                                if gcd(d, t) != 1:
                                    continue
                                x = center*C*d*d
                                hs = range(ceil(x-H), floor(x+H)+1)
                                for u in range(-2*B, 2*B+1):
                                    if gcd(u, t) != 1:
                                        continue
                                    groups[u, d] = hs
                                    inv = pow(lcm(c, d*d), -1, t)
                                    rows.update(h*u*u*inv % t for h in hs)
                            if not rows:
                                continue
                            actual = sum(k*k for k in rows.values())
                            total = 0
                            for (u, d), hs in groups.items():
                                for (v, f), ks in groups.items():
                                    l, r = u*f, v*d
                                    step = (max(abs(l), abs(r))//gcd(l, r))**2
                                    # Count by solving one linear congruence at a time.
                                    factor = l*l*pow(r*r, -1, t) % t
                                    points = 0
                                    for h in hs:
                                        first = ks.start+(h*factor-ks.start) % t
                                        points += len(range(first, ks.stop, t))
                                    if t > 64*H*(B*D)**2:
                                        assert points <= 1+2*H//step
                                        counts["line"] += 1
                                    else:
                                        assert points <= len(hs)*(1+2*H//t)
                                        counts["class"] += 1
                                    total += points
                            assert total == actual
                            counts["blocks"] += 1
    assert min(counts["class"], counts["line"]) > 0
    assert counts == {"blocks": 150, "line": 540, "class": 19200}
    print("Joint sieve and frequency checks:", dict(counts))
    return sum(counts.values())


def powers():
    cases = 0
    for i in range(33):
        gamma = F(i, 32*184)
        cap = (1+332*gamma)/516
        assert (cap > gamma) == (i < 32)
        for a in (gamma, (gamma+cap)/2, cap):
            small, large = 2*(a-gamma), 2*a-gamma
            rho = a+small
            assert 0 <= small <= large and rho >= a >= gamma
            assert gamma-a == (gamma-large)/2 == -small/2 == gamma+small-rho
            assert rho == 3*a-2*gamma and 172*rho+12*gamma <= 1
            off = -F(1, 4)+5*gamma/4+3*(2*a)/4+large+(gamma+large)/4
            assert off == -F(1, 4)+4*a+gamma/4 < gamma-a
            # Endpoints and hinge in log_X ell of the FKM estimate.
            costs = [max(0, 1-l)+(1+gamma-l)/2+max(F(0), l-1)/6-l/24
                     for l in (1-4*rho, F(1), 1+gamma)]
            assert max(costs) == 37*rho/6+gamma/2-F(1, 24) <= -rho
            assert (max(costs) == -rho) == (a == cap)
            assert -4*rho+2*a <= -2*rho
            assert 2*(2*a+2*rho)+4*rho <= 12*rho
            assert 22*rho-12*rho == 10*rho
            assert 32*rho < 1-4*rho and 2-4*rho > 10*rho
            assert 2-4*rho-(1-4*rho)-12*rho == 1-12*rho
            assert max(gamma-5*rho, -F(1, 2)+6*rho) <= -4*rho
            cases += 1
    assert (1+332*F(1, 183))/516 < F(1, 183)
    print("Power estimate and FKM endpoint balances:", cases)
    return cases


# Bind the independent derivations to the printed formulas. A changed sign,
# exponent or endpoint in a numbered statement must fail even with clean logs.
FORMULAS = (
    (r"\label{four}", r"\frac{\binom{2m}{m}}{4^m\sqrt{2m-1}},\qquad\frac1{m\sqrt\pi},"
                      r"\qquad\frac1{2m},\qquad\frac1{2m}."),
    (r"\label{survive}", r"S_m=m(m+1)(m+2)/6-1"),
    (r"\label{th:b}", r"0\le\beta<3/4"),
    (r"\label{th:b}", r"\mathcalE_b=\sqrtv\,(X\sqrtv)^{(b+1)/(2b(b+2))}H^{-2/(b+2)}"),
    (r"\label{short}", r"\frac{6b-2-8b\beta}{2b^2+5b+1}"),
    (r"\label{short}", r"k^2v^{-1/4}"),
    (r"\label{pairtail}", r"H/D_1+X^{1/4}\log(2X)"),
    (r"\label{burg}", r"T^{(b+1)/(2b^2)}L^{-1/b}"),
    (r"\label{burg}", r"L_*=T^{(b+1)/(b(b+2))}H^{2b/(b+2)}"),
    (r"\label{division}", r"T_1^{3/35}H^{-2/7}"),
    (r"\label{division}", r"(7/9)(3/35)-1/14=-1/210"),
    (r"\label{optimal}", r"\max\{j/K,1-(j+2)/(2K)\}=\alpha_j"),
    (r"\label{length}", r"Y_5=X^{9/2+\delta}"),
    (r"\label{th:c}", r"0<\gamma<1/184"),
    (r"\label{th:c}", r"\gamma<a<(1+332\gamma)/516"),
    (r"\label{joint}", r"\eta_0=2(a-\gamma),\qquadz_0=2a-\gamma,"),
    (r"\label{joint}", r"\varrho=a+\eta_0=3a-2\gamma"),
    (r"\label{cross}", r"D'=h(ud')^2-h'(u'd)^2"),
    (r"\label{cross}", r"D_4^{-1/2}/Z"),
    (r"\label{cross}", r"X^{-1/4+4a+\gamma/4+\eps}"),
    (r"\label{target}", r"X^{37\varrho/6+\gamma/2-1/24}"),
    (r"\label{target}", r"R'\ggX^{1-12\varrho}"),
    (r"\label{target}", r"\gamma-5\varrho,-1/2+6\varrho"),
)


def mutations():
    tex = (Path(__file__).resolve().parents[1]/"paper/main.tex").read_text("ascii")
    text = "".join("".join(line.split("%")[0].split()) for line in tex.splitlines())
    def validate(source):
        for anchor, formula in FORMULAS:
            part = source.split(anchor, 1)[1].split(r"\section", 1)[0]
            assert formula in part, (anchor, formula)

    validate(text)
    for anchor, formula in FORMULAS:
        i = max(i for i, c in enumerate(formula) if c.isdigit())
        mutant = formula[:i]+str((int(formula[i])+1) % 10)+formula[i+1:]
        if "<" in formula:
            mutant = formula.replace("<", r"\le")
        try:
            validate(text.replace(formula, mutant))
        except AssertionError as error:
            assert error.args[0] == (anchor, formula)
        else:
            raise AssertionError(("surviving mutation", mutant))
    # Mathematical negative controls independent of the manuscript text.
    # Omitting the crossed square divisors changes the matching relation.
    assert 4*3**2 == 9*2**2 and 4 % 11 != 9 % 11
    # Using the old d cutoff with the new FKM cap violates its budget.
    g = F(1, 200)
    assert 172*(3*g-g)+12*g > 1 > 172*(3*g-2*g)+12*g
    # b=3 would not suffice for the first moment at the limiting window.
    assert F(7, 9)*F(2, 15)-F(1, 10) > 0
    assert len(FORMULAS) == 23
    print("Rejected manuscript mutations:", len(FORMULAS), "arithmetic controls: 3")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Assertions required. Run without -O.")
    energies()
    total = 21+300+character_split()+short_windows()+intervals()
    cutoff()
    total += joint_counts()+powers()
    mutations()
    assert total == 25668
    print("PASS v3 exact cases:", total, "plus negative controls")

