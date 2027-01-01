# Vertical-Sato-Tate-Murmurations v6.0.0

**Odd Fricke traces across the prime-power transition and vertical Sato-Tate asymmetry**

omoriray | 2027-01-01

[Public preprint](paper/main.pdf) | [Public source](paper/main.tex) |
[Submission PDF](paper/tlms-submission.pdf) | [Submission source](paper/tlms-submission.tex)

## Results and scope

We count embeddings of newforms at squarefree levels with fixed even
weight. Write m = 2j+1 for the odd order and v = p^m/X.

### Section 11 short intervals

Theorems A-C remain unconditional. For H = X^h, h = 1-beta, the
combined unconditional square-divisor count in Lemma 11.1 costs
X^(rho+epsilon), with

    rho = min(max(h/2, 1/4), 5/24 + max(h-1/4, 0)).

Together with the existing first-moment Burgess bound this extends the
weight-two sign threshold to 0 < beta < 19/24 unconditionally.

Proposition 11.2 assumes hybrid Lindelof on the critical line for
negative fundamental quadratic characters. GRH for these characters
suffices. For fixed even k, fixed 0 <= beta < 19/24 and 1 <= v <= X,
the ratio decays by a power when v is of order X^theta and
0 < theta < min(h, 2(h-rho)). This includes the fixed BV weight at
beta = 0. Combining Lindelof with the earlier square sieve gives
0 < theta < min(h, 2h-1/2) for h > 1/4.

For 3/4 <= beta < 19/24 both inputs give 0 < theta < 19/12 - 2 beta.
Under the same hybrid Lindelof assumption, Corollary 11.3 selects levels as in Corollary 3.2 for 0 < beta < 19/24
and 1/(m-1) < min(c, h, 2(h-rho)). At beta = 3/4 the strict limit is
theta < 1/12, so m = 15 works for c > 1/14. Selection is one-sided.
The contribution here is the combined estimate and its application to
Fricke traces. For related short-interval sieve results see
[Pandey](https://arxiv.org/abs/2401.13981) and
[Trifonov, Theorem 2](https://arxiv.org/abs/2609.17715).
We make no priority claim. The proof received independent AI review.
This preprint has not undergone journal peer review.

### Results from v4.0.0

At a single squarefree level N, take an odd prime p not dividing N with
log p = o(log N). Fix 0 < eta < 1. Proposition 3.1 sums the sine modes
of the normalized asymmetry through the largest odd L satisfying
p^L <= N^(1-eta). The projection approaches, uniformly in t,

~~~
Psi_p(t) = -sqrt(p)/pi arctan(2 sqrt(p) sqrt(1-t^2)/(p-1)).
~~~

All retained trace ratios are exact for even k >= 4. The weight-two
error uses Siegel's ineffective class-number lower bound. As p grows,
the projections tend to the translated profile of
[Jeong, Oh and Yang](https://arxiv.org/html/2612.40794v1), who conjecture
the tilted profile for a different family of elliptic curves.

### Corollary 3.2 of Theorem B (v5.0.0)

Fix even k >= 2, c > 0 and 0 < beta < 3/4. Choose an integer b >= 3
above 1/(3-4 beta), then a fixed odd m >= 5 with
1/(m-1) < min(c, (6b-2-8b beta)/(2b^2+5b+1)). For each large odd
prime p, set X = p^(m-1). In [X, X+X^(1-beta)] there is a squarefree
N coprime to p with p <= N^c and S_1 > 0. The S_1-weighted mean
selects a level with a_m = S_m/S_1 <= o(1), a one-sided bound.
Lower odd ratios tend uniformly to one. Thus on [0,1] the integral
of (D_N - Psi_tr) U_(m-1) is at least (1-o(1))/(2m).

For either translated target Psi_tr or Psi_p, the full discrepancy
and every projection error retaining mode m eventually have liminf
at least binom(2m,m)/(4^m sqrt(2m-1)) in ordinary L2, 1/(m sqrt(pi))
in angular L2 with measure dt/sqrt(1-t^2), 1/(2m) in uniform norm
and 1/(4m) in ordinary L1, all on [0,1]. Each fixed positive integer
cutoff below m gives uniform convergence on these selected sequences.

For a nondecreasing bound P(x) >= 3, some common cutoff L(N) tending
to infinity approximates Psi_p uniformly over good odd primes
p <= P(N) at all large squarefree levels if and only if
log P(x) = o(log x). Full convergence for subpower primes remains open.
The weight-two averages overlap with [Hua and Mok, v2, Theorem 6.1](https://arxiv.org/html/2609.00777v2)
([v1, Theorem 4.1](https://arxiv.org/pdf/2609.00777v1)) in their common
range. The selected mth mode lies at the excluded growth boundary.

### Further v4.0.0 results

Proposition 3.3 tests the raw discrepancy from the tilt against fixed
polynomials. The following lower limits require no high-frequency estimate.

| Discrepancy | Cubic bound as p grows | All fixed odd modes |
| --- | --- | --- |
| Ordinary L2 | sqrt(5)/16 | sqrt(8/35)/pi = 0.152181... |
| Uniform | 1/6 | 2/(3 pi), about 0.212207 |
| Scaled V W1 | 1/6 | sqrt(3)/(2 pi), about 0.275664 |

For H = X^(1-beta), 0 < beta < 3/4, k = 2, odd m >= 3, p growing
and v tending to v0 in (0, 1/4), Proposition 5.1 gives the limiting
ratio 1 - pi sqrt(v0)/C(0). Its zero satisfies
0.213037 < v_* < 0.213038. Section 5.4 explains why passing to the full
product requires p to grow. At p = 3, k = 4 and X = 8 times 3^m, the
correction is 36/35. Section 9.3 details the large-prime estimate and
the origin of the exponent 1/184.

### Main theorems

| Result | Scope and conclusion |
| --- | --- |
| Theorem A and Propositions 2.1-2.2 | Two Parseval identities and sharp bounds at the first nonzero higher odd ratio r_m. The multipliers of abs(r_m) in ordinary L2, angular L2, uniform error and scaled W1 are binom(2m,m)/(4^m sqrt(2m-1)), 1/(m sqrt(pi)), 1/(2m) and 1/(2m). With only r_m prescribed the angular multiplier is 1/sqrt(pi (m(m+1)(m+2)/6-1)). Finite atomic probabilities give the same infima. |
| Theorem B | For 4v < 1 the ratio of the mth moment to the first is the sum of p^(-b) for 0 <= b <= j, with error O(sqrt(v)) in weight two and zero error in higher weights. At fixed p=m=3 the limit is 4/3. |
| Theorem B, short intervals | For H = X^(1-beta), 0 <= beta < 3/4 and v of order X^theta, the ratio decays by a power when 0 < theta < max((6-10 beta)/9, (6b-2-8b beta)/(2b^2+5b+1)) for any fixed integer b >= 3. Taking b = 3 recovers the earlier beta < 2/3 result. At beta = 7/10, b = 10 gives theta < 2/251. |
| Theorem C, cubic logarithmic saving | For a joint average over levels and primes of order X, counting frequency coincidences over the moduli gives arbitrary logarithmic savings through X^(1+gamma) for 0 < gamma < 1/9. This uses the convolution coefficients and allows bounded prime multipliers in the numerator. |
| Theorem C, cubic power saving | Jointly correlating the square divisors and frequencies extends gamma < 1/356 to 0 < gamma < 1/184. On [X, X^(1+gamma)] the original prime windows give O(X^(gamma-a+epsilon)) for gamma < a < (1+332 gamma)/516. This also holds with coefficient one. |
| Theorem C, higher odd orders | For j >= 1 the finite expansion stops at 2Y_m, where Y_m = X^(2j+alpha_j+delta), 0 < delta < 1. The exponent alpha_j is 2j/(3j+2) for even j and (2j+1)/(3j+3) for odd j. |

Theorem B is uniform over odd m >= 3 for 1 <= v <= X^(2/3).
For variable even k the ratio admits the lattice bound k^2 v^(-1/4)
with k times the stated arithmetic error. The proof uses a square-divisor
count with remainder O(X^(1/4) log X) and separates the power of two
before applying Burgess with a free parameter.

Proposition 6.1 proves optimality of alpha_j for the two-term moment
bound at conductor scale F = 1. In particular changing the moment alone
cannot lower Y_5 = X^(9/2+delta). This leaves open the possibility of
shorter truncations by other methods.

### What remains open

For each fixed 0 < gamma < 1/9 the cubic signed sum on
(X^(1+gamma), 2X^(5/2+delta)] still requires cancellation. For j >= 2
the unresolved sum runs from X^(j/2) exp(c_m sqrt(log X)) to 2Y_m,
with a sufficiently small positive c_m. Neither upper endpoint for
gamma is included. The estimates do not establish vanishing of all
higher odd moments at primes of order X or control of the frequency
tails. The conditional comparison in Section 10 with
[Jeong, Oh and Yang](https://arxiv.org/abs/2612.40794) still needs
an independent arithmetic estimate.

omoriray is the sole responsible author. OpenAI and Gemini assisted with
mathematical research, drafting, internal review and computation.

## Reproduction

CI uses Python 3.13 and Node.js 22. From the repository root run

~~~sh
python -B scripts/verify_certificates.py
python -B scripts/verify_v3.py
python -B scripts/verify_v4.py
python -B scripts/verify_short.py
node .github/check.mjs
~~~

The Node check reruns all four standard-library Python suites. The first checks
13,066 frequencies in cyclotomic rings, detects 166 groups where omitting
the sieve fails, and tests 951 projected Kloosterman rows, 64 residue
collision blocks, 7,329 conductor reductions and 30 square sieve counts.
The 76 composite-level trace comparisons with modular symbols include
oldforms and empty newspaces. Other tests cover local factors, eta products,
extremal constants and rational exponent balances through j = 40.
Complex Fourier comparisons, Hankel derivative quadrature and cumulative
distances use floating point. Finite checks cannot certify the asymptotic
proofs. The v3 suite adds 25,668 exact cases, including 150 joint
collision blocks and 19,740 constituent pair checks. It tests sharp
constants through m = 43, Burgess and cutoff balances through b = 100
and j = 100, 23 manuscript mutations and three arithmetic negative controls.
The v4 suite checks 50 fixed-prime cases and 255 trace ratios with
their divisor corrections. It verifies the sine identity by polynomial
interpolation at 25 rational nodes after differentiation, checks all
three squared constants and their decimal rounding, and encloses the
Euler product using 78,498 primes through 10^6 and a telescoping tail.
It also tests signed selection and half-interval pairings through m = 43.
It rejects 33 manuscript mutations and six arithmetic negative controls.
The short-interval suite uses rational endpoint checks for the sieve
blocks, exact gap and exponent identities, strict range tests and
in-memory mutations. It does not verify the analytic estimates or GRH.
The proofs use cited results including the trace formula, the quadratic
large sieve, Burgess, Deligne and Fouvry--Kowalski--Michel.

To rebuild both PDFs with Tectonic and configured system fonts, run

~~~sh
tectonic --keep-logs paper/main.tex
tectonic --keep-logs paper/tlms-submission.tex
node .github/check.mjs
~~~

With a populated Tectonic cache, add --only-cached to each build.
Both sources are identical. The local PDFs have 36 pages each.
CI checks the release files and certificates.
When local TeX logs are present, the Node check requires both completed
builds with equal page counts and no warnings or box diagnostics.
Citation metadata is in [CITATION.cff](CITATION.cff).
