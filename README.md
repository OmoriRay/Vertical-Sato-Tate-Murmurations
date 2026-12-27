# Vertical-Sato-Tate-Murmurations v2.0.0

**Odd Fricke traces across the prime-power transition and vertical Sato-Tate asymmetry**

omoriray | 2026-12-28

[Public preprint](paper/main.pdf) | [Public source](paper/main.tex) |
[Submission PDF](paper/tlms-submission.pdf) | [Submission source](paper/tlms-submission.tex)

## Results and scope

We count embeddings of newforms at squarefree levels with fixed even
weight. Write m = 2j+1 for the odd order and v = p^m/X.

| Result | Scope and conclusion |
| --- | --- |
| Theorem A and Proposition 2.1 | Two Parseval identities and sharp lower bounds at fixed cubic ratio r. The constants multiplying abs(r) in ordinary L2, angular L2, uniform error and scaled W1 are sqrt(5)/16, 1/(3 sqrt(pi)), 1/6 and 1/6. Finite atomic probabilities give the same infima. |
| Theorem B | For 4v < 1 the ratio of the mth moment to the first is the sum of p^(-b) for 0 <= b <= j, with error O(sqrt(v)) in weight two and zero error in higher weights. At fixed p=m=3 the limit is 4/3. |
| Theorem B, short intervals | For H = X^(1-beta), 0 <= beta < 2/3 and v of order X^theta, the ratio decays by a power when 0 < theta < max((6-10 beta)/9, (8-12 beta)/17). The first-moment lower bound is uniform in the stated range. |
| Theorem C, cubic logarithmic saving | For a joint average over levels and primes of order X, counting frequency coincidences over the moduli gives arbitrary logarithmic savings through X^(1+gamma) for 0 < gamma < 1/9. This uses the convolution coefficients and allows bounded prime multipliers in the numerator. |
| Theorem C, cubic power saving | On [X, X^(1+gamma)] with 0 < gamma < 1/356, the original prime windows give O(X^(gamma-a+epsilon)) for gamma < a < (1+160 gamma)/516. This also holds with coefficient one. |
| Theorem C, higher odd orders | For j >= 1 the finite expansion stops at 2Y_m, where Y_m = X^(2j+alpha_j+delta), 0 < delta < 1. The exponent alpha_j is 2j/(3j+2) for even j and (2j+1)/(3j+3) for odd j. |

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
node .github/check.mjs
~~~

The Node check reruns the standard-library Python suite. It checks
13,066 frequencies in cyclotomic rings, detects 166 groups where omitting
the sieve fails, and tests 951 projected Kloosterman rows, 64 residue
collision blocks, 7,329 conductor reductions and 30 square sieve counts.
The 76 composite-level trace comparisons with modular symbols include
oldforms and empty newspaces. Other tests cover local factors, eta products,
extremal constants and rational exponent balances through j = 40.
Complex Fourier comparisons, Hankel derivative quadrature and cumulative
distances use floating point. Finite checks cannot certify the asymptotic
proofs.

To rebuild both PDFs with Tectonic and configured system fonts, run

~~~sh
tectonic --keep-logs paper/main.tex
tectonic --keep-logs paper/tlms-submission.tex
node .github/check.mjs
~~~

With a populated Tectonic cache, add --only-cached to each build.
Both sources are identical. CI checks the release files and certificates.
When local TeX logs are present, the Node check requires both completed
builds with equal page counts and no warnings or box diagnostics.
Citation metadata is in [CITATION.cff](CITATION.cff).
