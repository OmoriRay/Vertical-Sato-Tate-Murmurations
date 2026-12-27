# Vertical-Sato-Tate-Murmurations v1.1.1

**Odd Fricke traces across the prime-power transition and vertical Sato-Tate asymmetry**

omoriray | 2026-12-27

[Public preprint](paper/main.pdf) | [Public source](paper/main.tex) |
[Submission PDF](paper/tlms-submission.pdf) | [Submission source](paper/tlms-submission.tex)

## Results and scope

We count embeddings of newforms at squarefree levels, with fixed even
weight and fixed odd order m. Write v = p^m/X.

| Theorem | Conclusion |
| --- | --- |
| A and Proposition 2.1 | Two exact Parseval identities. For fixed nonzero cubic ratio r, the sharp constants multiplying abs(r) for ordinary L2, angular L2, uniform error and scaled W1 are sqrt(5)/16, 1/(3 sqrt(pi)), 1/6 and 1/6. Finite atomic probabilities give the same infima. |
| B | For v tending to zero the ratio is asymptotic to the sum of p^(-b) for 0 <= b <= (m-1)/2. This gives 4/3 for fixed p=m=3 and one for growing p. For v of order X^theta the ratio decays by a power on [X,X+X^(1-beta)] when 0 <= beta < 3/5 and 0 < theta < 2/3 - 10 beta/9. |
| C | At primes of order X, the cubic expansion ends at 2Y with Y = X^(5/2 + delta). The Kloosterman expansion gives arbitrary logarithmic savings through X^(1+gamma) for 0 < gamma <= 1/13 with the actual coefficients. Independently, the FKM argument saves a power on [X,X^(1+gamma)] for 0 < gamma < 1/528, also for coefficient one. |

The signed cubic band X^(1+1/13) < q <= 2Y, higher modes and frequency
tails remain open. A remark in Section 10 gives a conditional equivalence
for uniform convergence of both normalized families to the same shape.
The comparison with the elliptic curves of
[Jeong, Oh and Yang](https://arxiv.org/abs/2612.40794) requires an
independent arithmetic estimate.

omoriray is the sole responsible author. OpenAI and Gemini assisted with
mathematical research, drafting, internal adversarial auditing and
computational verification.

## Reproduction

Run from the repository root with Python 3.13 and Node.js 22.

~~~sh
python -B scripts/verify_certificates.py
node .github/check.mjs
~~~

The Node check reruns the same Python suite. It includes 13,066 exact
cyclotomic Fourier comparisons for the sieved Poisson identity, 166 groups detecting the missing
sieve, local root counts, degenerate lines, eta products, modular symbols,
rational exponent and extremal calculations, and short-window sieve counts.
A separate complex Fourier comparison, Hankel derivative quadrature and
cumulative distances use floating point. Finite checks do not certify the
asymptotic arguments.

To rebuild both PDFs with Tectonic and a configured system font directory,
run the following commands from the repository root.

~~~sh
tectonic --keep-logs paper/main.tex
tectonic --keep-logs paper/tlms-submission.tex
node .github/check.mjs
~~~

CI checks the release sources and certificates. Local builds additionally
check available TeX logs. The two manuscript sources are identical.
Citation metadata is in [CITATION.cff](CITATION.cff).
