# Quantitative exceptional elliptic factors and prescribed polarization degrees on unitary Shimura varieties

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25775447.svg)](https://doi.org/10.5281/zenodo.25775447)

Working draft based on the preprint by omoriray, version 3.0.0, December 30, 2026.

**Theorem G is pending independent review.** The DOI and citation
metadata describe the archived v3 release. The linked local PDFs
include the proposed extension.

[Main PDF](paper/main.pdf) | [TLMS submission](paper/tlms-submission.pdf) | [Citation](CITATION.cff)

## Results

Theorem G drops everywhere potentially good reduction from the
quantitative conclusions of A and B and the non-CM matching in C.
Fix N divisible by the rational primes below all places where A lacks
potentially good reduction. Every positive prescribed valuation must
be away from N. Zero prescriptions at unramified primes dividing N
are allowed. The sampled index is coprime to N. The actual degree
can still include a factor supported on the discriminant of E.
The boundary argument uses all indices to bound shortest vectors
and coprime indices to count intersections.

Let A be a geometrically simple principally polarized abelian variety
over a number field K with everywhere potentially good reduction. Assume
an action over K by the full ring of integers of an imaginary quadratic field E
of signature (r,1), r >= 2, with Rosati acting by conjugation.
Count distinct rational primes p admitting a good place v of K above p
with Nv <= x where the geometric reduction contains an O_E-stable
elliptic curve C. Write L(x) = (log x / log log x)^(1/r).

- **Theorem A** gives at least a constant times L(x) primes and places,
  even with p larger than a fixed positive multiple of L(x) log L(x).
- **Theorem B** retains this bound for fixed v_q(a(C)) = k_q >= 0 at
  finitely many unramified primes, including 2 when D_E is odd. Here
  D_E is the absolute discriminant of E, a(C) is the restricted
  line-bundle degree and the polarization morphism has degree a(C)^2.
- **Theorem C** gives non-CM A as many distinct degrees of order L(x)
  on distinct primes. Each degree is u times a prescribed prime power
  product times a squarefree integer coprime to D_E and the prescribed
  primes. Here u divides gcd(h^2,D_E) for the lattice enlargement index h.
  Outside the prescribed set only ramified 2 can violate squarefreeness,
  with v_2(a(C)) <= v_2(D_E) <= 3 in that case.
- **Theorem D** gives CM prime and place counts with main terms equal
  to positive rational multiples of Li(sqrt(x)) and errors bounded by
  O(sqrt(x) exp(-c sqrt(log x))) for some c > 0. The constants are
  independent of the prescriptions. Outside finitely many primes,
  supporting places have even residue degree because E lies in K
  and the primes are inert. Degrees above two contribute at most
  [K:Q] pi(x^(1/4)) places. Under GRH for the Dedekind zeta function
  of the fixed Galois field L of the CM test, both errors become
  O(x^(1/4) log x). Two abstract Hermitian models show
  what the height and lifting estimates alone allow. One attains prime
  count asymptotic to r^(1/r) L(x). In the other, no fixed positive
  constant can replace the vanishing factor in Theorem E.
- **Theorem E** realizes all but o(Y) indices Y < m <= 2Y coprime to
  D_E for non-CM A, including within fixed valuation families. The
  degree is u m with u as in Theorem C. No squarefreeness is required.
  For any positive psi(Y) tending to zero, p exceeds both 2Y and
  psi(Y) Y log Y, with log Nv = O(Y^r log Y). For
  z = max(2/log Y, psi(Y)), the exception count is
  O(Y (eta(Y) + z log(2/z))). The bound applies to the full interval
  and hence to each fixed valuation family.
- **Theorem F** matches at least a constant times sqrt(x)/log x distinct
  CM supporting primes with distinct exact degrees a(C) = m, squarefree
  outside the prescribed set even at 2. With Y = sqrt(x)/4 the intervals
  are 3Y < p <= 4Y and Y < m <= 2Y.

### Rational primes and the loss in Theorem E

For non-CM A, (SS) counts rational primes with a full-rank place of
any residue degree. Let D be the analytic dimension of the compact
image obtained by inducing from F and projectivizing each block.
Put alpha = 1/D, e(T) = log T / ((log log T)^2 log log log T) and
e_R(T) = sqrt(T) / (log T)^2. The upper bound is O(Li(T)/e(T)^alpha).
Under Dedekind zeta GRH throughout the finite Galois tower of this
image, it is O(Li(T)/e_R(T)^alpha). The proof restricts to the actual
cycle image. Averaging gives the differential rank as a fixed-space
dimension, at least one even on disconnected components. No block
independence or minimal endomorphism field is assumed.

Partial summation gives eta(Y) = e(Y)^(-alpha) unconditionally and
eta(Y) = 1/log Y under tower GRH. Each dyadic interval of surviving
minima costs O(Y^r log Y) per prime. Taking B = 1/z yields the
z log(2/z) term. At the cutoff 2Y the conditional exception count is
O(Y log log Y / log Y). The plateau model still prevents deducing
a fixed positive cutoff constant for density one from these inputs.

## Reproduction

Use Python 3.11+, Node.js 20.12+ and Tectonic 0.17.0 on PATH.
The first TeX build may need network access to populate the cache.

```sh
python -B scripts/verify_certificates.py
node .github/check.mjs
```

The 27 verification suites pass 15850 assertions and detect all 50 mutations.
The boundary examples compare torus valuations with signed depth
counts and test cusp widths, nonunit minima, the coprime sample,
ramification and the archimedean degree factor.
The new checks compare ordered cycle products with block powers,
test averaging on product and diagonal Lie algebras, distinguish CM
prime and place weights at the fourth-power boundary, and test
partial summation, fixed-place normalization and dyadic loss bounds.
The Python script uses only the standard library. Counts include one
assertion per tested case or grouped identity, excluding mutation reruns.
The squarefree samples isolate prescriptions at 3 and 7, including
a zero valuation at 3. Direct counts modulo 7, 49 and 343 test the
ramified density. The abstract models test generator depths, extra
log weight bounds and the leading convolution through norm 350.
Additional checks cover ideal powers and gluing, signed density ratios,
Dieudonne blocks, trace covolumes, ramified 2, square sieving, CRT tails,
CM matching, plateau indexing through 100000 and Green function factors.
Independent checks track ordered ideal actions, enumerate diagonal CM
solutions modulo p and at p=3 modulo 9, and compare square-sieve counts
with finite-field zero counts and both split column loci. For r=2 the
plateau weights through 24 are recovered by deconvolution from direct
norm counts and densities modulo 49. Mutations restore the incorrect
denominator 9 and the incorrect odd-n character factor separately.
Integer bounds bracket counts for a finite periodic surrogate obtained
by repeating the initial sample of B. No uniform error is inferred.
Weight tuning, limiting ratios and the split-kernel tail are numerical
sanity checks. Finite checks do not prove geometric or asymptotic results.

The Node command repeats the certificates, checks ASCII, metadata,
references and source equality, builds both editions, inspects the logs,
converts PDF streams to ASCII hex and compares all decoded streams.
It follows the PDF page tree to resolve page contents. If PyMuPDF is
installed, it also compares all RGB pixels at 144 dpi. In a Git checkout
with a commit, `--compare-head` requires both PDFs in HEAD and compares
each ordered sequence of page contents with its rebuilt counterpart.
CITATION.cff uses the JSON subset of YAML for dependency-free validation.
CFF 1.2.0 represents the preferred preprint as an unpublished work with
preprint status.

The manuscript and supporting code are distributed under the MIT license.

## AI assistance

The sole human author, omoriray, acknowledges assistance from OpenAI Codex
and Google Gemini with literature searches, argument development and
review, drafting and intermediate calculations. OpenAI Codex also
assisted with verification code, typesetting and repository preparation.
The author takes responsibility for the proofs, references, code and text.
