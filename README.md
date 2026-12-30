# Quantitative exceptional elliptic factors and prescribed polarization degrees on unitary Shimura varieties

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25775447.svg)](https://doi.org/10.5281/zenodo.25775447)

Preprint by omoriray, version 1.0.0, December 30, 2026.

[Main PDF](paper/main.pdf) | [TLMS submission](paper/tlms-submission.pdf) | [Citation](CITATION.cff)

## Results

Let A be a geometrically simple principally polarized abelian variety
over a number field K with everywhere potentially good reduction. Assume
an action over K by the full ring of integers of an imaginary quadratic field E
of signature (r,1), r >= 2, with Rosati acting by conjugation.
Count distinct rational primes p admitting a good place v of K above p
with Nv <= x where the geometric reduction contains an O_E-stable
elliptic curve C. Write L(x) = (log x / log log x)^(1/r).

- **Theorem A** gives at least a positive constant times L(x) primes.
- **Theorem B** retains this bound for fixed v_q(a(C)) = k_q >= 0 at
  finitely many inert or split primes q outside the fixed exclusions S
  (in particular, odd and unramified). Here a(C) is the restricted
  line-bundle degree. The polarization morphism has degree a(C)^2.
- **Theorem C** gives as many pairwise distinct degrees comparable to
  L(x) on distinct primes for non-CM A. Each is u m with u | gcd(h^2, D_E),
  where h is the lattice enlargement index and D_E the absolute field
  discriminant. Removing factors supported on h recovers m. Outside
  the prescribed set these degrees are squarefree for odd D_E. For
  even D_E only 2 can be exceptional and v_2(a(C)) <= v_2(D_E) <= 3.
- **Theorem D(i)** gives N_(A,k)(x) ~ 2 delta_(A,K) sqrt(x)/log x for CM A.
  The positive rational density counts Frobenius elements admitting
  a supersingular degree-two place. Weighting by the number of such
  places gives the place-count constant in place of delta_(A,K).
  The density is 1/2 for Jac(y^2 = x^7 - 1) over Q(sqrt(-7)).
- **Theorem D(ii)** constructs an abstract Hermitian model with
  I(m) = C(m) m^r log m + O_(r,d_F)(m^r) and supporting prime count
  asymptotic to r^(1/r) L(x) under the stated estimates. Its constant
  is tuned. Sharpness for geometric non-CM reductions remains open.

## Reproduction

Use Python 3.11+, Node.js 20.12+ and Tectonic 0.17.0 on PATH.
The first TeX build may need network access to populate the cache.

```sh
python -B scripts/verify_certificates.py
node .github/check.mjs
```

The 12 verification suites pass 13547 assertions and detect all 16 mutations.
The Python script uses only the standard library. Counts include one
assertion per tested case or grouped identity, excluding mutation reruns.
The squarefree samples isolate prescriptions at 3 and 7, including
a zero valuation at 3. Direct counts modulo 7, 49 and 343 test the
ramified density. Section 9 checks include generator depths, extra
log weight bounds and the leading convolution through norm 350.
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
