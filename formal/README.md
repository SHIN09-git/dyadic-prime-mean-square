# Lean verification of the band-limited dyadic bound

The public entry point is `Dyadic.paper_bound` in `Dyadic.lean`. It uses the Riemann theorem and a concrete integral of the von Mangoldt summatory function. The mathlib identifier `RiemannHypothesis` designates the proposition about the real parts of nontrivial zeta zeros. Alpöge’s external declaration `riemannHypothesis : RiemannHypothesis` proves it in Lean 4.33.1. This project uses Lean 4.24.0 and accepts a proof of that proposition through its `rh` argument. [Joint verification statement](https://leanprover-community.github.io/blog/posts/riemann-hypothesis/) · [The public declaration and checks](https://math.mit.edu/~drew/grh/)

Read the complete printed statement and all four parameter definitions in `../evidence/lean-axioms.txt`.

## Build and inspect

Lean is pinned to 4.24.0 and mathlib to v4.24.0 (commit `f897ebcf72cd16f89ab4577d0c826cd14afaafc7`). Run these commands from this directory. For a new checkout, a network connection is needed to obtain the pinned dependencies. The optional `lake exe cache get` downloads precompiled mathlib dependencies.

```sh
lake build
lake env lean Audit.lean
```

For an installation of the matching `lean4checker`, the following commands replay exported proof terms. Fresh checking the integer module replays its transitive dependency closure. The second command rechecks the project entry point relative to its imports.

```sh
lake env lean4checker --fresh Dyadic.Data.All
lake env lean4checker Dyadic
```

The default build uses ordinary kernel reduction and proof terms. The audit reports the three standard foundations `propext`, `Classical.choice` and `Quot.sound` for the public theorem. The exact decimal comparison `Certificate.decimalHead` has an empty axiom list. The parameterized analytic statements below appear in the theorem's type, so they need to be read alongside the printed axiom report.

## Signature and remaining obligations

```lean
theorem Dyadic.paper_bound (v : ℕ → ℝ) (g : Dyadic.Cell → ℝ) (N : ℝ → ℝ)
    (rh : RiemannHypothesis) (explicitFormula : Dyadic.ExplicitInput v)
    (scalarFourier : Dyadic.ScalarFourier) (brackets : Dyadic.Brackets v g)
    (counting : Dyadic.CountData v N) :
    Filter.limsup Dyadic.meanSquare Filter.atTop < 441968 / 1000000
```

Here `v 0` is the first positive ordinate in the intended interpretation. The map `g` assigns an actual real number to each certified grid row. `N` is interpreted as the right-continuous positive zero count with multiplicity. An end-to-end Lean proof of the numerical bound requires a compatible import of the verified Riemann theorem and proofs of the following four inputs for these objects.

| Parameter | Content | Evidence in the mathematical manuscript |
| --- | --- | --- |
| `ExplicitInput v` | Given a proof of the Riemann theorem, for every positive tolerance and all sufficiently large real X, some finite conjugate-pair sum controls the integral on the logarithmic interval up to that tolerance. It includes no target decimal constant. | Section 1 deduces this input from the truncated von Mangoldt explicit formula, the zero count and a uniform error after squaring. |
| `ScalarFourier` | For every real modulation and phase, the integral of the translated squared sinc times a cosine equals the stated triangular transform, including its phase and normalization. | Section 2 obtains the identity by convolving two interval indicators. |
| `Brackets v g` | Every assigned real lies in its certified interval and the ordered list is exactly the first 22,491 entries of v. | Section 4 and the FLINT programs establish enclosure, sign changes, indexed isolation and the count with multiplicity. |
| `CountData v N` | Ordering, all later ordinates above 20,000, a prefix count comparison, a zero-count discrepancy of at most 0.28 log x, and the two positive tail moment estimates. | Section 3 applies Brent–Platt–Trudgian, Corollary 1 and Lemmas 5–6, to the actual positive zeros. |

The arithmetic of these inputs is checked downstream. Their instantiation for the zeta zeros and the scalar Fourier identity are external obligations in this release. The separate Gram-matrix estimate of 0.712751 is checked with Arb and is outside the Lean statement.

## Checked components

| Source | Mathematical content |
| --- | --- |
| `Dyadic/Exact.lean`, `Dyadic/Pruning.lean`, `Dyadic/Data/` | A band scan is equivalent to summing over every earlier row. Each reciprocal-weight inequality, the row count, the active pair count and the final integer total are checked using the kernel. |
| `Dyadic/Head.lean` | For any actual reals satisfying the brackets, the true triangular finite sum times 27π/20 is strictly less than 0.428238013. |
| `Dyadic/Window.lean`, `Dyadic/WindowL1.lean` | The squared sinc majorizes the exponential everywhere on [0, log 2]. The proof uses a seventh-degree sine minorant, positive Bernstein coefficients and convexity. A global 13/(1+t²) bound gives integrability. |
| `Dyadic/Analytic.lean`, `Dyadic/Fourier.lean` | Real conjugate pairs define the energy. The interval integral is bounded by the whole-line window integral. Product-to-sum identities, termwise integration and the scalar transform remove opposite-sign terms and bound every finite Gram sum. |
| `Dyadic/Rows.lean`, `Dyadic/Counting.lean` | A layer integral represents the triangular row weight including repeated ordinates. The proof derives the local inequality from counting discrepancy and accounts for every earlier ordinate when bounding a high row. Both moment bounds yield a uniform tail estimate for all finite outer cutoffs. |
| `Dyadic/Tail.lean`, `Dyadic/Constants.lean` | Rational comparisons of π and Taylor estimates for exponentials enclose the logarithms in the actual analytic expression. Its contribution is strictly less than 0.013729818. |
| `Dyadic/Transfer.lean`, `Dyadic.lean` | For all sufficiently large X the mean square is at most 0.4419679. Nonnegativity and eventual boundedness then yield the claimed real-filter limsup bound. |

## Exact integer data

The grid scale is 10¹⁰ and the weight scale is 10¹⁷. The final numerator is 60583285803317646784955235382423270618469768. The denominator is 600000000000000000000000000000000000000000000. There are 22,491 rows and 143,273 active unordered off-diagonal pairs.

The optional Python generator accepts decimal seed strings as exact rational centers. It can regenerate the Lean source declarations. The source is distributed in full, and the generator is outside the trusted build. In a working copy run

```sh
python make_certificate.py ../replication/zeros-20000.tsv
python window_bernstein.py
lake build
```

The first command rewrites the generated files under `Dyadic/Data/`. The second prints the seven rational coefficients used in the window proof. The audit and replay records are in `../evidence/`.
