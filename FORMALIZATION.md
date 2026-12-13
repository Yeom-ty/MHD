# MHD — formalization starter, 2026-12-13

**Status: partial formalization source, not Lean-certified.** This bundle preserves the two original MHD proof drafts and their original programs/certificates. Both source proofs remain AI-assisted research drafts. The original ZIP SHA-256 manifest was verified (17/17); the MHD subset manifest here verifies 9 source files. The three original programs were rerun and outputs matched byte-for-byte. The new Lean source has not been compiled: the execution environment has no Lean or Lake and could not resolve github.com. No claim of a kernel-checked PDE or geometric theorem is made.

## Source map

| Lean file | Source theorem/section | Formalization scope |
|---|---|---|
| `MHD/StrongField.lean` | `original/mhd_dynamics/01_periodic_strong_field.md`, §§3–4 | integer-band uniqueness; high-frequency and remainder absorption; corrected-energy comparison; scalar energy closure; dissipation splitting; bootstrap margin |
| `MHD/ClosedTube.lean` | `original/mhd_geometry/01_closed_tube.md`, §§2–4 | radial polynomial identities; rational Poincaré majorants; cross-term combination; quadratic form criterion; magnetic energy growth; final stability constants |
| `MHD/RadiusCertificates.lean` | `original/mhd_geometry/radius.txt` | exact rational positivity of the determinant margin for each of the four rounded upper-bound triples |

No `sorry` or custom axioms are intentionally included. This is **not** equivalent to a successful Lean build. These lemmas state the necessary scalar hypotheses explicitly instead of silently treating them as proven. The `radius.txt` bounds are input to the Lean determinant checks; their derivation is still outside the Lean files.

## Remaining substantive formalization obligations

### Strong-field global solutions

1. Define divergence-free, mean-zero periodic vector fields, Elsässer variables and the time-dependent translations. Formalize the exact transformed equation and the energy and triad identities (§2), including unequal diffusivities and Leray projection.
2. Prove the three discrete Fourier estimates (§3) for arbitrary Galerkin radius: weighted line convolution, lattice-shell sums, high-frequency estimate and low-frequency derivative estimate. The integer-band lemma does not by itself prove the weighted convolution bound.
3. Define the finite-dimensional normal form `Q`, prove its derivative and bounds, then obtain the scalar inequalities already targeted here. Formalize the integrating factor and continuity bootstrap with the exact `M,K,A` threshold.
4. Construct Galerkin ODEs and pass to the PDE via the uniform Sobolev and time-derivative estimates, compactness, passage of the nonlinear term, strong initial trace, pressure recovery, parabolic smoothing and difference estimate. The conclusion must refer to the original PDE and not merely to scalar variables satisfying assumed inequalities.

### Closed-tube nonlinear stability

1. Define the embedded solid torus, differential forms, volume form and volume-preserving isotopy. Prove Cartan/averaging and exactness assertions with boundary conditions (§2).
2. Prove the geometric orbit estimate (6), including Stokes and circular Poincaré. Construct the relative vector potential, prove its trace/flux constraints, global exactness and helicity identity (8). Formalize Neumann and Dirichlet estimates and the two disk Poincaré inequalities; the polynomial identities alone do not prove these analytic inequalities.
3. Combine the true cross-term bound with the metric comparison; derive the quantitative energy inequality and ideal-flow magnetic freezing implication. Formalize Landreman's coordinate chart, non-axisymmetry, pressure, metric and analytic upper bounds on T,D,G before applying the rational certificates.

## Reproduction

Python 3 with SymPy: `python check.py`. This runs actual exact arithmetic checks; it is not formal proof verification.

Lean 4.19.0 + matching mathlib: `lake update`, `lake exe cache get`, `lake build`. GitHub Actions configuration is included, but **no remote CI run has been started**. After building, inspect `#print axioms` for the declared results, and review the exact theorem statements and assumptions. A green build for these modules would certify only the listed lemmas, not either full original theorem.
