import Mathlib

/-! Algebraic part of §§3–4 of `01_periodic_strong_field.md`.
The arguments are scalar consequences of the Fourier estimates, not proofs of
those estimates or of the Galerkin limit. -/
namespace MHD.StrongField

-- A band of width one cannot contain two different integer heights.
theorem unique_band_height (c : ℝ) (p q : ℤ)
    (hp : |c + (p : ℝ)| < 1 / 2)
    (hq : |c + (q : ℝ)| < 1 / 2) : p = q := by
  have hp' := abs_lt.mp hp
  have hq' := abs_lt.mp hq
  have h1 : (p : ℝ) - (q : ℝ) < 1 := by linarith
  have h2 : (q : ℝ) - (p : ℝ) < 1 := by linarith
  have h3 : p - q < 1 := by exact_mod_cast h1
  have h4 : q - p < 1 := by exact_mod_cast h2
  omega

-- The original constants 44 and 9 yield the two quarter-dissipation bounds.
theorem high_frequency_absorption (Y Z s M : ℝ)
    (hY : 0 ≤ Y) (hYM : Y ≤ M) (hs : 0 < s) (hcut : 176 * M ≤ s) :
    44 / s * Y * Z^2 ≤ Z^2 / 4 := by
  have h : 44 * Y / s ≤ 1 / 4 := by
    apply (div_le_iff₀ hs).2
    linarith
  have hh := mul_le_mul_of_nonneg_right h (sq_nonneg Z)
  convert hh using 1 <;> ring

theorem remainder_absorption (A M N Y Z : ℝ)
    (hA : 0 < A) (hY : 0 ≤ Y) (hYM : Y ≤ M) (hN : 0 ≤ N)
    (hlarge : 40 * M * N ≤ A) :
    9 / A * N * Y * Z^2 ≤ Z^2 / 4 := by
  have hMN : Y * N ≤ M * N := mul_le_mul_of_nonneg_right hYM hN
  have hMN0 : 0 ≤ M * N := mul_nonneg (hY.trans hYM) hN
  have h : 9 * N * Y / A ≤ 1 / 4 := by
    apply (div_le_iff₀ hA).2
    nlinarith
  have hh := mul_le_mul_of_nonneg_right h (sq_nonneg Z)
  convert hh using 1 <;> ring

-- Q comparison, assuming the source's quantitative Q bound.
theorem corrected_energy_comparison (Y Q F : ℝ)
    (hF : F = Y^2 / 2 + Q) (hQ : |Q| ≤ 3 * Y^2 / 40) :
    2 * Y^2 / 5 ≤ F ∧ F ≤ 3 * Y^2 / 5 := by
  have h := abs_le.mp hQ
  constructor <;> nlinarith [sq_nonneg Y, h.1, h.2]

-- The full scalar closure (12), after the three analytic estimates.
theorem corrected_energy_closure (Y Z F dF : ℝ)
    (h : dF + Z^2 ≤ Z^2 / 4 + 6 * Y^2 * Z + Z^2 / 4)
    (hF : 2 * Y^2 / 5 ≤ F) :
    dF + Z^2 / 4 ≤ 90 * Y^2 * F := by
  have hyoung : 6 * Y^2 * Z ≤ Z^2 / 4 + 36 * Y^4 := by
    nlinarith [sq_nonneg (Z / 2 - 6 * Y^2)]
  have hm := mul_nonneg (sq_nonneg Y) (sub_nonneg.mpr hF)
  have h90 : 36 * Y^4 ≤ 90 * Y^2 * F := by nlinarith
  linarith

-- The coefficient 5/24 arises by splitting off half the remaining dissipation.
theorem exponential_dissipation (Y Z F dF : ℝ)
    (h : dF + Z^2 / 4 ≤ 90 * Y^2 * F)
    (hF : F ≤ 3 * Y^2 / 5) (hP : Y^2 ≤ Z^2) :
    dF + Z^2 / 8 + 5 * F / 24 ≤ 90 * Y^2 * F := by
  linarith

-- Final scalar bootstrap margin, once the time-integrated inequality is known.
theorem bootstrap_margin (Y U M expE : ℝ)
    (hU : 0 ≤ U) (he : 0 ≤ expE)
    (hM : 2 * U * expE ≤ M)
    (hY : Y^2 ≤ 3 / 2 * U^2 * expE^2) : Y^2 ≤ 3 / 8 * M^2 := by
  have h0 : 0 ≤ 2 * U * expE := mul_nonneg (mul_nonneg (by norm_num) hU) he
  have hsq : (2 * U * expE)^2 ≤ M^2 := by
    have hx := mul_nonneg (sub_nonneg.mpr hM) (add_nonneg (h0.trans hM) h0)
    nlinarith
  nlinarith

end MHD.StrongField
