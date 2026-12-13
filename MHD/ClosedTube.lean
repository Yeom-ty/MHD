import Mathlib

/-! Scalar endpoint of the closed-tube proof. The geometric estimates and
relative helicity identity are explicit hypotheses, not axioms or proved here. -/
namespace MHD.ClosedTube

-- Polynomial forms of the two radial supersolution identities in §3.
theorem disk_dirichlet_polynomial (s : ℝ) :
    -( -8 / 3 + 4 * s^2) - (-8 / 3 + 4 / 3 * s^2) -
      (16 / 3) * ((1-s^2)*(1-s^2/3)) =
      (16 / 9)*s^2*(1-s^2) := by ring

-- Multiplication by s clears the radial singularity at the origin.
theorem disk_neumann_polynomial (s : ℝ) :
    -s * (-5*s/2+s^3) - (1-5*s^2/4+s^4/4) +
      (1-5*s^2/12+s^4/20) - (10/3)*s*(s*(1-5*s^2/12+s^4/20)) =
      s^4*(17-15*s^2)/90 := by ring

-- Sum of the squared-root Poincaré constants is strictly below one.
-- We use two rational majorants, verified by squaring.
theorem poincare_majorants :
    (3 : ℚ)/16 < (44/100)^2 ∧ (3 : ℚ)/10 < (55/100)^2 ∧
    (44 : ℚ)/100 + 55/100 < 1 := by norm_num

-- The following version uses the positive-semidefinite criterion directly,
-- avoiding any need to formalize eigenvectors of a real symmetric 2x2 matrix.
theorem quadratic_control (d g t u v : ℝ)
    (ht : 0 < t) (hdet : g^2 ≤ 4*t*(t-d/2)) :
    d/2*u^2 + g*u*v ≤ t*(u^2+v^2) := by
  have hp := mul_nonneg (sub_nonneg.mpr hdet) (sq_nonneg u)
  have hsq := sq_nonneg (2*t*v-g*u)
  have h : 0 ≤ 4*t*(t*(u^2+v^2)-(d/2*u^2+g*u*v)) := by
    calc
      0 ≤ (2*t*v-g*u)^2 + (4*t*(t-d/2)-g^2)*u^2 := add_nonneg hsq hp
      _ = 4*t*(t*(u^2+v^2)-(d/2*u^2+g*u*v)) := by ring
  have hpos : 0 < 4*t := by linarith
  have hh := (mul_nonneg_iff_of_pos_left hpos).mp h
  linarith

-- Combine the geometric and helicity estimates as in (6)–(7).
theorem combine_cross_terms (cross hel k d l r j u v : ℝ)
    (hgeo : |cross-k*hel| ≤ d/2*u^2+l*u*v)
    (hhel : |hel| ≤ r*j*u*v/2) :
    |cross| ≤ d/2*u^2+(l+|k|*r*j/2)*u*v := by
  have h₁ : |cross| ≤ |cross-k*hel|+|k*hel| := by
    calc
      |cross| = |(cross-k*hel)+k*hel| := by congr 1 <;> ring
      _ ≤ _ := abs_add_le _ _
  have h₂ := mul_le_mul_of_nonneg_left hhel (abs_nonneg k)
  rw [abs_mul] at h₁
  calc
    |cross| ≤ |cross-k*hel|+|k|*|hel| := h₁
    _ ≤ (d/2*u^2+l*u*v)+|k|*(r*j*u*v/2) := add_le_add hgeo h₂
    _ = _ := by ring

-- If the cross term is controlled, the relative magnetic energy is coercive.
theorem magnetic_energy_growth (change cross b2 L : ℝ)
    (hexpand : change = b2/2 + cross) (hcross : |cross| ≤ L*b2) :
    (1/2-L)*b2 ≤ change ∧ change ≤ (1/2+L)*b2 := by
  have h := abs_le.mp hcross
  constructor <;> nlinarith [h.1,h.2]

-- Uniform stability bound 3/50 and 97/50 in the four examples.
theorem stability_047 (kin0 kin1 b0 b1 L : ℝ)
    (hb0 : 0 ≤ b0) (hb1 : 0 ≤ b1) (hL : L ≤ 47/100)
    (henergy : kin1+(1-2*L)*b1 ≤ kin0+(1+2*L)*b0) :
    kin1+3/50*b1 ≤ kin0+97/50*b0 := by
  have h0 := mul_nonneg hb0 (sub_nonneg.mpr hL)
  have h1 := mul_nonneg hb1 (sub_nonneg.mpr hL)
  nlinarith

end MHD.ClosedTube
