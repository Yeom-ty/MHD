import MHD.ClosedTube

/-! Exact rational checks of the rounded upper bounds in radius.txt.
The analytic derivation of the upper bounds is not formalized in this file.
With t=(47/100)/T, the determinant criterion gives the desired threshold. -/
namespace MHD.RadiusCertificates

def passes (T D G : ℚ) : Prop :=
  0 < T ∧ 0 ≤ D ∧ 0 ≤ G ∧
  G^2 < 4*(47/100/T)*(47/100/T-D/2)

theorem row1 : passes (1258245889/100000000) (3952553/100000000) (4929220/100000000) := by
  norm_num [passes]
theorem row2 : passes (633088804/100000000) (3765590/100000000) (12636649/100000000) := by
  norm_num [passes]
theorem row3 : passes (503175028/100000000) (2211644/100000000) (15039527/100000000) := by
  norm_num [passes]
theorem row4 : passes (461067960/100000000) (1588033/100000000) (18762243/100000000) := by
  norm_num [passes]

end MHD.RadiusCertificates
