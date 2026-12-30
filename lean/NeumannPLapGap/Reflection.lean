import NeumannPLapGap.Basic

/-!
Step 3 (Inverse Generalized Prüfer Derivative Ordering):
For `0 < b < 1`, `0 < F ≤ 1`, `-1 ≤ X_L < X_R ≤ 1`, and `k > 0`, the denominator
`1 - b * X * F` stays strictly positive (bounded below by `1 - b`) and the inverse
phase derivative `X'(s) = 1 / (k * (1 - b * X(s) * F(s)))` satisfies `X'(s) < X'(P - s)`.
-/
namespace NeumannPLapGap
open Lean.Grind

theorem prufer_denom_pos
    {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]
    {b X F : R} (hb0 : 0 < b) (hb1 : b < 1)
    (hXlo : -1 ≤ X) (hXhi : X ≤ 1) (hF0 : 0 ≤ F) (hF1 : F ≤ 1) :
    1 - b ≤ 1 - b * X * F ∧ 1 - b * X * F ≤ 1 + b ∧ 0 < 1 - b * X * F := by
  have hbF0 : 0 ≤ b * F := mul_nonneg (by grind) hF0
  have hbF_le_b : b * F ≤ b * 1 := mul_le_mul_of_nonneg_left (by grind) hF1
  have hbFX_le : b * F * X ≤ b * F * 1 := mul_le_mul_of_nonneg_left hbF0 hXhi
  have hbFX_ge : b * F * (-1) ≤ b * F * X := mul_le_mul_of_nonneg_left hbF0 hXlo
  have hassoc : b * X * F = b * F * X := by grind
  grind

theorem inverse_prufer_deriv_lt
    {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]
    {k b X_L X_R F : R}
    (hk : 0 < k) (hb0 : 0 < b) (hb1 : b < 1)
    (hFpos : 0 < F) (hF1 : F ≤ 1)
    (hXL_lo : -1 ≤ X_L) (hX_lt : X_L < X_R) (hXR_hi : X_R ≤ 1) :
    1 / (k * (1 - b * X_L * F)) < 1 / (k * (1 - b * X_R * F)) := by
  have hXL_hi : X_L ≤ 1 := by grind
  have hdL : 0 < 1 - b * X_L * F :=
    (prufer_denom_pos hb0 hb1 hXL_lo hXL_hi (by grind) hF1).2.2
  have hdR : 0 < 1 - b * X_R * F :=
    (prufer_denom_pos hb0 hb1 (by grind) hXR_hi (by grind) hF1).2.2
  have hbF_pos : 0 < b * F := mul_pos hb0 hFpos
  have hprod_lt : b * F * X_L < b * F * X_R := mul_lt_mul_of_pos_left hbF_pos hX_lt
  have hden_lt : k * (1 - b * X_R * F) < k * (1 - b * X_L * F) := by
    have hsub : 1 - b * X_R * F < 1 - b * X_L * F := by grind
    exact mul_lt_mul_of_pos_left hk hsub
  have hkL_pos : 0 < k * (1 - b * X_L * F) := mul_pos hk hdL
  have hkR_pos : 0 < k * (1 - b * X_R * F) := mul_pos hk hdR
  exact div_lt_div_of_pos_left (by grind) hkR_pos hden_lt

end NeumannPLapGap
