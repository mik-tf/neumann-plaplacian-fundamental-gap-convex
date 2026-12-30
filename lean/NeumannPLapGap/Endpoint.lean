import NeumannPLapGap.Basic

/-!
Step 2 (Nonlinear Energy Trace Identity & Turning-Point Elimination):
From `(λᵢ - a) Rᵢ - (λᵢ + a) Lᵢ = -a` for `i = 1, 2` at a stationary slope `a > 0`,
deduce the subtracted identity `(λ₂ - a)(R₂ - R₁) = (λ₂ + a)(L₂ - L₁) + g(L₁ - R₁)`
and hence `λ₂ > a`, eliminating any generalized Prüfer turning point on `[-1, 1]`.
-/
namespace NeumannPLapGap
open Lean.Grind

theorem endpoint_trace_identity
    {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]
    {a lam1 lam2 L1 R1 L2 R2 : R}
    (h1 : (lam1 - a) * R1 - (lam1 + a) * L1 = -a)
    (h2 : (lam2 - a) * R2 - (lam2 + a) * L2 = -a) :
    (lam2 - a) * (R2 - R1) = (lam2 + a) * (L2 - L1) + (lam2 - lam1) * (L1 - R1) := by
  grind

theorem stationary_lambda2_gt_slope
    {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]
    {a lam1 lam2 L1 R1 L2 R2 : R}
    (h1 : (lam1 - a) * R1 - (lam1 + a) * L1 = -a)
    (h2 : (lam2 - a) * R2 - (lam2 + a) * L2 = -a)
    (hR : R1 < R2) (hL : L1 < L2) (hL1R1 : R1 < L1)
    (h_lam2_pa : 0 < lam2 + a) (h_gap : 0 < lam2 - lam1) :
    a < lam2 := by
  have hid : (lam2 - a) * (R2 - R1) = (lam2 + a) * (L2 - L1) + (lam2 - lam1) * (L1 - R1) :=
    endpoint_trace_identity h1 h2
  have ht1 : 0 < (lam2 + a) * (L2 - L1) := mul_pos h_lam2_pa (by grind)
  have ht2 : 0 < (lam2 - lam1) * (L1 - R1) := mul_pos h_gap (by grind)
  have hrhs : 0 < (lam2 - a) * (R2 - R1) := by grind
  by_cases hle : lam2 ≤ a
  · have hnonpos : 0 ≤ (a - lam2) * (R2 - R1) := mul_nonneg (by grind) (by grind)
    grind
  · grind

theorem stationary_b_in_unit
    {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]
    {a lam2 : R} (ha : 0 < a) (hlt : a < lam2) :
    0 < a / lam2 ∧ a / lam2 < 1 := by
  have hlam2 : 0 < lam2 := by grind
  have hb_pos : 0 < a / lam2 := div_pos ha hlam2
  have hinv : 0 < lam2⁻¹ := inv_pos hlam2
  have hmul : a * lam2⁻¹ < lam2 * lam2⁻¹ := mul_lt_mul_of_pos_right hinv hlt
  have h1 : lam2 * lam2⁻¹ = 1 := Field.mul_inv_cancel (by grind)
  have hdef : a / lam2 = a * lam2⁻¹ := by grind
  grind

end NeumannPLapGap
