import NeumannPLapGap.Basic
import NeumannPLapGap.Endpoint
import NeumannPLapGap.Reflection
import NeumannPLapGap.Squares
import NeumannPLapGap.Integral

/-!
Step 6 (Gap Lower Bound & Contradiction Assembly):
Combines `Endpoint`, `Reflection`, `Squares`, and `Integral` to deduce
`P < 2 * k` and hence `G₀ < λ₂ - λ₁`, contradicting any putative stationary
affine minimum `a > 0` with `λ₂ - λ₁ ≤ G₀`.
-/
namespace NeumannPLapGap
open Lean.Grind

theorem prufer_period_lt_two_k
    {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]
    {P k b I : R} (hk : 0 < k) (hb : 0 < b) (hI : 0 < I)
    (hP : P = 2 * k - k * b * I) :
    P < 2 * k := by
  have hkb : 0 < k * b := mul_pos hk hb
  have hkbI : 0 < k * b * I := mul_pos hkb hI
  grind

theorem neumann_plap_affine_gap
    {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]
    {a lam1 lam2 L1 R1 L2 R2 k P I G0 : R}
    (ha : 0 < a) (hk : 0 < k)
    (hl1_neg : lam1 < 0) (hl1_gt : -a < lam1)
    (h_id1 : (lam1 - a) * R1 - (lam1 + a) * L1 = -a)
    (h_id2 : (lam2 - a) * R2 - (lam2 + a) * L2 = -a)
    (hR : R1 < R2) (hL : L1 < L2) (hL1R1 : R1 < L1)
    (h_gap : 0 < lam2 - lam1)
    (hI : 0 < I) (hP : P = 2 * k - k * (a / lam2) * I)
    (h_pow : P < 2 * k → G0 < lam2) :
    G0 < lam2 - lam1 := by
  have h_lam2_pa : 0 < lam2 + a := by grind
  have h_lam2_gt : a < lam2 :=
    stationary_lambda2_gt_slope h_id1 h_id2 hR hL hL1R1 h_lam2_pa h_gap
  have hb : 0 < a / lam2 := (stationary_b_in_unit ha h_lam2_gt).1
  have hP_lt : P < 2 * k := prufer_period_lt_two_k hk hb hI hP
  have hG0_lt : G0 < lam2 := h_pow hP_lt
  grind

theorem neumann_plap_convex_gap
    {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]
    {gapV gapMinAffine G0 : R}
    (h_ach : gapMinAffine ≤ gapV)
    (h_affine : G0 ≤ gapMinAffine) :
    G0 ≤ gapV := by
  grind

end NeumannPLapGap
