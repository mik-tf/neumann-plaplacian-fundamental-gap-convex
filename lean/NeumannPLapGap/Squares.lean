import NeumannPLapGap.Basic

/-!
Step 4 (Reflected Sum Negativity & Strict Square Ordering):
From `S(0) = 0` and strict negative increment/slope `S' < 0` on `(0, P/2)`,
`S(s) = X(s) + X(P - s) < 0` follows, which combined with `X(s) < X(P - s)`
yields `X(s)^2 > X(P - s)^2`.
-/
namespace NeumannPLapGap
open Lean.Grind

theorem reflected_sum_neg_of_mean_slope
    {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]
    {S0 S_s s dS_avg : R}
    (hS0 : S0 = 0) (hs : 0 < s) (hdS : dS_avg < 0)
    (hmvt : S_s - S0 = s * dS_avg) :
    S_s < 0 := by
  have hneg : 0 < s * (-dS_avg) := mul_pos hs (by grind)
  grind

theorem reflected_sum_neg_discrete
    {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]
    (S : Nat → R) (h0 : S 0 = 0)
    (hstep : ∀ j : Nat, S (j + 1) < S j) :
    ∀ j : Nat, 0 < j → S j < 0
  | 0, hj => by omega
  | 1, _ => by
    have hs := hstep 0
    grind
  | j + 2, _ => by
    have ih : S (j + 1) < 0 := reflected_sum_neg_discrete S h0 hstep (j + 1) (by omega)
    have hs := hstep (j + 1)
    grind

theorem reflected_square_gt
    {R : Type} [Field R] [LE R] [LT R] [Std.IsLinearOrder R] [OrderedRing R] [Std.LawfulOrderLT R]
    {X_L X_R : R} (hlt : X_L < X_R) (hsum : X_L + X_R < 0) :
    X_R * X_R < X_L * X_L := by
  have hpos : 0 < (X_R - X_L) * (-(X_L + X_R)) := mul_pos (by grind) (by grind)
  grind

end NeumannPLapGap
