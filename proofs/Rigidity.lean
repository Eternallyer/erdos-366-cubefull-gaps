import Mathlib.Data.Real.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

namespace Rigidity366

-- The remaining degree-eight passport, after the two coefficient equations.
theorem no_real_zero (a b e t : ℝ) (ne : e ≠ 0)
    (c3 : 30*a = 78*b) (c2 : 9*a*b - 49*b^2 + 640*e = 0)
    (root : t^2 + a*t + 49*e = 0) : False := by
  have h : 25*e = b^2 := by
    linear_combination (5/128)*c2 - (3*b/256)*c3
  have hn : b ≠ 0 := by
    intro hb
    rw [hb] at h
    exact ne (by linarith)
  have ds : (2*t+a)^2 + 27*b^2/25 = 0 := by
    linear_combination 4*root + (a/30+13*b/150)*c3 - (196/25)*h
  nlinarith [sq_nonneg (2*t+a), sq_pos_of_ne_zero hn]

theorem degree_eight (t : ℝ) :
    (t^2+13*t+49)*(t^2+5*t+1)^3 -
    (t^4+14*t^3+63*t^2+70*t-7)^2 = 1728*t := by ring

theorem quadratic (n n₀ n₁ r₀ r₁ : ℕ)
    (deg : 2 ≤ n) (rh : n+2 ≤ n₀+n₁+1)
    (fib0 : 3*n₀ ≤ n+2*r₀) (fib1 : 2*n₁ ≤ n+r₁)
    (sources : r₀+r₁ ≤ 2) : n = 2 ∧ r₀ = 2 ∧ n₁ = 1 := by omega

theorem pole_seven (n n₀ n₁ ninf : ℕ)
    (deg : 8 ≤ n) (rh : n+2 ≤ n₀+n₁+ninf)
    (fib : 6*(n₀+n₁) ≤ 5*n+8) (poles : 7*ninf ≤ n+6) :
    n = 8 ∧ ninf = 2 ∧ n₀+n₁ = 8 := by omega

#print axioms Rigidity366.no_real_zero
#print axioms Rigidity366.degree_eight
#print axioms Rigidity366.quadratic
#print axioms Rigidity366.pole_seven
end Rigidity366
