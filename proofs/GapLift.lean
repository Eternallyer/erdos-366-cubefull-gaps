import FormalConjecturesForMathlib.Data.Nat.Full
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith

namespace Gap366
theorem product {x y k : ℕ} (hx : k.Full x) (hy : k.Full y) :
    k.Full (x*y) := by
  intro p hp
  obtain ⟨prime,d,nz⟩ := Nat.mem_primeFactors.mp hp
  rcases prime.dvd_mul.mp d with h|h
  · exact dvd_mul_of_dvd_left (hx p (Nat.mem_primeFactors.mpr
      ⟨prime,h,left_ne_zero_of_mul nz⟩)) _
  · exact dvd_mul_of_dvd_right (hy p (Nat.mem_primeFactors.mpr
      ⟨prime,h,right_ne_zero_of_mul nz⟩)) _

theorem lift {n : ℕ} (a : (3).Full n) (b : (3).Full (n+1)) :
    (3).Full (4*n*(n+1)) ∧ (2).Full ((2*n+1)^2) ∧
    (2*n+1)^2 = 4*n*(n+1)+1 := by
  refine ⟨?_,?_,by ring⟩
  · rw [mul_assoc]
    intro p hp
    obtain ⟨prime,d,nz⟩ := Nat.mem_primeFactors.mp hp
    have even : 2 ∣ n*(n+1) := by
      have h : 2 ∣ n ∨ 2 ∣ n+1 := by omega
      exact h.elim (fun u => dvd_mul_of_dvd_left u _) (fun u => dvd_mul_of_dvd_right u _)
    have div : p ∣ n*(n+1) := by
      rcases prime.dvd_mul.mp d with h|h
      · have h' : p ∣ 2*2 := h
        have e := (prime.dvd_mul.mp h').elim id id
        exact dvd_trans e even
      exact h
    exact dvd_mul_of_dvd_right (product a b p (Nat.mem_primeFactors.mpr
      ⟨prime,div,right_ne_zero_of_mul nz⟩)) _
  · intro p hp
    obtain ⟨prime,d,_⟩ := Nat.mem_primeFactors.mp hp
    exact pow_dvd_pow_of_dvd (prime.dvd_of_dvd_pow d) _

-- The equal-gap-one special case of the external input, in positive integers.
def MixedBound : Prop :=
  ∀ u : ℕ, 0 < u → (3).Full u → (2).Full (u+1) → u+1 < 2^84

def FiniteCheck : Prop :=
  ∀ n : ℕ, 0 < n → n+1 ≤ 2^41 → (3).Full n → (3).Full (n+1) → False

theorem reduction (bound : MixedBound) (check : FiniteCheck) :
    ¬ ∃ n : ℕ, 0 < n ∧ (3).Full n ∧ (3).Full (n+1) := by
  rintro ⟨n,hn,a,b⟩
  obtain ⟨u,v,e⟩ := lift a b
  rw [e] at v
  have h := bound (4*n*(n+1)) (by positivity) u v
  rw [← e] at h
  apply check n hn _ a b
  by_contra! bad
  have big : 2^42 ≤ 2*n+1 := by omega
  have hh := Nat.pow_le_pow_left big 2
  exact (Nat.not_le_of_gt h) hh

#print axioms Gap366.lift
#print axioms Gap366.reduction
end Gap366
