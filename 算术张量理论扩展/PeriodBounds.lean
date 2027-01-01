import Mathlib.Data.Nat.Multiplicity
import Mathlib.Data.Nat.Choose.Factorization
import Mathlib.Data.Nat.Choose.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Arithmetic of the denominator estimates for homogeneous corrections.
Theorems below concern integers and natural numbers, independently of the existence
of associators, comparison isomorphisms, or transcendence conjectures.
-/

namespace PeriodBounds

open Nat

/-- A partition into unlabelled nonempty blocks of equal size. -/
theorem partition_dvd (m b : ℕ) (hm : 0 < m) :
    m.factorial ^ b * b.factorial ∣ (b * m).factorial := by
  cases m with
  | zero => omega
  | succ k =>
    induction b with
    | zero => simp
    | succ b ih =>
      obtain ⟨c, hc⟩ := ih
      refine ⟨(b * (k+1) + k).choose k * c, ?_⟩
      calc
        ((b+1) * (k+1)).factorial =
            (b+1) * (k+1) * (b * (k+1) + k).factorial := by
              nth_rw 1 [Nat.succ_mul, ← Nat.add_assoc, Nat.factorial_succ]
              rw [Nat.succ_mul b, Nat.add_assoc]
        _ = _ := by
              rw [← Nat.add_choose_mul_factorial_mul_factorial, hc,
                Nat.factorial_succ k, Nat.factorial_succ b, pow_succ]
              ring

def fval (p n : ℕ) : ℕ := n.factorial.factorization p
def bound (p n : ℕ) : ℕ := n / (p-1) + fval p (n / (p-1))

theorem fval_mono (p : ℕ) : Monotone (fval p) := by
  intro a b hab
  exact Finsupp.le_def.mp ((Nat.factorization_le_iff_dvd
    (factorial_ne_zero a) (factorial_ne_zero b)).mpr (factorial_dvd_factorial hab)) p

theorem fval_add (p i j : ℕ) : fval p i + fval p j ≤ fval p (i+j) := by
  have dv : i.factorial * j.factorial ∣ (i + j).factorial := by
    refine ⟨(i+j).choose j, ?_⟩
    rw [← Nat.add_choose_mul_factorial_mul_factorial]
    ring
  have le := Finsupp.le_def.mp ((Nat.factorization_le_iff_dvd
    (mul_ne_zero (factorial_ne_zero i) (factorial_ne_zero j))
    (factorial_ne_zero _)).mpr dv) p
  rw [Nat.factorization_mul (factorial_ne_zero i) (factorial_ne_zero j),
    add_apply] at le
  exact le

theorem fval_block (p b m : ℕ) (hm : 0 < m) :
    b * fval p m + fval p b ≤ fval p (b*m) := by
  have ne := pow_ne_zero b (factorial_ne_zero m)
  have le := Finsupp.le_def.mp ((Nat.factorization_le_iff_dvd
    (mul_ne_zero ne (factorial_ne_zero b)) (factorial_ne_zero _)).mpr
    (partition_dvd m b hm)) p
  rw [Nat.factorization_mul ne (factorial_ne_zero b), Nat.factorization_pow,
    add_apply, smul_apply, smul_eq_mul] at le
  exact le

theorem fval_le {p : ℕ} (hp : p.Prime) (n : ℕ) : fval p n ≤ n / (p-1) := by
  have hpos : 0 < p-1 := Nat.sub_pos_of_lt hp.one_lt
  rw [Nat.le_div_iff_mul_le hpos, mul_comm, fval, Nat.factorization_def _ hp,
    hp.sub_one_mul_multiplicity_factorial]
  exact Nat.sub_le _ _

theorem bound_add {p : ℕ} (hp : p.Prime) (n k : ℕ) :
    bound p n + bound p k ≤ bound p (n + k) := by
  have hpos : 0 < p-1 := Nat.sub_pos_of_lt hp.one_lt
  have h : n / (p-1) + k / (p-1) ≤ (n+k) / (p-1) := by
    rw [Nat.le_div_iff_mul_le hpos, mul_comm, mul_add]
    exact Nat.add_le_add (Nat.mul_div_le _ _) (Nat.mul_div_le _ _)
  have v := (fval_add p _ _).trans (fval_mono p h)
  unfold bound
  omega

/-- The extra valuation of the exponential is absorbed in all degrees. -/
theorem bound_homogeneous {p : ℕ} (hp : p.Prime) (n b : ℕ) (hn : 0 < n) :
    b * bound p n + fval p b ≤ bound p (b*n) := by
  unfold bound
  by_cases h : n / (p-1) = 0
  · have z : fval p 0 = 0 := by simp [fval]
    rw [h, z, zero_add, mul_zero, zero_add]
    have hbn : b ≤ b*n := Nat.le_mul_of_pos_right b hn
    exact ((fval_le hp b).trans (Nat.div_le_div_right hbn)).trans (Nat.le_add_right _ _)
  · have h₁ := Nat.mul_div_le_mul_div_assoc b n (p-1)
    have h₂ := (fval_block p b _ (Nat.pos_of_ne_zero h)).trans (fval_mono p h₁)
    rw [mul_add, Nat.add_assoc]
    exact Nat.add_le_add h₁ h₂

theorem bound_two (n : ℕ) : bound 2 n = n + fval 2 n := by
  simp [bound]

theorem even_exponent (m : ℕ) : bound 2 (2*m) = 3*m + fval 2 m := by
  rw [bound_two, fval, fval, Nat.factorization_factorial_mul Nat.prime_two]
  omega

theorem digit_sum_pos (p n : ℕ) (hn : 0 < n) : 0 < (p.digits n).sum := by
  have aux : ∀ l : List ℕ, l.sum = 0 → Nat.ofDigits p l = 0 := by
    intro l
    induction l with
    | nil => simp
    | cons a l ih =>
      intro hl
      rw [List.sum_cons] at hl
      rw [Nat.ofDigits_cons, ih (by omega), show a = 0 by omega]
      simp
  by_contra h
  have z := aux (p.digits n) (by omega)
  rw [Nat.ofDigits_digits] at z
  omega

theorem fval_le_pred {p : ℕ} (hp : p.Prime) (n : ℕ) (hn : 0 < n) :
    fval p n ≤ (n-1)/(p-1) := by
  have pos : 0 < p-1 := Nat.sub_pos_of_lt hp.one_lt
  rw [Nat.le_div_iff_mul_le pos, mul_comm, fval, Nat.factorization_def _ hp,
    hp.sub_one_mul_multiplicity_factorial]
  exact Nat.sub_le_sub_left (digit_sum_pos p n hn) _

/-- All prime exponents in a crossing difference save one degree. -/
theorem crossing {p : ℕ} (hp : p.Prime) (h : ℕ) (ho : h % 2 = 1) :
    (2^(h-1) * h.factorial).factorization p ≤ bound p (h-1) := by
  have hpos : 0 < h := by omega
  rw [Nat.factorization_mul (pow_ne_zero _ (by decide)) (factorial_ne_zero h),
    Nat.factorization_pow, add_apply, smul_apply, smul_eq_mul]
  by_cases eq : p = 2
  · subst p
    have nd : ¬ 2 ∣ h := by omega
    have hval : fval 2 h = fval 2 (h-1) := by
      unfold fval
      conv_lhs => rw [← Nat.sub_add_cancel hpos, Nat.factorial_succ, Nat.sub_add_cancel hpos]
      rw [Nat.factorization_mul (Nat.ne_of_gt hpos) (factorial_ne_zero _),
        add_apply, Nat.factorization_eq_zero_of_not_dvd nd, zero_add]
    rw [bound_two, Nat.prime_two.factorization_self, mul_one, ← hval]
    exact le_rfl
  · have nd : ¬ p ∣ 2 := by
      intro hd
      have le := Nat.le_of_dvd (by decide : 0 < 2) hd
      have lo := hp.two_le
      omega
    rw [Nat.factorization_eq_zero_of_not_dvd nd, mul_zero, zero_add]
    exact (fval_le_pred hp h hpos).trans (Nat.le_add_right _ _)

/-- The two branches of the improved 2-adic triangular recurrence. -/
theorem two_recurrence (h : ℕ) (hh : 2 ≤ h) :
    bound 2 (h-1) + 1 + h.factorization 2 = bound 2 h ∧
    bound 2 (h-2) + 2 + h.factorization 2 ≤ bound 2 h := by
  have e : fval 2 h = h.factorization 2 + fval 2 (h-1) := by
    unfold fval
    have p : 1 ≤ h := by omega
    conv_lhs => rw [← Nat.sub_add_cancel p, Nat.factorial_succ, Nat.sub_add_cancel p]
    rw [Nat.factorization_mul (by omega) (factorial_ne_zero _), add_apply]
  have le := fval_mono 2 (show h-2 ≤ h-1 by omega)
  rw [bound_two, bound_two, bound_two]
  omega

/-- Energy identity on a pair, after clearing the factor 2. -/
theorem pair_identity (a b outer : ℤ) :
    2 * (outer + a^2 + b^2) - (a-b)^2 = 2*outer + (a+b)^2 := by
  ring

/-- The floor offsets used by the two-variable recurrence. -/
theorem pair_offset {q l : ℤ} (m : ℤ) (hl : 0 ≤ l) (hu : l < q) :
    let i := (-m) / 2 + l
    let j := -m - i
    (-2*q ≤ i-j ∧ i-j ≤ 2*q ∧ -2*q ≤ 2*i+m ∧ 2*i+m ≤ 2*q ∧
      -2*q ≤ 2*j+m ∧ 2*j+m ≤ 2*q) := by
  dsimp
  omega

theorem pair_mixed_gap {q a m i : ℤ}
    (ha : 2*a+m < -8*q ∨ 8*q < 2*a+m)
    (hi : -2*q ≤ 2*i+m ∧ 2*i+m ≤ 2*q) :
    a-i < -2*q ∨ 2*q < a-i := by
  omega

/-- Twice the competing minimum energy is strictly lower. -/
theorem pair_descent {q a b i j : ℤ} (total : ℤ)
    (near : -2*q ≤ i-j ∧ i-j ≤ 2*q)
    (far : a-b < -2*q ∨ 2*q < a-b) :
    2*total - (a-b)^2 < 2*total - (i-j)^2 := by
  rcases far with h | h
  · nlinarith [mul_pos (show 0 < (i-j)-(a-b) by omega)
      (show 0 < -(a-b)-(i-j) by omega)]
  · nlinarith [mul_pos (show 0 < (a-b)-(i-j) by omega)
      (show 0 < (a-b)+(i-j) by omega)]

/-- Nonnegative residual exponents after extracting both ends of a sector. -/
theorem sector_bound {p q s : ℕ} (hpq : p+q ≤ s) :
    (p-1) + (q-1) ≤ s-1 := by
  omega

/-- Bounds on each weight in a double-boundary filtration. -/
theorem boundary_weight {D d j s t a b : ℕ}
    (hd : d ≤ D) (hj : j ≤ 2*d) (lo : s+t ≤ j)
    (hi : j-s-t ≤ 2*(d-s-t)) (dim : s+t ≤ d)
    (hs : s ≤ a) (ht : t ≤ b) :
    let l := min j (2*D-j)
    j - min l a ≤ j-s+t ∧ j-s+t ≤ j + min l b := by
  dsimp
  omega

/-- The number of suspensions and the resulting dimension. -/
theorem suspension_range {n a b l : ℕ} (hab : a ≤ b) (hb : b ≤ l)
    (hn : n ≤ (a+b)/2) :
    let m := min a n
    m ≤ a ∧ n + (n-m) = 2*n-m ∧ 2*n-m ≤ b ∧ 2*n-m ≤ l := by
  dsimp
  omega

end PeriodBounds
