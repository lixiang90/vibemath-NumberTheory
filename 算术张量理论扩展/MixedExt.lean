import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Ring
import Mathlib.Algebra.Group.Hom.Basic
import Mathlib.Algebra.Field.Basic
import Mathlib.Tactic.FieldSimp
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.Card

/-!
Selected algebraic arguments for the mixed extension articles.

The exact categories, the analytic input and the classification of cycles
are outside this file. We prove an abstract comparison theorem assuming
the two exact sequences and elementwise effacements. The noncommutative
formulas are identities in one ring, as obtained by taking corners of the
endomorphism ring of a finite direct sum.
-/

namespace MixedExt

section Comparisons
variable {I : Type*} (F G : ℕ → I → Type*)
variable [∀ n i, AddCommGroup (F n i)] [∀ n i, AddCommGroup (G n i)]

/-- The four terms of a long exact sequence used in the induction. -/
structure Fragment (n : ℕ) (i j k : I) where
  prev : F n j →+ F n k
  connect : F n k →+ F (n + 1) i
  next : F (n + 1) i →+ F (n + 1) j
  exact₁ : ∀ x, connect x = 0 ↔ ∃ y, prev y = x
  exact₂ : ∀ x, next x = 0 ↔ ∃ y, connect y = x

variable {F G}
variable (cmp : ∀ n i, F n i →+ G n i)

/-- Commutes on one row coming from an inflation with its cokernel. -/
structure Rows (n : ℕ) (i j k : I) where
  left : Fragment F n i j k
  right : Fragment G n i j k
  prev : ∀ x, cmp n k (left.prev x) = right.prev (cmp n j x)
  connect : ∀ x, cmp (n + 1) i (left.connect x) = right.connect (cmp n k x)
  next : ∀ x, cmp (n + 1) j (left.next x) = right.next (cmp (n + 1) i x)

/-- No injectives or projectives are required. The two rows may be
chosen separately for each element, in each positive degree. -/
theorem comparison
    (base : ∀ i, Function.Bijective (cmp 0 i))
    (effF : ∀ n i (x : F (n+1) i), ∃ j k, ∃ r : Rows cmp n i j k, r.left.next x = 0)
    (effG : ∀ n i (x : G (n+1) i), ∃ j k, ∃ r : Rows cmp n i j k, r.right.next x = 0) :
    ∀ n i, Function.Bijective (cmp n i) := by
  intro n
  induction n with
  | zero => exact base
  | succ n ih =>
    intro i
    constructor
    · have hz : ∀ x, cmp (n+1) i x = 0 → x = 0 := by
        intro x hx
        obtain ⟨j,k,r,he⟩ := effF n i x
        obtain ⟨y,hy⟩ := (r.left.exact₂ x).mp he
        have hcy : r.right.connect (cmp n k y) = 0 := by
          rw [← r.connect, hy, hx]
        obtain ⟨z,hz⟩ := (r.right.exact₁ _).mp hcy
        obtain ⟨w,hw⟩ := (ih j).2 z
        have hy' : r.left.prev w = y := by
          apply (ih k).1
          rw [r.prev, hw, hz]
        rw [← hy]
        exact (r.left.exact₁ y).mpr ⟨w,hy'⟩
      intro x y hxy
      exact sub_eq_zero.mp (hz (x-y) (by rw [map_sub, hxy, sub_self]))
    · intro x
      obtain ⟨j,k,r,he⟩ := effG n i x
      obtain ⟨y,hy⟩ := (r.right.exact₂ x).mp he
      obtain ⟨z,hz⟩ := (ih k).2 y
      exact ⟨r.left.connect z, by rw [r.connect, hz, hy]⟩

end Comparisons

section Two
variable {R : Type*} [Ring R]

def d₀ (s t u v f : R) : R × R := (u*f - f*s, v*f - f*t)

def d₁ (s t u v : R) (z : R × R) : R :=
  u*z.2 - v*z.1 + z.1*t - z.2*s

def cup (b a : R × R) : R := b.1*a.2 - b.2*a.1

theorem curvature (s t u v f : R) :
    d₁ s t u v (d₀ s t u v f) = (u*v - v*u)*f - f*(s*t - t*s) := by
  unfold d₁ d₀
  dsimp
  noncomm_ring

theorem complex (s t u v f : R) (h : s*t = t*s) (k : u*v = v*u) :
    d₁ s t u v (d₀ s t u v f) = 0 := by
  rw [curvature, h, k, sub_self, sub_self, zero_mul, mul_zero, sub_self]

theorem leftBoundary (s t u v p q f : R) (a : R × R) :
    cup (d₀ u v p q f) a + f * d₁ s t u v a =
      d₁ s t p q (f*a.1, f*a.2) := by
  simp only [cup, d₀, d₁]
  noncomm_ring

theorem rightBoundary (s t u v p q f : R) (b : R × R) :
    d₁ u v p q b * f - cup b (d₀ s t u v f) =
      d₁ s t p q (b.1*f, b.2*f) := by
  simp only [cup, d₀, d₁]
  noncomm_ring

/-- Block actions on the three summands in the effacement. -/
def plusS (s t a : R) (x : R × R × R) : R × R × R :=
  (s*x.1 + a*x.2.1 + t*x.2.2, 0, 0)

def plusT (t a : R) (x : R × R × R) : R × R × R :=
  (t*x.1, 0, a*x.2.1 + t*x.2.2)

theorem plusCommute (s t a : R) (h : s*t = t*s) (x : R × R × R) :
    plusS s t a (plusT t a x) = plusT t a (plusS s t a x) := by
  simp only [plusS, plusT, mul_zero, add_zero, mul_add, ← mul_assoc, h, add_assoc]

theorem plusRestrict (s t a x : R) :
    plusS s t a (x,0,0) = (s*x,0,0) ∧ plusT t a (x,0,0) = (t*x,0,0) := by
  simp [plusS, plusT]

theorem plusEfface (s t a b : R) :
    plusS s t a (0,b,0) - plusT t a (0,0,0) = (a*b,0,0) := by
  simp [plusS, plusT]
  rfl

end Two

section Masses
variable {I K : Type*} [Fintype I] [Field K]

def mass (d : I → K) (n : K) (r : I → K) : I → K :=
  fun i => d i / n * r i

def residue (d : I → K) (n : K) (m : I → K) : I → K :=
  fun i => n / d i * m i

omit [Fintype I] in
theorem massInverse (d : I → K) (n : K) (hd : ∀ i, d i ≠ 0) (hn : n ≠ 0) :
    Function.LeftInverse (residue d n) (mass d n) ∧
    Function.RightInverse (residue d n) (mass d n) := by
  constructor
  · intro r
    funext i
    simp only [residue, mass]
    have hi := hd i
    field_simp
  · intro m
    funext i
    simp only [residue, mass]
    have hi := hd i
    field_simp

theorem weightedBalance (d r : I → K) (n : K) (hn : n ≠ 0) :
    (∑ i, mass d n r i) = 0 ↔ (∑ i, d i * r i) = 0 := by
  have hz : n * (∑ i, mass d n r i) = ∑ i, d i * r i := by
    rw [Finset.mul_sum]
    apply Finset.sum_congr rfl
    intro i _
    unfold mass
    field_simp
  rw [← hz, mul_eq_zero]
  simp [hn]

theorem traceCoordinate (n d m : K) (deg s : I → K)
    (hn : n ≠ 0) (hd : d ≠ 0) (hm : m ≠ 0) :
    n / d * (∑ i, d * deg i / (n * m) * s i) =
    (∑ i, deg i * s i) / m := by
  rw [Finset.mul_sum, div_eq_mul_inv (∑ i, deg i * s i), Finset.sum_mul]
  apply Finset.sum_congr rfl
  intro i _
  field_simp

theorem pullTrace (m : K) (deg : I → K) (hd : ∑ i, deg i = m)
    (hm : m ≠ 0) (r : K) :
    (∑ i, deg i * r) / m = r := by
  rw [← Finset.sum_mul, hd]
  field_simp

end Masses

section Counts
/-- Bookkeeping after the unit leaves have been propagated. The proof
that a particular labelled graph satisfies these inequalities is external. -/
theorem cutBound (initial after cuts eaten other high outputs : ℕ)
    (lost : initial + eaten ≤ after + cuts)
    (remain : cuts = eaten + other)
    (rooted : high + other ≤ outputs) :
    initial + high ≤ after + outputs := by
  omega

/-- The extra index of the right adjoint never truncates an outgoing arrow. -/
theorem copyIndex (w u v i : ℤ) (atSource : 0 ≤ i ∧ i ≤ w - u) (step : v < u) :
    0 ≤ i + 1 ∧ i + 1 ≤ w - v := by
  omega

end Counts

end MixedExt
