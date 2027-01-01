import Mathlib.Tactic.Ring
import Mathlib.Tactic.NoncommRing
import Mathlib.Algebra.Module.LinearMap.Basic
import Mathlib.Algebra.Module.Equiv.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Algebra.Module.BigOperators

/-!
Finite algebraic checks for the arithmetic tensor extensions.

* Last-leg elimination in the proof of the full mixed Lefschetz theorem.
* A noncommutative obstruction from the four- and five-cycle equations.
* Spectral moment identities determining the rational quaternion algebra.

These lemmas do not formalize the analytic continuation or the arithmetic inputs.
-/

namespace TensorChecks

section Elimination

variable {𝕜 : Type*} [CommRing 𝕜]
  {ι X Y Z U V W : Type*} [Fintype ι]
  [AddCommGroup X] [Module 𝕜 X] [AddCommGroup Y] [Module 𝕜 Y]
  [AddCommGroup Z] [Module 𝕜 Z] [AddCommGroup U] [Module 𝕜 U]
  [AddCommGroup V] [Module 𝕜 V] [AddCommGroup W] [Module 𝕜 W]

/-- After the middle equations in (9), the third component has this value,
without the summand coming from the top letter on the selected leg. -/
noncomputable def reduced (N : U ≃ₗ[𝕜] V)
    (F : ι → X →ₗ[𝕜] V) (G : ι → X →ₗ[𝕜] Z) (H : ι → U →ₗ[𝕜] Z)
    (x : X) : Z :=
  ∑ i, (G i x + H i (N.symm (-F i x)))

omit [Fintype ι] in
theorem middle_solve (N : U ≃ₗ[𝕜] V) (F : ι → X →ₗ[𝕜] V)
    (x : X) (w : ι → U) (h : ∀ i, N (w i) + F i x = 0) :
    w = fun i => N.symm (-F i x) := by
  funext i
  apply N.injective
  rw [N.apply_symm_apply]
  exact add_eq_zero_iff_eq_neg.mp (h i)

/-- Exact equivalence between the kernel problem for (9) and the radical
of (11). The annihilator hypothesis is (12), coming from the lower power. -/
theorem kernel_iff
    (A : X →ₗ[𝕜] W) (D : Y →ₗ[𝕜] Z) (N : U ≃ₗ[𝕜] V)
    (F : ι → X →ₗ[𝕜] V) (G : ι → X →ₗ[𝕜] Z) (H : ι → U →ₗ[𝕜] Z)
    (B : Z →ₗ[𝕜] X →ₗ[𝕜] 𝕜)
    (ann : ∀ z : Z, (∃ y : Y, D y = z) ↔ ∀ t : X, A t = 0 → B z t = 0)
    (x : X) :
    (∃ (w : ι → U) (y : Y),
      A x = 0 ∧ (∀ i, N (w i) + F i x = 0) ∧
        D y + ∑ i, (G i x + H i (w i)) = 0) ↔
    A x = 0 ∧ ∀ t, A t = 0 → B (reduced N F G H x) t = 0 := by
  constructor
  · rintro ⟨w, y, hA, hN, hD⟩
    rw [middle_solve N F x w hN] at hD
    refine ⟨hA, (ann _).mp ⟨-y, ?_⟩⟩
    rw [map_neg, add_eq_zero_iff_eq_neg.mp hD, neg_neg]
    rfl
  · rintro ⟨hA, hB⟩
    obtain ⟨y, hy⟩ := (ann _).mpr hB
    refine ⟨fun i => N.symm (-F i x), -y, hA, ?_, ?_⟩
    · intro i
      rw [N.apply_symm_apply, neg_add_cancel]
    · rw [map_neg, hy]
      exact neg_add_cancel _

/-- All line contributions are positive on the same primitive space.
When every middle equation and both outer equations vanish, so does the
entire original input. No assumption of simultaneous diagonalization. -/
theorem last_leg_injective [Nonempty ι] [LinearOrder 𝕜] [IsStrictOrderedRing 𝕜]
    (A : X →ₗ[𝕜] W) (D : Y →ₗ[𝕜] Z) (N : U ≃ₗ[𝕜] V)
    (F : ι → X →ₗ[𝕜] V) (G : ι → X →ₗ[𝕜] Z) (H : ι → U →ₗ[𝕜] Z)
    (B : Z →ₗ[𝕜] X →ₗ[𝕜] 𝕜) (inj : Function.Injective D)
    (orth : ∀ x y, A x = 0 → B (D y) x = 0)
    (pos : ∀ i x, A x = 0 → x ≠ 0 → 0 < B (G i x + H i (N.symm (-F i x))) x)
    (x : X) (w : ι → U) (y : Y) (hA : A x = 0)
    (hN : ∀ i, N (w i) + F i x = 0)
    (hD : D y + ∑ i, (G i x + H i (w i)) = 0) :
    x = 0 ∧ w = 0 ∧ y = 0 := by
  have hw := middle_solve N F x w hN
  have hx : x = 0 := by
    by_contra h
    have hp : 0 < ∑ i, B (G i x + H i (N.symm (-F i x))) x :=
      Finset.sum_pos (fun i _ => pos i x hA h) Finset.univ_nonempty
    let b : Z →ₗ[𝕜] 𝕜 :=
      { toFun := fun z => B z x
        map_add' := by intros; simp
        map_smul' := by intros; simp }
    have hzero : b (D y) = 0 := orth x y hA
    have he := congrArg b hD
    rw [hw, map_add, hzero, zero_add, map_sum, map_zero] at he
    exact (ne_of_gt hp) he
  have hw0 : w = 0 := by
    rw [hw, hx]
    funext i
    simp
  refine ⟨hx, hw0, inj ?_⟩
  simpa [hw0, hx] using hD

end Elimination

section FiveCycle

variable {R : Type*} [Ring R]

/-- With three matrices of product 1, no invertible matrix can anticommute
with all three unless 2 = 0. Used for the extra-direction obstruction. -/
theorem no_fourth_direction (A B C K : R)
    (two : (2 : R) ≠ 0) (prod : C * B * A = 1) (sq : K * K = -1)
    (a : K * A = -(A * K)) (b : K * B = -(B * K))
    (c : K * C = -(C * K)) : False := by
  have e : K = -K := calc
    K = K * (C * B * A) := by rw [prod, mul_one]
    _ = K * C * B * A := by simp only [mul_assoc]
    _ = -(C * B * A * K) := by
      rw [c, neg_mul, mul_assoc C K B, b, mul_neg, neg_neg,
        ← mul_assoc C B K, mul_assoc (C * B) K A, a, mul_neg, ← mul_assoc]
    _ = -K := by rw [prod, one_mul]
  have h : (2 : R) * K = 0 := by
    rw [two_mul]
    exact add_eq_zero_iff_eq_neg.mpr e
  have t := congrArg (fun x => x * K) h
  change 2 * K * K = 0 * K at t
  rw [mul_assoc, sq, mul_neg, mul_one, zero_mul, neg_eq_zero] at t
  exact two t

/-- For the rank-two projection slice the star triangles have unit imaginary
directions A,B,D. The edge skipping the first interior vertex is B*A.
The unnormalized five-cycle condition is exactly the last hypothesis. -/
theorem five_cycle_impossible (A B D : R)
    (two : (2 : R) ≠ 0)
    (aa : A * A = -1) (bb : B * B = -1) (dd : D * D = -1)
    (ba : B * A = -(A * B)) (db : D * B = -(B * D))
    (long : D * (B * A) = -(B * A * D))
    (five : (1 + D) * (1 + B) * (1 + A) +
            (1 - A) * (1 - B) * (1 - D) = 2) : False := by
  have ad : D * A = A * D := by
    have b : B * (D * A) = B * (A * D) := by
      rw [← mul_assoc D B A, db, neg_mul, mul_assoc B D A,
        mul_assoc B A D, neg_inj] at long
      exact long
    have b' := congrArg (fun x => B * x) b
    simpa only [← mul_assoc, bb, neg_one_mul, neg_mul, neg_inj, one_mul] using b'
  have triple : D * B * A = A * B * D := by
    rw [db, neg_mul, mul_assoc B D A, ad, ← mul_assoc B A D, ba, neg_mul, neg_neg]
  have anti : D * A + A * D = 0 := by
    have h : (1 + D) * (1 + B) * (1 + A) + (1 - A) * (1 - B) * (1 - D) =
        2 + (B * A + A * B) + (D * B + B * D) +
          (D * A + A * D) + (D * B * A - A * B * D) := by
      rw [← one_add_one_eq_two]
      noncomm_ring
    rw [h, triple, sub_self, ba, db, neg_add_cancel, neg_add_cancel,
      add_zero, add_zero, add_zero] at five
    exact add_left_cancel (show 2 + (D * A + A * D) = 2 + 0 by simpa using five)
  rw [ad, ← two_mul] at anti
  have h := congrArg (fun x => x * D * A) anti
  change 2 * (A * D) * D * A = 0 * D * A at h
  rw [mul_assoc 2 (A * D) D, mul_assoc A D D, dd, mul_neg, mul_one,
    mul_neg, neg_mul, mul_assoc, aa, mul_neg, mul_one, neg_neg,
    zero_mul, zero_mul] at h
  exact two h

end FiveCycle

section Moments

variable {R : Type*} [CommRing R]

/-- From the second through fourth power sums the product u can be
recovered rationally when nonzero, by dividing twice its cube by twice its square. -/
theorem recover_product (a b : R) :
    let h := a^2+b^2
    let t := a^3+b^3
    let w := a^4+b^4
    let u := a*b
    h^2-w = 2*u^2 ∧ t^2-h^3+3*h*u^2 = 2*u^3 := by
  dsimp
  constructor <;> ring

/-- Three entries of the imaginary Gram table and the oriented triangle
condition for the rational four-vertex model, with denominators cleared. -/
theorem rational_frame (r u : R) :
    let h := r^2-2*u
    let d := h-u
    let t := r*d
    let w := h^2-2*u^2
    h^3-t^2 = u^2*(3*h-2*u) ∧
    t^2-w*h = -(u^2*(h-2*u)) ∧
    4*d - 3*(h-2*u) = r^2 ∧
    t^3+3*t*u^2*(h-2*u)+4*d*r*u^3 = t*h^3 := by
  dsimp
  refine ⟨?_, ?_, ?_, ?_⟩ <;> ring

/-- Scalar Gram compatibility identity for the four-cycle condition. -/
theorem gram_gap (x y : R) :
    (1 - x - 2*(y-x))*(1-x+(y-x))^2 - x*(1-x-3*(y-x))^2 =
      2*(1-y)^3 - (1-3*y+2*x)^2 := by
  ring

end Moments

end TensorChecks
