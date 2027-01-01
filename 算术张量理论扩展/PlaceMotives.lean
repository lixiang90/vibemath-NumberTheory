import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Ring
import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.RingTheory.Nilpotent.Basic
import Mathlib.Algebra.Module.Submodule.Ker
import Mathlib.Algebra.Module.Submodule.Range
import Mathlib.Tactic.LinearCombination
import Mathlib.Data.Fintype.Card

/-!
Algebraic parts of the place reconstruction, weight filtration and place projections.
These results are independent of any analytic assertions about arithmetic cohomology.
-/

namespace PlaceMotives

section Lines
variable {I K : Type*} [Fintype I] [DecidableEq I] [Field K]

def pairing (x f : I → K) : K := ∑ i, x i * f i

/-- Tests of the reduced diagonal on the annihilator of the given vector. -/
def DiagonalLine (x : I → K) : Prop :=
  ∀ f g : I → K, pairing x f = 0 → pairing x g = 0 →
    ∑ i, x i * f i * g i = 0

def atom (i : I) (c : K) : I → K := fun k => if k = i then c else 0

def detector (x : I → K) (i j : I) : I → K :=
  fun k => atom i (x j) k - atom j (x i) k

theorem atomPair (i : I) (c : K) (f : I → K) :
    pairing (atom i c) f = c * f i := by
  simp [atom, pairing, ite_mul]

theorem detectorKills (x : I → K) (i j : I) :
    pairing x (detector x i j) = 0 := by
  simp [pairing, detector, atom, mul_sub, mul_ite, Finset.sum_sub_distrib, mul_comm]

theorem detectorFormula (x g : I → K) (i j : I) :
    ∑ k, x k * detector x i j k * g k = x i * x j * (g i - g j) := by
  simp [detector, atom, mul_sub, sub_mul, mul_ite, ite_mul, Finset.sum_sub_distrib]
  ring_nf
  simp

theorem lineCriterion (x : I → K) (hx : ∃ i, x i ≠ 0) :
    DiagonalLine x ↔
      (∃ i c, c ≠ 0 ∧ x = atom i c) ∨
      (∃ i j c, i ≠ j ∧ c ≠ 0 ∧ x = atom i c - atom j c) := by
  constructor
  · intro h
    obtain ⟨i, hi⟩ := hx
    by_cases h₂ : ∃ j, j ≠ i ∧ x j ≠ 0
    · obtain ⟨j, hji, hj⟩ := h₂
      right
      refine ⟨i, j, x i, Ne.symm hji, hi, ?_⟩
      funext k
      have he := h (detector x i j) (detector x i k)
        (detectorKills x i j) (detectorKills x i k)
      rw [detectorFormula] at he
      have hd := sub_eq_zero.mp ((mul_eq_zero.mp he).resolve_left (mul_ne_zero hi hj))
      by_cases hki : k = i
      · subst k
        simp [atom, Ne.symm hji]
      by_cases hkj : k = j
      · subst k
        simpa [detector, atom, hji, Ne.symm hji] using hd
      · simpa [detector, atom, hji, Ne.symm hki, Ne.symm hkj, hki, hkj] using hd
    · left
      refine ⟨i, x i, hi, ?_⟩
      funext k
      by_cases hki : k = i
      · subst k
        simp [atom]
      · have hz : x k = 0 := by
          by_contra hn
          exact h₂ ⟨k, hki, hn⟩
        simp [atom, hki, hz]
  · rintro (⟨i,c,_,rfl⟩ | ⟨i,j,c,_,hc,rfl⟩) f g hf hg
    · rw [atomPair] at hf
      simpa [atom, ite_mul] using congrArg (fun t => t * g i) hf
    · have hp : ∀ u : I → K, pairing (atom i c - atom j c) u =
                              c * (u i - u j) := by
        intro u
        simp [pairing, atom, sub_mul, ite_mul, Finset.sum_sub_distrib, mul_sub]
      rw [hp] at hf hg
      have hfi := sub_eq_zero.mp ((mul_eq_zero.mp hf).resolve_left hc)
      have hgi := sub_eq_zero.mp ((mul_eq_zero.mp hg).resolve_left hc)
      simp [atom, sub_mul, ite_mul, Finset.sum_sub_distrib, hfi, hgi]

end Lines

section Weight

variable {I R : Type*} [Fintype I] [Ring R]

/-- All components P i · f · P j drop the integral weight by at least d. -/
def Drops (P : I → R) (wt : I → ℤ) (f : R) (d : ℤ) :=
  ∀ i j, wt j - wt i < d → P i * f * P j = 0

theorem dropsMul {P : I → R} (hP : ∑ i, P i = 1) {wt : I → ℤ}
    {f g : R} {a b : ℤ} (hf : Drops P wt f a) (hg : Drops P wt g b) :
    Drops P wt (f * g) (a + b) := by
  intro i j h
  have he : P i * (f * g) * P j =
      ∑ k, P i * f * P k * (g * P j) := by
    rw [← Finset.sum_mul, ← Finset.mul_sum, hP]
    simp only [mul_one, mul_assoc]
  rw [he]
  refine Finset.sum_eq_zero (fun k _ => ?_)
  by_cases hk : wt k - wt i < a
  · rw [hf i k hk, zero_mul]
  · have hj : wt j - wt k < b := by omega
    rw [mul_assoc (P i * f), ← mul_assoc (P k), hg k j hj, mul_zero]

/-- A list can have different endomorphisms in every position. -/
theorem dropsList {P : I → R} (hP : ∑ i, P i = 1) {wt : I → ℤ}
    (h1 : Drops P wt 1 0) (l : List R)
    (h : ∀ f ∈ l, Drops P wt f 1) : Drops P wt l.prod (l.length : ℤ) := by
  induction l with
  | nil => simpa using h1
  | cons a l ih =>
    have ha := h a (by simp)
    have hl := ih (fun f hf => h f (by simp [hf]))
    rw [List.prod_cons, List.length_cons, Nat.cast_add, Nat.cast_one, add_comm]
    exact dropsMul hP ha hl

theorem mixedNilpotence {P : I → R} (hP : ∑ i, P i = 1) {wt : I → ℤ}
    (h1 : Drops P wt 1 0) (n : ℕ)
    (width : ∀ f : R, ∀ i j, (n : ℤ) < wt j - wt i → P i * f * P j = 0)
    (l : List R) (hlen : n < l.length) (h : ∀ f ∈ l, Drops P wt f 1) :
    l.prod = 0 := by
  have hD := dropsList hP h1 l h
  have hall : ∀ i j, P i * l.prod * P j = 0 := by
    intro i j
    by_cases hgap : (n : ℤ) < wt j - wt i
    · exact width _ i j hgap
    · exact hD i j (by omega)
  calc
    l.prod = (∑ i, P i) * l.prod * (∑ j, P j) := by rw [hP, one_mul, mul_one]
    _ = 0 := by
      rw [Finset.sum_mul, Finset.sum_mul]
      exact Finset.sum_eq_zero (fun i _ => by
        rw [Finset.mul_sum]
        exact Finset.sum_eq_zero (fun j _ => hall i j))

/-- Conjugacy of a projector and a lift whenever their discrepancy ideal is nil. -/
theorem conjugateLift (p q : R) (hp : p * p = p) (hq : q * q = q)
    (hn : IsNilpotent ((q - p) * (2 * p - 1))) :
    ∃ u : Rˣ, (u : R) * p = q * (u : R) := by
  have ha : 1 + (q - p) * (2 * p - 1) = q * p + (1 - q) * (1 - p) := by
    noncomm_ring [hp]
  refine ⟨hn.isUnit_one_add.unit, ?_⟩
  rw [IsUnit.unit_spec, ha]
  have hpp : (1-p)*p = 0 := by rw [sub_mul, one_mul, hp, sub_self]
  have hqq : q*(1-q) = 0 := by rw [mul_sub, mul_one, hq, sub_self]
  rw [add_mul, mul_assoc q p, hp, mul_assoc (1-q), hpp, mul_zero, add_zero,
    mul_add, ← mul_assoc q q, hq, ← mul_assoc q (1-q), hqq, zero_mul, add_zero]

end Weight

section PlaceSplittings
variable {K V L U : Type*} [Field K]
  [AddCommGroup V] [Module K V]
  [AddCommGroup L] [Module K L]
  [AddCommGroup U] [Module K U]

/-- At a fixed twist, t is the incoming shift and s is the outgoing shift. -/
theorem stableImage (s : V →ₗ[K] U) (t : L →ₗ[K] V)
    (hit : ∀ v, ∃ y, s (t y) = s v) (separate : ∀ y, s (t y) = 0 → t y = 0) (v : V) :
    ∃! w, w ∈ t.range ∧ v - w ∈ s.ker := by
  obtain ⟨y, hy⟩ := hit v
  refine ⟨t y, ⟨LinearMap.mem_range.mpr ⟨y,rfl⟩, ?_⟩, ?_⟩
  · rw [LinearMap.mem_ker, map_sub, hy, sub_self]
  · intro w hw
    obtain ⟨⟨x,rfl⟩, hx⟩ := hw
    rw [LinearMap.mem_ker, map_sub, sub_eq_zero] at hx
    have he := separate (x-y) (by rw [map_sub, map_sub, hy, hx, sub_self])
    rwa [map_sub, sub_eq_zero] at he

/-- A disjoint two-cut square with zero aggregate increase splits at its first vertex. -/
theorem pinCRT {A B : Type*} [AddCommGroup A] [Module K A] [AddCommGroup B] [Module K B]
    (a : V →ₗ[K] A) (b : V →ₗ[K] B) (p : A →ₗ[K] U) (q : B →ₗ[K] U)
    (complete : ∀ x y, p x = q y → ∃ v, a v = x ∧ b v = y)
    (separate : ∀ v, a v = 0 → b v = 0 → v = 0)
    (kill : ∀ v, p (a v) = 0) (v : V) :
    ∃! w, w ∈ b.ker ∧ v - w ∈ a.ker := by
  obtain ⟨w, ha, hb⟩ := complete (a v) 0 (by rw [kill, map_zero])
  refine ⟨w, ⟨LinearMap.mem_ker.mpr hb, ?_⟩, ?_⟩
  · rw [LinearMap.mem_ker, map_sub, ha, sub_self]
  · rintro z ⟨hz, hv⟩
    rw [LinearMap.mem_ker, map_sub, sub_eq_zero] at hv
    exact sub_eq_zero.mp (separate (z-w)
      (by rw [map_sub, ha, hv, sub_self])
      (by rw [map_sub, LinearMap.mem_ker.mp hz, hb, sub_self]))

end PlaceSplittings

section FiniteMotion
variable {G K : Type*} [Group G] [Fintype G] [Field K]

/-- Counting Haar measure. -/
def conv (f g : G → K) (x : G) : K := ∑ y, f y * g (y⁻¹ * x)

def reverse (w : G →* K) (f : G → K) (x : G) : K := w x⁻¹ * f x⁻¹

def moment (w : G →* K) (f : G → K) : K := ∑ x, w x * f x

theorem spliceAssoc (f g h : G → K) :
    conv (conv f g) h = conv f (conv g h) := by
  funext z
  simp only [conv, Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro y _
  refine Fintype.sum_equiv (Equiv.mulLeft y⁻¹) _ _ ?_
  intro x
  simp [mul_assoc]

omit [Fintype G] in
theorem reverseTwice (w : G →* K) (f : G → K) :
    reverse w (reverse w f) = f := by
  funext x
  simp only [reverse, inv_inv, ← mul_assoc, ← map_mul, inv_mul_cancel, map_one, one_mul]

theorem reverseSplice (w : G →* K) (f g : G → K) :
    reverse w (conv f g) = conv (reverse w g) (reverse w f) := by
  funext z
  simp only [reverse, conv, Finset.mul_sum]
  refine Fintype.sum_equiv (Equiv.mulLeft z) _ _ ?_
  intro x
  have zz : (Equiv.mulLeft z) x = z * x := rfl
  rw [zz, mul_inv_rev, mul_assoc x⁻¹ z⁻¹ z, inv_mul_cancel, mul_one, inv_inv, map_mul]
  have hw : w x⁻¹ * w x = 1 := by rw [← map_mul, inv_mul_cancel, map_one]
  linear_combination -w z⁻¹ * f x * g (x⁻¹ * z⁻¹) * hw

theorem spliceMoment (w : G →* K) (f g : G → K) :
    moment w (conv f g) = moment w f * moment w g := by
  rw [mul_comm (moment w f)]
  simp only [moment, conv, Finset.mul_sum, Finset.sum_mul]
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro y _
  refine Fintype.sum_equiv (Equiv.mulLeft y⁻¹) _ _ ?_
  intro x
  have hw : w y * w (y⁻¹*x) = w x := by rw [← map_mul, mul_inv_cancel_left]
  have zz : (Equiv.mulLeft y⁻¹) x = y⁻¹ * x := rfl
  rw [zz]
  linear_combination -f y * g (y⁻¹*x) * hw

theorem cyclicTrace (a : G → K) (central : ∀ x y, a (x*y) = a (y*x))
    (f g : G → K) :
    ∑ z, a z * conv f g z = ∑ z, a z * conv g f z := by
  have expand (u v : G → K) :
      ∑ z, a z * conv u v z = ∑ x, ∑ y, a (x*y) * u x * v y := by
    simp only [conv, Finset.mul_sum]
    rw [Finset.sum_comm]
    apply Finset.sum_congr rfl
    intro x _
    refine Fintype.sum_equiv (Equiv.mulLeft x⁻¹) _ _ ?_
    intro z
    simp [mul_assoc]
  rw [expand, expand, Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro i _
  apply Finset.sum_congr rfl
  intro j _
  rw [central]
  ring

end FiniteMotion

section Guard

/-- On a length N filtration any injective guard raising the filtration is fatal.
The terms at the successive twists need not have the same underlying group. -/
theorem guardDescent {X : ℕ → Type*} [∀ i, AddCommGroup (X i)]
    (T : ∀ i, X i →+ X (i+1)) (F : ∀ i, ℕ → Set (X i)) (N : ℕ)
    (full : ∀ i x, x ∈ F i 0)
    (ends : ∀ i r x, N ≤ r → x ∈ F i r → x = 0)
    (raises : ∀ i r x, x ∈ F i r → T i x ∈ F (i+1) (r+1))
    (inj : ∀ i, Function.Injective (T i)) : ∀ i x, x = (0 : X i) := by
  have h (s : ℕ) : ∀ i r x, N ≤ s+r → x ∈ F i r → x = 0 := by
    induction s with
    | zero =>
      intro i r x hN hx
      exact ends i r x (by omega) hx
    | succ s hs =>
      intro i r x hN hx
      apply inj i
      rw [map_zero]
      exact hs (i+1) (r+1) (T i x) (by omega) (raises i r x hx)
  intro i x
  exact h N i 0 x (by omega) (full i x)

end Guard

section Partition
variable {I B C : Type*} [Fintype B] [Fintype C]

/-- At fixed block count any competing partition that cannot cross blocks is equal. -/
theorem samePartition (b : I → B) (c : I → C)
    (hb : Function.Surjective b) (hc : Function.Surjective c)
    (hsize : Fintype.card B = Fintype.card C)
    (refines : ∀ i j, c i = c j → b i = b j) : ∀ i j, b i = b j ↔ c i = c j := by
  choose pick hs using hc
  let p : C → B := fun t => b (pick t)
  have hp (i : I) : p (c i) = b i := refines _ _ (hs (c i))
  have hsurj : Function.Surjective p := by
    intro v
    obtain ⟨i,rfl⟩ := hb v
    exact ⟨c i, hp i⟩
  have hinj : Function.Injective p :=
    (Fintype.bijective_iff_surjective_and_card p).mpr ⟨hsurj, hsize.symm⟩ |>.injective
  intro i j
  exact ⟨fun h => hinj (by rw [hp, hp, h]), refines i j⟩

end Partition

section Marked

/-- Finite reconstruction on one line after crossing the boundary of the support. -/
theorem differenceInverse {A : Type*} [AddCommGroup A] (f : ℕ → A) (N : ℕ)
    (outside : f N = 0) :
    (∑ j ∈ Finset.range N, (f j - f (j + 1))) = f 0 := by
  have h (n : ℕ) :
      (∑ j ∈ Finset.range n, (f j - f (j + 1))) = f 0 - f n := by
    induction n with
    | zero => simp
    | succ n ih => rw [Finset.sum_range_succ, ih, sub_add_sub_cancel]
  rw [h, outside, sub_zero]

/-- A product of commuting differences kills a competitor as soon as one shift
fixes it. The other factors are allowed to be arbitrary commuting operators. -/
theorem killCompetitor {R : Type*} [Ring R] (z S : R)
    (ops : List R) (fix : S * z = z) (member : 1 - S ∈ ops)
    (comm : ∀ x ∈ ops, x * S = S * x) : ops.prod * z = 0 := by
  induction ops with
  | nil => simp at member
  | cons x xs ih =>
    rw [List.prod_cons, mul_assoc]
    rcases List.mem_cons.mp member with h | h
    · have stable (L : List R) (c : ∀ y ∈ L, y * S = S * y) :
          S * (L.prod * z) = L.prod * z := by
        induction L with
        | nil => simpa using fix
        | cons y ys hy =>
          rw [List.prod_cons, mul_assoc, ← mul_assoc S y,
              ← c y (by simp), mul_assoc, hy (fun u hu => c u (by simp [hu]))]
      rw [← h, sub_mul, one_mul, stable xs (fun y hy => comm y (by simp [hy])),
          sub_self]
    · rw [ih h (fun y hy => comm y (by simp [hy])), mul_zero]

/-- Each pair records the positive weight drop and the number of directly
transmitted coordinates of that layer. -/
theorem groupBudget (layers : List (ℕ × ℕ)) (horizontal vertical : ℕ)
    (bound : ∀ p ∈ layers, 1 ≤ p.1 ∧ p.2 ≤ p.1)
    (total : (layers.map Prod.fst).sum = horizontal + vertical) :
    layers.length + (layers.map (fun p => p.2 - 1)).sum ≤ horizontal + vertical := by
  rw [← total]
  clear total
  induction layers with
  | nil => simp
  | cons x xs ih =>
    have hx := bound x (by simp)
    have h := ih (fun y hy => bound y (by simp [hy]))
    simp only [List.length_cons, List.map_cons, List.sum_cons]
    omega

/-- Degree accounting forces a connected full horizontal output to be a tree.
A vertical leg costs +1 in weight despite contributing -1 to degree minus two. -/
theorem treeBalance (edges vertices external vertical cycles drop : ℕ)
    (euler : edges + 1 = vertices + cycles)
    (degrees : drop + 2 * vertices = 2 * edges + external + 2 * vertical)
    (budget : drop + 2 ≤ external) :
    cycles = 0 ∧ vertical = 0 ∧ drop + 2 = external := by
  omega

end Marked

end PlaceMotives
