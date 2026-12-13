import PeriodJoin
import Mathlib.Analysis.SpecialFunctions.Gamma.Beta

/-!
Conditional independence of the four families. The Euler beta input includes
the endpoint j = N-1, obtained separately by the reflection formula.
-/

noncomputable section
namespace GammaBasis
open OAI.NumberTheory.Transcendence.MixedTate Complex

theorem gamma_of_beta (A : Type) [Field A] [Algebra A ℂ]
    {N : ℕ} (hn : 0 < N) {s : ℂ} (hs : 0 < s.re) (he : (N : ℂ) * s = 1)
    (hb : ∀ j : ℕ, 0 < j → j < N → IsAlgebraic A (betaIntegral s (j * s)))
    (k : ℕ) (hk : 0 < k) (hle : k ≤ N) :
    IsAlgebraic A (Gamma (k * s)) := by
  have hp (j : ℕ) (hj : 0 < j) : 0 < ((j : ℂ) * s).re := by
    rw [mul_re, natCast_re, natCast_im, zero_mul, sub_zero]
    exact mul_pos (by exact_mod_cast hj) hs
  have ratio (j : ℕ) (hj : 0 < j) (hjN : j ≤ N) :
      IsAlgebraic A (Gamma s ^ j / Gamma (j * s)) := by
    induction j with
    | zero => omega
    | succ j ih =>
      by_cases hz : j = 0
      · subst j
        simpa [div_self (Gamma_ne_zero_of_re_pos hs)] using
          (isAlgebraic_one (R := A) (A := ℂ))
      have hpos : 0 < j := by omega
      have ht := (ih hpos (by omega)).mul (hb j hpos (by omega))
      rw [betaIntegral_eq_Gamma_mul_div _ _ hs (hp j hpos),
          div_mul_div_comm, ← mul_assoc, mul_comm (Gamma (j * s)) (Gamma (s + j * s)),
          mul_div_mul_right _ _ (Gamma_ne_zero_of_re_pos (hp j hpos))] at ht
      rw [pow_succ, Nat.cast_succ, add_mul, one_mul, add_comm ((j : ℂ) * s)]
      exact ht
  have hN := ratio N hn le_rfl
  rw [he, Gamma_one, div_one] at hN
  have hg : IsAlgebraic A (Gamma s) := IsAlgebraic.of_pow hn hN
  apply mem_algebraicClosure_iff.mp
  have div := (algebraicClosure A ℂ).div_mem
    (mem_algebraicClosure_iff.mpr (hg.pow k))
    (mem_algebraicClosure_iff.mpr (ratio k hk hle))
  rw [div_div_cancel₀ (pow_ne_zero k (Gamma_ne_zero_of_re_pos hs))] at div
  exact div

def block {ι : Type} (d a : ι → ℕ) : Option ι → ℂ :=
  fun i => i.elim (Real.pi : ℂ) (fun j => Gamma ((a j : ℂ) * (1 / (d j : ℂ))))

def logs (p : Nat.Primes) : ℂ := Real.log (p.val : ℝ)

theorem four_rows {ι R A F : Type} [Field R] [Field A] [Field F]
    [Algebra R ℂ] [Algebra R A] [Algebra A ℂ] [IsScalarTower R A ℂ]
    [Algebra R F] [Algebra F ℂ] [IsScalarTower R F ℂ]
    [Algebra A F] [IsScalarTower A F ℂ]
    (d a : ι → ℕ) (ha : ∀ i, 0 < a i) (hd : ∀ i, a i < d i)
    (hc : AlgebraicIndependent R (block d a))
    (hp : IsAlgebraic A (Real.pi : ℂ))
    (hb : ∀ i, ∀ j : ℕ, 0 < j → j < d i →
      IsAlgebraic A (betaIntegral (1 / (d i : ℂ)) (j * (1 / (d i : ℂ)))))
    (hl : AlgebraicIndependent A logs)
    (hf : ∀ p, IsAlgebraic F (logs p))
    (hL : AlgebraicIndependent F DLIndex.val) :
    AlgebraicIndependent R (Sum.elim PeriodJoin.values (Sum.elim logs (block d a))) := by
  have hcm : ∀ i, IsAlgebraic A (block d a i) := by
    rintro (_|i)
    · exact hp
    have hn : 0 < d i := lt_trans (ha i) (hd i)
    have hn' : 0 < (d i : ℝ) := by exact_mod_cast hn
    have hs : 0 < (1 / (d i : ℂ)).re := by
      rw [one_div, inv_re, natCast_re]
      exact div_pos hn' (normSq_pos.mpr (by exact_mod_cast hn.ne'))
    have hne : (d i : ℂ) ≠ 0 := by exact_mod_cast hn.ne'
    exact gamma_of_beta A hn hs (by rw [one_div, mul_inv_cancel₀ hne])
      (hb i) (a i) (ha i) (hd i).le
  have hl' : AlgebraicIndependent ((algebraicClosure A ℂ).restrictScalars R) logs :=
    hl.algebraicClosure
  have hbase : AlgebraicIndependent R (Sum.elim logs (block d a)) := by
    refine hc.sumElim_of_tower ?_ hl'
    rintro _ ⟨i, rfl⟩
    exact ⟨⟨_, mem_algebraicClosure_iff.mpr (hcm i)⟩, rfl⟩
  apply PeriodJoin.joint hL hbase
  rintro (p|i)
  · exact hf p
  · exact (hcm i).extendScalars (algebraMap A F).injective

#print axioms GammaBasis.gamma_of_beta
#print axioms GammaBasis.four_rows

end GammaBasis
end
