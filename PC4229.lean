import Mathlib.Analysis.Complex.Basic
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring
import Mathlib.Tactic.LinearCombination

/-! Finite estimates for the phase records and the two-dimensional rotation. -/
open scoped BigOperators ComplexConjugate
open Finset

namespace PhaseRecords

variable {ι : Type*} [Fintype ι]

theorem schur_bound (a : ι → ℝ) (g : ι → ι → ℝ) (δ : ℝ)
    (hg : ∀ i j, 0 ≤ g i j) (hs : ∀ i j, g i j = g j i)
    (hr : ∀ i, ∑ j, g i j ≤ δ) :
    ∑ i, ∑ j, a i * g i j * a j ≤ δ * ∑ i, (a i)^2 := by
  have h : ∑ i, ∑ j, g i j * (a i)^2 ≤ δ * ∑ i, (a i)^2 := by
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i _
    rw [← Finset.sum_mul]
    exact mul_le_mul_of_nonneg_right (hr i) (sq_nonneg _)
  have h' : ∑ i, ∑ j, g i j * (a j)^2 ≤ δ * ∑ i, (a i)^2 := by
    rw [Finset.sum_comm]
    refine le_trans (le_of_eq ?_) h
    exact Finset.sum_congr rfl fun i _ => Finset.sum_congr rfl fun j _ => by rw [hs j i]
  have hmain : 2 * (∑ i, ∑ j, a i * g i j * a j) ≤
      (∑ i, ∑ j, g i j * (a i)^2) + (∑ i, ∑ j, g i j * (a j)^2) := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_le_sum
    intro i _
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_le_sum
    intro j _
    nlinarith [mul_nonneg (hg i j) (sq_nonneg (a i - a j))]
  linarith

/-- Apply this to the difference of the Gram matrix and the identity. -/
theorem gram_error (x : ι → ℂ) (G : ι → ι → ℂ) (δ : ℝ)
    (hs : ∀ i j, ‖G i j‖ = ‖G j i‖) (hr : ∀ i, ∑ j, ‖G i j‖ ≤ δ) :
    ‖∑ i, ∑ j, conj (x i) * G i j * x j‖ ≤ δ * ∑ i, ‖x i‖^2 := by
  refine (norm_sum_le _ _).trans ?_
  refine le_trans (Finset.sum_le_sum fun i _ => norm_sum_le _ _) ?_
  simpa only [norm_mul, Complex.norm_conj] using
    schur_bound (fun i => ‖x i‖) (fun i j => ‖G i j‖) δ
      (fun _ _ => norm_nonneg _) hs hr

/-- A two-level unitary with columns (a,b) and (-conj b,conj a). -/
def spin (a b : ℂ) (v : ℂ × ℂ) : ℂ × ℂ :=
  (a * v.1 - conj b * v.2, b * v.1 + conj a * v.2)

def z (v : ℂ × ℂ) : ℂ × ℂ := (v.1, -v.2)

def axis (a b : ℂ) (v : ℂ × ℂ) : ℂ × ℂ :=
  spin a b (z (spin (conj a) (-b) v))

theorem extract (a b : ℂ) (v : ℂ × ℂ) (h : a * conj a + b * conj b = 1) :
    axis a b v + z (axis a b (z v)) =
      (2 * (1 - 2 * (b * conj b))) • z v := by
  have ha : a * conj a = 1 - b * conj b := by linear_combination h
  simp only [starRingEnd_apply] at ha
  apply Prod.ext <;> simp only [axis, spin, z, map_neg, starRingEnd_apply, star_star,
    Prod.fst_add, Prod.snd_add, Prod.smul_fst, Prod.smul_snd, smul_eq_mul]
  · linear_combination (2 * v.1) * ha
  · linear_combination (-2 * v.2) * ha

theorem mixed_bound (a b : ι → ℝ) (g : ι → ι → ℝ) (δ : ℝ)
    (hg : ∀ i j, 0 ≤ g i j) (hc : ∀ j, ∑ i, g i j ≤ δ)
    (hr : ∀ i, ∑ j, g i j ≤ δ) :
    2 * (∑ i, ∑ j, a i * g i j * b j) ≤ δ * (∑ i, (a i)^2) + δ * (∑ j, (b j)^2) := by
  have h : ∑ i, ∑ j, g i j * (a i)^2 ≤ δ * ∑ i, (a i)^2 := by
    rw [Finset.mul_sum]
    apply Finset.sum_le_sum
    intro i _
    rw [← Finset.sum_mul]
    exact mul_le_mul_of_nonneg_right (hr i) (sq_nonneg _)
  have h' : ∑ i, ∑ j, g i j * (b j)^2 ≤ δ * ∑ j, (b j)^2 := by
    rw [Finset.sum_comm, Finset.mul_sum]
    apply Finset.sum_le_sum
    intro j _
    rw [← Finset.sum_mul]
    exact mul_le_mul_of_nonneg_right (hc j) (sq_nonneg _)
  have hmain : 2 * (∑ i, ∑ j, a i * g i j * b j) ≤
      (∑ i, ∑ j, g i j * (a i)^2) + (∑ i, ∑ j, g i j * (b j)^2) := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_le_sum
    intro i _
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    apply Finset.sum_le_sum
    intro j _
    nlinarith [mul_nonneg (hg i j) (sq_nonneg (a i - b j))]
  linarith


/-- Control of compressed insertions between arbitrary unit vectors. -/
theorem two_sided (x y : ι → ℂ) (G : ι → ι → ℂ) (δ : ℝ)
    (hx : ∑ i, ‖x i‖^2 = 1) (hy : ∑ i, ‖y i‖^2 = 1)
    (hr : ∀ i, ∑ j, ‖G i j‖ ≤ δ) (hc : ∀ j, ∑ i, ‖G i j‖ ≤ δ) :
    ‖∑ i, ∑ j, conj (x i) * G i j * y j‖ ≤ δ := by
  have h := mixed_bound (fun i => ‖x i‖) (fun j => ‖y j‖)
    (fun i j => ‖G i j‖) δ (fun _ _ => norm_nonneg _) hc hr
  rw [hx, hy] at h
  refine (norm_sum_le _ _).trans ?_
  refine le_trans (Finset.sum_le_sum fun i _ => norm_sum_le _ _) ?_
  simp only [norm_mul, Complex.norm_conj]
  linarith

#print axioms mixed_bound
#print axioms two_sided
#print axioms schur_bound
#print axioms gram_error
#print axioms extract
end PhaseRecords
