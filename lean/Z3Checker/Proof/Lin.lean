/-
Copyright (c) 2026 Microsoft Corporation. All rights reserved.

Evaluation of linear forms, and soundness of the Farkas and split checks.
-/
import Z3Checker.Check

namespace Z3Checker
namespace Lin

@[simp] theorem evalC_nil (ρ : Nat → Int) : evalC ρ [] = 0 := rfl
@[simp] theorem evalC_cons (ρ : Nat → Int) (v : Nat) (c : Int) (t : List (Nat × Int)) :
    evalC ρ ((v, c) :: t) = c * ρ v + evalC ρ t := rfl

theorem evalC_mergeC (ρ : Nat → Int) (a b : List (Nat × Int)) :
    evalC ρ (mergeC a b) = evalC ρ a + evalC ρ b := by
  fun_induction mergeC a b <;> simp_all <;> grind

theorem evalC_scaleC (ρ : Nat → Int) (k : Int) (l : List (Nat × Int)) :
    evalC ρ (scaleC k l) = k * evalC ρ l := by
  unfold scaleC
  split
  · simp_all
  · induction l with
    | nil => simp
    | cons p t ih => obtain ⟨v, c⟩ := p; simp [ih]; grind

@[simp] theorem eval_add (ρ : Nat → Int) (a b : Lin) : (a.add b).eval ρ = a.eval ρ + b.eval ρ := by
  simp [add, eval, evalC_mergeC]; omega
@[simp] theorem eval_smul (ρ : Nat → Int) (k : Int) (a : Lin) : (a.smul k).eval ρ = k * a.eval ρ := by
  simp [smul, eval, evalC_scaleC]; grind
@[simp] theorem eval_neg (ρ : Nat → Int) (a : Lin) : a.neg.eval ρ = - a.eval ρ := by
  simp [neg]
@[simp] theorem eval_addConst (ρ : Nat → Int) (a : Lin) (k : Int) :
    (a.addConst k).eval ρ = a.eval ρ + k := by
  simp [addConst, eval]; omega
@[simp] theorem eval_var (ρ : Nat → Int) (v : Nat) : (var v).eval ρ = ρ v := by simp [var, eval]
@[simp] theorem eval_num (ρ : Nat → Int) (k : Int) : (num k).eval ρ = k := by simp [num, eval]
@[simp] theorem eval_sub (ρ : Nat → Int) (a b : Lin) : (a.sub b).eval ρ = a.eval ρ - b.eval ρ := by
  simp [sub]; omega

theorem eval_of_coefs_nil (ρ : Nat → Int) (a : Lin) (h : a.coefs = []) : a.eval ρ = a.const := by
  simp [eval, h]

end Lin

/-- A key node holds, its members valued somehow. -/
def KNode.holds (ρ : Nat → Int) (β : Nat → Bool) (nodeVal : Nat → Bool) (k : KNode) : Prop :=
  ∃ sub, k.evalWith ρ β nodeVal sub = true

theorem farkasGo_sound (ρ : Nat → Int) (β : Nat → Bool) (nodeVal : Nat → Bool) :
    ∀ (ps : List KNode) (cs : List Int) (acc : Lin), farkasGo ps cs acc = true →
      (∀ p ∈ ps, p.holds ρ β nodeVal) → acc.eval ρ ≤ 0 → False := by
  intro ps
  induction ps with
  | nil =>
    intro cs acc h _ hacc
    match cs, h with
    | [], h =>
      simp [farkasGo] at h
      rw [Lin.eval_of_coefs_nil ρ acc h.1] at hacc
      omega
  | cons p ps ih =>
    intro cs acc h hps hacc
    match cs, h with
    | c :: cs, h =>
      obtain ⟨sub, hp⟩ := hps p (by simp)
      have hrest : ∀ q ∈ ps, q.holds ρ β nodeVal := fun q hq => hps q (by simp [hq])
      cases p with
      | const v =>
        simp only [farkasGo] at h
        by_cases hc : c != 0
        · simp [hc] at h; simp [KNode.evalWith, h] at hp
        · simp [hc] at h; exact ih cs acc h hrest hacc
      | le t =>
        simp only [farkasGo] at h
        by_cases hc : c < 0
        · simp [hc] at h
        · simp [hc] at h
          apply ih cs _ h hrest
          simp [KNode.evalWith] at hp
          have : c * t.eval ρ ≤ 0 := Int.mul_nonpos_of_nonneg_of_nonpos (by omega) hp
          simp; omega
      | eq t pos =>
        cases pos with
        | false => simp [farkasGo] at h
        | true =>
          simp only [farkasGo] at h
          apply ih cs _ h hrest
          simp [KNode.evalWith] at hp
          simp [hp]; exact hacc
      | b _ _ | atom _ _ | and _ | or _ => simp [farkasGo] at h

theorem farkasOk_sound (ρ : Nat → Int) (β : Nat → Bool) (nodeVal : Nat → Bool)
    (ps : List KNode) (cs : Array Int) (h : farkasOk ps cs = true)
    (hps : ∀ p ∈ ps, p.holds ρ β nodeVal) : False :=
  farkasGo_sound ρ β nodeVal ps cs.toList (Lin.num 0) h hps (by simp)

theorem splitOk_sound (ρ : Nat → Int) (β : Nat → Bool) (nodeVal : Nat → Bool)
    (ps : List KNode) (below above : Array Int) (h : splitOk ps below above = true)
    (hps : ∀ p ∈ ps, p.holds ρ β nodeVal) : False := by
  unfold splitOk at h
  dsimp only at h
  split at h
  · simp at h
  · rename_i i _
    split at h
    · simp at h
    · split at h
      · rename_i t hti
        simp only [Bool.and_eq_true] at h
        have hmem : KNode.eq t false ∈ ps := List.mem_of_getElem? hti
        obtain ⟨sub, ht⟩ := hps _ hmem
        simp [KNode.evalWith] at ht
        have hset : ∀ x, x.holds ρ β nodeVal → ∀ q ∈ ps.set i x, q.holds ρ β nodeVal := by
          intro x hx q hq
          rcases List.mem_or_eq_of_mem_set hq with hq | hq
          · exact hps q hq
          · rw [hq]; exact hx
        by_cases hlt : t.eval ρ < 0
        · apply farkasOk_sound ρ β nodeVal _ below h.1
          apply hset
          exact ⟨fun _ => false, by simp [KNode.evalWith]; omega⟩
        · apply farkasOk_sound ρ β nodeVal _ above h.2
          apply hset
          exact ⟨fun _ => false, by simp [KNode.evalWith]; omega⟩
      · simp at h

end Z3Checker
