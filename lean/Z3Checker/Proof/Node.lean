/-
Copyright (c) 2026 Microsoft Corporation. All rights reserved.

The forward pass is right: every node's key evaluates to the node's truth value, and its
linear form to its integer value.
-/
import Z3Checker.Proof.Flatten

namespace Z3Checker

-- the per-node cases share one simp set
set_option linter.unusedSimpArgs false

theorem internAll_builds {tab : Tab} (hg : tab.Good) :
    ∀ (ks : List KNode), (∀ k ∈ ks, k.members = []) →
      let r := internAll tab ks
      r.2.Good ∧ tab.Le r.2 ∧ (∀ i ∈ r.1, i < r.2.nodes.size) ∧
        ∀ (ρ : Nat → Int) (β nv : Nat → Bool),
          r.1.map (keyEval r.2.nodes ρ β nv) = ks.map (fun k => k.evalWith ρ β nv (fun _ => false)) := by
  intro ks
  induction ks generalizing tab with
  | nil => intro _; exact ⟨hg, Tab.Le.refl _, by simp [internAll], fun _ _ _ => rfl⟩
  | cons k ks ih =>
    intro hm
    have hk : k.members = [] := hm k (by simp)
    obtain ⟨g1, le1, lt1, ev1⟩ := intern_spec hg k (by simp [hk])
    obtain ⟨g2, le2, lt2, ev2⟩ := ih g1 (fun k' hk' => hm k' (by simp [hk']))
    simp only [internAll]
    refine ⟨g2, le1.trans le2, ?_, fun ρ β nv => ?_⟩
    · intro i hi
      simp at hi
      rcases hi with hi | hi
      · subst hi; exact Nat.lt_of_lt_of_le lt1 le2.size
      · exact lt2 i hi
    · simp only [List.map_cons, ev2 ρ β nv]
      rw [le2.keyEval ρ β nv lt1, ev1]
      congr 1
      exact KNode.evalWith_congr ρ β nv k _ _ (by simp [hk])

theorem mapM_eval {α : Type} (f : α → Option Lin) (ρ : Nat → Int) (I : α → Int)
    (hf : ∀ a l, f a = some l → l.eval ρ = I a) :
    ∀ (xs : List α) (ls : List Lin), xs.mapM f = some ls → ls.map (Lin.eval ρ) = xs.map I := by
  intro xs
  induction xs with
  | nil => intro ls h; simp at h; subst h; rfl
  | cons x xs ih =>
    intro ls h
    rw [List.mapM_cons] at h
    cases hx : f x with
    | none => simp [hx] at h
    | some l =>
      cases hxs : xs.mapM f with
      | none => simp [hx, hxs] at h
      | some ls' =>
        simp [hx, hxs] at h
        subst h
        simp [hf x l hx, ih ls' hxs]

theorem eval_foldl_add (ρ : Nat → Int) :
    ∀ (ls : List Lin) (acc : Lin), (ls.foldl Lin.add acc).eval ρ = acc.eval ρ + (ls.map (Lin.eval ρ)).foldr (· + ·) 0 := by
  intro ls
  induction ls with
  | nil => intro acc; simp
  | cons l ls ih => intro acc; simp [ih]; omega

theorem eval_foldl_sub (ρ : Nat → Int) :
    ∀ (ls : List Lin) (acc : Lin), (ls.foldl Lin.sub acc).eval ρ = (ls.map (Lin.eval ρ)).foldl (· - ·) (acc.eval ρ) := by
  intro ls
  induction ls with
  | nil => intro acc; simp
  | cons l ls ih => intro acc; simp [ih]

/-- All pairs, in order: `P x y` for every `x` before `y`. -/
def pw {α : Type} (P : α → α → Bool) : List α → Bool
  | [] => true
  | x :: xs => xs.all (P x) && pw P xs

theorem zipIdx_all_drop {α : Type} (P : α → α → Bool) (L : List α) :
    ∀ (l : List α) (k : Nat), L.drop k = l →
      ((l.zipIdx k).all fun (x, i) => (L.drop (i + 1)).all (P x)) = pw P l := by
  intro l
  induction l with
  | nil => intro k _; rfl
  | cons x xs ih =>
    intro k hk
    have : L.drop (k + 1) = xs := by
      rw [← List.drop_drop, hk]; rfl
    simp only [List.zipIdx_cons, List.all_cons, pw, this, ih (k + 1) this]

theorem pw_map {α β : Type} (f : α → β) (P : β → β → Bool) :
    ∀ (l : List α), pw P (l.map f) = pw (fun x y => P (f x) (f y)) l := by
  intro l
  induction l with
  | nil => rfl
  | cons x xs ih => simp [pw, ih, List.all_map]; rfl

theorem pw_congr {α : Type} (P Q : α → α → Bool) (h : ∀ x y, P x y = Q x y) :
    ∀ (l : List α), pw P l = pw Q l := by
  have : P = Q := by funext x y; exact h x y
  subst this; intro _; rfl

theorem distinct_pairs (ρ : Nat → Int) (β nv s : Nat → Bool) (ls : List Lin) :
    ((ls.zipIdx.flatMap fun (x, i) => (ls.drop (i + 1)).map fun y => normEq (x.sub y) false).map
        (fun k => k.evalWith ρ β nv s)).all id =
      ((ls.map (Lin.eval ρ)).zipIdx.all fun (x, i) => ((ls.map (Lin.eval ρ)).drop (i + 1)).all fun y => x != y) := by
  rw [zipIdx_all_drop (fun x y => x != y) _ _ 0 (by simp), pw_map]
  rw [List.all_map, List.all_flatMap]
  have := zipIdx_all_drop (fun x y => (normEq (x.sub y) false).evalWith ρ β nv s) ls ls 0 (by simp)
  simp only [List.all_map, Function.comp_def, id] at this ⊢
  rw [this]
  apply pw_congr
  intro x y
  rw [normEq_eval]
  simp
  by_cases h : x.eval ρ = y.eval ρ
  · simp [h]
  · have h' : ¬ (x.eval ρ - y.eval ρ = 0) := by omega
    simp [h, h']

/-- The infos of the nodes so far are right in table `tab`: keys evaluate to the nodes' truth
values (atoms read the nodes' own values), linear forms to their integer values. -/
structure InfoOk (g : Array Node) (tab : Tab) (infos : Array Info) : Prop where
  key_lt : ∀ a (h : a < infos.size), infos[a].key < tab.nodes.size
  key_eval : ∀ a (h : a < infos.size) (ρ : Nat → Int) (β : Nat → Bool),
    keyEval tab.nodes ρ β (holds g ρ β) infos[a].key = holds g ρ β a
  lin_eval : ∀ a (h : a < infos.size) l, infos[a].lin = some l →
    ∀ (ρ : Nat → Int) (β : Nat → Bool), l.eval ρ = (value g ρ β a).1

/-- Keys 0 and 1 are the constants. -/
def HasConsts (tab : Tab) : Prop :=
  tab.nodes[0]? = some (.const false) ∧ tab.nodes[1]? = some (.const true)

theorem HasConsts.mono {t t' : Tab} (h : HasConsts t) (le : t.Le t') : HasConsts t' := by
  have h0 : 0 < t.nodes.size := (Array.getElem?_eq_some_iff.mp h.1).1
  have h1 : 1 < t.nodes.size := (Array.getElem?_eq_some_iff.mp h.2).1
  exact ⟨by rw [le.nodes 0 h0, h.1], by rw [le.nodes 1 h1, h.2]⟩

theorem InfoOk.mono {g : Array Node} {t t' : Tab} {infos : Array Info} (h : InfoOk g t infos)
    (le : t.Le t') : InfoOk g t' infos where
  key_lt a ha := Nat.lt_of_lt_of_le (h.key_lt a ha) le.size
  key_eval a ha ρ β := by rw [le.keyEval ρ β _ (h.key_lt a ha)]; exact h.key_eval a ha ρ β
  lin_eval := h.lin_eval

theorem InfoOk.push {g : Array Node} {t : Tab} {infos : Array Info} (h : InfoOk g t infos)
    (i : Info) (hlt : i.key < t.nodes.size)
    (hev : ∀ (ρ : Nat → Int) (β : Nat → Bool), keyEval t.nodes ρ β (holds g ρ β) i.key = holds g ρ β infos.size)
    (hlin : ∀ l, i.lin = some l → ∀ (ρ : Nat → Int) (β : Nat → Bool), l.eval ρ = (value g ρ β infos.size).1) :
    InfoOk g t (infos.push i) where
  key_lt a ha := by
    simp only [Array.size_push] at ha
    by_cases hlt' : a < infos.size
    · rw [Array.getElem_push_lt hlt']; exact h.key_lt a hlt'
    · have : a = infos.size := by omega
      subst this; rw [Array.getElem_push_eq]; exact hlt
  key_eval a ha ρ β := by
    simp only [Array.size_push] at ha
    by_cases hlt' : a < infos.size
    · rw [Array.getElem_push_lt hlt']; exact h.key_eval a hlt' ρ β
    · have : a = infos.size := by omega
      subst this; rw [Array.getElem_push_eq]; exact hev ρ β
  lin_eval a ha l hl ρ β := by
    simp only [Array.size_push] at ha
    by_cases hlt' : a < infos.size
    · rw [Array.getElem_push_lt hlt'] at hl; exact h.lin_eval a hlt' l hl ρ β
    · have : a = infos.size := by omega
      subst this; rw [Array.getElem_push_eq] at hl; exact hlin l hl ρ β

/-- A formula node whose key `r` builds denotes the node. -/
theorem finish_formula {g : Array Node} {tab : Tab} {infos : Array Info} {r : Nat × Tab} {f}
    (hi : InfoOk g tab infos) (hb : Builds tab r f)
    (hf : ∀ (ρ : Nat → Int) (β : Nat → Bool), f ρ β (holds g ρ β) = holds g ρ β infos.size) :
    r.2.Good ∧ tab.Le r.2 ∧ InfoOk g r.2 (infos.push { lin := none, key := r.1 }) :=
  ⟨hb.1, hb.2.1, (hi.mono hb.2.1).push _ hb.2.2.1
    (fun ρ β => (hb.2.2.2 ρ β _).trans (hf ρ β)) (fun _ h => by simp at h)⟩

/-- An integer node: its key is the atom of the node. -/
theorem finish_arith {g : Array Node} {tab : Tab} {infos : Array Info} (hg : tab.Good)
    (hi : InfoOk g tab infos) (lin : Option Lin)
    (hlin : ∀ l, lin = some l → ∀ (ρ : Nat → Int) (β : Nat → Bool), l.eval ρ = (value g ρ β infos.size).1) :
    let r := tab.intern (.atom infos.size true)
    r.2.Good ∧ tab.Le r.2 ∧ InfoOk g r.2 (infos.push { lin := lin, key := r.1 }) := by
  obtain ⟨g', le, lt, ev⟩ := intern_spec hg (.atom infos.size true) (by simp [KNode.members])
  exact ⟨g', le, (hi.mono le).push _ lt (fun ρ β => by rw [ev]; simp [KNode.evalWith]) hlin⟩

theorem builds_same {tab : Tab} (hg : tab.Good) {i : Nat} (hi : i < tab.nodes.size) :
    Builds tab (i, tab) (fun ρ β nv => keyEval tab.nodes ρ β nv i) :=
  ⟨hg, Tab.Le.refl _, hi, fun _ _ _ => rfl⟩

theorem nodeInfo_spec {g : Array Node} {tab : Tab} {infos : Array Info} {node : Node}
    (hg : tab.Good) (hc : HasConsts tab) (hi : InfoOk g tab infos) (hgn : g[infos.size]? = some node) :
    let r := nodeInfo infos infos.size node tab
    r.2.Good ∧ tab.Le r.2 ∧ InfoOk g r.2 (infos.push r.1) := by
  -- the children, as `value` reads them
  have h0 : 0 < tab.nodes.size := (Array.getElem?_eq_some_iff.mp hc.1).1
  have hkey_lt : ∀ a, (if a < infos.size then (infos[a]?.map (·.key)).getD 0 else 0) < tab.nodes.size := by
    intro a; split
    · rename_i ha; simp [Array.getElem?_eq_getElem ha, hi.key_lt a ha]
    · exact h0
  have hkey_ev : ∀ a (ρ : Nat → Int) (β : Nat → Bool),
      keyEval tab.nodes ρ β (holds g ρ β) (if a < infos.size then (infos[a]?.map (·.key)).getD 0 else 0) =
        (if a < infos.size then value g ρ β a else (0, false)).2 := by
    intro a ρ β; split
    · rename_i ha; simp [Array.getElem?_eq_getElem ha]; exact hi.key_eval a ha ρ β
    · rw [keyEval_of_get _ ρ β _ hc.1 (by simp [KNode.members])]; rfl
  have hneg_ev : ∀ a (ρ : Nat → Int) (β : Nat → Bool),
      keyEval tab.nodes ρ β (holds g ρ β) (tab.negOf (if a < infos.size then (infos[a]?.map (·.key)).getD 0 else 0)) =
        !(if a < infos.size then value g ρ β a else (0, false)).2 := by
    intro a ρ β; rw [hg.neg_eval ρ β _ _ (hkey_lt a), hkey_ev]
  have hlin : ∀ a l, (if a < infos.size then (infos[a]?.bind (·.lin)) else some (Lin.num 0)) = some l →
      ∀ (ρ : Nat → Int) (β : Nat → Bool), l.eval ρ = (if a < infos.size then value g ρ β a else (0, false)).1 := by
    intro a l h ρ β; split at h
    · rename_i ha; simp [Array.getElem?_eq_getElem ha] at h; simp [ha]; exact hi.lin_eval a ha l h ρ β
    · rename_i ha; simp at h; subst h; simp [ha]
  have hholds : ∀ (ρ : Nat → Int) (β : Nat → Bool), holds g ρ β infos.size = (value g ρ β infos.size).2 :=
    fun _ _ => rfl
  have h1 : 1 < tab.nodes.size := (Array.getElem?_eq_some_iff.mp hc.2).1
  cases node with
  | iv =>
    apply finish_arith hg hi
    intro l hl ρ β; simp at hl; subst hl; rw [value]; simp [hgn]
  | num k =>
    apply finish_arith hg hi
    intro l hl ρ β; simp at hl; subst hl; rw [value]; simp [hgn]
  | add xs =>
    apply finish_arith hg hi
    intro l hl ρ β
    simp only [Option.map_eq_some_iff] at hl
    obtain ⟨ls, hls, rfl⟩ := hl
    rw [eval_foldl_add, mapM_eval _ ρ _ (fun a l h => hlin a l h ρ β) _ ls hls, value]
    simp [hgn]
  | sub xs =>
    apply finish_arith hg hi
    intro l hl ρ β
    simp only [Option.bind_eq_some_iff] at hl
    obtain ⟨ls, hls, hl⟩ := hl
    have hm := mapM_eval _ ρ _ (fun a l h => hlin a l h ρ β) _ ls hls
    cases ls with
    | nil => simp at hl
    | cons l0 rest =>
      simp at hl; subst hl
      rw [eval_foldl_sub, value]
      simp only [hgn]
      rw [← hm]
      simp
  | neg a =>
    apply finish_arith hg hi
    intro l hl ρ β
    simp only [Option.map_eq_some_iff] at hl
    obtain ⟨l', hl', rfl⟩ := hl
    rw [Lin.eval_neg, hlin a l' hl' ρ β]; conv => rhs; rw [value]
    simp [hgn]
  | mul k a =>
    apply finish_arith hg hi
    intro l hl ρ β
    simp only [Option.map_eq_some_iff] at hl
    obtain ⟨l', hl', rfl⟩ := hl
    rw [Lin.eval_smul, hlin a l' hl' ρ β]; conv => rhs; rw [value]
    simp [hgn]
  | bv =>
    apply finish_formula hi (intern_builds hg _ (by simp [KNode.members]))
    intro ρ β; rw [hholds, value]; simp [hgn, KNode.evalWith]
  | tt =>
    apply finish_formula hi (builds_same hg h1)
    intro ρ β; rw [hholds, value, keyEval_of_get _ ρ β _ hc.2 (by simp [KNode.members])]; simp [hgn, KNode.evalWith]
  | ff =>
    apply finish_formula hi (builds_same hg h0)
    intro ρ β; rw [hholds, value, keyEval_of_get _ ρ β _ hc.1 (by simp [KNode.members])]; simp [hgn, KNode.evalWith]
  | not a =>
    apply finish_formula hi (builds_same hg (hg.neg_lt _ (hkey_lt a)))
    intro ρ β; rw [hneg_ev, hholds]; conv => rhs; rw [value]
    simp [hgn]
  | and xs =>
    apply finish_formula hi (flatten_builds hg true _ (by simp; intro a _; exact hkey_lt a))
    intro ρ β; rw [hholds, value]; simp [hgn, comb, List.all_map, Function.comp_def, hkey_ev]
  | or xs =>
    apply finish_formula hi (flatten_builds hg false _ (by simp; intro a _; exact hkey_lt a))
    intro ρ β; rw [hholds, value]; simp [hgn, comb, List.any_map, Function.comp_def, hkey_ev]
  | imp a b =>
    apply finish_formula hi (flatten_builds hg false _ (by
      simp; exact ⟨hg.neg_lt _ (hkey_lt a), hkey_lt b⟩))
    intro ρ β; rw [hholds, value]; simp [hgn, comb, hkey_ev, hneg_ev]
  | iff a b =>
    apply finish_formula hi (andOfOrs_builds hg _ _ _ _
      ⟨hg.neg_lt _ (hkey_lt a), hkey_lt b, hkey_lt a, hg.neg_lt _ (hkey_lt b)⟩)
    intro ρ β; rw [hholds, value]; simp only [hgn, hkey_ev, hneg_ev]
    cases (if a < infos.size then value g ρ β a else (0, false)).2 <;>
      cases (if b < infos.size then value g ρ β b else (0, false)).2 <;> rfl
  | xor a b =>
    apply finish_formula hi (andOfOrs_builds hg _ _ _ _
      ⟨hkey_lt a, hkey_lt b, hg.neg_lt _ (hkey_lt a), hg.neg_lt _ (hkey_lt b)⟩)
    intro ρ β; rw [hholds, value]; simp only [hgn, hkey_ev, hneg_ev]
    cases (if a < infos.size then value g ρ β a else (0, false)).2 <;>
      cases (if b < infos.size then value g ρ β b else (0, false)).2 <;> rfl
  | ite c a b =>
    apply finish_formula hi (andOfOrs_builds hg _ _ _ _
      ⟨hg.neg_lt _ (hkey_lt c), hkey_lt a, hkey_lt c, hkey_lt b⟩)
    intro ρ β; rw [hholds, value]; simp only [hgn, hkey_ev, hneg_ev]
    cases (if c < infos.size then value g ρ β c else (0, false)).2 <;> simp
  | le a b =>
    simp only [nodeInfo]
    split
    · rename_i la lb hla hlb
      apply finish_formula hi (intern_builds hg _ (by simp))
      intro ρ β
      rw [normLe_eval, hholds]
      conv => rhs; rw [value]
      simp only [hgn, Lin.eval_sub, Lin.eval_addConst, Lin.eval_neg, hlin a la hla ρ β, hlin b lb hlb ρ β]
      simp only [beq_true, beq_false, decide_eq_decide, Bool.not_eq_eq_eq_not, Bool.not_true, decide_eq_false_iff_not]
      omega
    · apply finish_formula hi (intern_builds hg _ (by simp [KNode.members]))
      intro ρ β; simp [KNode.evalWith]
  | lt a b =>
    simp only [nodeInfo]
    split
    · rename_i la lb hla hlb
      apply finish_formula hi (intern_builds hg _ (by simp))
      intro ρ β
      rw [normLe_eval, hholds]
      conv => rhs; rw [value]
      simp only [hgn, Lin.eval_sub, Lin.eval_addConst, Lin.eval_neg, hlin a la hla ρ β, hlin b lb hlb ρ β]
      simp only [beq_true, beq_false, decide_eq_decide, Bool.not_eq_eq_eq_not, Bool.not_true, decide_eq_false_iff_not]
      omega
    · apply finish_formula hi (intern_builds hg _ (by simp [KNode.members]))
      intro ρ β; simp [KNode.evalWith]
  | ge a b =>
    simp only [nodeInfo]
    split
    · rename_i la lb hla hlb
      apply finish_formula hi (intern_builds hg _ (by simp))
      intro ρ β
      rw [normLe_eval, hholds]
      conv => rhs; rw [value]
      simp only [hgn, Lin.eval_sub, Lin.eval_addConst, Lin.eval_neg, hlin a la hla ρ β, hlin b lb hlb ρ β]
      simp only [beq_true, beq_false, decide_eq_decide, Bool.not_eq_eq_eq_not, Bool.not_true, decide_eq_false_iff_not]
      omega
    · apply finish_formula hi (intern_builds hg _ (by simp [KNode.members]))
      intro ρ β; simp [KNode.evalWith]
  | gt a b =>
    simp only [nodeInfo]
    split
    · rename_i la lb hla hlb
      apply finish_formula hi (intern_builds hg _ (by simp))
      intro ρ β
      rw [normLe_eval, hholds]
      conv => rhs; rw [value]
      simp only [hgn, Lin.eval_sub, Lin.eval_addConst, Lin.eval_neg, hlin a la hla ρ β, hlin b lb hlb ρ β]
      simp only [beq_true, beq_false, decide_eq_decide, Bool.not_eq_eq_eq_not, Bool.not_true, decide_eq_false_iff_not]
      omega
    · apply finish_formula hi (intern_builds hg _ (by simp [KNode.members]))
      intro ρ β; simp [KNode.evalWith]
  | eq a b =>
    simp only [nodeInfo]
    split
    · rename_i la lb hla hlb
      apply finish_formula hi (intern_builds hg _ (by simp))
      intro ρ β
      rw [normEq_eval, hholds]
      conv => rhs; rw [value]
      simp only [hgn, Lin.eval_sub, Lin.eval_addConst, Lin.eval_neg, hlin a la hla ρ β, hlin b lb hlb ρ β]
      simp only [beq_true, beq_false, decide_eq_decide, Bool.not_eq_eq_eq_not, Bool.not_true, decide_eq_false_iff_not]
      omega
    · apply finish_formula hi (intern_builds hg _ (by simp [KNode.members]))
      intro ρ β; simp [KNode.evalWith]
  | distinct xs =>
    simp only [nodeInfo]
    split
    · rename_i a b hab
      split
      · rename_i la lb hla hlb
        apply finish_formula hi (intern_builds hg _ (by simp))
        intro ρ β
        rw [normEq_eval, hholds]
        conv => rhs; rw [value]
        simp only [hgn, hab, Lin.eval_sub, hlin a la hla ρ β, hlin b lb hlb ρ β]
        simp [List.zipIdx]
        generalize (if a < infos.size then value g ρ β a else (0, false)).fst = x
        generalize (if b < infos.size then value g ρ β b else (0, false)).fst = y
        by_cases h : x = y
        · simp [h]
        · have h' : ¬ (x - y = 0) := by omega
          simp [h, h']
      · apply finish_formula hi (intern_builds hg _ (by simp [KNode.members]))
        intro ρ β; simp [KNode.evalWith]
    · split
      · apply finish_formula hi (intern_builds hg _ (by simp [KNode.members]))
        intro ρ β; simp [KNode.evalWith]
      · rename_i ls hls
        obtain ⟨g1, le1, lt1, ev1⟩ := internAll_builds hg
          (ls.zipIdx.flatMap fun (x, i) => (ls.drop (i + 1)).map fun y => normEq (x.sub y) false)
          (by
            intro k hk
            simp only [List.mem_flatMap, List.mem_map] at hk
            obtain ⟨_, _, _, _, rfl⟩ := hk
            simp)
        have fb := flatten_builds g1 true _ lt1
        apply finish_formula hi ⟨fb.1, le1.trans fb.2.1, fb.2.2.1, fb.2.2.2⟩
        intro ρ β
        rw [hholds]
        conv => rhs; rw [value]
        simp only [hgn]
        have hm := mapM_eval _ ρ _ (fun a l h => hlin a l h ρ β) _ ls hls
        rw [← hm, ← distinct_pairs ρ β (holds g ρ β) (fun _ => false) ls, ← ev1 ρ β (holds g ρ β)]
        simp [comb, List.all_map, Function.comp_def]

end Z3Checker
