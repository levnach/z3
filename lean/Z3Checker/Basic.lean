/-
Copyright (c) 2026 Microsoft Corporation. All rights reserved.

The data of the Z3 proof checker and its meaning: integer linear forms, literal keys (a
canonical form of literals over linear atoms and Boolean variables), and the shared term and
formula graph of a certificate. Variables are graph nodes: an integer variable is valued by
`ρ : Nat → Int`, a Boolean one by `β : Nat → Bool`, both indexed by node id.
-/

namespace Z3Checker

/-! ## Linear forms -/

/-- `Σ c * x_v + const`. `coefs` is sorted by variable without zero coefficients when built by
the functions below, so that equal forms are equal data; nothing relies on it for soundness. -/
structure Lin where
  coefs : List (Nat × Int)
  const : Int
  deriving DecidableEq, Hashable, Repr, Inhabited

namespace Lin

def evalC (ρ : Nat → Int) : List (Nat × Int) → Int
  | [] => 0
  | (v, c) :: t => c * ρ v + evalC ρ t

def eval (ρ : Nat → Int) (l : Lin) : Int := evalC ρ l.coefs + l.const

/-- Sum of two coefficient lists sorted by variable. -/
def mergeC : List (Nat × Int) → List (Nat × Int) → List (Nat × Int)
  | [], b => b
  | a :: as, [] => a :: as
  | (v, c) :: as, (w, d) :: bs =>
    if v < w then (v, c) :: mergeC as ((w, d) :: bs)
    else if w < v then (w, d) :: mergeC ((v, c) :: as) bs
    else if c + d = 0 then mergeC as bs else (v, c + d) :: mergeC as bs
  termination_by a b => a.length + b.length

def scaleC (k : Int) (l : List (Nat × Int)) : List (Nat × Int) :=
  if k = 0 then [] else l.map (fun p => (p.1, k * p.2))

def add (a b : Lin) : Lin := ⟨mergeC a.coefs b.coefs, a.const + b.const⟩
def smul (k : Int) (a : Lin) : Lin := ⟨scaleC k a.coefs, k * a.const⟩
def neg (a : Lin) : Lin := smul (-1) a
def addConst (a : Lin) (k : Int) : Lin := ⟨a.coefs, a.const + k⟩
def var (v : Nat) : Lin := ⟨[(v, 1)], 0⟩
def num (k : Int) : Lin := ⟨[], k⟩
def sub (a b : Lin) : Lin := add a (neg b)

end Lin

/-! ## Literal keys -/

/-- A node of the key table: the canonical form of a literal. `le t` is `t ≤ 0`, `eq t p` is
`t = 0` (p) or `t ≠ 0`, `b v p` a Boolean variable or its negation, `atom n p` a graph node kept
as it is (a formula the canonical form does not cover, true when the node's value is `p`),
`and`/`or` conjunctions and disjunctions of the keys with the given ids. Keys are hash-consed:
equal keys have equal ids, and shared subformulas are stored once. -/
inductive KNode where
  | le (t : Lin)
  | eq (t : Lin) (pos : Bool)
  | b (v : Nat) (pos : Bool)
  | atom (n : Nat) (pos : Bool)
  | const (val : Bool)
  | and (ks : Array Nat)
  | or (ks : Array Nat)
  deriving DecidableEq, Hashable, Repr, Inhabited

/-- The value of a key node, its members valued by `sub`. -/
def KNode.evalWith (ρ : Nat → Int) (β : Nat → Bool) (nodeVal : Nat → Bool) (sub : Nat → Bool) :
    KNode → Bool
  | .le t => decide (t.eval ρ ≤ 0)
  | .eq t p => decide (t.eval ρ = 0) == p
  | .b v p => β v == p
  | .atom n p => nodeVal n == p
  | .const v => v
  | .and ks => ks.all sub
  | .or ks => ks.any sub

/-- The value of key `i` of the table `ks`. A member that is not below its key reads as false,
so every table has a meaning. -/
def keyEval (ks : Array KNode) (ρ : Nat → Int) (β : Nat → Bool) (nodeVal : Nat → Bool)
    (i : Nat) : Bool :=
  match ks[i]? with
  | none => false
  | some k => k.evalWith ρ β nodeVal (fun c => if c < i then keyEval ks ρ β nodeVal c else false)
  termination_by i
  decreasing_by assumption

/-! ## The graph -/

/-- A node of the certificate's graph. Children are node ids smaller than the node's own. -/
inductive Node where
  | iv | bv
  | num (k : Int)
  | add (xs : Array Nat) | sub (xs : Array Nat) | neg (a : Nat) | mul (k : Int) (a : Nat)
  | tt | ff
  | not (a : Nat) | and (xs : Array Nat) | or (xs : Array Nat)
  | imp (a b : Nat) | iff (a b : Nat) | xor (a b : Nat) | ite (c a b : Nat)
  | le (a b : Nat) | lt (a b : Nat) | ge (a b : Nat) | gt (a b : Nat) | eq (a b : Nat)
  | distinct (xs : Array Nat)
  deriving Repr, Inhabited

/-- The value of a node: an integer and a truth value (the one of its sort is meaningful).
A child that is not below its parent reads as `(0, false)`, so ill-formed graphs still have
a value. -/
def value (g : Array Node) (ρ : Nat → Int) (β : Nat → Bool) (n : Nat) : Int × Bool :=
  let child := fun (a : Nat) => if a < n then value g ρ β a else (0, false)
  let ints := fun (xs : Array Nat) => xs.toList.map (fun a => (child a).1)
  let bools := fun (xs : Array Nat) => xs.toList.map (fun a => (child a).2)
  match g[n]? with
  | none => (0, false)
  | some .iv => (ρ n, false)
  | some .bv => (0, β n)
  | some (.num k) => (k, false)
  | some (.add xs) => ((ints xs).foldr (· + ·) 0, false)
  | some (.sub xs) => match ints xs with
    | [] => (0, false)
    | x :: rest => (rest.foldl (· - ·) x, false)
  | some (.neg a) => (-(child a).1, false)
  | some (.mul k a) => (k * (child a).1, false)
  | some .tt => (0, true)
  | some .ff => (0, false)
  | some (.not a) => (0, !(child a).2)
  | some (.and xs) => (0, (bools xs).all id)
  | some (.or xs) => (0, (bools xs).any id)
  | some (.imp a b) => (0, !(child a).2 || (child b).2)
  | some (.iff a b) => (0, (child a).2 == (child b).2)
  | some (.xor a b) => (0, (child a).2 != (child b).2)
  | some (.ite c a b) => if (child c).2 then child a else child b
  | some (.le a b) => (0, decide ((child a).1 ≤ (child b).1))
  | some (.lt a b) => (0, decide ((child a).1 < (child b).1))
  | some (.ge a b) => (0, decide ((child a).1 ≥ (child b).1))
  | some (.gt a b) => (0, decide ((child a).1 > (child b).1))
  | some (.eq a b) => (0, decide ((child a).1 = (child b).1))
  | some (.distinct xs) =>
    let vs := ints xs
    (0, (vs.zipIdx.all fun (x, i) => (vs.drop (i + 1)).all fun y => x != y))
  termination_by n
  decreasing_by all_goals assumption

/-- The truth value of a formula node. -/
def holds (g : Array Node) (ρ : Nat → Int) (β : Nat → Bool) (n : Nat) : Bool := (value g ρ β n).2

/-- A literal: a nonzero integer, node `|l| - 1`, positive or negative. -/
def litHolds (g : Array Node) (ρ : Nat → Int) (β : Nat → Bool) (l : Int) : Bool :=
  holds g ρ β (l.natAbs - 1) == decide (l > 0)

def clauseHolds (g : Array Node) (ρ : Nat → Int) (β : Nat → Bool) (c : Array Int) : Bool :=
  c.any (litHolds g ρ β)

end Z3Checker
