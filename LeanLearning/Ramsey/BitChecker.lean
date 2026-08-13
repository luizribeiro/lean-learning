import LeanLearning.Ramsey.Checker
import Mathlib.Data.Nat.Bitwise

namespace LeanLearning.Ramsey

private def bitRow (rows : List Nat) (i : Nat) : Nat :=
  rows.getD i 0

/-- The graph whose edge between distinct vertices `i < j` is encoded by bit `j` of row `i`. -/
def ofBits (n : Nat) (rows : List Nat) : SimpleGraph (Fin n) where
  Adj i j := i ≠ j ∧ (bitRow rows (min i.val j.val)).testBit (max i.val j.val) = true
  symm := ⟨by
    intro i j h
    simpa only [ne_eq, ne_comm, Nat.min_comm, Nat.max_comm] using h⟩
  loopless := ⟨fun i h => h.1 rfl⟩

private def restrictCandidates (complement : Bool) (candidates row : Nat) : Nat :=
  if complement then candidates &&& (candidates ^^^ row) else candidates &&& row

-- Explicit `Nat.rec` keeps the search loops efficiently reducible by kernel `decide` and `rfl`.
private def cliqueScan (rows : List Nat) (complement : Bool) (next : Nat → Nat → Bool)
    (candidates v fuel : Nat) : Bool :=
  Nat.rec (motive := fun _ => Nat → Bool)
    (fun _ => false)
    (fun _ previous v =>
      if candidates.testBit v then
        next (restrictCandidates complement candidates (bitRow rows v)) (v + 1) || previous (v + 1)
      else previous (v + 1))
    fuel v

private def cliqueSearch
    (rows : List Nat) (complement : Bool) (n k candidates start : Nat) : Bool :=
  Nat.rec (motive := fun _ => Nat → Nat → Bool)
    (fun _ _ => true)
    (fun _ previous candidates start =>
      cliqueScan rows complement previous candidates start (n - start))
    k candidates start

/-- Searches for a `k`-clique in the encoded graph or, when `complement` is true, its complement. -/
def hasClique (n : Nat) (rows : List Nat) (complement : Bool) (k : Nat) : Bool :=
  cliqueSearch rows complement n k (2 ^ n - 1) 0

/-- Checks that the encoded graph has no `s`-clique and its complement has no `t`-clique. -/
def ramseyCheck (n : Nat) (rows : List Nat) (s t : Nat) : Bool :=
  !hasClique n rows false s && !hasClique n rows true t

end LeanLearning.Ramsey
