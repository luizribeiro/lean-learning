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

private theorem cliqueScan_eq_true_of_le {rows : List Nat} {complement : Bool}
    {next : Nat → Nat → Bool} {candidates v fuel target : Nat}
    (hvt : v ≤ target) (ht : target < v + fuel)
    (hbit : candidates.testBit target = true)
    (hnext : next (restrictCandidates complement candidates (bitRow rows target))
      (target + 1) = true) :
    cliqueScan rows complement next candidates v fuel = true := by
  induction fuel generalizing v with
  | zero => omega
  | succ fuel ih =>
      by_cases h : v = target
      · subst v
        simp [cliqueScan, hbit, hnext]
      · have hlt : v < target := lt_of_le_of_ne hvt h
        have hr := ih (v := v + 1) (by omega) (by omega)
        simp only [cliqueScan]
        split
        · apply Bool.or_eq_true_iff.mpr
          exact Or.inr hr
        · exact hr

private theorem cliqueSearch_eq_true_of_pairwise {rows : List Nat} {complement : Bool}
    {n k candidates start : Nat} {vertices : Finset (Fin n)}
    (hcard : vertices.card = k)
    (hstart : ∀ x ∈ vertices, start ≤ x.val)
    (hcandidates : ∀ x ∈ vertices, candidates.testBit x.val = true)
    (hpairs : ∀ x ∈ vertices, ∀ y ∈ vertices, x.val < y.val →
      (bitRow rows x.val).testBit y.val = !complement) :
    cliqueSearch rows complement n k candidates start = true := by
  induction k generalizing candidates start vertices with
  | zero => simp [cliqueSearch]
  | succ k ih =>
      have hne : vertices.Nonempty := by
        rw [← Finset.card_pos, hcard]
        omega
      let x := vertices.min' hne
      have hx : x ∈ vertices := Finset.min'_mem vertices hne
      have hxmin (y : Fin n) (hy : y ∈ vertices) : x.val ≤ y.val := by
        exact_mod_cast Finset.min'_le vertices y hy
      have herase : (vertices.erase x).card = k := by
        rw [Finset.card_erase_of_mem hx, hcard]
        omega
      have hrecursive :
          cliqueSearch rows complement n k
            (restrictCandidates complement candidates (bitRow rows x.val)) (x.val + 1) = true := by
        apply ih herase
        · intro y hy
          have hymem := Finset.mem_of_mem_erase hy
          have hyne := Finset.ne_of_mem_erase hy
          have hle := hxmin y hymem
          omega
        · intro y hy
          have hymem := Finset.mem_of_mem_erase hy
          have hyne := Finset.ne_of_mem_erase hy
          have hlt : x.val < y.val := by
            have := hxmin y hymem
            exact lt_of_le_of_ne this (by simpa [Fin.ext_iff] using hyne.symm)
          have hc := hcandidates y hymem
          have hp := hpairs x hx y hymem hlt
          cases complement <;> simp_all [restrictCandidates, Nat.testBit_and, Nat.testBit_xor]
        · intro a ha b hb hab
          exact hpairs a (Finset.mem_of_mem_erase ha) b (Finset.mem_of_mem_erase hb) hab
      apply cliqueScan_eq_true_of_le (target := x.val)
      · exact hstart x hx
      · have := x.isLt
        have := hstart x hx
        omega
      · exact hcandidates x hx
      · exact hrecursive

private theorem hasClique_eq_true_of_isNClique {n k : Nat} {rows : List Nat}
    {complement : Bool} {vertices : Finset (Fin n)}
    (h : (if complement then (ofBits n rows)ᶜ else ofBits n rows).IsNClique k vertices) :
    hasClique n rows complement k = true := by
  apply cliqueSearch_eq_true_of_pairwise (vertices := vertices) h.card_eq
  · simp
  · intro x hx
    simp [Nat.testBit_two_pow_sub_one, x.isLt]
  · intro x hx y hy hxy
    have hne : x ≠ y := by
      exact Fin.ne_of_val_ne (Nat.ne_of_lt hxy)
    have hadj := h.isClique (by simpa using hx) (by simpa using hy) hne
    cases complement with
    | false =>
        simp at hadj
        simpa [ofBits, Nat.min_eq_left hxy.le, Nat.max_eq_right hxy.le, hne] using hadj
    | true =>
        simp only at hadj
        simp only [Bool.not_true]
        apply Bool.eq_false_iff.mpr
        intro hbit
        apply hadj.2
        exact ⟨hne, by simpa [Nat.min_eq_left hxy.le, Nat.max_eq_right hxy.le] using hbit⟩

/-- If the search finds no clique, the encoded graph (or its complement) is clique-free. -/
theorem cliqueFree_of_hasClique_eq_false {n k : Nat} {rows : List Nat}
    {complement : Bool} (h : hasClique n rows complement k = false) :
    (if complement then (ofBits n rows)ᶜ else ofBits n rows).CliqueFree k := by
  intro vertices hclique
  have := hasClique_eq_true_of_isNClique hclique
  rw [h] at this
  contradiction

theorem ramseyCheck_sound {n : Nat} {rows : List Nat} {s t : Nat} :
    ramseyCheck n rows s t = true → IsRamseyWitness s t (ofBits n rows) := by
  intro h
  simp only [ramseyCheck, Bool.and_eq_true] at h
  have hs : hasClique n rows false s = false := by
    cases hsc : hasClique n rows false s <;> simp_all
  have ht : hasClique n rows true t = false := by
    cases htc : hasClique n rows true t <;> simp_all
  exact ⟨cliqueFree_of_hasClique_eq_false hs, cliqueFree_of_hasClique_eq_false ht⟩

/-- The upper-triangular row encoding of the pentagon graph. -/
def pentagonBits : List Nat := [18, 4, 8, 16, 0]

/-- The upper-triangular row encoding of the complete graph on six vertices. -/
def completeSixBits : List Nat := [62, 60, 56, 48, 32, 0]

/-- The upper-triangular row encoding of the edgeless graph on six vertices. -/
def edgelessSixBits : List Nat := [0, 0, 0, 0, 0, 0]

/-- The upper-triangular row encoding of the Paley graph on seventeen vertices.
Bit `j` of row `i` is set iff `i < j` and `j - i` is a quadratic residue modulo 17. -/
def paleySeventeenBits : List Nat :=
  [107286, 83500, 35928, 71856, 12640, 25280, 50560, 101120, 71168,
    11264, 22528, 45056, 90112, 49152, 98304, 65536, 0]

theorem pentagonBits_isRamseyWitness : IsRamseyWitness 3 3 (ofBits 5 pentagonBits) :=
  ramseyCheck_sound (by rfl)

theorem completeSixBits_is_rejected : ramseyCheck 6 completeSixBits 3 3 = false := by
  decide

theorem edgelessSixBits_fails_complement :
    hasClique 6 edgelessSixBits false 3 = false ∧
      hasClique 6 edgelessSixBits true 3 = true ∧
      ramseyCheck 6 edgelessSixBits 3 3 = false := by
  decide

theorem mixedFiveBits_has_triangle : hasClique 5 [22, 8, 16, 16, 0] false 3 = true := by
  decide

set_option maxRecDepth 10000 in
theorem paleySeventeenBits_isRamseyWitness :
    IsRamseyWitness 4 4 (ofBits 17 paleySeventeenBits) :=
  ramseyCheck_sound (by rfl)

end LeanLearning.Ramsey
