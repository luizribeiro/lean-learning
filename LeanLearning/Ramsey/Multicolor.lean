import LeanLearning.Ramsey.BitChecker

namespace LeanLearning.Ramsey

/-- A family of graphs witnessing that the multicolor Ramsey number
`R(t₁, …, tₖ)` is greater than its number of vertices. Each graph is
clique-free at its corresponding threshold, and every edge of the complete
graph occurs in at least one graph. Coverage prevents empty or thin families
from being vacuous witnesses. A covering suffices because choosing one
covering color for each edge gives a proper coloring, whose color graphs are
subgraphs of the original clique-free graphs. -/
def IsMulticolorWitness (ts : List ℕ) {n : ℕ}
    (colors : List (SimpleGraph (Fin n))) : Prop :=
  colors.length = ts.length ∧
    List.Forall₂ (fun t color => color.CliqueFree t) ts colors ∧
    ∀ u v, u ≠ v → ∃ color ∈ colors, color.Adj u v

/-- Checks that each plane is clique-free at its paired threshold. -/
def cliqueFreeCheck (n : ℕ) : List (List Nat) → List ℕ → Bool
  | [], [] => true
  | plane :: planes, t :: ts =>
      !hasClique n plane false t && cliqueFreeCheck n planes ts
  | _, _ => false

/-- Checks that every edge of `K_n` occurs in at least one plane. -/
def coverageCheck (n : ℕ) (planes : List (List Nat)) : Bool :=
  (List.range n).all fun i =>
    (List.range n).all fun j =>
      if i < j then planes.any fun plane => (plane.getD i 0).testBit j else true

/-- Checks matching color/threshold counts, clique-freeness of every color,
and coverage of every edge of `K_n`. -/
def multicolorCheck (n : ℕ) (planes : List (List Nat)) (ts : List ℕ) : Bool :=
  cliqueFreeCheck n planes ts && coverageCheck n planes

private theorem cliqueFreeCheck_sound {n : ℕ} {planes : List (List Nat)} {ts : List ℕ}
    (h : cliqueFreeCheck n planes ts = true) :
    planes.length = ts.length ∧
      List.Forall₂ (fun t color => color.CliqueFree t) ts (planes.map (ofBits n)) := by
  induction planes generalizing ts with
  | nil =>
      cases ts <;> simp_all [cliqueFreeCheck]
  | cons plane planes ih =>
      cases ts with
      | nil => simp [cliqueFreeCheck] at h
      | cons t ts =>
          simp only [cliqueFreeCheck, Bool.and_eq_true] at h
          refine ⟨by simp [ih h.2 |>.1], List.Forall₂.cons ?_ (ih h.2 |>.2)⟩
          have hf : hasClique n plane false t = false := by
            cases hc : hasClique n plane false t <;> simp_all
          simpa using cliqueFree_of_hasClique_eq_false (complement := false) hf

private theorem coverageCheck_sound {n : ℕ} {planes : List (List Nat)}
    (h : coverageCheck n planes = true) :
    ∀ u v : Fin n, u ≠ v → ∃ color ∈ planes.map (ofBits n), color.Adj u v := by
  intro u v huv
  let i := min u.val v.val
  let j := max u.val v.val
  have hij : i < j := by
    dsimp [i, j]
    omega
  have hjn : j < n := by
    dsimp [j]
    omega
  simp only [coverageCheck, List.all_eq_true, List.mem_range] at h
  have hp := h i (by omega) j hjn
  simp only [hij, ↓reduceIte, List.any_eq_true] at hp
  obtain ⟨plane, hplane, hbit⟩ := hp
  refine ⟨ofBits n plane, List.mem_map.mpr ⟨plane, hplane, rfl⟩, ?_⟩
  simp only [ofBits]
  refine ⟨huv, ?_⟩
  change (plane.getD (min u.val v.val) 0).testBit (max u.val v.val) = true
  simpa [i, j] using hbit

/-- A successful multicolor check produces a kernel-checked Ramsey witness. -/
theorem multicolorCheck_sound {n : ℕ} {planes : List (List Nat)} {ts : List ℕ} :
    multicolorCheck n planes ts = true →
      IsMulticolorWitness ts (planes.map (ofBits n)) := by
  intro h
  simp only [multicolorCheck, Bool.and_eq_true] at h
  obtain ⟨hlength, hfree⟩ := cliqueFreeCheck_sound h.1
  refine ⟨by simpa using hlength, ?_, coverageCheck_sound h.2⟩
  exact hfree

/-- The two upper-triangular planes of the pentagon and its complement. -/
def pentagonMulticolorPlanes : List (List Nat) :=
  [pentagonBits, [12, 24, 16, 0, 0]]

theorem pentagonMulticolorPlanes_isMulticolorWitness :
    IsMulticolorWitness [3, 3] (pentagonMulticolorPlanes.map (ofBits 5)) :=
  multicolorCheck_sound (by rfl)

/-- The three upper-triangular planes of the cubic-residue coloring of `GF(16)`. -/
def r333Witness16Planes : List (List Nat) := [
  [38146, 27136, 25864, 39424, 22816, 42496, 22144, 43264,
    512, 0, 2048, 0, 8192, 0, 32768, 0],
  [10380, 5196, 33312, 16656, 33472, 16832, 10240, 5120,
    35840, 19456, 8192, 4096, 49152, 49152, 0, 0],
  [17008, 33200, 6352, 9440, 9216, 6144, 33024, 16896,
    28672, 45056, 53248, 57344, 0, 0, 0, 0]]

set_option maxRecDepth 100000 in
/-- Greenwood–Gleason (1955) introduced this cubic-residue coloring of `GF(16)`
to prove `R(3,3,3) > 16`, and separately established the matching upper bound,
giving `R(3,3,3) = 17`. -/
theorem r333Witness16Planes_isMulticolorWitness :
    IsMulticolorWitness [3, 3, 3] (r333Witness16Planes.map (ofBits 16)) :=
  multicolorCheck_sound (by rfl)

theorem r333Witness16Planes_missing_color_is_rejected :
    cliqueFreeCheck 16 r333Witness16Planes.tail [3, 3] = true ∧
      coverageCheck 16 r333Witness16Planes.tail = false ∧
      multicolorCheck 16 r333Witness16Planes.tail [3, 3] = false := by
  decide

theorem multicolor_family_with_triangle_is_rejected :
    cliqueFreeCheck 5 [[6, 4, 0, 0, 0], [24, 24, 24, 16, 0]] [3, 3] = false ∧
      coverageCheck 5 [[6, 4, 0, 0, 0], [24, 24, 24, 16, 0]] = true ∧
      multicolorCheck 5 [[6, 4, 0, 0, 0], [24, 24, 24, 16, 0]] [3, 3] = false := by
  decide

end LeanLearning.Ramsey
