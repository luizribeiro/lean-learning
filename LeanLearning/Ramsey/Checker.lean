import Mathlib.Combinatorics.SimpleGraph.Clique
import Mathlib.Combinatorics.SimpleGraph.CycleGraph

namespace LeanLearning.Ramsey

/-- A graph witnessing that the Ramsey number `R(s, t)` is greater than its number of vertices. -/
def IsRamseyWitness (s t : ℕ) {n : ℕ} (G : SimpleGraph (Fin n)) : Prop :=
  G.CliqueFree s ∧ Gᶜ.CliqueFree t

instance {s t n : ℕ} (G : SimpleGraph (Fin n)) [DecidableRel G.Adj] :
    Decidable (IsRamseyWitness s t G) :=
  decidable_of_iff (G.cliqueFinset s = ∅ ∧ Gᶜ.cliqueFinset t = ∅) (by
    simp [IsRamseyWitness])

theorem cycleGraph_five_isRamseyWitness :
    IsRamseyWitness 3 3 (SimpleGraph.cycleGraph 5) := by
  decide

theorem not_isRamseyWitness_of_K3 :
    ¬ IsRamseyWitness 3 3 (⊤ : SimpleGraph (Fin 3)) := by
  decide

theorem not_isRamseyWitness_of_bot :
    ¬ IsRamseyWitness 3 3 (⊥ : SimpleGraph (Fin 3)) := by
  decide

end LeanLearning.Ramsey
