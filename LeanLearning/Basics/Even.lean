import Mathlib.Algebra.Group.Even

namespace LeanLearning.Basics

def Even (n : Int) : Prop :=
  ∃ k : Int, n = 2 * k

theorem negativeTwoIsEven : Even (-2) :=
  ⟨-1, rfl⟩

theorem negativeTwoIsEven' : _root_.Even (-2 : Int) :=
  ⟨-1, rfl⟩

end LeanLearning.Basics
