def Even (n : Int) : Prop :=
  ∃ k : Int, n = 2 * k

theorem negativeTwoIsEven : Even (-2) := by
  exact ⟨-1, rfl⟩
