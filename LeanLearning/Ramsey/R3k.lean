import LeanLearning.Ramsey.BitChecker

namespace LeanLearning.Ramsey

/-- The unique (3,9,35) Ramsey graph (Kalbfleisch 1966; uniqueness proved by
Goedgebeur–Radziszowski 2013), decoded from Brendan McKay’s dataset
https://users.cecs.anu.edu.au/~bdm/data/r39_35.g6. It is 8-regular. -/
def r39Witness35Bits : List Nat := [510,
 11895570944,
 19910377472,
 22314749952,
 11349918720,
 14111737856,
 22951501824,
 13425115136,
 20406108160,
 545688576,
 17219796992,
 2216239104,
 1208442880,
 8613036032,
 4565008384,
 234946560,
 293601280,
 17498636288,
 8707375104,
 713031680,
 1233125376,
 2491416576,
 4764729344,
 4294967296,
 536870912,
 1073741824,
 17179869184,
 2147483648,
 8589934592,
 1073741824,
 0,
 4294967296,
 0,
 17179869184,
 0]

set_option maxRecDepth 100000 in
set_option maxHeartbeats 4000000 in
-- the `rfl` walks the checker's full independent-set search tree, which for
-- triangle-free graphs is far larger than the default elaboration budget
/-- This graph certifies `R(3,9) > 35`, i.e. `R(3,9) ≥ 36`, which is tight:
`R(3,9) = 36` (Grinstead–Roberts 1982). -/
theorem r39Witness35Bits_isRamseyWitness :
    IsRamseyWitness 3 9 (ofBits 35 r39Witness35Bits) :=
  ramseyCheck_sound (by rfl)

end LeanLearning.Ramsey
