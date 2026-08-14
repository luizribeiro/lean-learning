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

/-- Geoffrey Exoo’s (3,10,39) Ramsey graph (1989), decoded from
https://cs.indstate.edu/ge/RAMSEY/r3.10.39 (published there in complement form;
this is the triangle-free orientation). -/
def r310Witness39Bits : List Nat := [8665465938,
 17330931844,
 138782314760,
 2686722576,
 347926446112,
 17718972992,
 69831237760,
 2223522048,
 279323903488,
 146298439680,
 71408568320,
 4336947200,
 283551801344,
 154754236416,
 1344536576,
 17450991616,
 70334414848,
 2189688832,
 279257284608,
 8725200896,
 279258857472,
 77447823360,
 429773553664,
 70346866688,
 139619991552,
 9193914368,
 154753040384,
 35701915648,
 71403831296,
 38654705664,
 294205259776,
 4294967296,
 146028888064,
 51539607552,
 68719476736,
 481036337152,
 0,
 0,
 0]

/-- A (3,7,22) Ramsey graph found on 2026-08-14 by this repository's own
GPU tabu search running a policy tuned by `LeanLearning/Ramsey/tools/evolve.py`,
then verified
independently before kernel checking. -/
def r37Witness22Bits : List Nat :=
  [17706, 174144, 2232488, 295440, 1060096, 1583104, 787584, 84224, 790528,
    153600, 69632, 2097152, 32768, 81920, 3145728, 1638400, 393216, 1572864,
    3145728, 2097152, 0, 0]

set_option maxRecDepth 100000 in
/-- This graph certifies `R(3,7) > 22`, i.e. `R(3,7) ≥ 23`, which is tight:
`R(3,7) = 23` (Kalbfleisch 1966; Graver–Yackel 1968). -/
theorem r37Witness22Bits_isRamseyWitness :
    IsRamseyWitness 3 7 (ofBits 22 r37Witness22Bits) :=
  ramseyCheck_sound (by rfl)

set_option maxRecDepth 100000 in
set_option maxHeartbeats 4000000 in
-- the `rfl` walks the checker's full independent-set search tree, which for
-- triangle-free graphs is far larger than the default elaboration budget
/-- This graph certifies `R(3,9) > 35`, i.e. `R(3,9) ≥ 36`, which is tight:
`R(3,9) = 36` (Grinstead–Roberts 1982). -/
theorem r39Witness35Bits_isRamseyWitness :
    IsRamseyWitness 3 9 (ofBits 35 r39Witness35Bits) :=
  ramseyCheck_sound (by rfl)

set_option maxRecDepth 100000 in
set_option maxHeartbeats 4000000 in
-- the `rfl` walks the checker's full independent-set search tree, which for
-- triangle-free graphs is far larger than the default elaboration budget
/-- This graph certifies `R(3,10) > 39`, i.e. `R(3,10) ≥ 40` — the best known
lower bound, standing since 1989. As of 2026, `R(3,10)` is 40 or 41
(Angeltveit 2024: `R(3,10) ≤ 41`). -/
theorem r310Witness39Bits_isRamseyWitness :
    IsRamseyWitness 3 10 (ofBits 39 r310Witness39Bits) :=
  ramseyCheck_sound (by rfl)

end LeanLearning.Ramsey
