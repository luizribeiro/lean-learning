import LeanLearning.Ramsey.BitChecker

namespace LeanLearning.Ramsey

/-- A Ramsey(5,5,42) graph: the first graph in Brendan McKay’s dataset
https://users.cecs.anu.edu.au/~bdm/data/r55_42some.g6 (graph6 format), from the collection
of 656 such graphs (Exoo 1989; McKay–Radziszowski 1997). -/
def r55Witness42Bits : List Nat := [1139573399136,
 2500436905360,
 1561790522080,
 3123547570640,
 3562820363136,
 4114865099584,
 2414515753728,
 1586221114112,
 3181056688640,
 2030509228032,
 2787047241728,
 1945372389376,
 202841628672,
 2399245254656,
 409566150656,
 1774326448128,
 1807214706688,
 800856997888,
 506520928256,
 3129522257920,
 3614405820416,
 4149286535168,
 74868326400,
 1894298681344,
 2708278870016,
 1446263128064,
 3162572324864,
 2968896143360,
 1596117221376,
 2674690883584,
 2048699400192,
 4011499454464,
 3908420239360,
 3624952397824,
 1168231104512,
 2886218022912,
 2748779069440,
 1374389534720,
 549755813888,
 3298534883328,
 2199023255552,
 0]

set_option maxRecDepth 100000 in
/-- This graph certifies `R(5,5) > 42`, equivalently `R(5,5) ≥ 43` — as of 2026 the best
known lower bound, first established by Exoo (1989); the best known upper bound is 46
(Angeltveit–McKay 2024). -/
theorem r55Witness42Bits_isRamseyWitness :
    IsRamseyWitness 5 5 (ofBits 42 r55Witness42Bits) :=
  ramseyCheck_sound (by rfl)

end LeanLearning.Ramsey
