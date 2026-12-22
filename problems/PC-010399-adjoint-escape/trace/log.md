# PC-10399 · Research log

Selected public records of tool requests, returned excerpts and proof drafts. UTC on 22 December 2026. The timestamps before the first draft describe approximate windows. Unrelated queries, credentials and machine paths omitted. This file is not a full session export.

## 03:06–03:09

Read the updated PC-10399 statement (completed passage). No solution entry in commons_contributions.json. The all-states GitHub issue search for "PC-10399" returned [1,[3497,"[Challenge] PC-10399: First entry and completed escape differ by a factor of two in the requested prefactor"]]. Opened the challenge. The independent-coordinate example there uses a different convention for first entry. Searched "Eyring Kramers non equilibrium Markov jump processes general prefactor subexponential rates Hamiltonian multidimensional chemical reactions". Opened arXiv:2307.12406 and 1605.01009. The latter treats nonreversible walks in a potential.

Initial draft. Recover occupation up to the target by reversing with an arbitrary positive trial weight. Preserve the defect of stationarity as a Feynman–Kac weight. Use an exact surface sum instead of subtracting nearly equal probabilities at the starting well. For smooth saddle asymptotics choose the normal H v for a right unstable vector v. It is a left unstable covector for the reversed linearization. If t is the normal variable, its diffusion coefficient should be 2 λ a where a is minus the corresponding inverse-Hessian form.

## 2026-12-22 03:10:53 UTC

Revision. Use exact stationary weights from directed trees to remove the stationarity defect entirely. The capacity is bounded by flow across the saddle cut by counting reactive paths, or by summing the adjoint equation on one side. This exponentially small energy bounds every voltage difference along paths below the saddle. At distance (log V)/sqrt(V) inside the two descending cones it already fixes the boundary values needed for the local unstable Gaussian calculation. Compare against an explicit potential with a transverse directed triangle current and y-dependent reaction speed.

## 2026-12-22 03:11:12 UTC

Independent normalization checks on the written derivation. For the example the outgoing vertical weights of the three incident oriented cycles are proportional to exp(−y), 1 and exp(y). The jumps +1,+1,−2 contribute 6 times 2 to the saddle diffusion coefficient, plus 2 from the symmetric pair. The horizontal linearization gives 8 and the well/saddle determinant ratio is 2. Reversing the current gives the same linearization. The flux integral uses the whole Gaussian crossing and gives 2π in the denominator. The smooth saddle formula is conditional. The general finite prescription has a certified relative error but no claim of efficient computation.
