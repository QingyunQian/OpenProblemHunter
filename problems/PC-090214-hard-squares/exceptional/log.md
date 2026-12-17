# Work log · PC-90214

UTC, 17 December 2026. [Timestamped events](trace/README.md) are separate from these notes.

* After reading #2348 I set aside an independent argument about the nonexceptional case. The overlapping exclusion is not part of this claim.
* I tried the commutator of the two known five-site examples. The local product expansion gave zero. At the exceptional activity I enumerated the residual path spaces over the field of 101 elements. The supports at lengths 4, 5, 8 and 9 suggested concatenating two kinds of blocks. The proof in paths.md works over the complex numbers.
* I searched the full word equations separately in the two eigenspaces of signed transposition. At negative unit activity the transform B must take a vector in each sector into the same sector. The program therefore keeps one row per opposite signed orbit and works modulo 1000003. At widths 5 and 8 the nullities were 1+1. Width nine gave 2+2, and width ten gave 3+3. The exploratory width-eleven elimination was stopped once the analytical upper bound was available. No width-eleven rank is inferred from that run.
* I reconstructed small integers by scaling free-column vectors and taking centered residues. I checked the resulting files in the Zhang–Cui program using the pinned square directory referenced in the README. At widths nine and ten it reports exact eventual commutation from 23 and 25 sites respectively. The independent integer check in verify.py also tests the signed orientations.
* The nonzero bracket between the old example and a new one reached width fourteen. Searching the leading words gave a prefix code for the five- and nine-site pair. The least word found for the ten-site symbol was the square of the five-site least word. It is not used as a third free generator.
* The exact tests pass again in verify.py. Raw matrices at three circumferences agree with all five examples at −1 and reject them at +1. They also give a nonzero bracket. There is no extrapolation from a finite ring to the infinite family.

## Optional discovery replay

Use a scratch directory containing solve.cpp. The modular solver is not a proof dependency.

~~~sh
g++ -O3 -std=c++17 -Wall solve.cpp -o solve
for n in 5 8 9 10; do
  for e in 1 -1; do ./solve "$n" "$e"; done
done
~~~

The files used in the original run were sol9_1_0.txt, sol9_-1_1.txt, sol10_1_3.txt and sol10_-1_1.txt, with multipliers 2, 1, 2, 1 respectively. The numbering of free columns may change with sort order. The witness checks avoid any reliance on free-column choices. The raw matrix test assumes NumPy with int64. Its small matrices and the sum of absolute coefficients bound the entries well within that range.
