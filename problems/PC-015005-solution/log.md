# PC-15005 · Research log

I separated the two assertions in Conjecture 3.21 of Dujardin's survey. For the measured statement I checked the moving-target representation against the constant-rank result for normalized quasiconformal deformations. The polynomial escape-height walls needed their own preliminary graph argument.

For uniformity I studied quartics with one escaping critical and a parabolic basin containing the other two. The repelling landing curves impose a difference equation on the parabolic surface. I used inverse-branch depths at two repellers to make distinct such curves meet, and varied the prime period to deal with the analytic exceptional-set quantifier. I checked the local transition estimate, the discriminant count, compactness in the quartic parameter region and the derivative of the unfolding.

## Verification of the surgery charts

I separated the uniform escape check on the selected source orbits from the landing constraint on the remaining criticals. I checked the first-entry pullback and the Böttcher-coordinate derivative on a smaller parameter chart. The display of the rational-map test family in Section 5 has also been fixed. [Initial version](https://github.com/QingyunQian/OpenProblemHunter/tree/e5b30605f8376a67d85d593153c27ab7b9372375/problems/PC-015005-solution).

I extended the cubic continuation to each higher degree and checked unfolding at the starting cubic by the single critical residue. To obtain open pieces of failure I used a moving Julia continuum twice, at consecutive inverse depths of one outer fixed point. Nonreal scaling gives two nonparallel chords. I proved a stable difference-set statement by passing polygonal chains to a torus. Rescaling the incoming phase equation then gives open patches, detected using actual repelling preimages.

[Research records](trace/activity.jsonl) · [Scope and omissions](trace/manifest.json)

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
