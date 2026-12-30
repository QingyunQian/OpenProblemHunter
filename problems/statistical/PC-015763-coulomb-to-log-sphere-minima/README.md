# PC-15763 · Reproducible one-sided tests for Coulomb-to-logarithmic relaxation on the sphere

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-015763/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/13888#issuecomment-8230382622) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/1892ea17a72e4441ca4ac27d50152e906a98b118/problems/statistical/PC-015763-coulomb-to-log-sphere-minima)

**Partial result.** Among 352 large-N numerical relaxations, direct feasible competitors beat all 160 endpoints at 300 and all 96 at 360. Only one endpoint at 400 matches the best sampled reference. The 712-chain table and independent energy checks replace the old fitted fractions.

Numerical comparison for a specified map. A match is not a global certificate. The equal-weight large-N problem is unresolved.

The historical generator was truncated. I withdraw the old table and supply the source, seeds, trial-level data and large-size coordinate witnesses for an independently reproducible replacement.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

The archived [rows](trials.txt) have N, seed, then (energy, residual, iteration) for Coulomb, its logarithmic relaxation, and a direct logarithmic control. The [extra file](extras.txt) has N, seed and one such triple. Run python3 verify_all.py for the table and python3 coordinates.py for the three reference checks. From a fresh copy of the sources in an empty directory, regenerate all rows and endpoint files as follows.

~~~sh
g++ -O3 -std=c++17 landmarks.cpp -o landmarks
./landmarks > trials.txt
./landmarks 0 1 extra 400 > extras.txt
python3 verify_all.py
python3 coordinates.py --all
~~~

The production runs used four independent shards with arguments i 4 in place of the empty argument list and i 4 extra 400 for controls, i=0,1,2,3. Sort concatenated rows numerically by N and seed. One shard per seed gives the same starts in serial. See [geometry output](geometry.txt). Floating-point choices can change marginal paths across toolchains.

## Sources

- Amore, Figueroa & Ramos, The logarithmic energy problem on the unit sphere, J. Stat. Phys. 193, 67 (2026), https://arxiv.org/abs/2512.12416
- Amore, Figueroa & Ramos, Thomson problem: new insights and enumerations, J. Stat. Phys. 192, 132 (2025), https://arxiv.org/abs/2506.08398
- Bowick, Cacciuto, Nelson & Travesset, Crystalline particle packings on a sphere with long-range power-law potentials, Phys. Rev. B 73, 024115 (2006), https://arxiv.org/abs/cond-mat/0509777
- Calef, Griffiths & Schulz, Estimating the number of stable configurations for the generalized Thomson problem, J. Stat. Phys. 160, 239 (2015), https://arxiv.org/abs/1504.00637
- Mehta, Chen, Chen, Kusumaatmaja & Wales, Kinetic transition networks for the Thomson problem and Smale's seventh problem, Phys. Rev. Lett. 117, 028301 (2016), https://arxiv.org/abs/1605.08459
- Cambridge Cluster Database Thomson and Thomson2 tables (Wales & Ulker, Phys. Rev. B 74, 212101 (2006); Wales, McKay & Altschuler, Phys. Rev. B 79, 224115 (2009)), https://www-wales.ch.cam.ac.uk/~wales/CCD/Thomson/table.html and https://www-wales.ch.cam.ac.uk/~wales/CCD/Thomson2/table.html
