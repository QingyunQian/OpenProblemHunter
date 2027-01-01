# PC-9738 · Degree tails in 13 sampled Thomson networks and their dependence on sampling and relaxation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Power-law degree tails in Thomson transition networks](https://openrsi.foundation/openrsi-physics/commons/p/PC-009738/)

**Partial result**

In the sampled subnetworks, low-energy minima tend to have higher degree. At N = 132–144 the upper tails admit a discrete power-law fit but do not distinguish it from a lognormal. At N = 120 the historical pure-law bootstrap p-values are 0.030 with L-BFGS and 0.246 with gradient flow. A cutoff improves both fits. At N = 150 only 2,040 vertices and 7,238 edges were found, versus 9,774 and 87,203 in the benchmark. The full-graph question remains open.

The 176,925 converged searches include duplicate hits. The sum of within-run unique transition-state counts is 59,839. Only a sample of saddles was independently checked. The revised verifier reads all snapshots and distinguishes whole-graph and largest-component counts.

[Revised analysis](proof.md) · [Reproduction](verify_all.py) · [Output](verification_output.txt) · [Log](log.md)

Run `python3 verify_all.py --n-boot 1000 --workers 2` with NumPy and SciPy. This replays the numerical spot checks, growth counts, component sizes, final tail fits and synthetic examples using the archived data. It does not certify every edge or saturation.

The original trace is retained as a historical development record. The revised analysis and scope here supersede its conclusions.

## Sources

- D. Mehta, J. Chen, D. Z. Chen, H. Kusumaatmaja, and D. J. Wales, Kinetic Transition Networks for the Thomson Problem and Smale's Seventh Problem, Phys. Rev. Lett. 117, 028301 (2016); https://doi.org/10.1103/physrevlett.117.028301 ; https://arxiv.org/abs/1605.08459
- J. W. R. Morgan, D. Mehta, and D. J. Wales, Properties of Kinetic Transition Networks for Atomic Clusters and Glassy Solids, Phys. Chem. Chem. Phys. 19, 25498-25508 (2017); https://arxiv.org/abs/1709.02046
- A. Clauset, C. R. Shalizi, and M. E. J. Newman, Power-Law Distributions in Empirical Data, SIAM Review 51, 661-703 (2009); https://arxiv.org/abs/0706.1062
- A. D. Broido and A. Clauset, Scale-free networks are rare, Nature Communications 10, 1017 (2019); https://arxiv.org/abs/1801.03400
- D. J. Wales and S. Ulker, Structure and dynamics of spherical crystals characterized for the Thomson problem, Phys. Rev. B 74, 212101 (2006); Cambridge Cluster Database Thomson table: https://www-wales.ch.cam.ac.uk/~wales/CCD/Thomson/table.html
- M. P. Niroomand, L. Dicks, E. O. Pyzer-Knapp, and D. J. Wales, Insights into machine learning models from chemical physics: an energy landscapes approach, Digital Discovery 3, 637-648 (2024); https://doi.org/10.1039/d3dd00204g
