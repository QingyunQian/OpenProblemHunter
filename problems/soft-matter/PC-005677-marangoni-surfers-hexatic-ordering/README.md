# PC-5677 · Edge and corner Hopf thresholds in ten triangular-crystal slices

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-005677/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/14251#issuecomment-8211022765) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/5acd9a32a38489c3f51c1bd0940dd79f5a17b293/problems/soft-matter/PC-005677-marangoni-surfers-hexatic-ordering)

**Partial result.** All ten formerly tabulated onsets agree to 0.2% with the zone-edge midpoint calculation. The corner thresholds are 14–41% higher. For loss 0.10 at density 0.1714 the values are 61.992 and 84.630.

I withdraw the corner-selection theorem, the three-star formula as an onset prediction, the analytical monotonicity and phonon interpretations and the universal exclusion of equilibrium descriptions.

The revision evaluates the two symmetry points separately with the original reciprocal-lattice operator. It does not infer the global minimum from one symmetry point.

[Derivation](proof.md) · [Record](log.md)

## Reproduction

Python 3 with NumPy and SciPy. Run python3 -B endpoints.py and compare [endpoints.txt](endpoints.txt). It imports the earlier reciprocal vectors and bisection routine and evaluates only the two high-symmetry points. The historical solver outputs and pass messages belong to the earlier version. Where they differ, this revision supersedes their interpretations.

## Sources

- C. Gouiller, C. Ybert, C. Cottin-Bizonne, F. Raynal, M. Bourgoin, and R. Volk, Two-dimensional numerical model of Marangoni surfers: From single swimmer to crystallization, Phys. Rev. E 104, 064608 (2021) (verified via PubMed abstract and OpenAlex record; HAL PDF endpoint was bot-gated and not bypassed): https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=pubmed&id=35030840&retmode=xml and https://api.openalex.org/works/https://doi.org/10.1103/PhysRevE.104.064608
- C. Gouiller, F. Raynal, L. Maquet, M. Bourgoin, C. Cottin-Bizonne, R. Volk, and C. Ybert, Mixing and unmixing induced by active camphor particles, Phys. Rev. Fluids 6, 014501 (2021): https://arxiv.org/pdf/2101.02605
- Q. Yang, M. Jiang, F. Picano, and L. Zhu, Shaping active matter from crystalline solids to active turbulence, Nature Communications 15, 2874 (2024): https://www.nature.com/articles/s41467-024-46520-4.pdf
- E. P. Bernard and W. Krauth, Two-step melting in two dimensions: First-order liquid-hexatic transition, Phys. Rev. Lett. 107, 155704 (2011): https://arxiv.org/pdf/1102.4094
- S. C. Kapfer and W. Krauth, 2D melting: From liquid-hexatic coexistence to continuous transitions, Phys. Rev. Lett. 114, 035702 (2015): https://arxiv.org/pdf/1406.7224
- J. U. Klamser, S. C. Kapfer, and W. Krauth, Thermodynamic phases in two-dimensional active matter, Nature Communications 9, 5045 (2018): https://arxiv.org/pdf/1802.10021
- P. Digregorio, D. Levis, A. Suma, L. F. Cugliandolo, G. Gonnella, and I. Pagonabarraga, Full phase diagram of active Brownian disks: from melting to motility-induced phase separation, Phys. Rev. Lett. 121, 098003 (2018): https://arxiv.org/pdf/1805.12484
