# Sources and validation

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Bravyi, Chowdhury, Gosset and Wocjan](https://arxiv.org/abs/2110.15466) connect additive free energy to witness counting through polynomial-time reductions. [Gharibian and Kamminga, Theorem 1.4](https://arxiv.org/abs/2510.06796) give the qq-QAM upper bound. The [ITCS 2026 discussion of quantum approximate counting](https://drops.dagstuhl.de/storage/00lipics/lipics-vol362-itcs2026/html/LIPIcs.ITCS.2026.10/LIPIcs.ITCS.2026.10.html) distinguishes counting witness subspaces from estimating a quantum acceptance probability. Only a one-way containment for the thermal decision problem is used here.

[Kretschmer, Theorem 12](https://arxiv.org/pdf/1902.02398) supplies the intersection lower bound. The [Kobayashi, Le Gall and Nishimura public-coin model](https://drops.dagstuhl.de/storage/00lipics/lipics-vol033-ccc2015/LIPIcs.CCC.2015.488/LIPIcs.CCC.2015.488.pdf) includes classical public coins. [Bravyi and Terhal](https://arxiv.org/abs/0806.1746) discuss small-probability upper bounds for stoquastic ground energy. The Boolean quadratic AND cost and the signed counting interference trick are standard.

The contribution concerns finite-temperature decisions. It combines a uniform SBQP normalization for dense oracle entries with the intersection obstruction and handles either answer orientation. The separate exact classification for stoquastic inputs includes a reduction with fixed transverse fields on every site. The hardness obstruction has a restricted oracle model, and there is no claim that unrestricted qq-QAM hardness is impossible.

Run `python3 verify.py` with the standard library. Single-CPU result was PASS for AND costs, duplicate encoding, field bounds up to 128 sites, two thermal moments and all 256 subsets of the three-bit universe under affine hashing. These are finite consistency checks. The complexity-class and query conclusions use the proofs.

OpenAI Codex (GPT-6) assisted with literature search, derivation, drafting and validation.
