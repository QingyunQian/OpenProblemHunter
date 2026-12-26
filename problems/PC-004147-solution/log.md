# PC-4147 · Method and checks

The analysis separates the kinetic bound, the finite-lag DMFT input and the large-time caging input. The analytic normalization was checked by two integration formulas, and the code was reviewed separately for the exclusion of the visited volume and handling of repeat collisions. Recompilation reproduced the first 16 blocks at dimension 8 and first block at dimension 48 byte for byte on the same CPU environment. An independent method generates all possible obstacle centers in a bounded shell in dimension 8. The dimension fits in the last section deliberately include the cases where the nominal linear interval misses the theoretical value.

The fast check reads the archived block means. To regenerate all blocks in a working copy run `bash reproduce.sh` from this folder.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/90be284360fe3c0cb51f8b80bc91cb836df762f3/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
