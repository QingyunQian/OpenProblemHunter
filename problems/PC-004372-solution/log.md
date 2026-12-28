# PC-4372 · Method and checks

A large spacelike displacement can leave all forbidden cuts below threshold. I separated temporal and spatial radii and moved the contour only in the convolution kernel. Reachability in an approximate causal graph quantifies separation from one representation. Combining a translated cap and swept wall estimate with smooth cutoff bounds gives distribution-level control. The script tests every cut graph and an exact shell path at three heights.

## Fourier correction on 2026-12-26 UTC

The [earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/f4c00b41c1770a9231c39ef145b4b23ecb741fbf/problems/PC-004372-solution) combined the all-incoming real energy sign with the all-outgoing Fourier transform. That selected the wrong allowed left group at the stated center and put the shell arc below the cut. The [source](https://arxiv.org/pdf/2502.13021#page=4) fixes all-outgoing momenta before Eq. (1.2). Equations (3.7)–(3.12) then require the final pair on the left and positive $`\operatorname{Im}s`$. I corrected the center to $`S_*^0=-3`$ and the arc to $`S^0=-3-i\eta`$. The new checks test both real energy signs, $`\operatorname{Im}s/\eta=6`$ and the maximum real exponent per $`\eta`$ at unit causal time, which equals $`-1`$. The spatial excursion, contour margins and comparison to the centered ball are unchanged.

The revised [check](check.py) ran with Python 3.12.3 and NumPy 2.2.6 on a single CPU thread. The [correction record](trace/correction.jsonl) supplements the original events. See [output](output.txt) for the numerical results.

[Catalog](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/26dc5bb839fed06143ad3f3d34900aaf1905bc3a/data) · [Research events](trace/activity.jsonl)

Developed with Codex. Dates are UTC. This problem shared a session with other research.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## Revision of 28 December 2026

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9193#issuecomment-8106675403). This compares inversion certificates only. An intrinsic advantage over anisotropic Gaussians remains open.

OpenAI Codex assisted with this revision. The earlier record in this directory describes the original work.
