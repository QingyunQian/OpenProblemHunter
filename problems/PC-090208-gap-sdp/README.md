# PC-90208 · Convergence of the local translation-invariant gap SDP

**Full solution.** Under the assumptions of [Liang Yan's problem #2181](https://github.com/OpenRSI-Foundation/physics-commons/issues/2181), the nearest-neighbor hierarchy of [Rai et al.](https://arxiv.org/html/2411.03680v3) converges to the periodic thermodynamic gap. For all sufficiently large levels the error is at most $C(\log n)/n$ for a model-dependent constant. [Official assignment](https://github.com/OpenRSI-Foundation/physics-commons/issues/2181#issuecomment-7800315250) · [Catalogue entry 058](https://github.com/jgmcm/problems/blob/main/catalogue/problems/058_lti_sdp_gap_hierarchy_completeness.txt) · [Background on matrix product states](https://arxiv.org/abs/2011.12127).

## Review

The [proof](proof.md) works directly with the dual of the specified hierarchy. Sections 3 and 4 are the main steps. The gluing map connects the inner virtual indices across an arbitrarily long exterior MPS segment and stores the outer indices in a spectator space. A second use of infinite-volume uniqueness upgrades the buffer error to a bound proportional to the input energy density. This upgrade matters even for input densities exponentially close to the ground state. The argument uses uniqueness on the infinite chain, including states that break translation invariance.

## Reproduction of finite controls

Run in this directory with Python 3 and its standard library.

~~~sh
python3 -IS check.py > replay.txt
diff -u output.txt replay.txt
sha256sum -c SHA256SUMS
~~~

[check.py](check.py) tests Section 3 using four physical symbols and a two-dimensional virtual space. Its matrix units have nonuniform weights and a transfer channel with a nonzero subleading eigenvalue. The program works in the unnormalized frame so that all checks of squared norms and local support involve exact rationals. It applies both buffer duals, checks the two seams and internal bonds, and rejects a deliberately incorrect virtual index. [Reference output](output.txt).

The controls check the map on finite samples. The all-level conclusion is analytic and requires expert review. [Log](log.md) · [Selected research record](trace/README.md).

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian). Text and data under CC BY 4.0, code under Apache-2.0.
