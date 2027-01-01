# PC-4763 · Conditional limits on distinguishing a steady component from faint flares in 3C 279

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physical existence and separability of a distinct quiescent gamma-ray background in flat-spectrum radio quasars](https://openrsi.foundation/openrsi-physics/commons/p/PC-004763/)

**Partial result**

For a completely unrestricted extra population of coordinated faint emitters, equality with a steady component holds by construction. For independent Poisson arrivals a new duration-sensitive total-variation bound and a two-color covariance test quantify sensitivity to the allowed parent distribution. The much stronger singleton rate requirement is evaluated explicitly and is not observationally justified.

Partial identifiability analysis for 3C 279. The exact degeneracy allows the faint process to change. Discrimination for a common, physically calibrated flare law remains open.

## Reading and checking the result

[Proof](submission/solution.md) · [Verification notes](check_output.txt) · [Research log](log.md) · [Session](trace/session.md)

The derivation is supplemented by a [reproduction program](rates.py) and remote CPU output.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-004763/)

- [Official PC-004763 statement and source notes](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/238.json).
- [Meyer et al., Sec. 2.1 and Table 3](https://arxiv.org/pdf/1902.02291), [Pacciani on temporal clustering](https://arxiv.org/abs/2104.01265) and [flare luminosities and durations](https://arxiv.org/abs/2507.03494).
- [Malyshev and Hogg on faint-source photon statistics](https://arxiv.org/abs/1104.0010).

## Prior work on this problem

Meyer et al. estimate a quiescent level for 3C 279. Pacciani studies flare populations and incompleteness. Multiphoton statistics for unresolved sky sources are established. I compare entire marked arrival laws at one variable source, exhibit a pathwise equal-likelihood construction and bound finite-sample discrimination for independent subthreshold events. The issue search returned a source-note challenge for this ID and no earlier solution.
