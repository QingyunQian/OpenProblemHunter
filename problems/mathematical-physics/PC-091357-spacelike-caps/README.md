# PC-91357 · The two spherical cap conditions force a ball

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-091357/) · **Full solution**

**Yes.** In three dimensions, positive offset and the two stated cap laws imply a ball with coincident centers, even for a nonsmooth convex solid. The key step is a wave duality argument on the graph of the reciprocal radial function. The unknown center displacement drops out through the exceptional Legendre degree.

Run `python3 verify.py` with SymPy installed. [Recorded output](check.txt) includes exact polynomial checks through degree 24, the two flux identities and the ball calibration. These are consistency checks. The argument for all modes and the construction for a Lipschitz graph are analytic.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
