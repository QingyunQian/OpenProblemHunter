# PC-8409 · A spacetime Bartnik lower bound from angularly boosted collars

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008409/) · **Full solution**

The boundary metric, untrapped mean curvature vector and normal connection give a quantitative bound through a scalar optimization on the sphere. For a round metric, constant mean-curvature-vector norm $q\in(0,2/R)$ and $\omega=d\operatorname{arctanh}(P/H)$, the mass is exactly the Hawking mass. The extrinsic trace may vary and change sign.

The sharp estimate invokes [the spacetime Penrose preprint, Theorem 7.14](https://github.com/openai/math/blob/main/preprints/The-spacetime-Penrose-inequality-and-enclosing-area-September-27-2026/paper.pdf). Separate from that input, Section 5 gives a universal positive multiple under the Allen–Bryden–Kazaras–Khuri end hypotheses. See the proof for decay assumptions.

Run `python3 verify.py` with SymPy. [Recorded output](check.txt) checks the collar Einstein tensor in a local warped surface chart, the DEC jump, radius threshold and an example. Smoothing and area comparison are proved analytically.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
