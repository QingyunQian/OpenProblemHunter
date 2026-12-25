# PC-7541 · Method and checks

Write the mean on imaginary momenta as a scalar Laplace integral. Invert its Volterra kernel for a rational target whose cubic factor has a quantitative Hurwitz margin. Use three cancellations to obtain weighted L1 control and automatic vanishing of the first time moment. Pass to a dense layer family with the cancellations exact, and provide a rational enumeration with a checkable stopping test. Verify the algebra and standard normalization symbolically.

## Explicit construction and sharp lower bound

The first archive [at the original commit](https://github.com/QingyunQian/OpenProblemHunter/tree/5bbf391b2b98013544d2fb0cc8ef6f087723e599/problems/PC-007541-solution) contains the [analytic existence argument](existence.md). The new [proof](proof.md) supplies the weights and a sharp obstruction for all smaller maximum indices.

After factoring out the three required roots, the symbol is linear in the free polynomial. Look for positive real part after removing the double zero and rotating the phase with a rational function. A linear program on a frequency grid suggested a quadratic factor. Simplification gave the rational example. The grid played no role in certifying it. To test sharpness, parameterize the shorter family by a line segment and track possible unstable zeros. Two overlapping parameter intervals suffice, each with a fixed contour. Use a uniform chord error on the imaginary axis and the rectangle edges, a Bessel rotation for the high-frequency tail and integer enclosures at each node. The second implementation works directly from the layer weights using ball arithmetic and local Taylor models.

The main command runs the original algebra checks and the integer certificate. To check the sharp theorem alone, run `python3 -IB layers.py`. For the supplementary validation and plot use `python3 -IB balls.py` and `python3 -IB figure.py` with python-flint 0.9.0. Expected outputs are three positive tests with 39, 24 and 53 Taylor segments and 15 small root enclosures. Use Python without optimization so all assertions run. The exploratory searches used SciPy, NumPy, SymPy and mpmath.

[Official snapshot](https://github.com/OpenRSI-Foundation/openrsi-physics/tree/e5196e01eccd5c497b9ec73f8e0fe27a9a554a04/data) · [Dated activity](trace/activity.jsonl)

Developed with Codex. This is one problem from a shared session.

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
