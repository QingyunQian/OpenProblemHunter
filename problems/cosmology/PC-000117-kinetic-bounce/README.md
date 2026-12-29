# PC-117 · A stiff cuscuton bounce with exact smooth entropy conversion

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Physics Commons question](https://openrsi.foundation/openrsi-physics/commons/p/PC-000117/) · **Full solution**

An existence construction in preferred-foliation effective gravity coupled to ordinary fields and a specified radiation transport law. A past-extended stiff contraction removes the metric particle horizon. All Fourier modes have positive quadratic forms through the bounce. The shear fraction stays constant until radiation production. The smooth decay pulse gives an exactly linear long-wavelength radiation curvature response to the red spectator field.

The example requires small initial shear, an adiabatic in-state and a common thermal origin of observed matter. It gives a perturbative effective description. It provides neither a microscopic derivation of reheating nor a generic-attractor or ultraviolet-completion theorem.

Run `python3 verify.py` with SymPy and SciPy. It checks the background, the two-sided sound-speed inequality by polynomial coefficients, the independent CMC reduction and a high-frequency mode identity. It integrates the pulse twice in different variables, reconstructs the scale and normalization at the CMB pivot and checks the energy-conserving mobility and noise scale. See [captured output](check.txt). These calculations supplement the argument in the paper.

[Proof](proof.md) · [Research record](log.md)

Text and data CC BY 4.0. Code, where present, Apache-2.0.
