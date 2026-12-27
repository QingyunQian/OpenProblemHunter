# PC-10423 · A monitored mass field with slow memory and a spectrum-independent heating bound

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-10423) · [Derivation](proof.md) · [Work log](log.md) · [Selected research record](trace/README.md)

A vacuum pointer field implements Born reduction, with OU force spectrum and exactly computable output and residual memory overlaps. For angular bandwidth up to 10^-6 per second, the effective solid bound gives less than 0.132 pW/kg in Cu, with radiation, force and interference margins at the same setting.

Whole existence question in its stated-regime sense. The predicted lifetime and output-distinguishability time both agree with the Penrose scale to within 1.5% for frozen branches with rate at most 0.01 times the bandwidth.

This is a slow model. At the upper bandwidth the specified accuracy requires stable alternatives for lifetimes at least 10^8 seconds. The cold solid estimate uses low-energy packing, the radiation and force comparisons use conventional stationary response. No claim of rapid collapse at all masses.

## Reproduction

Run `python3 verify.py` from this directory. See [output](trace/check.txt) and [verification notes](checks.md).

Python 3 standard library arithmetic and analytic derivation.

## References

[Gravity-related heating and improved force bound](https://arxiv.org/abs/2109.14980), [exponential memory in the frozen limit](https://arxiv.org/abs/2406.18494), [radiation](https://doi.org/10.1103/PhysRevLett.132.250203), [XENONnT](https://doi.org/10.1103/2jm3-4976), [Pathfinder](https://arxiv.org/abs/1606.03637), [momentum obstruction](https://arxiv.org/abs/2209.09697).
