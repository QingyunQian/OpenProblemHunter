# A sharp common-profile ceiling for local Hubble fits with density and velocity caps

[PC-15122 · Contribution of the proposed local supervoid to the Hubble tension](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15122) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

The pointwise largest enclosed deficit consistent with compensation, radial density boxes and nested flow constraints is attainable by one profile. It simultaneously maximizes all positive-weight redshift slopes in the stated model. For the stated 70 Mpc compact example the ceiling beyond 100 Mpc is 0.0201 percent, rounded up.

Express cumulative deficit in enclosed volume coordinates. Forward and backward slope constraints turn all radial upper limits into cones whose lower envelope also maximizes the potential contribution.

A 70 Mpc compensation radius is an illustrative hard support hypothesis. The fitted scale in the cited CosmicFlows analysis does not impose such a boundary. This calculation excludes only a specified class and makes no joint observational fit.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Stiskalek, Desmond and Banik, Testing the local supervoid solution with direct distance tracers](https://arxiv.org/abs/2506.10518)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
