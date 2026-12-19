# How source discreteness can separate binary rate, mass scale and evolving scatter

[PC-14509 · Redshift evolution of supermassive black hole binaries from pulsar timing and galaxy maps](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14509) · Partial result

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver  
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

For circular GW-driven binaries, even separate measurements of shell intensity and shot power leave an exact direction mixing rate, mass and scatter. I derive a third-cumulant contrast that removes this degeneracy and a precision criterion using the covariance of the three log moments. In the example this gives a minimum rate ratio of about 1.74 at three standard deviations.

A source is weighted differently by its instantaneous intensity and by its residence time. Those exponents make the log Poisson cumulants a quadratic at three odd integers. Extrapolating it to zero recovers the merger rate.

This is a shell-level identifiability and design result. It requires known or bounded mass-ratio moments, response and selection. The added third cumulant needs information beyond the specified two-point summaries, and no PTA reach or actual detection is claimed.

[Proof and sources](proof.md) · [Code](check.py) · [Saved output](output.txt) · [Work log](log.md)

Run the following with assertions enabled in this directory.

    python3 check.py

The reference environment is Python 3.12 on CPU with NumPy 2.5.5 and SciPy 1.18.1 available. Calculations in the note are derived or illustrative unless a measurement is explicitly attributed. Codex assisted with research, writing and checks.

## References

- [Sah and Mukherjee, A formalism of nano-Hertz gravitational waves and galaxy cross-correlation](https://arxiv.org/abs/2407.11669)

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
