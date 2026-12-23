# PC-90149 · How fast does optimal joint success vanish?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

[Main proof](rates.md) · [Threshold and critical window](proof.md) · [Finite checks](verify.py) · [Run log](log.md) · [Selected commands](trace/README.md)

In [Ruxuan Chen's clock experiment](https://github.com/OpenRSI-Foundation/physics-commons/issues/1636) the estimator sees only four syndrome bits in each round. It must recover both continuous frequencies to within $1/T$, uniformly over unknown phases. [Zhang and Cui, #2026](https://github.com/OpenRSI-Foundation/physics-commons/issues/2026) give the sharp threshold $\kappa_*$ and a Gaussian critical window. We study the decay on the entire subcritical interval.

Put $\rho=345888/6900025$, $b=J_0(1)$ and define

$$
\kappa_c=\frac{2}{\rho b},\qquad
\kappa_*=\frac{2}{\rho\sqrt{1-b^2}}.
$$

The **new result** is that for every fixed $0<\kappa<\kappa_*$,

$$
1-R_T(\kappa)=T^{-D+o(1)},\qquad
D=(1-\kappa/\kappa_c)_+^2+(1-\kappa/\kappa_*)^2.
$$

The first term turns off strictly below the recovery threshold. A packing with separate carrier and modulation indices gives the converse using nested moments. A change of measure gives achievability for a single estimator. Near collisions the proof changes only the carrier amplitude, avoiding any assumption that the sidebands are mutually orthogonal.

## Reproduction

Use Python 3.10 or newer with the standard library, in this directory. Run the following commands.

```sh
sha256sum -c SHA256SUMS
python3 -IS verify.py
python3 -OIS verify.py
```

Both Python runs should reproduce [this output](verification_output.txt). No network or external package is required. The script enumerates 64 error patterns, checks both fixed marginals and the observed Fisher information, and bounds the threshold and scan margins with rational arithmetic. It tests exact and near frequency collisions, a shared spectral line, the auxiliary-law inequalities and examples of both optimizing moment regimes. The asymptotic proof is analytical.

## Sources and attribution

- [Official problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90149) and [the proposer’s one-round demo](https://github.com/Csusheu/qec-correlation-clock/blob/d9390c1779d46d0a8e1ccd7c587fd4c2d74d83e2/demo.py). The demo gives the total variation baseline only.
- [Zhang and Cui's earlier public solution](https://github.com/DelicateNorman/pc-90149/blob/423fb1467f663941be5a348ae4a35c33e824eb35/proof.md) for the threshold and limiting critical window. The companion note independently reaches those limits using a first-sideband final decision.
- [NIST DLMF §10.12](https://dlmf.nist.gov/10.12) for the Bessel generating function.
- OpenAI GPT-6 (Codex) assisted with the derivation, checks and drafting.
