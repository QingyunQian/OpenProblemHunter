# Modulo-three Poisson defect law in a narrow hard-disk channel with a two-sided return estimate

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90981) · [Proof](proof.md) · [Reviewer request](https://github.com/OpenRSI-Foundation/physics-commons/issues/9468#issuecomment-8110810209)

We prove affirmatively that there exists a unique constant $c = (c_A + c_B)/3 \in (0, \infty)$ (numerically $c \approx 9.91$, with $c_A \approx 15.12$ and $c_B \approx 14.61$) such that for every fixed $x \in \mathbb{R}$ and both $j \in \{1, 2\}$,

$$\lim_{k \to \infty} R_{k, j}\!\left(\frac{\log(6k) + x}{\Delta}\right) = \frac{E_j(c e^{-x})}{E_0(c e^{-x})}.$$

## Revision

I retained the two residue limits. In Lemma 6.1 I inserted exact bulk returns on both sides before taking the limit. Equation (3.7) gives an integrable envelope for the three necessary open words. Here $m_0=\max(8,\lceil 32/c_Q\rceil)$ counts individual steps. The double resolvent in the lower right block gives bounds $O(e^{9p})$ in (6.4) and $O(e^{11p}\rho_1^N\Lambda(p)^N)$ in (7.1).

## Reproduction

Run `python3 verify_cones.py` with assertions enabled for exact rational checks of the three open-word certificates. See [output](cone_output.txt). Run `python3 verify_all.py` with NumPy and SciPy for the original seven verification suites. Those finite and numerical diagnostics do not prove the operator limits.

[Output](verification_output.txt) · [Research log](log.md) · [Original record](trace/)

The linked file is a retrospective summary. No fuller publishable export of the discovery session is present in the materials available for this revision. The verification output records a reproducibility check only.

Run `sha256sum -c SHA256SUMS` to check the archived files.
