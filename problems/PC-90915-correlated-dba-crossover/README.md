# PC-90915 · DBA candidate formula with 25 two-class crossover pairs, exact tie tests and a resonant-core correction

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Problem](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90915) · [Proof](proof.md) · [Research log](log.md) · [Original evidence](trace/)

**Partial result.** For the prescribed candidate formula I reduce the nine labeled classes to $O(N^2)$ rows and give explicit finite inequalities for all 36 non-strict pair sets. Across the allowed parameters exactly 25 pairs can be the only two minimizing classes. Rational interval certificates give transverse crossings for all 25. The other 11 pairs require at least one more minimizer whenever they tie at the minimum. The old exclusion of D-MRH with L-SE is false. At $N=4$, $\rho=99/100$, $\alpha=1/100$, $(\tilde\delta,\tilde g,\tilde\beta)=(299/3500,-23/35,35)$ those classes alone attain 7. I retain the static activation formula and extend it to arbitrary resonant subsets.

Partial result on the candidate classification and the static resonance problem. The 25/11 count concerns ties with exactly two minimizing labels somewhere in parameter space. The non-strict sets also include plateaus and multiple ties. I withdraw the identification of the exact quantum exponent with the candidate, the strict exclusion of flickering resonance and the previous general threshold table. Matching dynamical bounds and access to resonant configurations remain open.

A window of detunings contains a narrower resonant core. Under the static donor Gaussian law the full core has probability $\theta^{N-1}e^{-I_{\rm FR}^{(1)}L+o(L)}$. Its equilibrium-weighted drain scale for order-one occupation is $\theta^N e^{-I_{\rm FR}^{(1)}L+o(L)}$. The former typical-detuning cap fails. Core weight alone gives no dynamical first-passage exponent, including for $N\le\alpha<2N-1$.

## Reproduction

Run `python3 verify_all.py` from this directory with Python 3, NumPy and SciPy. The revised tests use NumPy and exact rational arithmetic. The original dynamics calculations are archived in the [earlier version](https://github.com/QingyunQian/OpenProblemHunter/tree/d838ef777bf21422f9eb5e72a28c6b69cfd23de6/problems/PC-90915-correlated-dba-crossover). See [verification output](verification_output.txt). The log and trace describe earlier work. The current claims are those in the revised proof.

## References

The candidate is the one in [PC-90915, issue 7892](https://github.com/OpenRSI-Foundation/physics-commons/issues/7892). The separate [submission 9116](https://github.com/OpenRSI-Foundation/physics-commons/issues/9116) concerns the slow-bath regime. The reviewer identified the resonant-core error and the missing boundary argument. [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9164#issuecomment-8106320349).

- https://github.com/OpenRSI-Foundation/physics-commons/issues/7892
- https://github.com/OpenRSI-Foundation/physics-commons/issues/9116
- https://pmc.ncbi.nlm.nih.gov/articles/PMC4104919/
- https://doi.org/10.1073/pnas.1316519111
- https://pmc.ncbi.nlm.nih.gov/articles/PMC4333612/
- https://doi.org/10.1021/ar500271d
- https://pmc.ncbi.nlm.nih.gov/articles/PMC6591729/
- https://doi.org/10.1146/annurev-physchem-042018-052353
- https://doi.org/10.1039/c4fd00106k
- https://arxiv.org/abs/1505.00645
- https://arxiv.org/abs/2607.15785
