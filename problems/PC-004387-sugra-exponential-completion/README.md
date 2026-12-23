# PC-004387: Higher-Multiplicity Tree-Level Obstruction for Non-String Exponential Four-Point Amplitudes in 4D $`\mathcal{N}=8`$ Supergravity

**Problem:** Physics Commons `PC-004387` (*Higher-multiplicity tree-level completion of non-string exponential four-point amplitudes in $`\mathcal{N}=8`$ supergravity*).

**Result:** **Obstruction / complete classification of the product-reconstructed family.** Allowing unbounded spin and arbitrary degeneracy at each massive level, **no non-string massive member** of the product family $`A_4^S(s,t,u) = \frac{\kappa^2}{stu} \prod_{\sigma_j \in S} \frac{(\sigma_j+s)(\sigma_j+t)(\sigma_j+u)}{(\sigma_j-s)(\sigma_j-t)(\sigma_j-u)}`$ admits a meromorphic tree-level completion to generic five-point or six-point kinematics obeying crossing, $`\mathcal{N}=8`$ supersymmetry, massless factorization, and consistent positive-norm massive-pole factorization. The only surviving members are pure two-derivative $`\mathcal{N}=8`$ supergravity ($`S = \emptyset`$) and the closed superstring Virasoro–Shapiro amplitude ($`S = \sigma_1 \mathbb{Z}_{>0}`$).

## Key Findings

1. **Invisibility to the Collinear Master Equation & Exact Rational 5-Point Construction (Theorem 1):**
   - Formal odd-zeta substitution $`\zeta_{2k+1} \mapsto \sum_j (\sigma_1/\sigma_j)^{2k+1}`$ in the closed superstring single-valued expansion passes all massless-factorization, crossing, $`\mathcal{N}=8`$ SUSY, and six-scalar parity tests at all multiplicities $`n \ge 4`$ and all EFT orders.
   - Explicitly at 5 points, we construct over exact $`\mathbb{Q}`$ the two-parameter rational MHV superamplitude $`\mathcal{M}_5^{\mathrm{1-level}}(c_5, c_6)`$ extending the one-level benchmark $`A_4^{\mathrm{one}} = \frac{\kappa^2}{stu} + \frac{2\kappa^2}{(\sigma-s)(\sigma-t)(\sigma-u)}`$ with exact $`S_5`$ crossing, all 10 massless pole factorizations, exact leading Weinberg ($`S^{(0)}`$) and subleading Cachazo–Strominger ($`S^{(1)}`$) soft graviton theorems, and exact spurious-pole cancellation on $`s_{12} = \sigma`$—yet it fails massive-pole factorization for every $`(c_5, c_6) \in \mathbb{C}^2`$.
2. **Model-Independent 5-Point & Direct 6-Point Full-Factorization Obstruction (Theorem 2):**
   - Whenever $`\exists\,\sigma_b \in S`$ with $`\sigma_1 + \sigma_b \notin S`$ (including $`S = \{\sigma\}`$ and all finite $`N`$-level products), $`\operatorname{Res}_{t=\sigma_b}\operatorname{Res}_{s=\sigma_1} A_4^S \neq 0`$.
   - On the lowest massive pole $`s_{12} = \sigma_1`$ of $`\mathcal{M}_5`$—and independently of $`\mathcal{M}_6(1^-,2^-,3^+,4^+,5^+,6^-)`$ using only $`s_{123}=0`$ and $`s_{12}=\sigma_1`$—the crossed pole $`s_{15}=\sigma_b`$ (resp. $`s_{13}=\sigma_b`$) pinches the $`SO(3)`$ decay sphere at the non-spectrum threshold $`s_{34} = \sigma_1 + \sigma_b \notin S`$ (resp. $`s_{456} = \sigma_1 + \sigma_b \notin S`$) and enters the interior of the real physical $`2 \to 3`$ / $`2 \to 4`$ decay sphere for $`s_{34}, s_{456} > \sigma_1 + \sigma_b`$.
   - Vanishing of the Picard–Lefschetz monodromy for all $`(J, M)`$ (or physical-angle $`L^2(S^2)`$ convergence) forces $`\operatorname{Res}_{s_{15}=\sigma_b}\operatorname{Res}_{s_{12}=\sigma_1} \mathcal{M}_5 \equiv 0`$ (resp. $`\operatorname{Res}_{s_{13}=\sigma_b}\operatorname{Res}_{s_{12}=\sigma_1} \mathcal{M}_6 \equiv 0`$), contradicting its nonzero massless-factorization residue and forcing additive shift closure $`S + \sigma_1 \subset S`$ without assuming finite spin.
3. **Weierstrass Gamma-Shift Collapse & Quantitative Spin-2 Ghost Bound (Theorem 3):**
   - For any shift-closed locally finite spectrum $`S`$ with $`G' = (S \setminus (S+\sigma_1)) \setminus \{\sigma_1\} \neq \emptyset`$ and $`\alpha_* = \min_{g \in G'} g/\sigma_1 > 1`$, the lowest massive residue collapses to $`\frac{\kappa^2}{\sigma_1^2}\prod_{g\in G'}\bigl(1 + \frac{1-z^2}{4\alpha_g(\alpha_g-1)}\bigr)`$, whose spin-2 partial-wave coefficient obeys $`c_2(S) \le -\frac{1}{6\alpha_*(\alpha_*-1)} < 0`$ (massive spin-2 ghost). Hence $`G' = \emptyset`$ and $`S = \sigma_1\mathbb{Z}_{>0}`$.
4. **Non-Meromorphic Spin-Resummation Escape Hatches (Theorem 4):**
   - Local spin-$`J`$ derivative resummations $`\sum c_J r_5^J P_J(z_5)`$ diverge exponentially inside physical $`2 \to 3`$ scattering above $`s_{34} = (4 + 2\sqrt{2})\sigma \approx 6.8284\,\sigma`$ (Bernstein-ellipse radius $`\rho = 3 + 2\sqrt{2}`$), while fixed-$`z_5`$ resummations introduce non-simple poles $`1/(\sigma - s_{34})^J`$ and a non-Mandelstam spurious pole $`s_{25} + s_{34} = \sigma`$.

## Reproduction

Pure Python 3 standard library only (zero third-party dependencies):

```bash
python3 -IS verify_all.py
```

Expected runtime: ~20s (`ALL 6 STAGES PASSED`). Full logged output is stored in [`verification_output.txt`](verification_output.txt).

## Files

- [`proof.md`](proof.md) — Complete mathematical proof of Theorems 1–4.
- [`verify_all.py`](verify_all.py) — Standalone pure-stdlib exact rational + Cauchy-deformed verifier (Stages 1–6).
- [`verification_output.txt`](verification_output.txt) — Exact output from `python3 -IS verify_all.py`.
- [`log.md`](log.md) — Chronological research and verification log.
- [`trace/session_trajectory_redacted.jsonl`](trace/session_trajectory_redacted.jsonl) — Redacted AI session trajectory.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | https://github.com/QingyunQian | QingyunQian | solver
