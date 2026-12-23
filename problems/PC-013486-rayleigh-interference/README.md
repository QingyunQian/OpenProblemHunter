# Separating quasilocalized and background contributions to Rayleigh damping in glasses

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-13486](https://openrsi.foundation/openrsi-physics/#commons/p/PC-13486) · [Proof](proof.md) · [Verification script](check.py) · [Numerical output](check_output.txt) · [Selected command records](trace/commands.jsonl)

Three matched forcing evaluations at unchanged Hessian yield the diagonal and interference contributions $W = A + B + 2C$ to the harmonic Rayleigh linewidth. We prove a simultaneous-window commutation criterion ($`[P,H]=0`$) for channel independence, distinguish source-intervention gains from positive filtered-response ($`R_{\mathrm{soft}}`$) and mode-participation ($`M_{\mathrm{soft}}`$) partitions, and verify the entire framework in a canonical 2D polydisperse inverse-power-law ($`r^{-12}`$, $`C^2`$-smoothed) harmonic structural glass ensemble ($`N=2500`$, $M=16$ independent SWAP+MD annealed inherent structures).

## Key model-glass findings (`check_output.txt`)

- **Clean 2D Rayleigh scaling of total attenuation, but not separately of $`A, B, |C|`$:** Across $`\omega \in [0.40, 1.30]`$, total transverse attenuation obeys $`W(\omega) \propto \omega^{2.953 \pm 0.092}`$ (boxcar kernel: $`2.908 \pm 0.114`$), whereas for the baseline frozen-exterior zero-net-translation soft mask ($`R=2.5`$, $`\lambda_{\mathrm{th}}=9.5`$, mean rank $208.8 = 4.18\%$ of $2N$ DOF), $`A(\omega) \propto \omega^{2.588 \pm 0.139}`$, $`B(\omega) \propto \omega^{2.708 \pm 0.176}`$, and $`|C(\omega)| \propto \omega^{2.244 \pm 0.282}`$ are systematically shallower and cancel destructively to restore $\omega^3$ in $W$, while the positive partitions scale steeply ($`\alpha_{R_{\mathrm{soft}}} = 3.801 \pm 0.203`$, $`\alpha_{M_{\mathrm{soft}}} = 3.926 \pm 0.186`$).
- **Order-unity destructive interference and real-glass sign reversal:** At baseline, $`2 c_C / (c_A + c_B) = -0.4577 \pm 0.0784`$ (boxcar $-0.4674 \pm 0.0869$; sample-level mean $`\langle 2|C|/(A+B)\rangle = 0.3858 \pm 0.0307`$; $`\|PK(1-P)\|_F/\|K\|_F = 0.2552 \pm 0.0107`$). Consequently, isolated soft forcing $A/W = 0.9767 \pm 0.1014$ exceeds forward soft restoration $`(A+2C)/W = +0.1326 \pm 0.1402`$ by $7.4\times$ (reversing sign to $-0.0902$ at $\omega=0.40$, and reversing at the ensemble level to $-0.130$ with $9/16$ negative samples at $`\lambda_{\mathrm{th}}=12.5`$), while $`R_{\mathrm{soft}}/W = 0.2112 \pm 0.0380`$ and $`M_{\mathrm{soft}}/W = 0.1503 \pm 0.0395`$.
- **Sensitivity sweeps and matched random local masks:** Across radius $R \in \{2.0, 2.5, 3.2\}$, threshold $`\lambda_{\mathrm{th}} \in \{8.0, 9.5, 11.0, 12.5\}`$, rank $r \in \{40, 120, 250, 450\}$, and SVD tolerance $`\tau_{\mathrm{svd}} \in \{10^{-6}, 10^{-3}, 10^{-1}\}`$, the soft mask shows strong physical enrichment over matched random local zero-net-translation masks: at $R=2.5, r=120$, $`c_A`$ is $11.79\times$ larger than random-site masks (`R1`), $6.49\times$ larger than same-site random-direction masks (`R2`), and $12.65\times$ larger than random local eigenmode masks (`R3`), while $`|2C/(A+B)|`$ is $5.08\times$ larger than `R1` ($`0.3729`$ vs. $`0.0735`$) and $6.26\times$ larger than `R2` ($`0.0596`$).

## Sources and relation to previous results

No earlier Physics Commons solution was found. This submission builds on the microscopic harmonic sound-attenuation formalism and 2D polydisperse inverse-power-law glass benchmark of:

- [Sound Attenuation in Glasses (Szamel & Flenner, J. Chem. Phys. 163, 050903, 2025)](https://arxiv.org/abs/2505.04026)
- [The origin of sound damping in amorphous solids: Defects and beyond (Flenner & Szamel, Sci. Adv. 11, eadu6097, 2025)](https://pmc.ncbi.nlm.nih.gov/articles/PMC11988416/)
- [Microscopic analysis of sound attenuation in low-temperature amorphous solids reveals quantitative importance of non-affine effects (Szamel & Flenner, J. Chem. Phys. 156, 144502, 2022)](https://arxiv.org/abs/2107.14254)
- [Zero-temperature glass transition in two dimensions (Berthier et al., Nat. Commun. 10, 1508, 2019)](https://www.nature.com/articles/s41467-019-09512-3)
- [Elastic moduli fluctuations predict wave attenuation rates in glasses (Kapteijns et al., J. Chem. Phys. 154, 081101, 2021)](https://arxiv.org/abs/2008.08337)

## Reproduction · December 2026

Run `python3 -I -W error check.py` (Python 3.10+, NumPy, SciPy; optional `--workers N` to match available CPU cores). The calculation is deterministic across worker counts and reproduces `check_output.txt` exactly with zero warnings and all assertions passing. There is no official checking program for PC-13486.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
