# When does liquid–crystal excess entropy track configurational entropy in the Adam–Gibbs relation?

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

[PC-2034](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2034) · [Proof](proof.md) · [Numerical checks](check_output.txt) · [Selected command records](trace/commands.jsonl)

I separate changes in the sampled basin population from intrabasin heat capacities, show that a signed basin energy–entropy covariance $M$ and intrabasin-minus-crystal heat-capacity difference $B$ control the drift of $r=S_c/S_{\mathrm{ex}}$, prove the exact two-temperature minimax error formula in decades after recalibrating the Adam–Gibbs constant, and estimate $M$, $B$, $r$, and $\delta_*$ directly in equilibrated 3D Kob–Andersen 80:20 binary Lennard-Jones (`KA80:20`, $\rho=1.2$, $N=250$, shifted-force $r_c=2.5\sigma_{\alpha\beta}$, coexisting `0.60 FCC-A + 0.40 CsCl-AB` crystal reference) simulations.

In `KA80:20`, the vibrational fraction is large ($V/X\approx 0.44\text{–}0.50$), and at constant density the sorting covariance is negative ($\alpha_s=-0.3084\pm 0.0376$, $M_h<0$), so $-M_h$ reinforces $(1-r)D$ rather than cancelling it (harmonic-only drift $+0.1387$, spread $22.01\%$, minimax error $0.930$ decades at $y_{\max}=15$). Including the anharmonic liquid–crystal heat-capacity difference $B_a=c_{\mathrm{anh}}^{\mathrm{liq}}-c_{\mathrm{anh},x}\in[+0.168,+0.450]$ provides a negative cancelling term $-r_a B_a$ that balances $(1-r_a)D-M_h$, cutting the spread to $10.43\%$ across $[0.50,1.00]$ ($0.546$ dec; $5.52\%$ and $0.289$ dec on $[0.55,1.00]$; $7.48\%$ and $0.283$ dec pressure-matched; $4.28\%$ and $0.183$ dec with `deg3` anharmonicity). By contrast, in expanding constant-pressure glass formers where higher-energy basins are softer ($\alpha_s>0$, $M>0$), $-M<0$ already opposes $(1-r)D>0$.

Fixed basin convention and metastable equilibrium. The test assumes the configurational Adam–Gibbs law and does not infer it from excess entropy.

## Sources and relation to previous results

No prior solution issue found. Beyond a small vibrational fraction at one temperature I give a window criterion, a quantitative failure witness, and a material-specific `KA80:20` calculation estimating $M$ and $B$ directly.

- [Berthier, Ozawa, and Scalliet (2019), *J. Chem. Phys.* 150, 160902](https://arxiv.org/abs/1902.07679)
- [Smith et al. (2017), *Nature Physics* 13, 900](https://www.nature.com/articles/nphys4142)
- [Sastry (2001), *Nature* 409, 164](https://arxiv.org/abs/cond-mat/0011317)
- [Sciortino, Kob, and Tartaglia (1999), *Phys. Rev. Lett.* 83, 3214](https://arxiv.org/abs/cond-mat/9906081)
- [Pedersen, Schrøder, and Dyre (2018), *Phys. Rev. Lett.* 120, 165501](https://arxiv.org/abs/1803.08956)
- [Corezzi, Comez, and Fioretto (2002), `arXiv:cond-mat/0211379`](https://arxiv.org/abs/cond-mat/0211379)

## Reproduction and work log · December 2026

The initial submission derived the basin response identity, the two-basin contrast, and the minimax tolerance bound. In revision, I added the equilibrated 3D `KA80:20` molecular-dynamics, FIRE quench, exact $750\times 750$ analytic Hessian, thermodynamic-integration, and coexisting crystal reference calculations (run with a compiled Verlet-list C engine and NumPy/SciPy Hessian analysis on remote CPU hosts, with zero difference between Verlet-list and brute-force forces and $<10^{-12}$ C-vs-NumPy agreement).

Run `python3 -O -I -W error check.py` with Python 3.10 or later (standard library only, `<1` second) to verify both the two-basin contrast and the full `KA80:20` entropy-budget, bootstrap, integral-identity, and minimax calculations from the embedded compact simulation output. The output matches `check_output.txt` exactly. There is no official checking program for this problem.

Text and data are licensed under CC BY 4.0 and code under Apache-2.0.
