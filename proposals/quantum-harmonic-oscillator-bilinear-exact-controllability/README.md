# Small-control local exact reachability of the harmonic oscillator ground state with a step potential

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | proposer

## Statement

Let $H=-\partial_x^2+x^2$ on the line, with normalized real Hermite functions $\phi_j$ of eigenvalues $2j+1$, $j\ge0$. Use the single step $\mu=1_{[\pi,\infty)}$ and the mild equation $i\dot\psi=(H+u(t)\mu)\psi$, $\psi(0)=\phi_0$, with real $u\in L^2(0,T)$. Set $b_j=\langle\phi_j,\mu\phi_0\rangle$. In the space $Y$ of vectors with finite norm $\|z\|_Y^2=\sum_{j\ge0}|z_j/b_j|^2$ use the physical $L^2$ unit sphere and keep the global phase.

For every fixed $T>\pi$ and every $\epsilon>0$, is there a $\delta>0$ such that every unit vector $z\in Y$ with $\|z-e^{-iT}\phi_0\|_Y<\delta$ is exactly $\psi(T)$ for some $\|u\|_2<\epsilon$? No extra frequency control is available.

## Best known result

Integration gives $b_j=\phi_0(\pi)\phi_{j-1}(\pi)/\sqrt{2j}$ for $j\ge1$, nonzero by transcendence of the endpoint, and $b_0>0$. The derivative in interaction coordinates has entries $-i b_j\int_0^T u(t)e^{2ijt}dt$. After adjoining conjugate negative frequencies the real Fourier series on $[0,\pi]$ solves the full tangent moment problem, and extension by zero covers larger T. For shorter T the zero extension must vanish on a nonempty interval and cannot realize arbitrary Fourier data. Thus the linear threshold is inclusive. This refines the time convention in the comparison with Boussaïd and Duca §5 and says nothing decisive about nonlinear surjectivity.

For smooth bounded couplings with all derivatives bounded the ground-state flow preserves all Hermite orders, obstructing a full finite-order target neighborhood. Even potentials preserve parity. Approximate-control results need the corresponding coupling and spectral hypotheses. Beauchard–Pozzoli Theorem 2 uses an additional frequency input. The Beauchard–Laurent square-well comparison uses $x^2$ (Remark 2) since $x$ misses odd excited indices in the one-based convention.

## Why it matters

The resonant oscillator admits a transparent linear moment inversion but the step multiplier has poor regularity. A local inverse for the actual state, including the phase, would address a different issue from density of reachable states.

## How an answer can be checked

Prove the displayed assertion or give one fixed T above π and a positive control budget for which there are unreachable unit targets arbitrarily close in Y. Failure of differentiability in Y alone would not refute reachability. Global control and the nonlinear minimum time are outside this question.

## Sources

- J. M. Ball, J. E. Marsden, and M. Slemrod, *Controllability for distributed bilinear systems*, SIAM J. Control Optim. **20**(4), 575–597 (1982), https://doi.org/10.1137/0320042.
- M. Mirrahimi and P. Rouchon, *Controllability of quantum harmonic oscillators*, IEEE Trans. Autom. Control **49**(5), 745–747 (2004), https://doi.org/10.1109/tac.2004.825966.
- K. Beauchard, *Local controllability of a 1-D Schrödinger equation*, J. Math. Pures Appl. **84**(7), 851–956 (2005), https://doi.org/10.1016/j.matpur.2005.02.005.
- K. Beauchard and J.-M. Coron, *Controllability of a quantum particle in a moving potential well*, J. Funct. Anal. **232**(2), 328–389 (2006), https://doi.org/10.1016/j.jfa.2005.03.021.
- R. Illner, H. Lange, and H. Teismann, *Limitations on the control of Schrödinger equations*, ESAIM: Control Optim. Calc. Var. **12**(4), 615–635 (2006), https://doi.org/10.1051/cocv:2006014.
- T. Chambrion, P. Mason, M. Sigalotti, and U. Boscain, *Controllability of the discrete-spectrum Schrödinger equation driven by an external field*, Ann. Inst. Henri Poincaré C, Anal. Non Linéaire **26**(1), 329–349 (2009), https://doi.org/10.1016/j.anihpc.2008.05.001, https://arxiv.org/abs/0801.4893.
- K. Beauchard and C. Laurent, *Local controllability of 1D linear and nonlinear Schrödinger equations with bilinear control*, J. Math. Pures Appl. **94**(5), 520–554 (2010), https://doi.org/10.1016/j.matpur.2010.04.001, https://arxiv.org/abs/1001.3288.
- U. Boscain, M. Caponigro, T. Chambrion, and M. Sigalotti, *A weak spectral condition for the controllability of the bilinear Schrödinger equation with application to the control of a rotating planar molecule*, Commun. Math. Phys. **311**(2), 423–455 (2012), https://doi.org/10.1007/s00220-012-1441-z.
- N. Boussaïd, M. Caponigro, and T. Chambrion, *Weakly coupled systems in quantum control*, IEEE Trans. Autom. Control **58**(9), 2205–2216 (2013), https://doi.org/10.1109/tac.2013.2255948.
- K. Beauchard and M. Morancey, *Local controllability of 1D Schrödinger equations with bilinear control and minimal time*, Math. Control Relat. Fields **4**(2), 125–160 (2014), https://doi.org/10.3934/mcrf.2014.4.125, https://arxiv.org/abs/1208.5393.
- U. Boscain, M. Sigalotti, and D. Sugny, *Introduction to the Pontryagin Maximum Principle for quantum optimal control*, PRX Quantum **2**(3), 030203 (2021), https://doi.org/10.1103/prxquantum.2.030203, https://arxiv.org/abs/2010.09368.
- K. Beauchard and E. Pozzoli, *Examples of small-time controllable Schrödinger equations* (2024), https://arxiv.org/abs/2407.05698.
- N. Boussaïd and A. Duca, *$H^1$ local exact controllability of some one-dimensional bilinear Schrödinger equations* (2025), https://arxiv.org/abs/2504.16641.

## Reproduction

Codex assisted with research, reformulation and Python calibration. The accompanying checks illustrate the stated baselines and do not decide the question.

Run `python3 -B verify.py` in this directory with the dependencies imported in that file. Earlier trajectory files, where present, document the original investigation. This revision supersedes earlier claims.
