# Exact local eigenstate thermalization bound under arbitrary nonlinear on-site kicks

[PC-2228](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2228) · [Prior result #3182](https://github.com/OpenRSI-Foundation/physics-commons/issues/3182) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/blob/9bf17a2481e812620cc02379faf9e650938ce0ae/problems/PC-002228-cat-chain-local-thermalization/proof.md)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

The light-cone variance estimate of #3182 survives arbitrary site-dependent diagonal phases in the kick, with no smallness assumption, breaking linear Weyl evolution. For every traceless one-site observable the bound is $O(1/L)$ in normalized mean square, uniformly in odd local dimension. Only the full Floquet spectrum is treated.

## Argument

Keep the torus chain, odd N, drift, and $B=4I+S+S^{-1}$ of #3182. Multiply its kick by $\prod_j\exp(i f_j(x_j))$ for any fixed real functions on the site grid. This includes samples $2\pi N V_j(x_j/N)$ of smooth periodic potentials, shifting the classical momentum also by $V'_j$ in the positive kick convention. No assertion of classical ergodicity for arbitrary potentials is needed.

A Weyl character with frequency and shift labels $(r,s)$ modulo N is conjugated under the drift to one with shift $s'=s+2r$. More explicitly, write the Weyl action as multiplication by $e^{2\pi i r\cdot(x+s/2)/N}$ followed by translation of the argument to $x+s$. Use integer lifts. The drift in momentum k has phase $-2\pi k\cdot k/N$ and the kick in position has phase $\pi x^TBx/N$, with $B=4I+S+S^{-1}$ and S the ring shift. The drift label rule follows by taking the difference of the two momentum phases separated by r. The quadratic kick adds $Bs'$ to r. The extra kick multiplies by a product of phase differences at sites in the support of $s'$ only. Expand that product into characters. Every resulting term has shift $s'$ and frequency $r+Bs'+h$ with h supported on that same set. This is an exact support statement even for discontinuous phases.

Start from a nonzero one-site label. If $s+2r\ne0$, after one step the outermost frequencies on both new sites are $s+2r$, with zero shift there. At each further step the outermost frequency doubles on each newly reached site, independent of every Fourier choice behind it. Until the two fronts meet this cannot vanish modulo odd N. If $s+2r=0$, the first step gives precisely $(r,0)$ with $r\ne0$, so the same argument starts one step later. Therefore for $2\le t\le\lfloor(L-1)/2\rfloor$ every evolved traceless one-site operator is orthogonal to the original one-site algebra under normalized trace. Cancellation between words cannot create a missing Fourier label.

Let $m=1+\lfloor(L-1)/2\rfloor$. Time averaging preserves every Floquet diagonal entry in any eigenbasis. Only lags zero and one contribute to the normalized squared Hilbert–Schmidt norm of the average. By Cauchy–Schwarz the eigenbasis mean square is at most $(3m-2)\|O\|_{2,n}^2/m^2$. For a position-only observable lag one also vanishes. In particular for $O=\cos(2\pi x_0/N)$ the bound is $1/(2m)$. The argument makes no small-perturbation or simple-spectrum assumption. It does not extend the longer log-N or shrinking-arc estimates of the linear model.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
