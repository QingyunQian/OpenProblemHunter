# Optimal one-electron success versus fidelity and a nine-sideband finite grid example

Heralding optical superpositions on a specified electron energy in the ideal bilateral sideband model.

I solve the one-electron success maximization at fixed fidelity by a scalar equation, including the case where the cheapest number sector misses the target. A finite Gaussian grid example has squared fidelity above .994 with success above .017 using nine input levels. The source, loss calibration and optical measurement are outstanding.

## Model and inversion

Assume a bilateral electron energy ladder with unitary downward shift $B$, optical vacuum, and interaction $\exp(gBa^\dagger-gB^\dagger a)$ for $g>0$. Normal ordering uses $BB^\dagger=I$. Conditioning on final electron energy label zero maps the initial coefficients $c_n$ on $0\le n<L$ to optical coefficients $\sqrt{p_n}c_n$, $p_n=e^{-g^2}g^{2n}/n!$. Thus for unit output $y$ success is exactly $1/(y^\dagger D y)$, $D=\operatorname{diag}(1/p_n)$, with input proportional to $D^{1/2}y$. The model neglects recoil dependence of the shift amplitude and parasitic modes.

Let $h$ be the projection of a normalized target onto the available numbers, without renormalizing. Demand $|h^\dagger y|^2\ge F$. Above $\|h\|^2$ this is impossible. At equality for nonzero $h$ use normalized $h$. Up to the target weight in the minimum-cost eigenspace of $D$ the minimum cost is $d=\min D_{nn}$.

## Interior frontier

For $\lambda<d$ put $v=(D-\lambda I)^{-1}h$. The unit direction $v/\|v\|$ has fidelity decreasing from $\|h\|^2$ to the minimum-sector weight if that weight is positive. Indeed the fidelity is $s_1^2/s_2$ with $s_j=h^\dagger(D-\lambda I)^{-j}h$ and $s_2^2\le s_1s_3$. At a crossing with $F$ this direction is optimal by

$$y^\dagger D y\ge\lambda+F/s_1$$

from weighted Cauchy-Schwarz. If the minimum-sector weight vanishes take the endpoint pseudoinverse $v=(D-dI)^+ h$. For $F$ below its normalized fidelity use $\sqrt F v/(h^\dagger v)$ plus a minimum-eigenspace vector filling the remaining norm. This saturates the same inequality at $d$. The constant-fidelity degeneracy is covered by these endpoints.

For an even cat $|\alpha\rangle+|-\alpha\rangle$ with real $\alpha=g$ the exact projected input is uniform on even numbers. Success is the even Poisson mass below $L$ divided by the count of those numbers. The missing even tail divided by total even mass is the infidelity.

## Grid with a finite envelope

Use the approximate logical zero consisting of normalized real Gaussian wavefunctions $\exp[-(x-a)^2/(2s^2)]/(\pi s^2)^{1/4}$ with $a=2j\sqrt\pi$, $-4\le j\le4$, amplitudes proportional to $\exp(-s^2 a^2/2)$. Use $s=.45,g=2.1,L=9$. The Gram matrix has entries $\exp[-(a-b)^2/(4s^2)]$. The oscillator overlap generating function for each Gaussian is

$$\sum_n h_n(a)z^n/\sqrt{n!}=\sqrt{2s/(1+s^2)}\exp\left[-\frac{a^2}{2(1+s^2)}+\frac{\sqrt2 a z}{1+s^2}+\frac{s^2-1}{2(1+s^2)}z^2\right],$$

by Gaussian integration. The example uses exact projection and inversion, with no Fock cutoff in the target normalization. This is a specified finite-energy grid, without a fault-tolerance claim. Verification can project reconstructed optical data onto the finite vector and separately bound leakage, or estimate its projector by calibrated number coherences. The physical coupling and herald detector efficiency must be measured separately.

## Sources

[Physics Commons PC-1961](https://openrsi.foundation/openrsi-physics/#commons/p/PC-1961) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/98.json)

Background abstract — Creation of Optical Cat and GKP States Using Shaped Free Electrons (https://arxiv.org/abs/2206.08828)
