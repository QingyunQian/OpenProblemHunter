# A finite-volume exponential tail certificate for staggered magnetization

[PC-90588](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90588) · [Prior result #5156](https://github.com/OpenRSI-Foundation/physics-commons/issues/5156) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/ad3455591c2a852beaded82de15e344cdb05e3c1/problems/PC-090588-neel-patch-upper)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

The field certificate from #5156 implies a finite-torus Chernoff bound and a tail estimate for the sublattice total spin. In the limit the upper bonus tightens to (0.4196−0.000047/0.461604)²/3, below 0.05866. The main lower-bound milestones remain open.

## Argument

Write $N=L^2$, $X=M_z/N$, $e_L=E_0(H_L)/N$ and use the previously certified inequality of [#5156](https://github.com/OpenRSI-Foundation/physics-commons/issues/5156),
$$
 H_L/N\ge h X-(B+ch)I,\qquad
 B=0.668,\quad c=0.4196,\quad h=0.461604 .
$$
This is for the spin-half normalization and the even tori admitting the translated patch. The only energy input at infinity is the variational upper bound $e_\infty\le -0.668047$ from [Chadha et al.](https://arxiv.org/abs/2611.03241), as used in #5156. Our finite-size result can use any valid finite-volume upper energy in place of $e_L$.

### Exponential tilting at finite L

Put $c_L=c+(B+e_L)/h$. In the singlet ground state let $Z(t)=\langle e^{tM_z}\rangle$. For $t\ge0$,
$$
 \Pr[X\ge c_L+\delta]\le\exp\{-N[t\delta-(\sinh t-t)/h]\}.
$$
Indeed use the normalized tilted vector proportional to $e^{tM_z/2}\psi$. Its energy minus the ground energy equals the expectation in that vector of
$$
 H_L-\tfrac12(e^{tM_z/2}H_Le^{-tM_z/2}+e^{-tM_z/2}H_Le^{tM_z/2}).
$$
The longitudinal part cancels. Each flip-flop changes staggered magnetization by two in magnitude, so symmetrization multiplies the transverse part by $\cosh t$. Each transverse bond has norm $1/2$ and there are $2N$ bonds. Thus the energy excess is at most $N(\cosh t-1)$. Apply the field inequality to obtain $(\ln Z)'/N\le c_L+(\cosh t-1)/h$. Integrate from zero and use Markov's inequality. The maximizing tilt is $t=\operatorname{arcosh}(1+h\delta)$, giving a strictly positive exponent $I(\delta)$ for every positive $\delta$.

### Sublattice spin and the factor three

In the singlet, sublattice spins couple in equal-j pairs. Conditional on j the first magnetic number is uniform from $-j$ to j and $M_z$ equals twice that number. This follows from the singlet Clebsch–Gordan vector, or rotation invariance of the first marginal and total magnetic number zero. The spin labels commute with $M_z$, including multiplicities. Since $2j+1\le N/2+1$, taking just the top magnetic value gives
$$
 \Pr(2j/N\ge c_L+\delta)\le(N/2+1)e^{-NI(\delta)} .
$$
In particular, writing $u=c_L+\delta\ge0$, one has the fully finite bound
$$
 \langle X^2\rangle\le(u^2+2u/N)/3+\tfrac14(N/2+1)e^{-NI(\delta)} .
$$
Indeed the conditional second moment is $4j(j+1)/(3N^2)$, and $|X|\le1/2$ on the exceptional event. The same holds for any axis. Since $I(\delta)\sim (2/3)\sqrt{2h}\delta^{3/2}$, the excess over $c_L^2/3$ is $O((\ln N/N)^{2/3})$ by choosing a sufficiently large constant in the cutoff.

One explicit energy substitute is $e_L\le e_\infty+3/L$. Restrict a translation-invariant thermodynamic ground-state limit to an L-square, replacing the missing boundary terms by periodic bonds. Each of the $2L$ replacements changes the expectation by at most $3/2$. Equivalently average translated restrictions of larger finite tori and take the limit. For the asymptotic constant take L to infinity first, then let the positive threshold offset vanish. This yields the stated strict improvement and, separately, an exponential tail statement not implied by a second moment alone.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
