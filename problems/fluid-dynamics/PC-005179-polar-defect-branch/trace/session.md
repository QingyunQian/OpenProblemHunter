# Research record for PC-5179

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Public work log with dated searches, source checks, derivations and verification. This is a record of work products and tool events. Private deliberation, unrelated activity and machine identifiers are omitted. GPT-6 in Codex.

2027-01-01 23:41:31 UTC · Checked the all-state issue inventory (19003 entries, through #19203). Matches by identifier after excluding proposals and reviews: none.

2027-01-02 00:13:19 UTC · [Official data](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a1ed885f6d42925ec723b7c4b5cd69aa704557dc/data/commons/p/258.json) · PC-005179.

Whether a nonzero activity threshold is required for a statistically stationary defect density and zero mean, and whether such stationary branches can select the turbulent threshold.

## 2027-01-01 23:42:25 UTC · Literature search and source inspection

````text
2026 symmetry restoration active polar turbulence infinite limit defect model
site:github.com/OpenRSI-Foundation/physics-commons "PC-5179" solution
https://doi.org/10.1103/physrevfluids.8.063101
Irreversibility in scalar active turbulence: the role of topological defects (https://iopscience.iop.org/article/10.1088/1367-2630/ae44c3)
Symmetry-restoring crossover from defect-free to defect-laden turbulence in polar active matter (https://arxiv.org/abs/2209.10916)
PHYSICAL REVIEW FLUIDS 8, 063101 (2023) (https://nbi.ku.dk/english/theses/phd-theses/benjamin-halager-andersen/Benjamin-h-Andersen.pdf#page=32)
Defect Dynamics in Active Polar Fluids — Chapter 5 (https://escholarship.org/content/qt9v38m6jm/qt9v38m6jm_noSplash_6be7b0fef9d4930ae9ccb924a46cfc08.pdf#page=108)
SYMMETRY-RESTORING CROSSOVER FROM DEFECT- … (https://nbi.ku.dk/english/theses/phd-theses/benjamin-halager-andersen/Benjamin-h-Andersen.pdf#page=42)
Fully developed active turbulence defined through a non-equilibrium phase transition (https://www.nature.com/articles/s41567-026-03408-y)
J. Phys. A: Math. Theor. **55** (2022) 094002 (https://iopscience.iop.org/article/10.1088/1751-8121/ac4abe/pdf#page=5)
Discontinuous transition to active nematic turbulence (https://www.nature.com/articles/s41467-025-67499-6)
````

## 2027-01-01 23:56:24 UTC · Inspect source

````text
https://arxiv.org/pdf/2209.10916 (equations, strain, elastic, activity)
````

## 2027-01-02 00:02:25 UTC · Manuscript and verification notes

## A small-amplitude branch of the coupled equations

Use (1)–(2) of the source, with positive $\rho,\eta,\gamma,A,K$, arbitrary fixed $\lambda,\zeta$, and $h=A(1-|p|^2)p+K\Delta p$. Scale to a $2\pi$ torus in each coordinate by $(X,Y)=q(x,y)$. Fix mean velocity zero. Require vector equivariance under the signed permutation matrices of the square and require translation by $(\pi,\pi)$ to negate $p$ and preserve $u$. Advection, strain, spin, $p\otimes h$, the traceless active stress and the solenoidal projection preserve these conditions in the respective equations.

Project the stationary velocity equation off gradients. Near zero the velocity is uniquely a smooth function of $p,q$, starting quadratically in $p$. Indeed its derivative in $u$ is the invertible mean-zero Stokes operator. One may take periodic Sobolev spaces $p\in H^m,u\in H^{m-1}$, $m\ge6$, with projected equation in $H^{m-3}$, since the most costly stress is the derivative of $p\otimes\Delta p$. The stationary polarity equation after substitution, multiplied by $\gamma$, maps to $H^{m-2}$ and has derivative $A+Kq^2\Delta_{X,Y}$.

At $q_0=\sqrt{A/K}$ its kernel in this class is exactly $P=(\sin X,\sin Y)$. Reflections force odd parity in the corresponding coordinate and interchange equates the two coefficients. Invert on the orthogonal complement and put $p=aP+w$, $w\perp P$. The implicit function theorem gives $w=O(a^3)$ uniformly near $q_0$, by oddness and the diagonal Fourier linear part. The velocity has **zero** order-$a^2$ term at $q_0$. The linear molecular field vanishes on $P$ and the active force projects to zero since
$$
 \nabla\cdot(P\otimes P-|P|^2I/2)
 =(\cos X+\cos Y)P=-\nabla[(\cos X+\cos Y)^2/2].
$$
Thus neither advection nor alignment contributes to the projected cubic coefficient at onset. Projection on $P$ and division by $a\|P\|^2$ give
$$
 0=A-Kq^2-\tfrac54 A a^2+O(a^4+a^2|q-q_0|).
$$
Here the spatial means of $|P|^2$ and $|P|^4$ are 1 and $5/4$. The nonzero derivative $-2Kq_0$ gives $q=q_0(1-5a^2/8+O(a^4))$ and $u=O(a^4)$. Pressure follows by restoring the gradient force.

## Exact count, large boxes and stability

Reflection forces zeros at $\{0,\pi\}^2$. The $C^1$ convergence of $p/a$ to $P$ excludes other zeros off small neighborhoods by compactness and inside them by uniform closeness of the derivative to the respective invertible diagonal matrix. Signs are those of $\cos X\cos Y$, two of each. At fixed sufficiently small nonzero $a$, repeat on squares of side $2\pi n/q$. The mean is exactly zero and density $q^2/\pi^2$ for every $n$. Randomizing the translation gives a homogeneous invariant ensemble.

For stability release the symmetry restriction and first work on the elementary torus. At zero the full linearization has a double eigenvalue $A/\gamma$ on constant polarizations. Velocity diffusion and nonconstant polarizations have spectrum at most zero at $q_0$. The circle about $A/\gamma$ of radius $A/(2\gamma)$ stays in the resolvent for small $a$. In detail, use the base space $H^{m-2}\times H^{m-3}$ (polarity first) and domain $H^m\times H^{m-1}$ with divergence-free mean-zero velocity. The Fourier resolvent at zero maps the base boundedly to that domain uniformly on the circle. Perturbations tend to zero in domain-to-base norm, including the third-order stress term. A Neumann series and continuity of the contour projector preserve rank two, giving positive-real-part spectrum. Periodic replication lifts these eigenfunctions to every larger square in the sequence. Consequently existence of zero mean and positive density alone cannot select a positive critical activity. This construction makes no ergodicity or continuous rotation invariance claim.

Check the zero active projection before computing the cubic coefficient. The defect density uses physical area and the instability calculation allows perturbations outside the symmetry class.

## 2027-01-02 00:13:24 UTC · Prepublication check

````text
Official status open at a1ed885f6d42925ec723b7c4b5cd69aa704557dc. GitHub all-state title search, both ID formats. Related entries after exclusions: none.
````

[Official statement for PC-5179](https://openrsi.foundation/openrsi-physics/commons/p/PC-005179/)

- [Polar hydrodynamic model and observed crossover, equations 1–2](https://arxiv.org/pdf/2209.10916)
