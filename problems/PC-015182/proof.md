# PC-15182 · A two-current consistency bound and convergence test at the Hubbard ring count markers

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-15182) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/10577#issuecomment-8159905700) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/063587fae701b74cbe2ea3f683ba1c71f4f30d39/problems/PC-015182)

## Measured discrepancy and scope

I withdraw the claim that my scans account quantitatively for the published markers. I instead test a necessary inequality for the [Lange et al. model, Eqs. (32)–(33), (37)–(38) and Appendix A](https://arxiv.org/abs/2512.14174), under the precise current and emission conventions below. The conflict at ring order 15.1 is already present at the level of two-current inputs. It cannot be cured just by changing higher connected moments while retaining those inputs and the independent-emitter model.

## Finite-copy identity

Strip common photon coupling and mode phase factors, which cancel out of the count ratio. Let $p$ be the final unit vector of one driven emitter and $Y_1,Y_2$ its one- and two-current insertion vectors. With $U$ the unitary driven propagator, $p(t)=U(t,0)p(0)$, define them by
$$
Y_1(t)=\int_0^t U(t,s)e^{i\omega s}j(s)p(s)\,ds,\quad
Y_2(t)=2\int_0^t U(t,s)e^{i\omega s}j(s)Y_1(s)\,ds.
$$
The factor two orders the two insertions. Use the linear current coupling of the perturbative photon formula; no independent two-photon contact vertex is added. Write
$$
Y_1=\mu p+\chi,\quad Y_2=(\mu^2+b)p+2\mu\chi+w,\quad
\chi,w\perp p,\quad I=|\mu|^2,\quad v=\|\chi\|^2 .
$$
Here $v$ is the positive normal connected two-time integral, and $b$ is the ordered anomalous connected integral. In Heisenberg notation, with $j$ centered for the correlators,
$$
v=\int dt\,ds\,e^{i\omega(s-t)}\langle\Delta j(t)\Delta j(s)\rangle,\quad
b=2\int_{s<t}dt\,ds\,e^{i\omega(s+t)}\langle\Delta j(t)\Delta j(s)\rangle .
$$
The ordered product matters even for a pure initial state.

For $N$ independent identical emitters with common optical phase, orthogonalize by the subset of final emitters perpendicular to $p$. The intensity is $D=N^2 I+Nv$. The second factorial moment is
$$
|N^2\mu^2+Nb|^2+N\|2N\mu\chi+w\|^2+2N(N-1)v^2 .
$$
The last term comes from $2\chi_i\chi_j$ for each unordered distinct pair, the middle from one disturbed emitter and the first from the undisturbed sector. Thus with $P=\Re(\mu^{*2}b)/I$,
$$
g^{(2)}-1={2N^3I(v+P)+N^2(|b|^2+4\Re[\mu^*\langle\chi,w\rangle]+v^2)+N(\|w\|^2-2v^2)\over (N^2I+Nv)^2}.
$$
At a dark harmonic use the unexpanded formula if $D>0$. Two-time data are generally insufficient at finite $N$: the overlap with $w$ and its norm require third and fourth order information. The leading bright term is $2(v+P)/(NI)$. A small $v/(NI)$ alone need not control the remainder if $|b|/(NI)$ is appreciable.

In the same conventions the minimum quadrature excess, up to a common positive coupling factor, is $N(v-|b|)$. Photon counting projects $b$ onto the phase of $\mu^2$ and divides by $I$ in the leading bright term. Consequently a large $|b|$ may increase squeezing without any corresponding increase in the measured count anomaly. The two effects can be separated numerically.


## Necessary finite-copy inequality

Retaining only the undisturbed sector and using the triangle inequality gives, for $D>0$,
$$
g^{(2)}(0)\ge\frac{\max(0,NI-|b|)^2}{(NI+v)^2}.
$$
In particular, a count at most $g_*$ requires $|b|\ge NI-\sqrt{g_*}(NI+v)$. The inequality holds for every relative phase of $b$ and $\mu^2$, and every $w$. A factor of the current common to all insertions cancels.

For the ring at 15.1 and $N=1000$ I obtain $I=1.65382$, $v=0.654515$ and $|b|=19.2735$. The lower limit is about **0.976055**. Reaching 0.885 would require at least 97.38 in anomalous magnitude. The discrepancy survives even a much wider hypothetical uncertainty box $I\ge1.6$, $v\le1$, $|b|\le25$ since $(1575/1601)^2>0.96$. This box is a sensitivity check, not a rigorous error enclosure.

## What was integrated

Use a periodic half-filled eight-site Hubbard chain with four spins of each species, $U/t_0=12$, $V/t_0=4$, and hopping $-e^{i\phi}T+\mathrm{h.c.}$ in hopping units. $T$ moves a fermion from $i+1$ to $i$ including the sign of the fermionic permutation across the seam. Set $\phi=2\sin^2(\pi t/(40\pi))\cos(t/2)$ for $0\le t\le40\pi$, using $F_0=t_0/a$. Use the hopping phase derivative $j=-i(e^{i\phi}T-e^{-i\phi}T^\dagger)$, a linear current vertex, no independent two-photon contact term, and no post-pulse evolution. The field-free ground state has translation eigenvalue −1. Projection from 4900 states to the complete 618-dimensional translation sector intertwines the hopping and preserves the ground state. The diagonal interaction is constant within each translation orbit. No excited-state cutoff enters the ring.

Run the triangular current-insertion system with fixed-step classical RK4 and separately with adaptive DOP853. Both use the same Hamiltonian construction and moment definitions. The table gives the count ratio including the unit baseline.

|order|Fig. 4, approximate|9,000 steps|18,000|36,000|DOP853|
|---|---:|---:|---:|---:|---:|
|11.3|0.967|1.056638|1.056603|1.056600|1.056600|
|13.1|0.984|0.987570|0.987540|0.987538|0.987538|
|15.1|0.885|1.011096|1.011064|1.011061|1.011061|
|16.8|1.020|1.005576|1.005624|1.005627|1.005627|

The count differences between the two finest methods are below $5\times10^{-7}$ at the four markers. I read the black vector markers using the earlier [extraction procedure](checks.md) and [script](measure.py) on the arXiv PDF. The raw horizontal coordinate at the disputed point was about 15.0998. DOP853 also gives lower limits 0.97725 and 0.97486 at 15.099 and 15.101, respectively. These are neighboring samples. Using the rounded decimal strength $aF_0/\omega_L=1.97877$ instead of 2 gives a floor 0.97350 at 15.1. Using the field-free hopping current for insertions while retaining the pulsed hopping gives 0.96611. Neither convention check explains the discrepancy.

Thus the plotted 15.1 value and this explicit realization are incompatible to the numerical resolution tested. This does not identify the unpublished implementation choices or establish an error in the source. Other marker comparisons do not carry the same exclusion merely from the lower bound.

## Atomic truncation diagnostic

For the [Sec. III B](https://arxiv.org/pdf/2512.14174) cutoff suggestion, I tested the connected normal two-time integral separately. In a 6000 a.u. Dirichlet interval use the soft potential $-1/\sqrt{x^2+0.816^2}$, a centered difference momentum, and a centered kinetic stencil. Use the 20-cycle pulse with frequency 0.057 and strength 0.053. Propagate the wavefunction and one-insertion vectors with a midpoint Cayley step and symmetric endpoint insertions at the midpoint optical phase. The scalar $A^2/2$ and the ground-energy shift are common phases. In the interaction picture,
$$
v_J=\sum_{m=2}^{J}|\langle m|U(T,0)^\dagger Y_1(T)\rangle|^2,
$$
where $m=1$ is the ground state. This is the field-free intermediate-state truncation of the connected normal norm for this unitary model. It can be evaluated by applying the adjoint steps in reverse and projecting once. The returned unperturbed ground-state error stays below $10^{-12}$.

|spacing, steps|order|$v_{250}$|$v_{\rm all}$|
|---|---|---:|---:|
|0.50, 15500|7|0.35298|0.62540|
| |8.5|0.29472|0.52404|
| |10.4|0.23923|0.42804|
|0.25, 31000|7|0.33551|0.62052|
| |8.5|0.28138|0.52199|
| |10.4|0.22831|0.42426|

This discrepancy is substantial, but the atomic grids are coarser than the paper, do not use its mask, and the weak coherent intensity at 10.4 changes from $1.57\times10^{-4}$ to $5.60\times10^{-5}$. The cutoff on the normal norm alone does not give a projected count. That would require the ordered intermediate projections in the anomalous and higher moments too.

I withdraw any attribution of the atomic dots to unprojected scans. The boundary comparison in the review also argues against attributing the sign change simply to the box.

## Scope of the conclusion

This isolates an incompatibility for a precisely specified realization of the ring calculation. The source implementation remains undetermined. The atomic cutoff test concerns the normal two-time term only and leaves its count markers unresolved.

[Sources and reproduction](README.md)
