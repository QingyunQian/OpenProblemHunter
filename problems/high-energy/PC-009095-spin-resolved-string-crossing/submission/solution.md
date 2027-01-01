# PC-9095 · Spin-resolved breakup of an SU(3) electric string under a threshold sweep

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Vector-meson suppression in primary light-meson string fragmentation](https://openrsi.foundation/openrsi-physics/commons/p/PC-009095/)

**Partial result**

An exact real-time spin decomposition of the swept SU(3) string crossing gives a vector fraction ranging from 3/8 to 3/4 for unpolarized sources. A nonzero hyperfine gap can produce strong suppression, but its magnitude alone gives no continuous flavor hierarchy in this limit. I derive the mass-ordering and wavefunction dependence, including competing flavors, and a singular zero-gap limit with a finite-time bound.

The sweep is a driven strong-coupling experiment with pinned endpoints, explicit spin exchange and stable on-site mesons. It does not derive the hyperfine interaction or a time profile for relativistic light jets. The result tests sufficiency within this regime. A continuum QCD determination of the light-flavor fractions remains open.

## A controlled question

Can a larger hyperfine gap by itself predict a smaller primary vector fraction in a dynamical string crossing? In the following strong-coupling limit the answer is negative, even though resolving the split levels can change the fraction by order unity. The extra datum is the transition strength relative to the rate at which the string passes through the open channels. Both can change without changing the outgoing bound states.

## Electric string and dynamical pairs

Use the electric Hamiltonian on a spatial lattice with SU(3) links and electric energy $K C_2(R)$ per excited link. An unscreened straight fundamental string costs $4K/3$ per link. Pin a spin-half source of mass $M$ and its antiparticle on adjacent sites $L,R$, with spin independent trapping. A dynamical antiquark and quark of mass $m_f$ created at $L,R$ respectively can screen them. Take the lowest on-site S orbital and include a local color-singlet spin interaction $J_f\,\mathbf S_{\rm source}\cdot\mathbf s_f$ on each screened site. Put its spin-independent residual energy per site equal to $\mu_f=m_f+B_f$, subtracting the two source masses throughout. Thus the negative-parity singlet and triplet have residual energies
$$e_P=\mu_f-3J_f/4,\qquad e_V=\mu_f+J_f/4.$$
Here $J_f>0$ is a Hamiltonian input. For example contact exchange gives the model law $J_f=c|\psi_f(0)|^2/(M m_f)$ for a common coefficient $c$. In the strict on-site limit the spatial wavefunctions are identical. One can keep the spin interaction at fixed heavy masses with hopping suppressed by the traps. These mesons have no strong decay channel in the retained sector and their spins can be measured when the breaking vertex is switched off.

For clarity, in the link-coordinate representation the normalized unscreened color tensor is $U_{ij}/\sqrt3$, where $i,j$ label the external colors. The dynamical pair creation term has color tensor $U^*_{ab}/\sqrt3$ with new indices in the conjugate representations. It creates a normalized spin state
$$|\chi\rangle=(|\uparrow\downarrow\rangle+|\downarrow\uparrow\rangle)/\sqrt2$$
in axes along the link. This is the longitudinal spin-triplet choice for a directed pair vertex. Add the Hermitian conjugate and leave the source spins untouched. The two-site singlet product has tensor $\delta_{ia}\delta_{jb}/3$. Its contraction with the product tensor is $\sum_{ij}|U_{ij}|^2/9=1/3$, independently of the link. The rest of the color state has adjoint flux by $3\otimes\bar3=1\oplus8$. Thus a bare creation matrix element $h_f$ gives $g_f=h_f/3$ into the screened sector. A radial overlap per end $c_f$ would give $g_f=h_fc_f^2/3$ for two identical real overlaps. No factor favoring vectors has been assigned.

Use a linear ramp of the fundamental electric energy $E_s=2\mu_*+vt$, $v>0$, near the crossing cluster, with offsets $\mu_f-\mu_*$ fixed. The following order of limits gives the ideal scattering experiment without negative electric energy. On $[-T,T]$ send $\mu_*,K$ to infinity with $4K/3=E_s$. Keep the splittings and the couplings fixed as independent parameters. Freeze magnetic and other hopping terms, retaining the indicated link pair term. This is an anisotropic electric limit. The extra adjoint state costs $3K$ on top of the pair energies, and a second pair costs at least $4\mu_*+O(1)$ in total. With a finite set of spin and flavor modes these blocks decouple at fixed $T$. Indeed after subtraction of $2\mu_*$ the high block $D(t)$ has inverse of norm $O(1/\mu_*)$ and bounded time derivative of $D$. In the integral for the high amplitude with propagator $U_D(t,s)$, write $U_D=(\partial_s U_D)D^{-1}/i$ and integrate by parts. The low amplitude and its derivative are bounded on this interval by the low and off-diagonal blocks and unitarity. This gives leakage amplitude $O_T(1/\mu_*)$ and the same order of low evolution error. The single active link and finite occupations allow only finitely many color representations by Gauss' law. One can alternatively impose a hard single-pair cutoff from the start. Now take $T\to\infty$ in the low problem. An actual sweep with fixed modest masses need not realize this order of limits.

## Why independent spin weights would give a wrong answer

Let $W$ append $|\chi\rangle$ to the incoming two-spin state, and let $P_L,P_R$ be the two outgoing spin-singlet projectors. Each created spin is maximally mixed, so $W^\dagger P_L W=W^\dagger P_R W=I/4$. Projecting both singlets contracts $|\chi\rangle$ with the two normalized antisymmetric spin tensors. The resulting bra on the sources is $\langle b|/2$ up to phase, with $b$ a normalized Bell state (here the same triplet up to phase). Consequently for $B=|b\rangle\langle b|$ the three pulled-back channel projectors are
$$G_{PP}=B/4,\qquad G_{PV+VP}=(I-B)/2,\qquad G_{VV}=I/2+B/4.$$
In particular the PP amplitude has a three-dimensional kernel. Tracing first would obscure this kernel.

The channel energies are $2e_P,e_P+e_V,2e_V$. In each output energy space the images of different members of an orthonormal input basis diagonalizing $B$ are orthogonal, since their scalar products are entries of $G$. Normalize the nonzero images and discard only orthogonal, uncoupled dark states. Each input is now one sloped level coupled to parallel levels with squared couplings $|g_f|^2 w$, where the weights in that order are
$$w_b=(1/4,0,3/4),\qquad w_{\perp}=(0,1/2,1/2).$$
This exact decomposition also holds for simultaneous flavors with the same spin vertex.

## Probabilities and the mass test

For each sector use the Demkov–Osherov solution for a sloped incoming level, constant couplings and distinct parallel energies. For a channel $j$ in increasing energy order, put $a_j=2\pi|g_{f(j)}|^2w_j/v$. Then
$$p_j=\exp(-\sum_{i<j}a_i)(1-\exp(-a_j)),\qquad p_s=\exp(-\sum_i a_i).$$
Equal energies must first be combined into their bright vector and the combined probability apportioned in proportion to squared couplings. The parallel states can be rephased independently to make the couplings real. No separated-crossing approximation is needed. For a mixed input $I/4$ average each output with weights $1/4,3/4$ over the two sectors. For any specified flavor divide its mean vector count by twice its breakup probability.

For one flavor set $x=\exp[-2\pi|g_f|^2/(4v)]$. This yields
$$P_{PP}=(1-x)/4,\quad P_{PV+VP}=3(1-x^2)/4,\quad
P_{VV}=(x-x^4)/4+3(x^2-x^4)/4.$$
The sum is $1-x^4$, just the loss of string probability. The primary fractions and ratio are therefore
$$f_V=1-\frac{5+3x}{8(1+x+x^2+x^3)},\quad f_P=1-f_V,\quad R_{V/P}=f_V/f_P.$$
The derivative of $f_V$ is positive since $(5+3x)(1+2x+3x^2)-3(1+x+x^2+x^3)>0$. Fast passage gives conditional spin counting $3/4$. Slow passage gives $3/8$, with PP from one input sector and a single vector from the other three. The limiting ratio is $3/5$. At $x=1/3$ the fraction is $79/160$. Fractions below $3/8$ cannot be obtained this way for the stated initial mixture and isolated flavor.

All mass dependence in this experiment is explicit. The offsets and $J_f$ set the ordered list, and the overlaps set $x$. If one flavor's whole multiplet precedes another, the survival multiplier of the first is identical in both spin sectors, so each conditional fraction still obeys the displayed one-flavor law. In particular with common on-site overlaps and equal $h_f$, increasing $m_f$ and decreasing the gap leaves the fraction unchanged as long as the ordering is preserved. Reducing the overlap of the heavier flavor increases its fraction, and reversing that change reverses the hierarchy. Interleaved thresholds require the ordered formula above. It includes the different spin mixtures surviving the earlier crossings. This gives a test using measured matrix elements and gap order, without fitting vector weights.

There is a nonuniform limit here. At exactly $J_f=0$ all channels are degenerate and the bright projection gives the spin-counting fraction at every speed. At finite $T$ the difference in propagators at fixed spin-averaged threshold and coupling is bounded by $3T|J_f|$ by integrating the norm of the two-site spin interaction. Any event probability changes by at most this bound, and conditional fractions are continuous wherever the breakup probability is bounded below. Thus an arbitrarily small gap cannot cause finite suppression in a fixed finite experiment. The discontinuity belongs to the infinite sweep.

These are stable primary projections, without decay feed-down. The result isolates a dynamical source of suppression and a quantitative limitation of inferring it from spectroscopy. Obtaining light $\rho/\pi$ and $K^*/K$ yields would additionally require mobile endpoints, overlap and time-profile information from the gauge dynamics, and for unstable vectors a controlled spectral measurement.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-009095/)

- [Official PC-009095 statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/6aaef94184e3d24930ca7bfbc33a21c2889f1af2/data/commons/p/454.json) and [hyperfine generator model](https://arxiv.org/abs/2201.06316).
- [Drummond on string breaking in strong coupling](https://arxiv.org/abs/hep-lat/9805012) and [lattice QCD evidence for mixing](https://arxiv.org/abs/hep-lat/0001015).
- [Exact Demkov–Osherov probabilities, Sec. III.B of arXiv:1609.06285](https://arxiv.org/pdf/1609.06285) and [finite-duration caveats](https://arxiv.org/abs/1010.1280).

## Prior work on this problem

The hyperfine prescription of arXiv:2201.06316 assigns generator weights. Strong-coupling string–meson mixing and the Demkov–Osherov crossing formula are established results. I resolve the spin channels of a gauge-covariant link transition into two inequivalent crossing problems, including the incoming-spin selection in the two-pseudoscalar channel. I did not find a previous PC-9095 solution in the issue search.
