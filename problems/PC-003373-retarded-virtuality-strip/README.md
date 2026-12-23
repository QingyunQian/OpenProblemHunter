# PC-3373 | A two-variable continuation estimate for generalized crossing

We prove the equation under a sufficient real-energy collar condition. The continuation proof does **not** assume a common sheet along the desired complex on-shell semicircle. A pointwise statement that there is a regular local element near every point would leave precisely that sheet issue undecided.

Fix a perturbative order, smear spectator data where needed, and use stable scalar LSZ poles with unit residues. Keep the transverse data fixed. Put

$$
 p_3^+=a z,\qquad p_3^-=\xi/z,\qquad p_2^\pm=-p_3^\pm ,
$$

with $`a>0`$ and physical $`\xi=b>0`$. Spectator momentum conservation is unaffected. Write $`R(z,\xi)`$ for the amputated retarded product with leg 3 later than 2 between the spectator out bra and in ket. Use derivative contact terms in the LSZ product. We adopt [the conventions of (2.9)–(2.14) of Crossing beyond scattering amplitudes](https://arxiv.org/pdf/2310.12199).

## Hypotheses

* There is a retarded holomorphic element whenever $`\Im z>0`$ and $`\Im(\xi/z)>0`$, at least in the subdisks below. This is the forward Fourier–Laplace tube of the causal commutator at fixed transfer. We assume the indicated restriction after amputation and spectator limits is defined.
* For real $`|z|\ge R_0`$, the two physical **upper-edge** germs are joined to this element at $\xi=-c$ for some $`c>0`$ and extend in $\xi$ to $`|\xi+c|<r_*`$, where $`r_*>c+b`$. More precisely on every compact segment of these two real rays use joint holomorphic collars in $z$ on the appropriate local sheet for each smaller closed disk, agreeing with the retarded element near the center on the upper side. On shell these germs have the LSZ boundary values. The widths in $z$ and bounds on the functions may depend on the compact segment. No uniform growth bound at infinite energy is needed.

The second is a substantive no-obstruction condition in virtuality at real energies. It is not a consequence of the spectrum condition alone. Threshold endpoints must be avoided. The theorem also applies separately at every order satisfying these hypotheses, with a common arc for finitely many orders by increasing its radius.

## A quantitative continuation lemma

Expand $`R=\sum_{m\ge0}A_m(z)(\xi+c)^m`$. For $z=\rho e^{i\theta}$ the tube contains $`|\xi+c|<c\sin\theta`$. Thus the Taylor coefficients are single valued holomorphic functions in the upper half-plane. Fix $`c+b<r<r_*`$. In strip coordinates $`w=\log(z/R_0)=x+i\theta`$ consider the subharmonic functions

$$
 u_m(w)=m^{-1}\log |r^m A_m(R_0e^w)|,\qquad m\ge1.
$$

Use $`0<x<L`$, $`0<\theta<\pi`$. On the horizontal sides $`u_m\le O_L(1/m)`$ by the collar Cauchy bound. On both vertical sides

$$
 u_m\le g(\theta)+O_L(1/m),\qquad
 g(\theta)=\log(2r/c)-\log\sin\theta .
$$

Indeed use the half-radius tube circle and compactness away from the ends, then the collars at the ends. All constants here may depend on $L$. The important fact is $`g\in L^1(0,\pi)`$ independently of $L$.

The Dirichlet majorant from one vertical side is the sine series with coefficients $`g_j=2\int_0^\pi g(\theta)\sin(j\theta)d\theta/\pi`$ and multiplier $`\sinh(j(L-x))/\sinh(jL)`$. The other side uses $x\leftrightarrow L-x$. This follows by separation of variables, or by positive harmonic measure with integrable side data. Corner singularities cause no problem since the coefficients are locally bounded there by the collars. As $`|g_j|\le 2\|g\|_1/\pi`$, for $x,L-x\ge1$ the sum is bounded above by

$$
 C_g(e^{-x}+e^{x-L})+O_L(1/m)
$$

using the geometric series. First let $m\to\infty$ at fixed $L$ and only then take $L$ large. Locally uniformly at $`x>1`$ this gives

$$
 \limsup_m |A_m(z)|^{1/m}\le r^{-1}\exp(C_g R_0/|z|).
$$

Thus for all sufficiently large radii the Taylor series reaches $\xi=b$ with positive margin, normally along the entire semicircle. More explicitly choose the radius so $`C_g R_0/|z|<\log(r/(b+c))`$. The series agrees with both physical collars by Taylor uniqueness. This is the needed sheet identification. The two-variable strategy has a four-point predecessor in Appendix A of the cited paper. The estimate here uses just the moving tube disks, the two real collars and a strip with integrable side loss, independently of spectator count or loop topology.

## Endpoint algebra

Take the plus momenta larger in magnitude than the **total** spectator plus momenta on either side, and use disjoint generic packets. With $a^\dagger$ an incoming creator, $b^\dagger$ an outgoing one and $A,D$ the spectator strings, the two endpoint reductions are

$$
 R_+=\langle0|D b_3 a_2^\dagger A|0\rangle,\qquad
 R_-=-\langle0|D a_{\bar2} b_{\bar3}^\dagger A|0\rangle .
$$

For clarity, integrating the amputating wave operator on the earlier retarded leg gives the past free surface, and on the later leg the future free surface. The commutator gives their two orders. At the positive endpoint the reversed order would annihilate more plus momentum than is present in the incoming spectators, and at the negative endpoint the opposite order is excluded by the same spectrum test. Commuting past a coincident spectator would add delta terms, excluded by the packets. The surviving minus sign is the second commutator order. This is the real reduction (2.14) of the cited paper, used as an input separately from the continuation.

Insert an incoming resolution of identity just to the right of the out bra and an outgoing one just to the left of the in ket in the second expression. The middle matrix element is the overlap of an incoming bra with an outgoing ket. Consequently

$$
 [S(D3\leftarrow2A)]^{\rm upper\ arc}
 =-\sum_{X,Y}\int S(D\leftarrow Y)\,
 S^\dagger(Y\bar2\leftarrow\bar3 X)\, S(X\leftarrow A).
$$

Use complete on-shell measures including identical-particle factors, disconnected terms and all perturbative partitions of the order. This argument commutes with expansion as a formal series. It does not require convergence of the coupling expansion.

If a virtuality singularity separates a collar from the retarded center, the Taylor argument is unavailable. Continuation along a path differing from the physical return by a loop $\gamma$ adds $`(M_\gamma-1)R_-`$ in the endpoint trivialization, with $`M_\gamma`$ its monodromy. For a single positive circuit of a local term $h\log w$ with regular single-valued $h$ this is $2\pi i h$. Local regularity all along an arc does not exclude that effect. No unconditional claim that every QFT has these collars is made. See also [The ABCs of Amplitudes, Bogoliubov and Crossing](https://arxiv.org/abs/2603.17903).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
