# A controlled chiral ultraviolet fixed point with a fundamental Higgs and two running gauge factors

## Claim and scope

There is a perturbatively controlled family with an interacting semi-simple gauge sector, a genuinely chiral anomaly-free block, a fundamental Higgs and an additional vectorlike block. Both gauge couplings are nonzero at the fixed point and **both run** on a trajectory approaching it in the UV. No decoupled conformal spectator is used. The question does not require a simple group, absence of additional vectorlike fermions, or a flow from a specified IR theory. Those would be stronger restrictions. As usual in weak-coupling asymptotic safety, the result is perturbative, with a small parameter and persistence at each fixed order for sufficiently small parameter. It is not a constructive nonperturbative definition.

### Content and symmetries

Take $SU(N)\times SU(M)$, all fermions left-handed Weyl, with large ranks specified below.

| Fields | Gauge representation | Copies |
|---|---|---|
| Q | $(N,M)$ | 1 |
| U | $(\overline N,1)$ | M |
| V | $(1,\overline M)$ | N |
| $L,\widetilde L$ | $(N,1),(\overline N,1)$ | n each |
| complex H | $(\overline N,1)$ | 1 |
| complex S | $(1,1)$ | $n\times n$ |

The Q,U,V block is chiral. Its cubic anomalies are $M-M$ and $N-N$. Mixed traces with a single generator vanish. Both ranks exceed two and the vectorlike L sector cancels separately. No conjugate bifundamental exists. The interactions include

$$
y L_i S_{ij}\widetilde L_j+h H_a Q^{a\alpha}V_{1,\alpha}+\mathrm{h.c.}
$$

The Higgs couples two unpaired charged fermions. A Higgs expectation along one colour would pair that component of Q with $V_1$. The $M$ U fields and the remaining $N-1$ V fields each have their own special unitary flavour symmetry. Use independent $SU(n)$ rotations on the two L multiplets and the dual action on S. These traceless flavour generators have zero mixed gauge anomaly. The rank assumptions exclude low-degree epsilon invariants. These symmetries allow precisely the two displayed Yukawas up to phases and the quartics

$$
\lambda_u\,\mathrm{tr}[(S^\dagger S)^2]
+\lambda_v(\mathrm{tr}S^\dagger S)^2+\lambda_z(H^\dagger H)^2
+\lambda_p(H^\dagger H)\mathrm{tr}S^\dagger S,
$$

where the first term is $\lambda_u\mathrm{tr}(S^\dagger S S^\dagger S)$. Tune masses to zero and take the real CP slice. No symmetry sets the portal beta function to zero by fiat.

For integer $k\to\infty$ let

$$
\epsilon=1/k,\quad N=2k(11k-12),\quad M=4k^2,\quad n=(11k+2)(11k-12)-M.
$$

Thus $(n+M)/N=11/2+\epsilon$, $N/M=11/2-6\epsilon$ and $1/N=O(\epsilon^2)$. Write $r=2/11$ and $x=117/22$ for the limiting $M/N$ and $n/N$.

### Leading equations

Use $t=\log\mu$. Divide the following ordered list by $16\pi^2$ to define the couplings $(a,b,Y,W,u,v,z,p)$,

$$
(Ng_N^2,Mg_M^2,Ny^2,Nh^2,n\lambda_u,n^2\lambda_v,N\lambda_z,n\sqrt N\lambda_p).
$$

For all rescaled couplings $O(\epsilon)$ the required leading equations are

$$
\begin{aligned}
\dot a/(2a^2)&=2\epsilon/3+25a/2+rb/2-x^2Y,\\
\dot b/(2b^2)&=-4\epsilon+25b/2+a/(2r),\\
\dot Y/(2Y)&=(1+x)Y-3a,\\
\dot W/(2W)&=(r+1/2)W-3a/2-3b,\\
\dot u&=8u^2+4Yu-2xY^2,\\
\dot v&=4v^2+16uv+12u^2+4Yv+p^2,\\
\dot z&=4z^2+(4rW-6a)z+3a^2/4-2rW^2+p^2,\\
\dot p&=p(2Y+2rW-3a+4z+4v+8u).
\end{aligned}
$$

Omitted orders are $O(\epsilon^2)$ in the first four rows and $O(\epsilon^3)$ in the last four. In particular $p=0$ at the displayed zero need not be invariant beyond leading order.

**Coefficient audit.** Use $T_F=1/2$, $C_F(D)=(D^2-1)/(2D)$. For node D with f Dirac equivalents, the fermion plus pure-gauge coefficients in the unscaled gauge beta (positive means UV growth) are $(2f-11D)/3$ and $13Df/3-f/D-34D^2/3$. Here $f_N=n+M$, $f_M=N$. The one extra complex fundamental contributes $1/6$ and $4N/3-1/N$ to the first node. For a Weyl bifundamental the mixed term is $2T_N(Q)C_F(M)$ with $T_N(Q)=M/2$, and conversely. Treating Q as Dirac here would double the cross terms.

In the unscaled two-loop gauge brackets the Yukawa subtractions, with their extra loop factor understood, are $n^2 y^2+Mh^2/2$ and $Nh^2$. At the first node only Q in the h vertex carries colour, while at the second both fermions do. The h traces contribute only at subleading order to these gauge brackets. For h the one-loop self coefficient is $M+(N+1)/2$ from M copies in the H wave function and N and one partners on the two fermion legs. Its gauge subtraction is $3 C_F(N)g_N^2+6C_F(M)g_M^2$. The y coefficient is $(N+n)y^2-6C_F(N)g_N^2$. No fermion propagator is shared between these vertices.

The singlet contractions are those of the square-matrix model. For H, the scalar loop gives $4(N+4)\lambda_z^2$, while the fermion terms are $4Mh^2\lambda_z-2Mh^4$. The gauge terms are $-12 C_F(N)g_N^2\lambda_z+(3N/4+3/4-3/N+3/(2N^2))g_N^4$. The portal squared terms in the double trace and H quartic carry N and $n^2$, respectively. There is no mixed fermion box because the two Yukawas have disjoint fermions. The portal itself has linear coefficient

$$
2Ny^2+2Mh^2-6C_F(N)g_N^2+4(N+1)\lambda_z+4(n^2+1)\lambda_v+8n\lambda_u
$$

and an additional $4\lambda_p^2$ in its beta. These contractions follow from [Luo, Wang and Xiao, Eqs. 30–43 and Sec. VI](https://arxiv.org/abs/hep-ph/0211440). They can also be compared to [Eqs. 7a–j](https://arxiv.org/abs/1701.01453), remembering to remove their shared-fermion terms and to gauge the second index of Q.

### Solve and check the potential

Use capitals $A,B,Y_0,W_0,U_0,V_0,Z_0,P_0$ for the leading coefficients after division by $\epsilon$. Set

$$
D=3x^2/(1+x)-25/2=1421/1529>0.
$$

Then

$$
A=(2/3+4r/25)/(D+1/50),\quad B=(4-A/(2r))\,2/25,\quad
Y_0=3A/(1+x),\quad W_0=(3A/2+3B)/(r+1/2).
$$

These are approximately $(0.73287,0.15877,0.34798,2.31089)$. Set $P_0=0$ and choose

$$
U_0=Y_0(\sqrt{1+4x}-1)/4,\qquad
V_0=\tfrac12[-(4U_0+Y_0)+\sqrt{(4U_0+Y_0)^2-12U_0^2}].
$$

Take $Z_0$ the positive root of $4Z_0^2+(4rW_0-6A)Z_0+3A^2/4-2rW_0^2=0$. The constant is negative. One obtains $U_0\in(.323,.324)$, $V_0\in(-.222,-.220)$, $Z_0\in(1.046,1.048)$. The portal derivative divided by $\epsilon$ exceeds 5.

By $\mathrm{tr}[(S^\dagger S)^2]\ge(\mathrm{tr}S^\dagger S)^2/n$, the quartic divided by $16\pi^2$ is bounded below by

$$
(u+v)s^2+z t_H^2+p\,s t_H,\qquad
s=\mathrm{tr}(S^\dagger S)/n,\qquad t_H=H^\dagger H/\sqrt N.
$$

Here $u>0$, $u+v>0$, $z>0$, and $p^2<4z(u+v)$ with a strict rescaled margin. Small perturbative corrections preserve these inequalities.

### Ultraviolet trajectory

Separate the gauge coordinates from the six other coordinates. With the gauge couplings fixed, the leading fast Jacobian divided by $\epsilon$ is triangular at the zero, with diagonal

$$
2(1+x)Y_0,\quad 2(r+1/2)W_0,\quad16U_0+4Y_0,\quad
8V_0+16U_0+4Y_0,\quad 8Z_0+4rW_0-6A,\quad
2Y_0+2rW_0-3A+4Z_0+4V_0+8U_0.
$$

All are strictly positive. The leading slow Jacobian divided by $\epsilon^2$ after eliminating the fast variables is

$$
2\operatorname{diag}(A^2,B^2)
\begin{pmatrix}-D&r/2\\1/(2r)&25/2\end{pmatrix}.
$$

Its determinant is negative and neither off-diagonal entry vanishes. To see why this is the relevant matrix, the upper blocks of the flow derivative are order $\epsilon^2$ and the lower blocks order $\epsilon$. For an eigenvalue of order $\epsilon^2$, eliminating the lower block in the eigenvalue equation gives to leading order the Schur complement, equivalently differentiating the equations with the fast variables on their nullclines. Thus there is one negative eigenvalue for increasing $\log\mu$, whose eigenvector has both gauge components nonzero. The local stable manifold provides a nonconstant interacting trajectory converging to this point in the ultraviolet. It stays in the strict potential cone sufficiently near the endpoint. This is a saddle with a UV critical surface, not a sink for arbitrary initial couplings.

### Why the expansion is controlled

First take any fixed perturbative truncation containing at least gauge two-loop and the remaining one-loop terms. At fixed positive rank ratios the standard colour and flavour expansion has bounded coefficients with the displayed rescalings. Here is the counting, including the vector scalar. Count each large index, including the flavour indices of S, as a line of order N. Matrix fields have two such indices. The isolated $V_1$ and H carry one each. Trivalent vertices have weight $N^{-1/2}$, single-trace quartics $N^{-1}$. The two-index cubic vertices give ordinary ribbon surfaces. Segments of H and $V_1$ form boundaries with no large flavour sum. The remaining V and U flavours may be drawn with a second line. A connected closed ribbon part therefore counts at most $N^2$ if entirely matrix-valued or N if it has at least one unsummed vector boundary. This follows from $F-E+V_{\rm vertices}\le 2$ minus the number of such boundaries after capping indexed faces. Projecting from unitary to special-unitary gauge generators does not increase this bound, since the disconnected trace subtraction carries $1/N$ for every extra possible index loop.

For clarity about multi-traces, normalize the bilinears as $\mathrm{tr} S^\dagger S/n$ and $H^\dagger H/\sqrt N$. With the single-trace weights, a connected part with q matrix-bilinear insertions and j vector-bilinear insertions is bounded by $N^{2-q}$ if $j=0$ and by $N^{1-q-j/2}$ otherwise, by the same counting. Split double-trace vertices into the corresponding two insertions joined by an indexless edge. A part with at least two insertions is bounded. A part attached only once with no external legs would be a mass tadpole, absent in massless dimensional regularization. Thus graphs correcting the normalized two-trace interaction have bounded coefficients. Equivalently one may introduce auxiliary singlets coupled to the normalized bilinears, with order-one propagators. Their self energies are bounded, and adding an extra internal singlet line within a connected ribbon part can only lower its counting.

For single-trace counterterms one can close external legs in the adjoint of their index pattern. A two-point matrix amplitude loses the two traced indices, a vector one loses one. A matrix Yukawa closed with its conjugate vertex uses three independent index sums and one factor $N^{-1/2}$ and has vacuum bound $N^2$. A vector–matrix–vector Yukawa uses two sums and one factor $N^{-1/2}$ with vacuum bound N. Both therefore scale at most as $N^{-1/2}$. A single-trace matrix quartic similarly uses four sums and $N^{-1}$, with bound $N^2$, and the vector quartic uses two sums and $N^{-1}$ with bound N. For S, the single- and double-trace colour projections can be separated since the unit-normalized index tensors for different contractions have overlap $O(1/n)$. The same counting applies recursively to local subtractions. The portal can thus be retained as a running variable without any enhancement that compensates for a new loop.

After these rank bounds, every extra loop costs one more power of $\epsilon$ by counting trivalent couplings as $\sqrt\epsilon$ and quartics as $\epsilon$. The first gauge loop is tuned small, which is why two gauge loops were kept. In variables divided by $\epsilon$, divide the first four displayed fixed-point rows by $\epsilon$ and the last four by $\epsilon^2$. The remainders and their first derivatives are $O(\epsilon)$ on a small fixed neighbourhood of the positive leading point. The leading fixed-point Jacobian is invertible by the preceding block test. Hence a nearby root exists for all sufficiently large integer k by local persistence of simple zeros. One may apply the inverse limiting Jacobian as a contraction preconditioner at each k. The eigenvalue signs and the potential inequalities persist. This argument permits a generated portal $p=O(\epsilon^2)$. It does not extrapolate a resummation through a singularity.

### Comparison and checks

The matrix-Yukawa screening mechanism uses [Litim and Sannino](https://arxiv.org/abs/1406.2337). [Bond and Litim, Sec. III](https://arxiv.org/abs/1707.04217) use Dirac messengers. Here a single Weyl messenger and its two anomaly-cancelling sets of antifundamentals provide the chiral sector. Keeping the Higgs Yukawa on a separate fermion line is important for the portal. This is different from adding a two-index chiral family to one simple factor as discussed in [the original Higgs paper](https://arxiv.org/abs/1701.01453), from [chiral models with rank-two matter](https://arxiv.org/abs/1610.03130) and from the [Safe Pati–Salam](https://arxiv.org/abs/1807.03669) setting. The large-rank expansion is a simultaneous near-loss-of-freedom tuning, with no large-flavour pole.

The exact check encloses the leading solution. A separate finite-rank calculation assembles the unscaled two/one-loop system at five integer choices and uses complex-step derivatives of its full eight-coordinate beta function. It also integrates briefly away from the fixed point towards lower energy. These checks concern the retained orders. Higher-order control is the above power-counting and simple-zero argument.
