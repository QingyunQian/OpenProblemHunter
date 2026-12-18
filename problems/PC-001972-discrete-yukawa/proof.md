# A weak SO(13) gauge–Yukawa fixed point with finite flavour stabilizer

## Field content and frame

Use $SO(N)$ with $N=13$, $n=60$ left-handed Weyl fermions in its real vector representation and two neutral real scalars. There is no perturbative gauge anomaly for this real representation and $\pi_4(SO(13))=0$. Work on the massless critical surface, with dimensionful scalar couplings zero. In vector index normalization one has
$$T_V=1,\qquad C_V=(N-1)/2,\qquad C_A=N-2,\qquad d_G=NC_V.$$
The **full** possible singlet Yukawas are two arbitrary complex symmetric flavour matrices times the vector metric. Write their coupling as $-\phi_a\psi_i Y^a_{ij}\psi_j/2+\mathrm{h.c.}$ with the spinor and colour contractions understood. Evaluate the beta functions at
$$Y^a_{ij}=y\delta_{ij}v_{ia},\qquad v_i=(\cos\theta_i,\sin\theta_i).$$
Take the sixty angles $\arctan(k/100)+\ell\pi/4$ for $0\le k\le14$, $0\le\ell\le3$. All lines are distinct modulo $\pi$. The four rotations in each block cancel the second and fourth angular harmonics. In particular
$$\sum_i v_iv_i^T=(n/2)I,\qquad\sum_i(v_i\cdot x)^4=(3n/8)|x|^4.$$

## Vanishing of every component

Use the conventions of Luo, Wang and Xiao for two-component fermions, $\kappa=1/2$. In their gauge and Yukawa traces restore the colour identity. At our real diagonal point, $Y_2(F)=\sum_aY^{a\dagger}Y^a=y^2 I$ and $Y_2^{ab}(S)=\mathrm{Re\,Tr}(Y^{a\dagger}Y^b)=Nny^2\delta_{ab}/2$. The vertex contraction $\sum_bY^bY^{a\dagger}Y^b=y^2Y^a$. Their equation (33) therefore gives, as a matrix identity,
$$16\pi^2\beta_{Y^a}=[(3+Nn/2)y^2-6 C_Vg^2]Y^a.$$
In particular all off-diagonal and imaginary beta components vanish without imposing any symmetry restriction on allowed perturbations.

Set $r=6C_V/(3+Nn/2)$ and $y^2=r g^2$. In equations (30)–(31) the Yukawa trace divided by $d_G$ is $ny^2$. With $\alpha=g^2/(16\pi^2)$,
$$\beta_g=-g\alpha[b_0+(b_1+nr)\alpha],\quad
b_0=(11C_A-2n)/3,\quad
b_1=34C_A^2/3-(2C_V+10C_A/3)n.$$
Here $b_0=1/3$, $b_1=4114/3-2920=-4646/3$. Use the defining expressions for the fixed point $\alpha_*=-b_0/(b_1+nr)>0$. The coefficient $nr$ enters with a plus sign. For parametric control take arbitrarily large $N=13+8j$ and $n=(11(N-2)-1)/2$ using $n/4$ four-line blocks with distinct starting angles in $(0,\pi/8)$. Then $b_0=1/3$, $b_1\sim-25 N^2/2$, $nr=O(1)$ and both $C_A\alpha_*$ and $Nnr\alpha_*$ tend to zero.

Even if the scalar equation is imposed at one loop, take $V=\lambda(\phi^2)^2/4$. From (38)–(41) the scalar loop gives $20\lambda^2$, scalar wave function terms give $2Nny^2\lambda$ and the fermion box gives $-4Ny^4\sum_i(v_i\cdot\phi)^4/|\phi|^4$. Thus the quartic beta polynomial is isotropic in the full tensor space. Choose $\lambda/y^2$ to be the positive root of
$$20t^2+2Nnt-3Nn/2=0.$$
It lies between zero and one and the potential is bounded below.

## Stabilizer and equivalences

The continuous kinetic group before removing the kernel is $U(n)\times SO(2)$. A fermion basis change acts by unitary congruence. The kernel on the space of all Yukawas is discrete, as is also implied by the following calculation at just this tensor. Write an infinitesimal unitary as $X$ with $X^\dagger=-X$, and the rotation as $\omega J$ where J rotates by a quarter turn. The two component equations on the diagonal require
$$2X_{ii}v_i+\omega Jv_i=0.$$
Hence $X_{ii}=\omega=0$. Off diagonal one needs $X_{ij}v_i+X_{ji}v_j=0$. Pairwise nonparallel real vectors are also linearly independent over the complex numbers. Thus $X=0$. A closed zero-dimensional subgroup of this compact group is finite. Omitting the anomalous overall phase, or allowing a disconnected scalar reflection, cannot restore a continuous stabilizer.

Finally the projective zeros of $\det(x_aY^a)$ are the lines perpendicular to the $v_i$. Unitary congruence multiplies this polynomial by a constant. Within the displayed family at the same couplings two frames are basis-equivalent exactly when their unordered sets of lines are congruent under a scalar basis change. The converse follows by permuting fermions and multiplying the ones whose signs require reversal by i. This uses the full field-redefinition convention in the question. Rotations alone suffice if restricting the scalar basis to the identity component and comparing oriented transformations of the set. Consequently the many choices of starting angles are not all copies of one fixed tensor. No all-orders persistence of such continuous families is claimed.
