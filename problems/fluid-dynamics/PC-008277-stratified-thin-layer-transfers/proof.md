# PC-8277 · Equal wave feeding at each mode and an explicit scale of buoyancy conversion

**Partial result.** Exact transfer identities, shell budgets and short-time solutions. No claim of stationary channel dominance, universal ratios, numerical convergence or an explanation of the full turbulent crossover.

The previous revision retained only a numerical resolution warning. Here I prove the mean-flow identities, distinguish advection from donation, and give the mode coefficient, a nonzero conversion example and independent rational Fourier checks. The under-resolved DNS is not used to infer these results.

## Definitions and transfer convention

Consider smooth, mean-zero periodic fields. Write $N>0$ for the buoyancy frequency and $b$ for buoyancy, with vertical acceleration $+b$ and scalar source $-N^2u_z$. The other terms are incompressible advection, pressure, viscosity, diffusivity, horizontal mean-flow forcing and drag. Assume no scalar or wave forcing, and Fourier-diagonal dissipation preserving the subspaces below. Normalize spatial averages by volume. The Fourier convention is $\exp(i k\cdot x)$. A horizontal shell $J$ groups modes by $|k_h|$ and includes both signs. Set $C_J=-\langle u_{z,J} b_J\rangle$.

Write the velocity as $U+V+S+W$. Here $U$ is the vertically averaged **horizontal** flow, $V$ the horizontal solenoidal polarization at $k_h\ne0,\ k_z\ne0$, and $S(z)$ the horizontally uniform horizontal shear. $W$ is the remaining poloidal velocity at $k_h\ne0$. At each such mode, $W_h$ is parallel to $k_h$ and $k_h\cdot W_h=-k_z W_z$. At $k_z=0$ this includes the vertically invariant vertical velocity. At $k_h=0$ incompressibility and zero mean exclude vertical velocity. All four subspaces are orthogonal and each is solenoidal. Put $R=V+S+W$ and $u=U+R$.

Define the signed transfer
$$T_J(A,B;D)=-\langle B_J\cdot(D\cdot\nabla)A\rangle$$
from $A$ to $B$ advected by $D$. This convention fixes a decomposition of the nonlinearity. For donor shell $I$, integration by parts gives $T_J(A_I,B;D)=-T_I(B_J,A;D)$. This does not imply antisymmetry at the same recipient shell with unrestricted donor. Shell projection commutes with the polarization projectors and pressure drops out against each projected velocity.

## Which transfers enter the wave budget

For any horizontal solenoidal $A,B$, their commutator is horizontal and horizontally solenoidal:
$$ (B\cdot\nabla)A-(A\cdot\nabla)B=\nabla\times(A\times B)
=(\partial_y\Psi,-\partial_x\Psi,0),\quad \Psi=A_x B_y-A_y B_x. $$
It has zero poloidal projection **at each wavevector**. Thus $T_J(U,W;V)=T_J(V,W;U)$ even before shell summation. The two terms have equal sign and magnitude in this convention. They can be negative or zero. An interaction containing $S$ and a horizontal donor or advector has zero poloidal projection if both velocities are horizontal, since $(A\cdot\nabla)S=0$ for horizontal $A$ and the reverse has the same projection. In contrast $W_z\partial_z S$ need not vanish. In a transfer between $U$ and $S$ only vertically varying $W$ can mediate, by the same derivative test and vertical wavenumber conservation.

For $k_z=0$, a horizontal nonlinear acceleration has zero projection on the vertical polarization. In particular $U$ acting on itself cannot feed $W$. Expanding the equation for $W$ therefore gives the exact instantaneous balance
$$
\begin{aligned}
C_J={}&2T_J(U,W;V)+T_J(U,W;W)+T_J(V,W;V)\\
 &+T_J(V,W;W)+T_J(S,W;W)+T_J(W,W;u)\\
 &-D_{W,J}-\partial_t E_{W,J}.
\end{aligned}
$$
Here $E_{W,J}=\langle |W_J|^2\rangle/2$ and $D_{W,J}$ is viscous dissipation there. All five displayed non-wave donor terms can feed only $k_z\ne0$. $T_J(W,W;u)$ includes the straining by $U$ and can move wave energy between shells but sums to zero. $T_J(U,W;W)$ uses only vertically varying wave advectors, since the vertically invariant wave has no horizontal component and $\partial_z U=0$. Thus after summing over shells and dropping storage only under statistical stationarity, the mean-specific non-wave terms are precisely the doubled cross term and the wave-advection term. This identifies the terms involving $U$ without assuming that they dominate.

### Exact scale selection

Let $p=(p_h,0)$, $q=(q_h,c)$, $k=p+q$, $c\ne0$. For $U_p=i p_h^\perp\psi_p,\ V_q=i q_h^\perp\phi_q$, with $h^\perp=(-h_y,h_x)$ and horizontal vectors lifted into three dimensions, put $\Delta=p_xq_y-p_yq_x$. The unprojected acceleration from $U$ advecting $V$ is $i\Delta q_h^\perp\psi_p\phi_q$. Its horizontal dot product with $k_h$ is $-i\Delta^2\psi_p\phi_q$. Applying $I-kk^T/|k|^2$ thus gives the vertical component
$$ \widehat f_z(k)=\frac{ic\,\Delta^2}{|k_h|^2+c^2}\psi_p\phi_q $$
for **each** ordering. The toroidal part removed by the wave projector has zero vertical component. If $k_h=0$ the determinant itself vanishes. Parallel input wavevectors in the horizontal plane give no wave forcing. For donor radii $P,Q$ the nonzero output lies strictly between $|P-Q|$ and $P+Q$, at the vertical harmonic of $V$. These constraints apply to each interaction, with possible cancellation between different pairs at the same output.

## Conversion realized on a specified shell

Use a single pair of horizontal cosines initially,
$$ U=A\hat y\cos(ax),\qquad V=B\hat x\cos(dy+cz),\qquad W=S=b=0 . $$
Here $a,d>0$ are allowed horizontal frequencies and $c$ any nonzero layer harmonic. The symbol $d$ denotes the second frequency to distinguish it from buoyancy. Take a smooth solution locally in time, for example the unforced viscous problem. At zero time the two self-advections vanish and the linear dissipation is horizontal. Writing $\xi=ax$, $\eta=dy+cz$, the acceleration before pressure projection has components
$$ AB(d\cos\xi\sin\eta,\ a\sin\xi\cos\eta,0). $$
At wavevectors $(\pm a,d,c)$ the sine amplitudes are $(AB/2)(d,\pm a,0)$. Hence $w_1=\partial_t u_z(0)$ has sine amplitudes $\mp ABadc/(a^2+d^2+c^2)$. Each ordering supplies half. The two sine functions are orthogonal with squared norm $1/2$ each. The scalar equation gives $\partial_t b(0)=0$ and $\partial_t^2 b(0)=-N^2 w_1$. Thus the shell containing $K=\sqrt{a^2+d^2}$ has
$$
C_J(t)=\frac{N^2 A^2 B^2 a^2 d^2 c^2}{2(a^2+d^2+c^2)^2}t^3+O(t^4),
$$
and the cubic coefficient is zero outside $|k_h|=K,\ |k_z|=|c|$. The forcing feeds wave kinetic energy first. In fact its two equal signed transfers start at $t\|\partial_t W(0)\|_2^2/2$ apiece, whereas potential energy in the shell begins at $N^2\|w_1\|_2^2 t^4/8$. This lag explains why dropping storage in a transient budget would give a wrong conversion rate. At fixed input radii and amplitudes the vertical factor $c^2/(K^2+c^2)^2$ is maximized continuously at $|c|=K$ by differentiation, and decreases as $|c|^{-2}$ in a thin layer. If the first harmonic already exceeds $K$, the first harmonic maximizes this coefficient among allowed vertical modes for this family.

## Potential-energy transfer by the mean

For $E_{P,J}=\langle b_J^2\rangle/(2N^2)$ the other exact budget reads
$$ C_J=\partial_t E_{P,J}+D_{P,J}-P_J(U)-P_J(R),\qquad P_J(D)=-\langle b_J (D\cdot\nabla)b\rangle/N^2 . $$
Each advector sums to zero over all shells. More strongly $U$ preserves $k_z$, so its sum is zero separately at every vertical harmonic by horizontal integration by parts (real part of the complex inner product). It annihilates horizontally uniform buoyancy and cannot create its horizontal mean. Conversely $S$ preserves each horizontal wavevector, so $P_J(S)=0$ by horizontal integration by parts at each height. This does not imply absence of transfer between vertical harmonics.

For the same $U$, independently take $b=B_0\cos\eta+B_1\sin(\xi+\eta)$. The mean transfers $A d B_0B_1/(4N^2)$ to horizontal radius $K$ and the negative of this to radius $d$ for shells separating those radii. Indeed the average of $\sin(\xi+\eta)\cos\xi\sin\eta$ is $1/4$. This displays a nonzero potential transfer with no net creation by $U$.

## Checks and scope

[modes.py](modes.py) uses transverse projection of the two separate Fourier products over rational arithmetic. It checks 9,216 geometries including collinear and zero horizontal outputs, and constructs all signed Fourier pairs for 48 two-cosine cases to test the conversion and scalar exchange formulas. [Output](verification_output.txt). These finite tests supplement the proof. The historical simulation logs are not a source of precise transfer fractions. In particular these identities alone cannot assign stationary percentages, determine the sign of arbitrary turbulent triads or establish grid convergence.

[Question](https://openrsi.foundation/openrsi-physics/commons/p/PC-008277/) · [Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/15270#issuecomment-8241590397) · [Prior version](https://github.com/QingyunQian/OpenProblemHunter/tree/955b498261ccac0d2b518886e18f73b03d96b3ae/problems/fluid-dynamics/PC-008277-stratified-thin-layer-transfers) · [Sources and checks](README.md)
