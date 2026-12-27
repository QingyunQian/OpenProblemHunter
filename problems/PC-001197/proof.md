# A uniform obstruction to exponential relaxation on the full cell grid

For the ensemble of [Abraham, Colin and Valentini](https://arxiv.org/abs/1310.1899) with $M=K^2$, $K\ge2$, I get for all integer $j\ge0$
$$
 \bar H(2\pi j)\ \ge\ c_\epsilon
 \exp[-C_\epsilon(K+\sqrt K\,j^{1/4})] .
$$
The constants are independent of phases, including phases for which trajectories explore the bulk. This precludes a true exponential tail to zero and any finite return with exact cell equilibrium. If a tolerance $\delta$ is reached, the first such return has index at least
$$
 K^{-2}\big[C_\epsilon^{-1}\log(c_\epsilon/\delta)-K\big]_+^4.
$$
This bounds deep relaxation times and does not bound the time to a positive plateau. It uses the untruncated grid, and is compatible with a very fast decrease in a central simulation window.

## A slow corner of phase space

Write $l=K-1$, $p_m=H_m/\sqrt{2^m m!}$, so that $\phi_m=p_m\phi_0$. Use a square of scaled coordinates $(X,Y)=(x/R,y/R)$ with $1/2\le X,Y\le3$, and put $\eta=\sqrt K/R$ small. Throughout, error estimates on this square are uniform. In a fixed complex neighborhood of either coordinate interval,
$$
 B_j(X)=p_{l-j}(RX)/p_l(RX),\qquad
 |B_j|\le(C\eta)^j,\qquad
 B_1=\frac{\sqrt{l/2}}{RX}+O(\eta^3).
$$
Indeed the recurrence gives
$p_{m-1}(z)/p_m(z)=\sqrt{m/2}/[z-\sqrt{(m-1)/2}\,p_{m-2}(z)/p_{m-1}(z)]$.
Starting at $m=1$, the correction to $z$ is bounded by $C K/R$ by induction. Multiplication gives the first bound and one expansion gives the second. The same estimates hold through three derivatives on the real interval by Cauchy estimates on a smaller neighborhood.

Divide the wavefunction by its top product term including its phase. The result is
$$
 P=1+\sum_{a+b>0} c_{ab}B_a(X)B_b(Y)e^{i(a+b)t},
 \qquad |c_{ab}|=1,\quad 0\le a,b\le l .
$$
Hence $|P-1|\le C\eta<1/2$. The logarithm has only strictly positive temporal frequencies and the omitted real spatial factors do not contribute to the velocity. The scaled vector field
$V=R^{-2}\operatorname{Im}\nabla_{X,Y}\log P$
has **exact zero temporal mean at fixed position**. Set $v=\eta/R^2$. It has a decomposition in spatial $C^2$
$$
 V=V_1+V_2+O(v\eta^2),\quad \|V_i\|\le C v\eta^{i-1},
$$
where $V_i$ is the pure frequency $i$ part. In particular
$V_1=(a_1(X)\sin(t+\varphi_1),a_2(Y)\sin(t+\varphi_2))$
because the ratios are real and each first-order term involves only one coordinate. The remainder bound follows by grouping the convergent logarithm series by total degree (the sum of coefficients of degrees at least three is $O(\eta^3)$, also on the complex neighborhood).

## Stroboscopic gain

Over a fixed period, uniformly a fixed distance inside the square, Picard expansion gives the displacement
$$
 \int_0^{2\pi} V(t)\,dt+
 \int_0^{2\pi} DV(t)\int_0^t V(s)\,ds\,dt+O(v^3),
$$
all fields evaluated at the initial point. This follows by bounding the initial excursion by $O(v)$, then replacing it by its first integral with error $O(v^2)$ in the linear Taylor term. The first integral vanishes. In the second, unequal pure frequencies give zero by orthogonality, including the constant of integration because $DV$ has zero mean. The $1,1$ contribution vanishes coordinate by coordinate, since the spatial derivative is diagonal and the integral of a sinusoid times its primitive over a period is zero. Everything left is bounded by $C(v^2\eta^2+v^3)\le C K^2/R^8$. This gain over the instantaneous speed is crucial. The same bound holds backward by periodicity and the identical cancellations, or inversion in the interior.

Choose $R=C_0(\sqrt K+\epsilon+1+(jK^2)^{1/8})$ with a sufficiently large absolute constant. A whole mesh cell can be placed inside $[R,2R]^2$. All inverse trajectories from this cell stay in the enlarged square through $j$ periods. In fact the total scaled drift at returns is at most $CjK^2/R^8<1/4$ and each intra-period excursion is less than $1/8$. This bootstrap uses no control on the dynamics near central nodes.

## A cell that cannot yet equilibrate

In the enlarged square the recurrence bound also gives $|p_l|\ge(c/\eta)^l$. Consequently the initial ground density divided by the initial Born density is at most $4K^2(C\eta)^{4l}\le1/2$ there, uniformly for $K\ge2$ after increasing $C_0$. Equivariance transports this likelihood ratio along the inverse paths. At a return the Born measure is the original $\mu$, so the transported probability of the selected cell $B$ is at most $\mu(B)/2$. Also $\mu(B)\ge 2\epsilon^2 e^{-8R^2}/\pi$ by comparison to the ground density. This argument only needs smoothness along the entire backward tube, where the top term and $P$ have no zeros.

The mesh entropy is the discrete relative entropy. Writing it as $\sum_B\mu(B)(u_B\log u_B-u_B+1)$ with $u_B$ the cell likelihood, every summand is nonnegative. The selected one is at least $\mu(B)(1-\log2)/2$. Inserting $R$ proves the bound.

The earlier [PC-1196 analysis](https://github.com/OpenRSI-Foundation/physics-commons/issues/9966) concerned confinement carrying macroscopic entropy relative to the initial value. Here the obstructing mass is small and moves outward with the observation time. The bound tends to zero and leaves the strict positivity of the liminf and the typical residue law unresolved.
