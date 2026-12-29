# A tensor shift multiplet for every non-scalar PM gauge parameter

Work on fixed de Sitter space, $D\ge3$, $H>0$, at tree level. I give a local, deliberately tuned matter EFT. The stability statement is about the masses and residues in the Higgs vacuum. In particular, no healthy interpolation through the Higuchi gap is assumed. The global charge group used here is additive and noncompact.

## Two quadratic densities in overlapping variables

Take any $1\le t<s$, put $r=s-t$, and write

$$
p_j=(s-j-1)(s+j+D-4)H^2,\qquad
M^2=p_t+\Delta,\qquad \Delta> t(t+D-3)H^2.
$$

The right side of the last inequality is exactly $p_0-p_t$. Here is a finite prescription for the densities and the differential operator used below. This also specifies the auxiliary fields, which matter for spin greater than two.

Use the quadratic tower in [Zinoviev, Eqs. (16)–(22)](https://arxiv.org/pdf/hep-th/0108192) with $\Omega=H^2$ and $d=D$. Specifically sum the covariantized kinetic densities (16),(18), add (19) with the coefficients displayed after (20), and use (22) and $\alpha_{s-1}^2=m^2/s$. Use a consistent kinetic sign and metric convention in both copies. Keep the derivatives in the same order. The fields $\Phi_k$, $0\le k\le s$, are symmetric double traceless, and the gauge parameters $\xi_k$, $0\le k<s$, traceless. With the symmetrization of that paper the transformation is

$$
\delta\Phi_k=G_k\xi_{k-1}+\alpha_k\xi_k+\beta_k\{g\xi_{k-2}\}_{s.},\qquad
\alpha_k^2=\frac{(s-k)(s+k+D-3)}{(k+1)(2k+D-2)}(m^2-p_k).
$$

Here $G_k$ is normalized symmetrized gradient and out-of-range terms are absent. The formula also gives the stated top link. Use positive square roots on active links. I use the free-field results of that reference, specifically gauge invariance, splitting at a zero link and the massive spin-$s$ interpretation of the full tower. The unitarity threshold is the one in the question.

* At $m^2=p_t$ retain only ranks $t+1,\ldots,s$ of the split system. All links above the vanishing one are positive. Set the traceless projections $\Pi_k\Phi_k$ to zero for $t+1\le k<s$. The remaining array $A$ consists of $\Phi_s$ and the single traces of the lower retained fields of rank at least two. A single trace fixes the pure metric part uniquely. Call this restricted PM density $P(A)$.
* A residual transformation is specified by any traceless rank-$t$ tensor $\epsilon$. Set $\xi_t=\epsilon$ and recursively set $\xi_k=-\Pi_k G_k\xi_{k-1}/\alpha_k$ for $t<k<s$. Apply (20) to the retained components of $A$ with these parameters. This defines $\delta A=\mathcal D\epsilon$. Its order is at most $r$, with order $r$ on the top traceless projection. In particular the lower trace equations have been included in the definition. The space $\ker\mathcal D$ is exactly the Killing-tensor reducibility space of the PM theory. Indeed every reducibility tuple necessarily obeys the recursion by taking traceless projections, and every element of the kernel gives a tuple annihilating every original upper-block field by reconstruction.
* At $m^2=M^2$ retain the full system. Now set $\Pi_k\Phi_k=0$ for **all** $0\le k<s$. The variables left are the same array $A$ and the traces $Y$ of ranks $2\le k\le t$ (empty for $t=1$). Call this density $F(A,Y)$.

Both restrictions are legitimate action gauges. The map from the parameters used in gauge fixing to changes of the removed components is triangular with constant invertible diagonal. Its inverse uses only finitely many differentiations. Consequently the omitted Euler equations follow by applying the adjoint gauge identities once the retained Euler equations hold. This avoids inferring a massive spectrum from the top transverse-traceless equation alone.

Define the quadratic differential expression

$$
B(U,V)=F(U,V)-P(U).
$$

The arguments are substituted **before** differentiation. This prescription requires no inverse propagator and has only local terms.

## Matter multiplet and gauging

Take a real scalar $\rho$ and a traceless rank-$t$ tensor $X$. They carry the linear triangular representation $(\rho,X)\mapsto(\rho,X+\rho K)$. Introduce the neutral fields $Y$ above, and an algebraic neutral copy $T$ of the array type of $A$. Give the latter a nondegenerate invariant pairing, for instance direct sums of metric contractions with dimensional coefficients. The traceless and pure metric summands in each double-traceless field are orthogonal and nondegenerate.

Choose $v,\lambda>0$. Set

$$
f=(\rho/v)^{r+1},\qquad
Z=f(A-\mathcal D(X/\rho)),\qquad W=fY.
$$

These formulas mean **polynomials** in jets. For ordered derivatives of order $j$, multiplying the expansion of $\nabla^j(\rho\,X/\rho)=\nabla^j X$ by $\rho^j$ solves for $\rho^{j+1}\nabla^j(X/\rho)$ in terms of $\rho^j\nabla^j X$ and lower such polynomials. Each lower term of derivative order $k<j$ has a remaining factor $\rho^{j-k-1}$ times derivatives of $\rho$. No derivatives need be commuted. Hence every occurrence above extends through $\rho=0$, including subsequent differentiation of $Z,W$.

Use the canonical positive-energy scalar density $L_\rho$ with potential $\lambda(\rho^2-v^2)^2/4$. With nonzero real coupling $b$ and nonzero algebraic coefficient $a$, the full density is

$$
L=P(A)+L_\rho+B(Z,W)+b(\rho^2-v^2)\langle T,Z\rangle
-\tfrac a2\langle T,T\rangle. \tag{1}
$$

The ungauged matter density is (1) at $A=0$. The last two terms are a convenient way to make the shift test exact off shell. Eliminating $T$ gives the local interaction $b^2(\rho^2-v^2)^2\langle Z,Z\rangle/(2a)$ and no new pole.

Under $X\mapsto X+\rho\epsilon$ in the matter theory, $Z$ changes by $-f\mathcal D\epsilon$ including at zeros of $\rho$, by the polynomial identity. Thus every reducibility parameter generates a global shift. Conversely, for invariance under such a shift with neutral fields fixed, vary the action difference with respect to the arbitrary test field $T$. Taking $\rho$ constant and different from $0,\pm v$ forces $\mathcal D\epsilon=0$. This identifies the entire charge-shift sector without imposing the equations of motion. Spacetime isometries are understood separately.

Gauging consists of turning on $A$ as in (1) and simultaneously changing it by $\mathcal D\epsilon$. Both $Z$ and $W$ are now invariant for arbitrary local $\epsilon$ and $P$ is invariant at the action level. This implements the fracton symmetry as restricted spacetime-dependent translations of the tensor phase. In particular, writing $J$ for the Euler derivative of the coupled matter terms with respect to $A$, local invariance gives the higher-derivative Ward identity

$$
\mathcal D^\dagger J+\rho\, E_X=0
$$

in the traceless parameter bundle. On the matter equations each Killing tensor $K$ gives a conserved current by the Green identity for $J\cdot\mathcal D K-K\cdot\mathcal D^\dagger J$. It is obtained by one integration by parts per derivative. Integrated charges require the usual absence of boundary flux.

## Broken phase and spectrum

The configuration $\rho=v$, $A=X=Y=T=0$ is stationary. All nonzero global shifts move the ungauged order parameter since $\delta X=vK$. In the gauged theory there is an exact unitary gauge $X=0$ on this patch, by taking $\epsilon=-X/\rho$. Its omitted equation follows from the Ward identity and gauge invariance of $P$. Before gauging, the $\rho=0$ configuration with other fields zero is shift invariant and has no induced PM mass. There is no requirement of regular free phase kinetics there.

Write $\rho=v+\sigma$. At linear order in unitary gauge, $Z=A$ and $W=Y$. In particular every derivative hitting $f$ in the quadratic expression contributes only to interactions in the action. Thus, up to a constant,

$$
L^{(2)}=F(A,Y)+L_\rho^{(2)}(\sigma)-\tfrac a2\langle T,T\rangle.
$$

The scalar mass squared is $2\lambda v^2$. The entire constrained spin system is the positive massive branch since $M^2>p_0$ and every link is real and nonzero. It has exactly the traceless symmetric rank-$s$ polarization count in $D-1$ dimensions, equivalently the sum of the rank-$j$ traceless counts in $D-2$ dimensions for $0\le j\le s$, by telescoping binomial coefficients. The PM sector gains precisely the missing helicities. There is no independent tensor-phase pole, higher-derivative or otherwise. The auxiliary $T$ has an invertible algebraic equation. This proves the desired absence of ghosts and tachyons in the condensed spectrum.

The radial dependence is physical. For a constant radial background in unitary gauge the contribution $B$ is multiplied by $(\rho/v)^{2r+2}$. Already the transverse-traceless top mass term from this contribution is proportional to $\Delta$, producing a nonzero cubic coupling to the radial fluctuation. The $T$ correction after elimination starts at fourth order around the vacuum.

## The graviton

Take $s=2,t=1$ and normalize the vector parameter to give $\delta h_{\mu\nu}=2\nabla_{(\mu}\epsilon_{\nu)}$. Its kernel is precisely the de Sitter Killing vectors. In conventional Fierz–Pauli normalization,

$$
Z_{\mu\nu}=\frac{\rho^2 h_{\mu\nu}-2\rho\nabla_{(\mu}X_{\nu)}
+2X_{(\mu}\nabla_{\nu)}\rho}{v^2},\qquad
B=-\tfrac{M^2}{2}\left(Z_{\mu\nu}Z^{\mu\nu}-(Z^\mu{}_\mu)^2\right).
$$

Here $P$ is the linearized cosmological Einstein density, $Y$ is absent and any $M^2>(D-2)H^2$ works. Neither a background vector nor a preferred slicing is needed.

## Scope and antecedents

[A Partially Massless Superconductor](https://arxiv.org/pdf/2507.15932) motivates the use of a condensate with restricted shifts and gives the scalar-parameter construction. The tower and its mass relations above are established free theory. The additional steps here are the tensor representation on $(\rho,X)$, the polynomial compensation through zeros, and matching two fully specified gauge-fixed densities including the missing trace sector. The result concerns the gauged EFT's Higgs vacuum. It does not assert unitarity of an isolated ungauged higher-derivative phase theory, of fluctuations about arbitrary radial backgrounds, or of a nonlinear completion of gravity. A finite mass increment is essential for the stated vacuum.
