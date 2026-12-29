# Saddle-dominated scrambling of a holographic angular momentum

## Example and scope

Yes. Use the angular momentum of a smooth macroscopic droplet in $\mathrm{AdS}_5\times S^5$, with a mixed boundary condition for the spatially constant R-symmetry gauge potential. Its two unstable orientations produce the exponential in an ensemble average. Almost every orientation in that **same ensemble** has zero exponential rate. Both claims can be checked directly on the boundary, including the large parameter controlling the length of the time window.

This example uses a spatially nonlocal, time-local charge interaction and a stationary symmetry-sector ensemble. The question allows a squared commutator and does not require a thermal black-hole state, strictly local probes or the undeformed CFT Hamiltonian. The interaction acts on the gravitational theory's own conserved charges. No auxiliary quantum mechanical system is coupled to the boundary.

## Boundary theory and bulk implementation

Take strongly coupled four-dimensional $\mathcal N=4$ Yang–Mills theory on a unit three-sphere at even rank $N$, with the usual large-$N$, large 't Hooft coupling gravity limit (string coupling small). Use the $SO(3)$ rotating the first three real scalars. Let $J_i$ be its Hermitian charges, $[J_i,J_j]=i\epsilon_{ijk}J_k$. Write $j=N^2/2$ and take the Hamiltonian
\[
 H=H_0+F(J),\qquad F=\frac{J_x^2+2J_y^2+3J_z^2}{2j}.
\]
This is a well-defined positive deformation. The conserved-charge products can be defined exactly by the compact-group representation in each energy eigenspace of $H_0$, which commutes with all three. The coefficient is of gravitational order $N^{-2}$. One may multiply $F$ by any fixed positive constant to change the rate below. Every R-singlet probe still evolves exactly as under $H_0$.

On the gravity side let $Q_i$ be the corresponding asymptotic rotation charges of the internal sphere, equivalently the integrated electric charges of the R-symmetry gauge fields. They obey the same angular momentum Poisson brackets. Keep the nonconstant boundary sources fixed at zero and add $F(Q)$ to the asymptotic Hamiltonian. The spatially constant boundary multiplier of $Q_i$ is then
\[
 \mu_i=\partial_{Q_i}F .
\]
For example in the convention where a prescribed rotation has Hamiltonian $H_0+\mu_i Q_i$, the surface variation with the rotation held fixed is $\mu_i\,dQ_i$. With the displayed boundary condition this one-form is exact, and the corresponding boundary symplectic flux $d\mu_i\wedge dQ_i$ vanishes. This gives the differentiable generator $H_0+F$, including the required surface term. Equivalently one can time-slice the boundary evolution and Fourier transform the quadratic exponential in each charge into an integral over ordinary uniform gauge sources. The product formula for the three generators handles noncommutation. The large-charge stationary condition gives precisely the above field-dependent multiplier. This establishes the dual prescription for this nonlocal multitrace term directly from the ordinary source dictionary.

In the interior the additional flow is a rigid time-dependent internal rotation of a solution, with its boundary gauge potential transformed accordingly. Such a rotation carrying the asymptotic charge is physical in the fixed boundary axes. Its direction is determined self-consistently by the instantaneous electric flux. There is no curvature growth required in a freely rotating frame. The hyperbolic degree of freedom is the orientation of that flux relative to the three *unequal* boundary coefficients.

For specificity start with the half-BPS state of highest $J_z=j$ built from $Z=\Phi_1+i\Phi_2$. A macroscopic example is the rectangular Schur state with $N$ rows of length $N/2$. In the half-BPS free-fermion description the filled levels are $N/2,\ldots,3N/2-1$, giving a circular annulus with both radii macroscopic. This is a regular horizonless Lin–Lunin–Maldacena droplet. The rectangular profile follows from adding the row lengths to the filled oscillator levels $0,\ldots,N-1$. Its $SO(3)$ rotations give solutions with rotated angular momentum. The protected highest-weight energy and charge are both $j$ in the undeformed theory, and the raising operator kills the state. The orbit therefore spans an exact spin-$j$ irrep, denoted by $V_j$. Degeneracies of other copies are irrelevant because $H_0$ and the $J_i$ preserve this copy. No protection of the *deformed* energies is assumed.

Here is a detail about using the interacting $SU(N)$ theory. In the conventional $U(N)$ oscillator description one can first project the decoupled center oscillator to its vacuum. Its annihilator is $a_{\rm cm}=N^{-1/2}\sum_l a_l$ in particle coordinates. Only the lowest occupied level can move down, giving mean center occupation $1/2$ and projection probability at least $1/2$. The projection preserves total degree and highest weight. It also preserves the macroscopic droplet. Indeed the zero-occupation projector is the Gaussian Weyl integral
\[
 P_0=\int\frac{d^2\alpha}{\pi}e^{-|\alpha|^2/2}
          \exp(\alpha a_{\rm cm}^\dagger-\bar\alpha a_{\rm cm}).
\]
Each displacement translates every particle by $O(|\alpha|/N)$ in the scaled phase plane. For a normalized empirical Fourier mode $N^{-1}\sum_l e^{i k\cdot (q_l,p_l)/\sqrt N}$ the commutator with $P_0$ is therefore $O_k(1/N)$ in norm. The original Slater determinant has variance at most $1/N$ for these bounded one-body averages, by the one-particle projector formula for fermionic variance. Commuting through $P_0$ and dividing by its vacuum overlap preserves concentration on the same profile. Thus the large charge is carried by the gravitational sector itself.

Use the normalized trace in $V_j$, equivalently the uniform mixture of spin coherent states $|n\rangle$ on the orientation sphere. It is stationary for $H$. This is a smooth, fixed measure on the entire orbit. The instability is rare in this measure, with no deliberate localization of the state at the saddle. On the orbit $n=Q/j$ the effective Planck constant is $1/j$ and the rescaled Poisson bracket is $\{n_i,n_j\}=\epsilon_{ijk}n_k$. Dropping the Casimir, the classical Hamiltonian per $j$ is
\[
 E=(z^2-x^2)/2,\qquad (x,y,z)=n.
\]
The bulk dynamics $\dot Q=\mu\times Q$ gives
\[
 \dot x=-yz,\qquad \dot y=2xz,\qquad \dot z=-xy.
\]
Thus the middle-axis orientations are isolated saddles with exponents $\pm1$. All regular energy contours are periodic.

## Leading exponent including the rare phase volume

Take $u=(x-z)/2,\ v=(x+z)/2$, so $\dot u=yu$, $\dot v=-yv$ and $\{u,v\}=-y/2$. Let $\Phi_t$ be the flow, $\nu$ normalized sphere area and
\[
 I(t)=\int|\{u\circ\Phi_t,v\}|^2\,d\nu.
\]
We show $c e^t\le I(t)\le C(1+t)^3 e^t$ for $t\ge1$. The upper bound matters because a local saddle estimate alone only gives a lower bound on an OTOC exponent.

For the lower bound start on the positive-$y$ sheet with $0<u_0<\delta e^{-t}$ and $\delta<v_0<2\delta$ for a sufficiently small fixed $\delta$. Up to time $t$, $u_s\le\delta e^{s-t}$, $v_s\le2\delta e^{-s/2}$, and $y_s>1/2$ by continuity. Since $1-y_s^2=2(u_s^2+v_s^2)$, $\int_0^t(1-y_s)ds\le C\delta^2$. Also $\|D\Phi_s\|\le e^s$ globally. In fact the quadratic form of the velocity Jacobian on a unit vector $w$ is $z w_xw_y-2y w_xw_z+x w_yw_z$, of absolute value at most
$\sqrt{w_y^2(w_x^2+w_z^2)+4w_x^2w_z^2}\le1$.
Differentiating $u_t=u_0\exp(\int_0^t y_s ds)$ at fixed $v_0$ now gives $\partial_{u_0}u_t\ge c e^t$, since $u_0|\partial_{u_0}\int y_s ds|\le C\delta$. The bracket has this size on a set of measure at least $c e^{-t}$. This supplies the lower bound.

For the upper bound let $X$ be the velocity and $Y=\nabla E/|X|^2$ for the round metric. Along a regular contour,
\[
 m=2|E|(1-2|E|)\le |X|^2=x^2+z^2-4E^2\le 1-4E^2=M.
\]
A transported unit initial tangent has decomposition $a_s X+bY$ with $b=dE(w)$ constant and $|b|\le\sqrt M$. Differentiation gives $a'_s X$ equal up to sign to $b[X,Y]$. Since $|\nabla X|$ and $|\nabla^2 E|$ are bounded, $|[X,Y]|\le C/|X|$. Thus $|a'_s|\le C|b|/m$ and $|a_0|\le1/\sqrt m$. This proves
\[
 \|D\Phi_t\|\le C(1+t) M/m\le C'(1+t)/|E|
\]
on every regular orbit, also uniformly near the stable extrema. The energy density near zero is at most $C(1+|\log|E||)$, by $E=-2uv$ in the saddle charts and regularity elsewhere. Integrate the smaller of this derivative estimate and $e^t$, squared, splitting at $|E|=e^{-t}$. This gives the asserted upper bound. Every fixed region $|E|>\epsilon$ contributes only $O_\epsilon((1+t)^2)$.


## Quantum control up to logarithmic times

Set $U=(J_x-J_z)/(2j)$, $V=(J_x+J_z)/(2j)$ and define
\[
 T(f)=(2j+1)\int f(n) P_n\,d\nu,\qquad P_n=|n\rangle\langle n|.
\]
This positive unital map is contractive. Two exact identities are
\[
 [J_i,T(f)]/i=T(\{n_i,f\}),\qquad
 J_i T(f)+T(f) J_i=(2j+2)T(n_i f)-T(\nabla n_i\cdot\nabla f).
\]
The first follows by rotation covariance. For the second, on a single spin-$1/2$ projector $(1+n\cdot\sigma)/2$ the anticommutator with $\sigma_i/2$ equals $n_i P_n+\nabla n_i\cdot\nabla P_n$. Apply the product rule on the symmetric product of $2j$ spins, then integrate by parts using $\Delta n_i=-2n_i$. In particular $U=(1+1/j)T(u)$.

Dropping constants, $H=(J_z^2-J_x^2)/(2j)$ on the irrep. The identities give
\[
 i[H,T(f)]=T(X f)+j^{-1}T(Rf),\qquad X f=\{f,E\},
\]
where $R f=X f+\frac12\sum_{i=z,x}s_i\nabla n_i\cdot\nabla\{n_i,f\}$, with $s_z=1,s_x=-1$. Put $f_t=e^{tX}u$ and
$g_t=\int_0^t e^{(t-s)X}R f_s\,ds$.
Then
\[
 U(t)=(1+1/j)T(f_t+j^{-1}g_t)+O(j^{-2}e^{Ct})
\]
in operator norm. Indeed substitution in the Heisenberg equation leaves only a multiple of $j^{-2} T(R g_t)$. The finitely many derivatives involved are bounded by $C e^{Ct}$ by differentiating the smooth flow equation on the compact sphere and inducting on the derivative order. Unitary evolution bounds the remainder by the integral of the residual. The first correction is necessary here because the commutator will be rescaled by $j$. Exact rotation covariance now gives
\[
 (j/i)[U(t),V]=T(h_t)+O(j^{-1}e^{Ct}),\qquad h_t=\{u\circ\Phi_t,v\}.
\]

In each coherent state the second moment of this rescaled Hermitian operator differs from $h_t(n)^2$ by $O(j^{-1/2}e^{Ct})$, uniformly. In fact for real $h$,
\[
 \|(T(h)-h(n))|n\rangle\|^2
 \le(2j+1)\int|h(m)-h(n)|^2
       \left(\frac{1+n\cdot m}{2}\right)^{2j}d\nu(m)
 \le C\|\nabla h\|_\infty^2/j.
\]
The first inequality follows from the isometry into coherent-state wavefunctions and compression of multiplication, and the second by integrating the squared chord distance. Apply this to $h_t$ and use the same derivative bounds, enlarging $C$.

With angular brackets the stationary trace, take
\[
 C_j(t)=\frac{-\langle [U(t),V]^2\rangle}
 {\langle U^2\rangle\langle V^2\rangle},\qquad
 \langle U^2\rangle=\langle V^2\rangle=(1+1/j)/6.
\]
For sufficiently small fixed $\eta>0$ the above additive error in the rescaled second moment is $o(1)$ up to $\eta\log j$. Integrating over the coherent states proves
\[
 \lim_{\substack{j\to\infty,\ t\to\infty\\ t\le\eta\log j}}
       t^{-1}\log(j^2 C_j(t))=1.
\]
The corresponding median in the coherent decomposition, with the same fixed denominator, grows at most polynomially after rescaling. Indeed a compact set of regular contours has measure greater than half. Even the mean of $\log(1+j^2 C_{j,n}(t))$ is $O(\log(2+t))$ for the per-orientation squared commutator, by the regular-contour bound and integrability of $\log|E|$. This measures typical sensitivity using precisely the probes, initial orientations and time window of the exponential average. The saddle tubes control the difference. The undeformed Hamiltonian is a scalar here. Neither typical thermal chaos in other sectors nor a change in the scrambling rate of a black hole is inferred.

The finite matrices in the verifier test the spin algebra and unnormalized trace at several spins. They illustrate the growing window. The limit follows from the bounds, independently of any exponential fit.
