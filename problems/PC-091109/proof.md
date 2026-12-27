# No finite accumulation of FSSH attempts at a transverse seam

**Answer A.** Under the equations of [PC-91109](https://openrsi.foundation/openrsi-physics/#commons/p/PC-91109) even accumulation *away* from the seam has probability zero. Both accepted hops and frustrated reversals are counted. Below, a finite-horizon estimate also gives an $O(m^{-1/2})$ upper bound on the probability of $m$ attempts for the initial laws in the question.

The issue is controlling all attempt counts at once. The singular momentum Jacobian is cancelled in the transport of **attempt flux**. One must still justify using that cancellation for a possibly explosive minimal process.

## 1. Reference density and flux

Use the stated $S^3$ dynamics, Lebesgue volume in $(R,P)$ and counting measure on the surface $i$. Denote the product volume by $\nu$. Put $w_i=|c_i|^2$, let $X_i$ denote free adiabatic flow differentiation and set $B_i=X_i w_i$. On each sheet use the energy cutoff
$$
 e_i={\bf1}_{|P|^2/2+E_i(R)\le E_*},\qquad F_i=e_i w_i
$$
where $E_*$ is above the initial energies. This reference need only be locally integrable. The flow preserves $\nu$ locally since the base is Hamiltonian and the fiber evolution along each base path is unitary. It preserves $e_i$. The possible sign change of a real frame preserves all densities used here.

Let $\lambda_i$ be the prescribed attempted-hop intensity and $J$ the full attempt map. With $x_+=\max(x,0)$ one has, as measures,
$$
 \lambda_i F_i=e_i(-B_i)_+,\qquad
 J_*(\lambda F\,d\nu)_i=e_i(B_i)_+\,d\nu.                 \tag{1}
$$
Indeed, fix $R,c,P_\perp$ and a common unit vector along the coupling. In the resulting signed coordinate $p$ write $B_-=K p$, $B_+=-K p$ with $K$ independent of $p$ (subscripts on $B$ here denote sheets). For $K=0$ both fluxes vanish. Set $a^2=2\Delta E$. The high-momentum lower sheet $|p|>a$ is exchanged bijectively with the upper sheet $p'\ne0$, with $p'^2=p^2-a^2$ and unchanged sign. The identity $|p|\,dp=|p'|\,dp'$ for positive volume elements cancels the rescaling Jacobian, and $B$ changes sign after multiplication by the positive speed ratio. On the remaining lower sheet $|p|<a$ reversal $p\mapsto-p$ gives the same balance. The branches have disjoint images up to null thresholds. Energy is conserved on each branch. Coupling zero gives zero flux. At $w_i=0$ also $B_i=0$. This proves (1) by disintegration. In particular
$$
 X_iF_i+\lambda_iF_i=e_i(B_i)_+ .                        \tag{2}
$$
The derivative is along flow lines, so no regularization of the energy cutoff is needed.

## 2. Comparison before taking any infinite-attempt limit

Kill on exiting a bounded open region $G$ away from the seam and with active $w_i>\epsilon>0$, also killing when the image of an attempt leaves $G$. One can take $|R|,|P|<M$ and $\mathrm{dist}(R,\Sigma)>1/M$. The rate in this region is bounded. Write $S_t$ for density transport on each sheet with killing and with survival factor $\exp(-\int\lambda_i)$ up to time $t$. Thus it follows the unique backward characteristic if that entire segment stays inside and gives zero otherwise. Write $K_G f$ for the density of incoming attempts from $f$ inside $G$, retaining only images in $G$. The changes of variable above give existence of this density for absolutely continuous input. Positivity and (1) give $K_G(F|_G)\le e_i(B_i)_+$ there.

Integrating (2) backwards from an endpoint inside $G$, with the survival factor as integrating factor, gives
$$
 S_t(F|_G)+\int_0^t S_{t-s} K_G(F|_G)\,ds\ \le\ F|_G .
$$
At a backward boundary hit one drops a nonnegative boundary term. For any initial subdensity $f_0\le F|_G$, the alive density summed over at most $m$ attempts satisfies
$$
 f_t^{[0]}=S_t f_0,\qquad
 f_t^{[m+1]}=S_t f_0+\int_0^t S_{t-s}K_G f_s^{[m]}\,ds .
$$
This is conditioning on the last attempt using the exponential clocks. Induction bounds every sum by $F|_G$. Bounded rate permits summation over $m$ in this killed problem. In particular no invariance or global existence for the target process was presumed.

## 3. Exhaustion and exclusion of explosions

Start first with the subprobability density $f_0=\rho_0{\bf1}_{w_i\ge\delta}$ for $0<\delta<1$. It is bounded by $\|\rho_0\|_\infty F/\delta$. Up to time $T$, reachable positions and momenta lie in a common compact box $D$ by the energy bound and the speed estimate in the problem. In every killed region the expected attempt count (including a terminal attempted jump) is at most
$$
 \frac{T\|\rho_0\|_\infty}{\delta}\int_D
     \sum_i e_i(-B_i)_+\,dR\,dP\,d\sigma(c)
 \le C_T/\delta.                                       \tag{3}
$$
This follows by integrating the intensity against the alive law, equivalently by summing the clock densities before each attempt. Here $D$ includes all electronic states. In each compact seam chart $(g,h,y)$, $|B_i|$ is bounded by a constant times $1/\sqrt{g^2+h^2}$ because the momenta and the gradients of $g,h$ are bounded. This singularity is integrable in the two normal coordinates. A finite cover suffices and the remaining integrand is bounded.

Use the same clocks on increasing regions with $M\to\infty$, $\epsilon=1/M$. Almost surely each existing finite prefix through an attempt has positive minimum active population on its finitely many closed flow segments, counting both endpoint states at jumps. Indeed before a first population zero along a segment the integrated hazard is at least the log of the initial population divided by the current population, so the clock rings earlier. An actual attempt has $B_i<0$ almost surely, requiring both amplitudes nonzero. This argument starts at a positive active population almost everywhere and applies by induction. Attempt times before a seam hit have densities on the regular segments. Null threshold momentum sets have zero attempt flux by the killed comparison on any pre-attempt compact segment, followed by a countable exhaustion. Thus no exceptional rescaling convention affects the argument.

Every such prefix stays off the seam and eventually occurs in the killed process. This also holds for every finite prefix of an exploding path, even if the full path has no limiting momentum. Fatou applied to the counts therefore extends (3) to the number $N_T$ of attempts before termination and by time $T$, with value infinity on finite-time accumulation by $T$. The omitted initial mass is $O(\delta)$ because the squared modulus of a coordinate under normalized uniform $S^3$ volume is uniform on $[0,1]$ and the initial density has compact support. Hence
$$
 \Pr(N_T\ge m)\le C_0\delta+C_T/(m\delta).
$$
Taking $\delta=m^{-1/2}$ for $m>1$ proves non-explosion and the stated tail estimate.

## 4. Seam access with finitely many attempts

For clarity this also follows directly using the same comparison. At fixed $t$ every still alive path with finitely many attempts through $t$ exhausts into the killed regions. Its sublaw for the truncated initial density is dominated by $\|\rho_0\|_\infty F/\delta$ on $D$. Partition the horizon into $m$ equal intervals. A first hit in an interval open on the left and closed on the right requires the alive position at the left endpoint to be within $V T/m$ of the seam, where $V$ bounds speed. On the compact box this tube has position volume $O(m^{-2})$ by transversality. Integrating out the bounded momenta and compact electronic fiber, then summing, gives $O(1/(\delta m))$. Send $m$ to infinity and then $\delta$ to zero. There is no initial seam mass. This proves both asserted zero probabilities under the minimal convention.

The finite-attempt volume argument and model come from [Huang's proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/9371). The new comparison controls the entire sum over attempts. It uses unchanged electronic amplitudes at attempts, the specified reversal and the outflow sign. Other frustrated-hop or decoherence rules need their own flux identity. A pointwise asymptotic for the energy-gap density is outside this claim.
