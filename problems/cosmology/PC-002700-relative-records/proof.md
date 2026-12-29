# A closed curvature memory model and a criterion for shared records

**Definiteness here is branch-relative.** A symmetric unitary cannot select one nonsymmetric global wave function out of the invariant initial state. That fact has no implication that two internal memories must report different skies or a homogeneous sky. I give a local dynamical construction, a sharp criterion for which variables are common records in its linear limit, and the statistics of the readouts. The construction uses the usual quantum probability rule.

The branch interpretation and the importance of redundant records have precedents. See [the symmetry problem](https://arxiv.org/abs/gr-qc/0508100), [Nelson and Riedel](https://arxiv.org/abs/1704.00728) and [Kuroda, Sano and Yamada](https://arxiv.org/abs/2610.23999). The concrete channel here uses internal matter storing the intrinsic curvature of a physical clock slice. It allows an explicit treatment of finite-duration quantum disturbance, unequal response kernels and the loss of information from limited spatial coverage. It is an existence model of internal records. No claim that the actual recombination plasma implements a deliberately chosen impulse is needed.

## 1. The variable and its quantum law

Consider canonical single-field slow-roll inflation and the comoving curvature perturbation $\zeta$, using $h_{ij}=a^2 e^{2\zeta}\delta_{ij}$ in the scalar sector on a uniform inflaton slice. For the late recording epoch one can continue the adiabatic clock by a uniform-density slice. We start with a strictly monotone clock and a finite band of modes whose growing perturbations have frozen by the time of transfer. More generally use the linear transfer including the decaying mode, as below. Throughout, rods, clocks and memories belong to the system. The extra memory variables are late matter degrees of freedom, initially blank, with no extra inflationary source of fluctuations.

With $z=a\sqrt{2\varepsilon_H}M_{\rm Pl}$, the quadratic action is
$$
              \tfrac12\int d\eta\,d^3x\, z^2[(\zeta')^2-|\nabla\zeta|^2].
$$
For $v_k=z\zeta_k$, use $v_k''+(k^2-z''/z)v_k=0$ with $v_k\sim e^{-ik\eta}/\sqrt{2k}$ at early times. These are the Bunch–Davies data, see [Baumann](https://arxiv.org/abs/0907.5424). With the independent real degrees of freedom counted once, equal-time fields commute and their joint spectral measure is Gaussian. For any real test windows $f_i$ let $q_i=\int f_i\zeta$. Its characteristic function is
$$
        \langle e^{it^T q}\rangle=e^{-t^TCt/2},\qquad
 C_{ij}=\int\frac{d^3k}{(2\pi)^3}\,
       \overline{\tilde f_i(k)}\tilde f_j(k)P_\zeta(k),\qquad
 P_\zeta=|v_k/z|^2 .                                                \tag{1}
$$
This follows by writing $t^Tq$ as annihilation plus creation operators and using their scalar commutator in the vacuum. Thus no classical random seed is inserted. To leading slow-roll order $v_k\simeq(1-i/k\eta)e^{-ik\eta}/\sqrt{2k}$, giving $k^3P_\zeta/(2\pi^2)\simeq H_*^2/(8\pi^2\varepsilon_{H*}M_{\rm Pl}^2)$ with parameters at horizon exit. For finite-resolution observables we use smooth windows and exclude a homogeneous dilation. The equations work with a volume and ultraviolet regulator, or directly for smeared variables with finite covariance.

## 2. A local physical memory

In each of two or more initially independent matter components let a comoving parcel have an internal pointer displacement $X_A$ and momentum $P_A$. These may be internal oscillator coordinates with their free rotation removed during readout. A local response to spatial curvature is possible because the matter clock defines the hypersurface. For example take a term in the action per parcel
$$
             P_A\,dX_A-g_A(T) P_A\,{}^{(3)}R\,dT .
$$
Here $T$ is the local clock and the curvature is the scalar of the induced metric on its level surface. Both can be described covariantly with the clock normal and the Gauss equation. The coupling is a specified matter response in this model. It vanishes on the flat background. One may use a smooth pulse and a free pointer kinetic term, subtracting its calibrated free drift. All spatial cells obey the same rule. At linear order
$$
               {}^{(3)}R=-4a^{-2}\nabla^2\zeta .
$$
In particular a constant or linear coordinate mode produces no signal. Position is read relative to a comoving origin and axes in the recorded matter. Displacing the sampling position by a first-order metric or rod perturbation affects this already first-order scalar only at second order. One never needs a preferred origin or direction of the global state.

For an impulsive response, use momentum density per comoving coordinate volume in the continuum notation. In the interaction picture the unitary is
$$
 U=\exp[-i\sum_A\int d^3x\, P_A(x) (L_A\zeta)(x)] ,
 \quad L_A\zeta=-4\kappa_A a^{-2}\nabla^2\zeta ,
$$
with $\kappa_A=\int g_A\,dT$. Finite cell windows can be applied to the outputs. On a regulator this is an ordinary finite-dimensional canonical transformation. Equivalently for any finite set of resolved variables take smeared pointer coordinates. Its exact action is
$$
      X_A\longmapsto X_A+L_A\zeta,\qquad
      \pi_\zeta\longmapsto\pi_\zeta-\sum_A L_A^tP_A ,
             \qquad \zeta\longmapsto\zeta,\quad P_A\longmapsto P_A . \tag{2}
$$
The recoil is essential. We are copying a commuting observable into distinct coordinates, without copying its conjugate. The pointer fields and the scalar transform together under translations and rotations, the pulse commutes with their joint action, and a homogeneous isotropic blank state is admissible. Observers need only receive the displaced matter or a copy of its coarse position. Spatial comparisons can be made later by local signal exchange when the relevant regions are in causal contact. A frame label can itself be retained as a quantum register. Jointly transforming a frame and all fields leaves each reading in that frame unchanged. Equivalently all probabilities here can be computed for windows translated and rotated by the same arbitrary frame, since (1) gives identical answers for each such choice. No normalizable uniform distribution over the translations of infinite space is required.

If a bounded energy realization of the idealized velocity response is wanted, replace the free pointer Hamiltonian plus interaction by $(P_A+m_A g_A{}^{(3)}R)^2/(2m_A)$ in clock time. The extra local curvature-squared potential commutes with the recorded variable during a sharp pulse. At finite duration its force must be included in the calibrated linear evolution. For the estimates below use the displayed linear interaction with a fixed finite band and smooth finite pulse. At finite band a quadratic Hamiltonian defines unitary evolution over a finite time even if its instantaneous potential has an unstable direction. No limit of unbounded information or zero-width pointers at fixed energy is required.

## 3. Resolution and finite pulse disturbance

For commuting equal-time field coordinates $q$ and independent Gaussian blanks, the readouts have the exact form in distribution
$$
                Y_A=M_A q+\xi_A,\qquad
        \langle Y_A Y_B^t\rangle=M_A C M_B^t+\delta_{AB} N_A .       \tag{3}
$$
Here a complete independent set for the band is used as $q$, $N_A$ is the blank covariance, and $M_A$ includes the response and the windows. This follows by conjugating the readout characteristic function with (2). For an equal spatial Fourier window the response at $k\ne0$ is $4\kappa_A k^2/a^2$ times its window factor. Thus two full arrays admit common inhomogeneous records with a known inverse on every retained nonzero mode outside the zeros of both windows. In real space, without a global inverse, any smearing of $\zeta$ with window $\nabla^2 f$ for compactly supported $f$ is directly accessible by smearing the displaced matter against $f$. Such records can be strictly local.

A nonzero duration also works. On a fixed finite band write the interaction as $P^t D_h(t)Z(t)$, with $Z(t)$ a column of free linear field observables, $P$ all the constant pointer momenta and $D_h$ supported in $|t-t_*|\le h$ with bounded integrated norm. The pointer positions are calibrated for any free drift. The free commutator kernel $J(t,r)=[Z(t),Z(r)^t]/i$ is a c-number matrix. The exact output is
$$
 X_{\rm out}=X+\int D_h(t)Z(t)\,dt+
        \int_{r<t}D_h(t)J(t,r)D_h(r)^t\,dr\,dt\,P .                \tag{4}
$$
Indeed the first nested commutator translates the position, the second gives the displayed retarded response and the third vanishes. In (4) take $Z$ to be the free equal-time curvature coordinates, so $J(t,t)=0$. On every fixed band the second integral is $O(h)$ by differentiability, and the first differs from the impulse signal by $O(h)$ in rms for a fixed initial Gaussian state. Thus, at any fixed finite blank widths, both errors vanish in rms. With blank width $\sigma$ and conjugate width of order $1/\sigma$, the recoil error is $O(h/\sigma)$ with fixed response. The limit order matters. For an oscillator with $Z=q\cos t+p\sin t$ and constant pulse of weight $1/(2\sin h)$ on $[-h,h]$, the free output is exactly $q$ and the magnitude of the retarded coefficient is $(2h-\sin 2h)/(4\sin^2h)=h/3+O(h^3)$. This exhibits the effect directly. On finite bands all required errors can be made small at finite parameters. The model does not require per-mode temporal squeezing to turn noncommuting fields into exactly commuting classical trajectories.

## 4. Which records can be definite in common?

For a full-rank Gaussian law on the retained variables there is a necessary and sufficient criterion. A scalar $l^tq$ is independently recoverable to arbitrarily small rms error in every memory, in the low-noise impulse limit, precisely when
$$
                       l\in\bigcap_A \operatorname{ran} M_A^t .      \tag{5}
$$
For sufficiency take $M_A^t w_A=l$ and read $w_A^tY_A$. For necessity the conditional variance given the entire $A$ readout is
$$
       l^t\left[C-C M_A^t(M_A C M_A^t+N_A)^{-1}M_A C\right]l .
                                                                    \tag{6}
$$
At zero noise use the pseudoinverse. This is the squared length of the component of $C^{1/2}l$ perpendicular to the rows of $M_A C^{1/2}$. It is strictly positive outside (5) for at least one array, and even a nonlinear estimator cannot beat the conditional mean in squared error. This proves the criterion. A shared realization extends just to the jointly accessible variables. Missing modes are not obtained by declaring decoherence.

For an explicit branch consistency bound, bin a common scalar with thresholds $t_1,\dots,t_B$. If its density is bounded by $D$, the probability that it lies within $r$ of any boundary is at most $2BrD$. Let $e_A$ be the rms error of the estimator on each array. In the impulse model all readouts and the recorded field commute, hence the probability that any memory gives a different bin from the field is at most
$$
                     2BrD+\sum_A e_A^2/r^2.                         \tag{7}
$$
Use a union bound for finitely many coordinates. Saturation bins handle the unbounded Gaussian tails. For finite duration the memories still commute with one another. Their joint Gaussian laws from (4) converge to the impulse law, and the bin boundaries have zero weight. Thus memory agreement persists to any chosen tolerance. For a branch projector onto an initial field bin, one can instead first restrict the initial wave function to that bin. The finite-mode quadratic transformations converge strongly to the impulsive transformation as the pulse shrinks, by the commuting-momentum translation and quadratic-phase formula underlying (4). Consequently the joint amplitude of an initial bin and inconsistent final memory bins converges to the corresponding impulse amplitude. This avoids treating the disturbed field and an earlier noncommuting observable as simultaneously measured.

The records can be stabilized by reversible copying of the orthogonal bin labels into internal ancillary bits. For instance translate an initially zero register modulo the number of labels, controlled by the corresponding position projectors. This is a unitary on memory and bits. A second register can be routed to another observer. Tracing even one perfect copy makes all off-diagonal bin blocks invisible to operations on the remainder. With total squared norm $\delta$ in inconsistent branches, projecting onto agreement and normalizing changes the pure state by trace distance $\sqrt{\delta}$, so the corresponding local statistics have that error bound. In each high-weight consistent alternative the records refer to the same set of amplitudes. Their relative state is obtained by restricting the final state to the register values and normalizing. The global state still contains every alternative. At least one nontrivial common contrast has a continuous nondegenerate Gaussian distribution under (1), hence vanishing contrast has probability zero and a small unresolved bin has probability controlled by its width. This is how an inhomogeneous relative record occurs without breaking a symmetry of the global density operator.

## 5. Measurable consequences and the selection question

Equation (3) gives a cross-power method independent of blank noise bias. On a finite-volume mode with the volume factor absorbed in $P_k$, let $Y_A=m_A q_k+\xi_A$ and $Y_B=m_B q_k+\xi_B$. Then
$$
              {\mathbb E}\,\frac{Y_A Y_B^*}{m_A m_B^*}=P_k .
$$
Average this estimator over a band, accounting for window coupling by (3). All higher moments follow by Wick pairing in the Gaussian approximation. In the ideal case the variance of the mean square of $n$ independent real quadratures of equal variance $P$ is $2P^2/n$. Redundant copies of the same modes do not reduce this cosmic variance. More generally a sky observable with linear transfer $\Delta_\ell(k)$ has
$$
 a_{\ell m}=4\pi i^\ell\int \frac{d^3k}{(2\pi)^3}
            \zeta_{\bf k}\Delta_\ell(k)Y_{\ell m}^*(\hat k),
 \qquad
 C_\ell=4\pi\int d\log k\,\frac{k^3P_\zeta}{2\pi^2}
                                   |\Delta_\ell(k)|^2 ,
$$
by angular orthogonality and (1). For a real Gaussian sky the noise-free full-sky variance is $2C_\ell^2/(2\ell+1)$. Standard linear matter and photon responses can be inserted as appropriate, see [Ma and Bertschinger](https://arxiv.org/abs/astro-ph/9506072). A two-dimensional sky is not an invertible record of all three-dimensional modes. Finite survey masks and transfer zeros are exactly the sort of limitations in (5). For an interacting initial field replace the Gaussian characteristic function in (3) by the actual equal-time one evaluated at $\sum_A M_A^t t_A$ and multiply by the blank characteristic functions. Copying alone does not generate a primordial bispectrum.

Finally distinguish three claims.

* A unitary commuting with the symmetries preserves invariance of the full state by conjugation. A globally selected asymmetric field does not follow from that evolution.
* A literal selection rule that only dephases already copied bins with Born probabilities leaves all block-diagonal record statistics identical, including the cross spectra above. One cannot claim a distinguishing primordial spectrum without specifying additional dynamics.
* There is an operational distinction in principle if **all** coherent copies can be controlled. In an ideal finite pure experiment undo the closed copying evolution and test return to the initial state. Unitary evolution gives one. Actual bin selection with probabilities $p_j$ gives $\sum_j p_j^2$, by orthogonality of the branch projectors. One can formulate the return test relative to the internal preparation, with an invariant initial state. Access to the actual cosmological environment on that scale is not assumed. Earlier stochastic modifications can also change $C$ or higher cumulants, in which case (3) specifies their observational transfer.

This answers the records question with internal quantum dynamics and conditional definiteness. It neither derives a single global outcome from unitarity nor relies on a nonzero one-point function of the symmetric state.
