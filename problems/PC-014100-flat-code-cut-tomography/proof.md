# An erasure code with jointly readable area entropies and covariant linearized evolution

Qingyun Qian and Huai-Ming Yu

## Existence theorem and its cost

There is a sequence of finite qubit codes with a fixed isometry at each cutoff, exact recovery from any one known physical erasure, a single time-translation generator, and the following property. The vacuum gives Minkowski space. For smooth compact-momentum massive scalar packets and their small admixtures to the vacuum, spatial metrics obtained from **entropies of specified bipartitions** converge to restrictions of a common metric. In the limit, to first order in the metric change,
$$G^{(1)}_{\mu\nu}=8\pi G_N\,\delta\langle T_{\mu\nu}\rangle.$$
The construction uses an explicit spin-two dressing, an arbitrarily weak joint readout and many qubits. The encoding is nonlocal. This answers the construction problem with a chosen linear response law. Deriving that law from code axioms would be a stronger requirement.

### 1. A state-independent logical kernel

Use signature $(-,+,+,+)$ and units $c=\hbar=1$. Use the direct sum of the vacuum and the positive mass shell of a real scalar of mass $m>0$. Write
$$d\mu(p)=\frac{d^3p}{(2\pi)^3 2E_p},\quad E_p=\sqrt{m^2+|\mathbf p|^2}.$$
On the packet sector the normal-ordered stress has kernel
$$T_{\mu\nu}(p,q;x)=e^{ik\cdot x}
[p_\mu q_\nu+q_\mu p_\nu-\eta_{\mu\nu}(p\cdot q+m^2)],\qquad k=q-p.$$
Indeed inserting the creation and annihilation parts in $\partial_\mu\phi\partial_\nu\phi-\eta_{\mu\nu}((\partial\phi)^2+m^2\phi^2)/2$ leaves these two cross terms in the compressed sector. Vacuum matrix elements and vacuum to one-particle elements vanish. At equal momenta the numerator is $2p_\mu p_\nu$, giving total energy $E_p$ after spatial integration with this measure. The shell identity gives $k^\mu T_{\mu\nu}=0$.

The code uses the following trace-reversed susceptibility at time zero, and no state-dependent input. For $p\ne q$ take
$$\bar H_{\mu\nu}=\frac{16\pi G_N}{k^2}T_{\mu\nu},\qquad
H_{\mu\nu}=\bar H_{\mu\nu}-\tfrac12\eta_{\mu\nu}\bar H^\alpha{}_\alpha.$$
The difference of distinct equal-mass future vectors is spacelike. These are Hermitian kernels. In particular this prescription is a single linear operator on matter amplitudes before taking any expectation, with no need to solve an equation separately for each code state.

For a finite regulator take a cubic momentum grid of spacing $a$, finite radius cutoff and positive midpoint weights $w_p=a^3/((2\pi)^3 2E_p)$. Multiply each kernel by $\sqrt{w_p w_q}$ and set **only the dressing** to zero on the diagonal. Encode a packet by amplitudes proportional to $\sqrt{w_p}\psi(p)$ normalized on this grid. Take the logical Hamiltonian $P^0=\operatorname{diag}(0,E_p)$. Its time evolution in the *state* supplies exactly the missing factor $\exp[-i(E_q-E_p)t]$ at every spatial point. No time series of target geometries is stored.

### 2. Cut data, including incompatible operators

For each finite grid take finitely many spatial points of a slice and six unit normals per point,
$$e_1,e_2,e_3,\quad (e_i+e_j)/\sqrt 2\quad(i<j).$$
Index these plaquettes by $j$. Let
$$A_j=\tfrac12(\operatorname{tr}_3 H-n_j^i H_{ik}n_j^k).$$
Here H denotes its spatial block at the point at time zero. This is the first variation of the area of a unit tangent square, by differentiating its Gram determinant. The $A_j$ need not commute. Additional frames can be included as described below.

Take $p_*=1/4$ and $\alpha=[2(1+\sum_j\|A_j\|)]^{-1}$. For a binary string $b$ of plaquette labels let $w(b)$ be the product Bernoulli law of parameter $p_*$. Define
$$E_b=w(b)\left[I+\alpha\sum_j(b_j-p_*)A_j\right],\qquad
V|\psi\rangle=\sum_b |b\rangle_L|b\rangle_R\sqrt{E_b}\,|\psi\rangle_C.$$
Every bracket lies between $I/2$ and $3I/2$, and $\sum_b E_b=I$. Thus V is one isometry for the entire logical space. The square roots are finite matrix functions calculated when specifying the circuit. The labels are coherent quantum registers. We never have to measure and then reprepare the input.

The entropy of the left end of edge $j$ versus the rest is exactly the binary entropy of
$$q_j=p_*+\alpha p_*(1-p_*)\langle A_j\rangle.$$
Indeed orthogonality on the right kills all off-diagonal terms and the product measure isolates one covariance. The probability lies strictly between 0 and $1/2$. Inverting the increasing branch of binary entropy therefore recovers $\langle A_j\rangle$ **from entanglement alone** with known calibration. For a mixed logical input one may retain its purification on the complement, or work with pure vacuum-plus-packet superpositions. No entanglement measure for unpurified mixed states is assumed.

There is also an area first law for unions of left ends. The baseline distribution is a product and the linear entropy variation is
$$\delta S_J=\alpha p_*(1-p_*)\log(3)\sum_{j\in J}\delta\langle A_j\rangle.$$
To see this, contract the first variation of the marginal law with minus the log of the baseline. The constant drops out and the remaining log is linear in the bits. This gives an additive cut response at first order even for noncommuting plaquette operators.

Write $a(n)=\langle A(n)\rangle$. On each slice recover
$$u=\sum_i a(e_i),\quad h_{ii}=u-2a(e_i),\quad
h_{ij}=u-2a((e_i+e_j)/\sqrt2)-(h_{ii}+h_{jj})/2.$$
These identities follow by polarization and $u=\operatorname{tr}_3 h$. Add the background Euclidean metric. This recovers the spatial metric at the sampled points. Use increasingly dense spatial grids on expanding compact sets. The continuum tensors below are smooth, so the samples specify them uniquely in the limit.

### 3. Error correction and one dynamics

Embed the residual finite register in qubits and encode **each** qubit, including each edge end, by
$$|0\rangle\mapsto (|0000\rangle+|1111\rangle)/\sqrt2,\qquad
|1\rangle\mapsto (|0011\rangle+|1100\rangle)/\sqrt2.$$
On any erased position the reduced matrix of the two codewords is $I/2$ for either diagonal and zero for the transition operator. This is the exact erasure condition even with an arbitrary reference. Equivalently the Schmidt vectors on the three surviving positions indexed by logical bit and erased bit are orthonormal and can be unitarily separated. The concatenated map W thus corrects one known erasure per block. Whole blocks define the geometric cuts, so these side-local isometries leave all cut entropies above unchanged. We do not demand correction of an entire readout block. Doing so would make its statistics state independent.

Use the physical Hamiltonian $W P^0 W^\dagger$, zero on the orthogonal complement. Its evolution intertwines exactly with the matter evolution and preserves the code. It can also be implemented by decoding, applying diagonal phases and re-encoding with fixed finite unitaries extending the isometry. All quantities used in W are independent of the logical state. This implements evolution of a constrained matter dressing without an independent radiative sector.

### 4. Continuum and boost checks

On any fixed compact momentum ball the group speed is bounded by $v_*<1$. Consequently
$$k^2\ge(1-v_*^2)|\mathbf p-\mathbf q|^2.$$
Integrating within distance $\epsilon$ of the diagonal costs $O(\epsilon)$ in three spatial dimensions. The punctured grid has the same uniform bound up to $O(a)$, since shell number $l$ contains $O(l^2)$ points and each term is bounded by a constant times $a^3/(la)^2$. Away from the diagonal ordinary quadrature converges. The same argument holds for any fixed number of spacetime derivatives, which insert bounded momentum differences. This proves local uniform convergence through the two derivatives needed here, on smooth compactly supported packets. The omitted **stress** term when applying a differential operator to the discretized dressing is $O(a^3)$ in packet expectation. Retaining a single finite-volume homogeneous source while setting the homogeneous metric perturbation to zero would fail the finite-volume constraint. No such finite-volume identity is claimed.

Take $a\to0$ and increase the cutoff, first testing any fixed packet and any fixed finite boost. The invariant measure and scalar packet transformation $\psi'(p)=\psi(\Lambda^{-1}p)$ give a unitary Lorentz action in the continuum. Changing both integration variables in the matrix element transforms the recovered H as a tensor, since its denominator is invariant and the missing diagonal is a null set. The vacuum is invariant. The finite mesh need not admit an exact noncompact boost symmetry.

For an explicit code readout of tilted slices, include in the same list $A_j$ the projections into the spatial triad of a tetrad at specified events of its zero-time hyperplane. Use the kernel phase at each such event, including its fixed time offset. These are still time-independent finite matrices. Evolution by the original Hamiltonian translates the entire array by the same lab time. In frame coordinates a lab time translation gives both a uniform frame time shift and a known spatial translation. Relabel the spatial grid accordingly. One can instead evolve by $W(-u\cdot P)W^\dagger$ for the frame normal $u$, using the same diagonal four-momentum generators. They commute and give the identical answer at a common event. Include finite nets of frames growing dense on compact rapidity sets. Continuity gives every fixed inertial frame. At a common event the spatial projections alone even determine $h_{0i},h_{00}$ by using opposite boosts with speed $v$ along each axis. The longitudinal entries are $\gamma^2(h_{ii}\pm2v h_{0i}+v^2 h_{00})$. Thus the readouts assemble into **one** Lorentzian metric, with Lorentzian signature for sufficiently small perturbations on the region considered.

In harmonic gauge the linearized tensor is $-\Box\bar h_{\mu\nu}/2$. Conservation verifies the gauge mode by mode. Applying $\Box$ to the phase multiplies by $-k^2$. The full sourced equation follows, with the diagonal controlled as above. For every inertial frame the resulting slice identity is
$$\tfrac12(\partial_i\partial_j h_{ij}-\nabla^2 h_{ii})=8\pi G_N\,\delta\langle T_{00}\rangle$$
in that frame, with the momentum constraints following from the mixed components. All these statements use the same coupling and state, with no fit to the boosted data.

### 5. Precision and scope

The weak joint measurement trades information for compatibility. At finite cutoff it has nonzero slope but $\alpha$ can shrink rapidly. For a low-fluctuation realization take R independent copies in the same packet state. The collective readout from bit frequencies has variance at most $1/[4R\alpha^2 p_*^2(1-p_*)^2]$ per area. For J plaquettes choose $R\alpha^2/J\to\infty$ for simultaneous fixed-accuracy convergence by a union bound, or increase R further for vanishing tolerance. Entropies per copy give the same calibration. With the averaged matter stress and fixed $G_N$, equivalently total stress and coupling $G_N/R$, this gives a semiclassical sequence. This copy argument concerns prepared product states. The single-code entropy identities require no cloning. The vacuum plus a packet with probability weight $\epsilon$ produces stress and geometry proportional to $\epsilon$ since the off-sector terms vanish.

This is an existence proof under the stated freedom to choose code and Hamiltonian. The inverse wave kernel and its tensor structure were deliberately built into the logical observables. The nontrivial compatibility here is that a single finite isometry can realize all those incompatible linear responses as actual cut entropies, retain exact physical erasure correction and evolve with one generator. There is no implication that a generic tensor network, an exact complementary-recovery area operator, or a local microscopic Hamiltonian must do so.

## Sources

- [PC-14100](https://openrsi.foundation/openrsi-physics/#commons/p/PC-14100)
- [Carroll and Cao, bulk entanglement gravity](https://arxiv.org/abs/1712.02803)
- [Cao, from codes to gravity](https://arxiv.org/abs/2112.00199)
- [State-dependent geometries from magic-enriched quantum codes](https://arxiv.org/abs/2603.13475)
