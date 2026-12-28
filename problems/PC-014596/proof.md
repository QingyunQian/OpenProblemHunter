# Majorana transport in a paired crystal with specified glide and junction rules

Strict glide here is an extra kinetic restriction. A pair reservoir can relax it even at fixed total parity. The two junction rules are alternative engineered paths with their signs specified in advance. I withdraw the inference of a unique pure-braid sign from the exchange of identical defects.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9762#issuecomment-8112765777) asks for the full glide trajectory and points out the role of the condensate and the ambiguity of the sign.

## Choice of phase

Consider spin-polarized fermions in a two-dimensional self-organized rectangular paired solid. Take the topological weak-pairing stack along material direction 1 and the trivial weak index along the other chain orientation. Invariantly the weak reciprocal vector is $G_2/2$, with $G_i\cdot a_j=2\pi\delta_{ij}$. I assume the paired crystalline phase and construct its low-energy defect theory. Its existence is not an assertion that an arbitrary repulsive Wigner crystal forms such a pair condensate.

A material description uses two compact phases $X^i$ with equilibrium gradients $G_i$ and density harmonics $\cos X^i$. The action for smooth displacements $u$ with $X^i=G_i\cdot(x-u)$ has kinetic density $\rho|\dot u|^2/2$ and energy $C_{ijkl}u_{ij}u_{kl}/2$, with positive elastic form on symmetric strains. The pair phase has a compressibility and a gradient stiffness. There is no substrate potential for $u$. Translating all density ridges translates the fermion orbitals and pairing links too. The normal modes include acoustic phonons. A finite specimen with center of mass fixed as a coordinate choice regulates the infrared.

For a local gapped fermion representative put one complex orbital $c=(a+ib)/2$ on each material site. At the solvable pairing point the gapped links are $iJ b_{l,j}a_{l+1,j}$ along each row $j$, $J>0$. This is a parity-conserving BdG description in a fixed condensate gauge. Smooth strain may change link strengths without changing which Majoranas are paired. Small generic transverse couplings remove separate row parity; retain total parity, a bulk fermion gap and the weak index. The construction uses the known weak-superconductor dislocation mechanism and Majorana exchange rule cited in the README. Its purpose here is to impose the dynamics and mobility of the *material* lattice on those operations.

## Defect data and motion

Work in the orientable sector with no isolated rotation defects or condensate vortices. Allowed singularities are dislocations (rotation-defect dipoles) and their composites, with integer charges $n_i=-\oint dX^i/(2\pi)$ and Burgers vector $b_{\rm el}=\sum n_i a_i$. The defect path integral sums material configurations with these windings, local core energies and finite positive core inertia. On each time slice use the fermion links above in the cut and reglued material frame. Adiabatic link changes transport the core Hilbert spaces as specified below. Remote compensators or opposite defects ensure net neutrality. Only dislocations whose separation stays large compared with the core radius are braided.

A cut translated by $n_2$ rows terminates $|n_2|$ chains at its endpoint, up to creation of paired ends. An integer shift along a row merely continues its pairing pattern. All local even bilinears on the terminated modes are allowed. A real skew matrix of generic couplings has nullity zero for an even number and one for an odd number. Thus a core carries a protected Majorana precisely for
$$
 \nu(b_{\rm el})=n_2\bmod 2=G_2\cdot b_{\rm el}/(2\pi)\bmod 2=1.
$$
The parity obstruction persists under local continuous gap-preserving deformations: nonzero eigenvalues of the skew matrix enter and leave zero in pairs. The label adds modulo two on fusion. Fix the even-core sector without any incidental bound quasiparticle.

In material coordinates a displacement $dR$ of a Volterra end sweeps signed area $b_{\rm el}\times dR$. In units of the primitive cell area this is the number of cells that must exchange material with the vacancy/interstitial sector. This gives the following separate rules.

A paired solid need not obey strict glide. As emphasized in the [elasticity duality discussion](https://arxiv.org/abs/1808.05621), a superfluid can exchange material with the crystal. A number-conserving description permits exchange with the condensate at fixed total number. Its BdG counterpart retains total parity. Here is a conditional microscopic counting rule. If a decoration locks an integer $q$ fermions to a cell, climb through $m$ signed cell areas exchanges $qm$ fermions. An even transfer can proceed through pairs, freely as far as this selection rule goes. A large core barrier or weak pair tunneling can still suppress the rate. For odd $q$ a one-cell transfer is odd. It is forbidden in a projected sector with only even transfers and no compensating parity change. With a gapped compensating quasiparticle it costs the excitation energy and is suppressed at low temperature. Virtual intermediate excitations can permit a two-cell step even then. A zero mode exchanging parity with the rest of the system can change this conclusion and the fusion sector must be tracked. The count assumes actual integer locking, not a mean filling. In particular there is no derivation of a parity ban on single steps at arbitrary compressible filling. Strict glide of all individual cores requires an extra restriction, for example enforcing zero matrix element for every nonzero swept area, including multi-cell steps. Finite barriers can only approximate it on a specified time scale.

* For strict local glide set $b_{\rm el}\times\dot R=0$ at each separated core. In a simply connected planar sample, identical defects stay on parallel lines. They cannot swap lines, or pass through each other on the same line. For nonparallel lines the two slide coordinates form a plane with one collision point removed. A rectangle around that point in the two slide coordinates winds the relative displacement once, since the map $(s,t)\mapsto R_1^0-R_2^0+s b_1-t b_2$ is invertible. With sufficient room this gives either sense of a mutual winding without any climb. Parallel lines allow no mutual winding. These statements hold for separated fixed-charge paths, not reactions or transport around a periodic sample.
* With a mobile material reservoir allow finite local climb matrix elements as well as glide. A completed winding has zero integrated material cost for each returning core. An exchange of identical Burgers charges has zero summed signed cost. Intermediate changes must be supplied by the reservoir. For a paired reservoir use a decoration with two particles per material cell or allow intermediate vacancy excitations, keeping total parity fixed. In this case paths in the punctured plane are available. In a strict number-conserving normal solid one cannot infer this second dynamics from the weak index.

## Operations on the core space

A local reconnection step is explicit. To move a free Majorana $\gamma_1$ through a paired link $\gamma_2,\gamma_3$ turn on
$$
 iJ\gamma_2(\gamma_3\cos s+\gamma_1\sin s),\qquad 0\le s\le\pi/2 .
$$
The gap is constant and the free linear combination is $\gamma_1\cos s-\gamma_3\sin s$. The sign of the new pairing can be reversed with a corresponding change of transport sign. Newly needed trivial orbitals enter as paired dimers. A chain end can thus be lengthened or shortened along the row. For a step between neighbouring rows one reroutes the last link by the same three-mode rotation using an adjacent dimer, with transverse links permitted at the core. Such changes implement the difference between the two local Volterra cuts while the bulk pairing away from the moving tip stays gapped. A change in the number of available sites still has the separate material requirement above.

For a simple exchange of identical odd cores the two transported real zero modes must finish at each other's sites, up to signs. Spectators are fixed, and a returning gapped sector has unchanged parity. Conservation of total parity then requires the signed permutation on the two zero modes to have determinant one. Consequently, up to core sign choices and orientation, the operation is
$$
 U_{ij}=\exp(\pi\gamma_i\gamma_j/4),\qquad
 U_{ij}^\dagger(\gamma_i,\gamma_j)U_{ij}=(\gamma_j,-\gamma_i).
$$
In the two fusion channels its phases differ by $\pi/2$. A full winding gives $U_{ij}^2=\gamma_i\gamma_j$, with opposite eigenvalues in the two channels. With four odd cores and fixed total parity this is observable, and exchanges sharing one core do not commute even projectively. Reversing the path inverts the operation.

## Different charges at an engineered crossing

Take a charge $a_2$ on one glide line and $a_1+a_2$ on the other. Label the four rays cyclically $0,1,2,3$ with opposite rays on one line. Put each tip a large distance $L$ (in its own lattice steps) from the origin on rays 0 and 1. Move one tip at a time through the origin to the opposite end, in order $0\to2,1\to3,2\to0,3\to1$. This is the rectangle in slide coordinates. The other tip is always remote. The core worldlines never intersect. Here are all the fermion terms that vary, in a junction model added to the parity decoration. The remaining dimers and compensators are spectators. The port network represents routed chain ends in the defect sector. It does not add an independent pair of free modes on top of two unpaired core modes. This assumes the unpaired ends can be attached to those ports and the links along the cut can be controlled. There is no claim that the unmodified straight-row Hamiltonian realizes this network.

Use central Majoranas $p_j$ and dimers $iJ u_{jr}v_{jr}$ at steps $r=1,\ldots,L$ on each unused ray. To extend a free tip $w$ (initially $p_j$, subsequently $v_{j,r-1}$), replace the next dimer for $0\le\theta\le\pi/2$ by
$$iJ u_{jr}(v_{jr}\cos\theta-w\sin\theta).$$
Its zero vector $w\cos\theta+v_{jr}\sin\theta$ transports with positive sign. An occupied ray consists of the final links of these steps. Retract by reversing the steps in reverse order.

At a corner the two empty rays are $j,j+1$ in cyclic order. Add precisely $iJ c_j p_j p_{j+1}$, where $c_j=\pm1$ is fixed once for each edge. For the four crossings use $j=2,3,0,1$ respectively, always modulo four. Retract ray $j+2$ to its port. Rotate the one central link through
$$iJp_{j+1}(-c_j p_j\cos\theta+c_{j+1}p_{j+2}\sin\theta).$$
It finishes at the required new edge $j+1,j+2$. Its normalized zero vector is
$$p_{j+2}\cos\theta+c_jc_{j+1}p_j\sin\theta.$$
Extend out along $j$. The second zero vector stays constant throughout each crossing. The displayed real unit vectors have zero internal connection, including off-diagonal elements because the stationary tip has disjoint support. Every varying block is one normalized dimer plus one free Majorana. The many-body fermionic excitation gap outside the zero space is $2J$ throughout. At the last corner every dimer and sign is exactly back at the starting value.

The first charge acquires $(c_2c_3)(c_0c_1)$, the second $(c_3c_0)(c_1c_2)$. Changing the convention at a port flips two incident edge signs and preserves the product. A negative product gives the simultaneous sign reversal, implemented projectively by $\gamma_1\gamma_2$. A positive one gives identity. Only relative fusion phases are specified. These two Hamiltonian protocols exhibit the role of extra reconnection data. Their existence in an enlarged, controllable defect Hamiltonian does not establish that both are possible by passive motion in one fixed bulk and core model.

The adiabatic statement takes finite size first, with transport slow relative to the gapped fermions and finite-volume sound frequencies but short compared with the inverse splitting of separated zero modes. At the dimer point the splitting vanishes. At finite correlation length an exponentially small splitting allows this window at separations growing faster than the logarithm of size. Ordinary elastic, condensate and dynamical phases are common to the fusion space in the separated limit because local parity-even operators on a single isolated Majorana are scalar there. They need not be topological. The nonbosonic conclusion concerns the protected relative operation in this stated phase. It neither gaps the phonons nor assigns a universal scalar exchange angle to every crystal of fermions.
