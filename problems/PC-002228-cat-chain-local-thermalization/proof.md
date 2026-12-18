# Two uniform thermalization windows in a coupled quantum cat chain

Use a closed, discrete-time system. Here thermalization means density-one convergence of a local eigenstate expectation to the uniform (infinite-temperature) value, and convergence of a time-averaged local measurement on typical initial states specified below. There is no conserved continuous energy in this example. The microcanonical analogue is the full quasienergy circle. No bath or random gates are used.

## Family and exact semiclassics

On a periodic chain of $L\ge3$ two-tori per-site coordinates are $(q_j,p_j)$ modulo one. Let $B=4I+S+S^{-1}$ with $S$ the cyclic shift. First kick $p'=p+Bq$, then drift $q'=q+2p'$. The symplectic integer map is
$$A=\begin{pmatrix}I+2B&2I\\ B&I\end{pmatrix}.$$
The kick couples neighbors. In spatial Fourier coordinates each block has determinant one and trace $2+2b\ge6$, $b\in[2,6]$. Thus there are no unit-modulus eigenvalues. Classical mixing follows by character orthogonality: any nonzero integral character escapes every finite set under $(A^T)^t$ (a purely contracting integral vector is impossible), then use density of polynomials. The per-site instability persists as $L$ grows.

Quantize at odd local dimension $N\ge3$, $\hbar_{\rm eff}=1/(2\pi N)$. In position basis $x\in(\mathbb Z/N)^L$ apply the phase $\exp(\pi i x^TBx/N)$ and then in momentum basis $k$ the phase $\exp(-2\pi i k^Tk/N)$. The even diagonal of $B$ ensures periodicity. These give a unitary $U$ on $N^L$ dimensions with a product of nearest-neighbor phase gates in the kick. For an integral label $(r,s)$ use
$$W(r,s)\psi(x)=e^{2\pi i r\cdot(x+s/2)/N}\psi(x+s).$$
Use integral lifts in this formula. Conjugation $U^\dagger W U=W(A^T(r,s))$ follows by subtracting the quadratic phases: the drift sends $s$ to $s+2r$ and the kick then adds $B(s+2r)$ to $r$. This is an exact Egorov identity. Reducing labels mod $N$ can produce signs but distinct residues give orthogonal operators in normalized Hilbert–Schmidt product by the shift and character sums.

## A uniform quantum variance bound

Take $O=\cos(2\pi x_0/N)$, norm at most one, trace zero. Define
$$T_L=\lfloor(L-1)/2\rfloor+1,\qquad T_N=1+\max\{t\in\mathbb Z_{\ge0}:2\cdot19^t<N\},\qquad T=\max(T_L,T_N).$$
I claim that for **every** orthonormal eigenbasis,
$$N^{-L}\sum_\nu|\langle \nu|O|\nu\rangle|^2\le 1/(2T).$$

Start the positive Fourier label at $(e_0,0)$. For $0<t\le\lfloor(L-1)/2\rfloor$, the position-label component at distance $t$ to the right is exactly $2^t$: its outermost contribution must use the same one-step shift at every iteration, and the momentum-label component only reaches distance $t-1$. The other direction has not reached that site. This coefficient is a unit modulo **any odd** $N$. Thus distinct times before the two fronts meet have distinct labels even up to sign. The same holds for all times below $T_N$ by a different argument: the maximum row sum of $A^T$ is at most 19, so reducing labels cannot identify any two even up to sign. Distinctness over the integers follows from hyperbolicity. The longer of these two windows is therefore available. A label and its negative are always distinct since the map is unimodular and $N$ odd.

Consequently the $T$ evolved cosines are orthogonal with squared norm $1/2$. Their time average has squared norm $1/(2T)$. Every eigenstate sees the same expectation of the average as of $O$; keeping just diagonal matrix entries proves the bound. Even the projection onto entire degenerate quasienergy blocks obeys this bound by orthogonal projection. The fraction deviating by $\epsilon$ is at most $1/(2T\epsilon^2)$. A spectral subset of relative weight $f$ inherits this bound divided by $f$, and its own mean minimizes its variance. For a uniformly sampled product position basis vector the same diagonal inequality bounds the mean square of the time-averaged signal. None of these statements requires a random eigenbasis.

The first mechanism works at fixed odd $N$ as $L$ grows. The second gives at least logarithmic averaging time at fixed $L$ in the semiclassical limit. Beyond both windows the precise obstruction is arithmetic recurrence: one must count coincidences of the two signed label orbits modulo $N$, and cancellations can depend on lift signs. No claim is made for all eigenstates or pointwise relaxation at every late time. The controlled setting is a lattice map, not a static energy-conserving spin Hamiltonian.

The code checks modular separation for prime and composite local dimensions and verifies the conjugation on a complete small Hilbert space by two independent phase calculations.
