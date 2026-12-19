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

The first mechanism works at fixed odd $N$ as $L$ grows. The second gives at least logarithmic averaging time at fixed $L$ in the semiclassical limit. Beyond both windows the precise obstruction is arithmetic recurrence. The return calculation below deals with lift signs for this mode. No claim is made for all eigenstates or pointwise relaxation at every late time. The controlled setting is a lattice map, not a static energy-conserving spin Hamiltonian.

The code checks modular separation for prime and composite local dimensions and verifies the conjugation on a complete small Hilbert space by two independent phase calculations.

## Exact late-time formula for this model

The finite group arithmetic in fact gives an all-time answer for this observable. Write $w=(e_0,0)$ and let $R$ be the least positive return time of $(A^T)^t w$ to $\{w,-w\}$ modulo $N$. Invertibility gives a finite return and the preceding argument gives $R\ge T$. Although general label reductions can introduce signs, the return here has **positive** sign. A return of the complex Weyl operator must be $\pm W(w)$ or $\pm W(w)^\dagger$. Its $N$th power is the identity by unitary conjugation from $W(w)$. Both negative choices have $N$th power $-I$ since $N$ is odd. Taking real parts proves $O_R=O$. Distinct times modulo $R$ have orthogonal operators by applying the inverse map to a proposed label coincidence.

For $m=qR+j$, $0\le j<R$, the normalized Hilbert–Schmidt norm of the average therefore obeys the exact equality
$$
 \left\|\frac1m\sum_{t=0}^{m-1}O_t\right\|_{2,\rm norm}^2
 =\frac{(R-j)q^2+j(q+1)^2}{2m^2}
 =\frac1{2R}+\frac{j(R-j)}{2Rm^2}.
$$
Before return this is $1/(2m)$. The infinite average is the average over a single cycle. It commutes with $U$ and is Hermitian. Its diagonal in any eigenbasis of $U$ is the diagonal of $O$, and a simultaneous eigenbasis makes it diagonal. Thus **the largest possible mean square over all orthonormal eigenbases equals $1/(2R)$**. The same cycle formula bounds the average over initial position states. At individual return times the full signal recurs exactly, so averaged control cannot imply pointwise late-time relaxation.

[Schubert](https://arxiv.org/abs/math-ph/0503045) gives logarithmic quantum ergodicity estimates including perturbed cat maps. [Sommers, Huse and Gullans](https://arxiv.org/abs/2210.10808) analyze operator propagation in spatially periodic Clifford circuits. Here the edge coefficient gives an explicit window valid for every odd local dimension, including composite dimensions, simultaneously with a semiclassical window. Beyond the windows the positive-sign return gives the exact arithmetic variance formula. This result remains confined to a linear Clifford family and a particular mode. It gives neither energy-resolved predictions for generic chaotic systems nor a universal description of their late-time behavior.
