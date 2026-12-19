# Two uniform thermalization windows in a coupled quantum cat chain

Use a closed, discrete-time system. Here thermalization means density-one convergence of a local eigenstate expectation to the uniform (infinite-temperature) value, and convergence of a time-averaged local measurement on typical initial states specified below. There is no conserved continuous energy in this example. I first average on the full quasienergy circle, then resolve shrinking arcs of it. No bath or random gates are used.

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

[Schubert](https://arxiv.org/abs/math-ph/0503045) gives logarithmic quantum ergodicity estimates including perturbed cat maps. [Sommers, Huse and Gullans](https://arxiv.org/abs/2210.10808) analyze operator propagation in spatially periodic Clifford circuits. Here the edge coefficient gives an explicit window valid for every odd local dimension, including composite dimensions, simultaneously with a semiclassical window. Beyond the windows the positive-sign return gives the exact arithmetic variance formula. This exact equality concerns one mode in a linear Clifford family. It gives neither energy-resolved predictions for generic chaotic systems nor a universal description of their late-time behavior.

## Local algebras and shrinking quasienergy arcs

Normalize trace by $D=N^L$. A block of $\ell$ consecutive sites may be anywhere on the ring. Let $O$ be **any** centered operator on it and put
$$
 m=1+\lfloor (L-\ell)/2\rfloor,\qquad
 M=\max(\lfloor L/4\rfloor,\lfloor\log_{19} N\rfloor),\qquad
 E=N^{-L/2}.
$$
For $M\ge4$, let $J$ be a half-open arc of the quasienergy circle of circumference one, of length $f$. The fraction $d_J$ of eigenvectors it contains, counted with multiplicities, satisfies
$$ |d_J-f|\le 8/(M+1)+4ME. $$
In every eigenbasis, for $d_J>0$,
$$
 \frac{1}{D d_J}\sum_{\theta_\nu\in J}|O_{\nu\nu}|^2
 \ \le\
 \frac{(f+8/(M+1))\,b+4ME\,c^2}{d_J},
\quad
 b=\min(1,(2\ell+1)/m)\,\|O\|_{2,\rm norm}^2,
\quad c=\sum_w |o_w|\le N^\ell\|O\|_{2,\rm norm},
$$
where $o_w$ are its coefficients in the local Weyl basis. One may replace $b$ by the squared norm of **any** time average and retain $c$. In particular use $b=1/(2R)$ and $c=1$ for the cosine. Centering at the arc mean can only decrease the variance.

### Spatial escape for arbitrary local operators

Use the shift indeterminate $z$, $B=4+z+z^{-1}$ and $C=A^T$ in two-by-two Laurent form. For any nonzero label $w=(r,s)$ supported in the block, a return to that block after $1\le t<m$ forces $t\le\ell$. In this range the initial block enlarged by $t$ on both sides has length at most $L$. Thus a modular return is already a Laurent-polynomial support statement before imposing spatial periodicity. To handle a composite modulus choose a prime power $p^e\Vert N$ on which the label is nonzero. Divide out its common $p$-power (strictly less than $e$) and reduce modulo $p$. The initial vector stays nonzero and the support assertion still holds.

Over $\mathbb F_p(z)$ the polynomial
$$
 Q(w)=\det(w,Cw)=2r^2-2Brs-Bs^2
$$
cannot vanish. For $s\ne0$ a root would require $B(B+2)$ square. The two numerator quadratics $z^2+4z+1$ and $z^2+6z+1$ are coprime, and the second has discriminant 32, nonzero at every odd prime. For $s=0$ the assertion follows directly. By Cayley–Hamilton,
$\det(w,C^tw)=P_{t-1}(2+2B)Q(w)$ with $P_0=1$, $P_1=X$ and $P_{j+1}=XP_j-P_{j-1}$. The monic factor has Laurent breadth $2(t-1)$ since its extreme coefficients are powers of 2. Breadths add. If both columns lie in the same block the determinant has breadth at most $2(\ell-1)$. This proves the claim even for labels with a cancelled leading front.

Weyl orthogonality now gives zero autocorrelation for $\ell<t<m$. In the double sum for the length-$m$ average, at most $m(2\ell+1)$ terms remain. Cauchy–Schwarz and the trivial contraction bound give the stated $b$. This argument avoids a factor counting modes in the full-circle bound.

### Twisted traces and localization in quasienergy

For every Weyl operator $W$ and $1\le k\le M$,
$$ D^{-1}|\operatorname{Tr}(U^k W)|\le E . $$
Indeed the trace of conjugation by a unitary on matrix space is its squared absolute trace. In the Weyl basis the conjugation here is a permutation with unit phases, so that squared trace is at most the number of solutions of $(C^k-I)w=0$ modulo $N$. For $k\le L/4$, the adjugate forces each component to satisfy the scalar cyclic recurrence with polynomial $2-\operatorname{tr}(C^k)$. Its extreme degrees are $\pm k$ with coefficients $-2^k$, units modulo $N$. Any $2k$ consecutive values determine a component. Thus there are at most $N^{4k}$ fixed labels. For $k\le\log_{19}N$, use the ordinary $2L$-dimensional integer matrix instead. Its difference from identity after powering has nonzero determinant, of absolute value $\prod_j(\lambda_j^k+\lambda_j^{-k}-2)\le 19^{kL}$ for the $L$ expanding eigenvalues $1<\lambda_j<19$. Smith reduction bounds the kernel size by this determinant since each invariant factor contributes its gcd with $N$. Either bound suffices. Negative $k$ follow by adjunction and cyclicity.

For clarity here is the arc estimate without an equidistribution hypothesis. For a positive measure of mass $a$ with Fourier coefficients of orders $1,\ldots,M$ bounded by $h$, its maximum absolute arc discrepancy from uniform mass $a$ is at most $8a/(M+1)+4Mh$. Convolve with the mass-one Fejér kernel of degree $M$. The convolved discrepancy is bounded by $2Mh$. The mass $\tau$ of this kernel outside distance $\delta=2/(M+1)$ is at most $1/[2(M+1)\delta]=1/4$ by $\sin(\pi x)\ge2x$ on the half circle. Absolute discrepancy equals the supremum of positive discrepancy by complementation. Take an arc approaching this supremum $\Delta$ and enlarge both ends by $\delta$. If enlargement fills the circle the original excess is already at most $2a\delta$. Otherwise for shifts within $\delta$ its excess is at least the original excess minus $2a\delta$, and for other shifts at least $-\Delta$. Consequently $(1-2\tau)\Delta\le 2Mh+2a\delta$, as claimed.

Apply this first to the normalized eigenphase count. Next put $V$ equal to the chosen time average and give each eigenphase weight $(V^\dagger V)_{\nu\nu}/D$. This positive measure has mass $\|V\|_{2,\rm norm}^2$ and dominates the desired diagonal squares. The Weyl coefficient sum in absolute value of $V$ is at most $c$ by the exact permutation, and that of $V^\dagger V$ is at most $c^2$. The twisted trace estimate gives $h=Ec^2$, finishing the proof.

### Consequences and limits

* For $L\to\infty$, $\ell=o(L)$, bounded operator norm and $f(M+1)\ge 20$ eventually, the block variance tends to zero uniformly in the arc position. This holds even as odd $N$ grows. The arc mean approaches the infinite-temperature mean by Cauchy–Schwarz.
* At fixed $L$ and $N\to\infty$, use the exact cosine bound instead. This gives decay also in arcs of order $1/\log N$ with sufficiently large constant. The spatial estimate alone need not decay in this limit.
* For fixed odd $N$ the entire reduced density matrix of a typical eigenstate in such an arc tends to $I/N^\ell$ in trace norm whenever $N^{2\ell}(2\ell+1)=o(L)$. Indeed its squared trace norm deviation is at most $N^\ell$ times the squared Hilbert–Schmidt deviation, which by local Parseval equals the sum of squared expectations of nonidentity local Weyls after that multiplication. Sum the arc estimate with $c=1$ for each. This is for a specified block, uniformly in its location.
* These are bounds for the specified Floquet chain. There is no continuous energy shell here, no guarantee for every individual eigenstate, and no lower bound on the count in an arbitrarily narrow arc. The conditional variance estimate applies even in degenerate eigenspaces because it starts from an arbitrary orthonormal eigenbasis.
