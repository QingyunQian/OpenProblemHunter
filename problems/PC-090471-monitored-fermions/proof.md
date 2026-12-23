# A size-independent entanglement bound at strong monitoring and a polylogarithmic bound at every rate

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

## Statement and scope

Take the even periodic chain, alternating initial occupation, nearest-neighbor hopping $-J$ and normalized occupation diffusion in [PC-90471](https://github.com/OpenRSI-Foundation/physics-commons/issues/3696). In particular, the noise coefficient is $`\sqrt\gamma(n_j-\langle n_j\rangle)`$ and the Itô drift correction is $`-\frac{\gamma}{2}\sum_j(n_j-\langle n_j\rangle)^2`$. Let $A$ be the first half of the chain, $`N_A=\sum_{j\in A}n_j`$ and $`S_A`$ its von Neumann entropy, in nats. Variances below are conditional quantum variances before averaging the record.

**Theorem 1.** Put $`z=4(1+\sqrt2)J/\gamma`$. If $`z<1`$, then

$$
 \sup_{L,t\ge0}\mathbb E S_A(t) \le \frac{2z}{(1-z)^2},
 \qquad
 \mathbb E|\langle c_i^\dagger c_j\rangle_t|\le
 \frac{z^{d(i,j)}}{1-z}\quad(i\ne j),
$$

where $L$ ranges over even integers at least four, and $d$ is ring distance. The same estimates hold for any initial occupation basis vector at fixed particle number.

**Theorem 2.** For the specified initial state and every fixed $`r=J/\gamma>0`$,

$$
\begin{aligned}
 \limsup_{t\to\infty}\mathbb E\,\mathrm{Var}_t(N_A)&\le
      \frac{r}{\pi}\log L+O_r(1),\\
 \limsup_{t\to\infty}\mathbb E S_A(t)&\le
      \frac{r}{2\pi}\log^2 L+O_r(1+\log L).
\end{aligned}
$$

The estimates use the microscopic process with the time limit first. They are **upper bounds**. Neither a critical rate nor asymptotic growth is inferred. Whether the entropy stays bounded for all weaker monitoring remains open.

## 1. Reference records and the entropy observable

On a finite horizon work under a reference law with independent standard real Brownian motions $`B_j`$. Use the unnormalized vector

$$
 d\phi=(-iH-\tfrac\gamma2\sum_j n_j)\phi\,dt+
                 \sqrt\gamma\sum_j n_j\phi\,dB_j .
$$

Indeed $`d\|\phi\|^2=2\sqrt\gamma\|\phi\|^2\sum_j\langle n_j\rangle\,dB_j`$ with normalized expectations. The coefficients in this stochastic exponential are bounded at fixed size. Weighting the reference law by $`\|\phi_t\|^2`$ gives Brownian innovations $`dW_j=dB_j-2\sqrt\gamma\langle n_j\rangle dt`$. The Itô quotient rule for $`\phi/\|\phi\|`$ gives precisely the stated diffusion. In particular, writing $`\mathbb E_0`$ for reference expectation,

$$
 \mathbb E|\langle c_i^\dagger c_j\rangle_t|
 =\mathbb E_0|\langle\phi_t,c_i^\dagger c_j\phi_t\rangle|.
 \tag{1}
$$

The trajectories are Slater determinants. To see this, evolve the occupied orbitals by the one-particle linear equation and take their exterior product. The Itô cross terms between two factors hit by the same site projector vanish by antisymmetry since that projector has rank one. Lifting the drift and noise therefore gives the equation above. Normalization leaves the occupied space unchanged.

Let $`P_{ij}=\langle c_j^\dagger c_i\rangle`$ be the orthogonal one-body projection. For $`D=P_{AA}`$ and $`T=P_{A A^c}`$ we have $`D(1-D)=TT^\dagger`$. Diagonalizing the Gram matrix of the occupied orbitals restricted to $A$ gives the independent Bernoulli factors of the reduced state, including deterministic factors. Thus

$$
  S_A=\operatorname{Tr}h(D),\quad h(x)=-x\log x-(1-x)\log(1-x),
  \qquad\mathrm{Var}(N_A)=\operatorname{Tr}TT^\dagger.
$$

By Jensen's inequality $`h(x)\le2\log(\sqrt x+\sqrt{1-x})\le 2\sqrt{x(1-x)}`$. The trace norm triangle inequality gives

$$
 S_A\le 2\|T\|_1\le 2\sum_{i\in A,j\notin A}|P_{ij}| .
 \tag{2}
$$

## 2. A single open path in the double occupation expansion

Use the occupation basis in site order. In the fixed particle sector every allowed hop has modulus $J$. Its sign on the wrap bond is fixed by particle parity, since the other sites contain one fewer particle than the total in a hopping configuration. We can therefore use ordinary two-site hopping matrices with a fixed boundary sign, also when sites are temporarily removed.

Expand the ket and the bra in (1) in hopping events, leaving the diagonal diffusion exact. For any fixed occupation history $`x(s)`$ the diagonal factor is

$$
 K(x)=\exp\!\left\{\sqrt\gamma\sum_a\int_0^t x_a\,dB_a-
                 \gamma\sum_a\int_0^t x_a\,ds\right\}.
$$

For two histories $x,y$ the mean of $`K(x)K(y)`$ is $`\exp(-\frac\gamma2\int_0^t\sum_a|x_a-y_a|\,ds)`$. These expansions follow by variation of constants with the invertible diagonal propagator. At fixed $L,t$ the sum of the integrated absolute weights, including expectation, is bounded by $`\exp(2LJt)`$ by ordering all event times. Consequently we may regroup the histories before taking absolute values. Coincident hop times have measure zero.

Call a site segment a disagreement when $`x_a\ne y_a`$. At every hop of one history both incident bits of that history flip. At each of the two sites exactly one of the incoming and outgoing legs is a disagreement. Connect these two disagreement legs across the hop. Vertical disagreement segments together with the connections form nonbranching curves. Initially there are no disagreements. A term in (1) has exactly two terminal disagreements, at $i,j$, with their signs fixed by the observable. Therefore **one path connects the two terminal points**. Other components are closed.

Mark just this path, tracing it from $i$ at time $t$ to $j$ at time $t$. A specification gives its ordered nearest-neighbor walk of $k$ hops and their times in path order. The sign $`x_a-y_a`$ is propagated unchanged on a time-monotone move and flips at a time reversal because hopping preserves total charge. Thus the marked bits on both histories are determined. Invalid specifications, including overlaps of marked segments on one site, are discarded. At any one chronological time let $M$ be the sites currently marked. The bits on other sites are unrestricted, apart from the local conditions at marked events and the endpoint pairing.

### Why all the other histories can be summed at unit cost

Fix a valid specification. Process its marked events in chronological order. On each intervening interval no unmarked hop can touch a marked site, since such a hop would have belonged to the path. Sum **all** events on the complement. For a given record this gives the linear map $X\mapsto K X K^\dagger$ on the complementary occupation space. Here $K$ is the reference propagator on the remaining sites with just their internal bonds. Its two copies have the same Hamiltonian, including the fixed sign on the wrap bond when present. Its average satisfies $`\mathbb E_0 K^\dagger K=I`$ by the squared-norm calculation. For any matrix $X$,

$$
 \mathbb E_0\|KXK^\dagger\|_1\le\|X\|_1 .
 \tag{3}
$$

Apply a singular value decomposition and Cauchy–Schwarz to each pair of propagated singular vectors. This also works conditionally given earlier intervals. The marked sites on this interval supply an independent positive scalar factor of mean $`\exp(-\gamma |M|\Delta t/2)`$.

For precision, the complementary matrix uses ket occupations as rows and bra occupations as columns. At a marked event one removes the fixed incoming disagreement bits and factors out the fixed outgoing ones. The following maps on the remaining bits include **both** possible choices of which history hops. The common modulus $J$ is suppressed. Tensor all blocks with the untouched sites. Phases below have modulus one.

* **Move.** A marked site loses its disagreement and the neighboring site gains it. The entering complementary bit is matched between copies, with value $b=0$ or $1$. Its value is transferred to the leaving site, matched again, since the hop exchanges the two occupations. For each $b$ only one copy can hop. Thus the map keeps the two diagonal blocks $`X_{bb}`$ with separate phases and relabels the site. Pinching is contractive in trace norm, so the cost is at most one.
* **Creation in chronological time.** Both sites become marked. For the given outgoing signs the incoming matched occupations must be $01$ or $10$. The map is the sum of $`X_{01,01}`$ and $`X_{10,10}`$ with separate phases. Pinching on both sites followed by the triangle inequality costs at most one.
* **Annihilation in chronological time.** Two oppositely marked sites become unmarked. The map inserts matched $01$ and $10$ diagonal blocks, each a phased copy of $X$. The cost is at most two.

These rules follow directly by applying the single hopping commutator to an occupation matrix unit. They impose all required equality constraints. In particular a previously unmarked disagreement cannot join the path at a move. Conversely, expanding the complementary propagators and these local maps recovers precisely the histories with this marked path. There is no condition excluding closed components on the unmarked sites. The path order from the specified first site is unique, and each ordering of its distinct event times occupies its own integration simplex. There is no additional permutation factor.

The initial matrix has trace norm one. At the end the other sites must match, and the fermionic matrix element is a diagonal contraction on them (the occupation-order sign). Its pairing costs at most the trace norm. Successively using (3), the three maps and independence of increments bounds the expected absolute contribution density of the specification by

$$
  J^k\,2^a\,\exp\!\left[-\frac{\gamma}{2}
                 \sum_{\ell=0}^k |s_{\ell+1}-s_\ell|\right],
 \qquad s_0=s_{k+1}=t ,
 \tag{4}
$$

where $a$ counts chronological annihilations. The crucial point is to take absolute values only **after** summing the unrestricted evolution away from the path.

## 3. Counting the paths

Set $\lambda=\gamma/2$. In path order the first time direction is down and the last is up. A local minimum is a creation and a local maximum is an annihilation. Thus there are $a+1$ minima and $a$ maxima. Each change of direction costs at most a factor $\sqrt2$ in the product majorant for $2^a$.

For fixed directions, discard the last decay factor and use the positive lengths of the first $k$ vertical segments as integration variables. Their Jacobian in absolute value is one. Extending these lengths to the entire positive orthant gives $\lambda^{-k}$. For each fixed spatial walk the sum over the $k-1$ free time directions, including the prescribed final turn or continuation, is bounded by $`(1+\sqrt2)^k`$. Indeed the transfer matrix has diagonal one and off-diagonal $\sqrt2$, so every entry of its $`k`$th power is at most that row sum. The cost per spatial walk is at most $`(z/2)^k`$.

There are at most $2^k$ such walks from one site, and $k$ must be at least the ring distance. This proves the correlation bound. For a fixed word of $k$ left and right steps, at most $k$ starting sites in $A$ can end outside $A$. At some step the walk must exit $A$, and for a prescribed step and direction just one starting site can put it on that oriented exit bond. Consequently the sum across the cut is at most $`\sum_{k\ge1}kz^k`$. Applying (2) proves Theorem 1.

## 4. A corrected density and a differential inequality at every rate

We now return to physical expectations. This argument does not use the expansion of Sections 2–3. Write

$$
 {\cal L}Y=i[H,Y]-\frac{\gamma}{2}\sum_j[n_j,[n_j,Y]],
 \qquad v_t(Y)=\mathbb E(\langle Y^\dagger Y\rangle-|\langle Y\rangle|^2).
$$

At each finite size the unconditional density converges to the normalized identity on the fixed half-filled sector. Indeed an eigenoperator of $\mathcal L$ of purely imaginary eigenvalue commutes with all $`n_j`$ by taking the real Hilbert–Schmidt inner product. It is diagonal, and the diagonal of its commutator with $H$ vanishes. Hence it commutes with $H$, and is constant by connectivity of adjacent exchanges in the sector. There are no nontrivial peripheral Jordan blocks by contraction. Denote the resulting trace state by $\tau$. For a traceless one-body matrix $b$ and its lift $`d\Gamma(b)`$,

$$
 \tau(d\Gamma(b)^\dagger d\Gamma(b))=s\,\operatorname{Tr}(b^\dagger b),
 \qquad s=\frac{L}{4(L-1)} .
 \tag{5}
$$

For diagonal matrices this follows by sampling $L/2$ sites without replacement. Unitary invariance gives the Hermitian case and traciality gives the complex case.

For $q=2\pi k/L$, $`1\le k<L`$, set $`\omega=2\sin(q/2)`$, $`b_0=r\omega`$ and

$$
 A_q=L^{-1/2}\sum_j e^{iqj}n_j,\qquad C=i[H,A_q]/\gamma,\quad Y=A_q+C.
$$

The correction $C$ is entirely off-diagonal with one particle moved. The dephasing part sends it to $-\gamma C$. This cancels the first-order current, giving

$$
 {\cal L}Y=B=-[H,[H,A_q]]/\gamma .
$$

In one-particle momentum coordinates the matrix of $`A_q`$ shifts by $q$ with coefficient $1/\sqrt L$. The energy difference on that shift has modulus at most $2J\omega$ and mean square $2J^2\omega^2$ over momentum (average the squared sine). By (5),

$$
 c^2:=\tau(C^\dagger C)=2s b_0^2,\quad
 \sqrt{\tau(B^\dagger B)}\le 2\gamma b_0 c,\quad
 \sum_j \tau([n_j,Y]^\dagger[n_j,Y])=2c^2 .
 \tag{6}
$$

The last equality counts the two changed sites of each off-diagonal matrix unit in $C$.

Let $`v=v_t(Y)`$. The conditional equation has noise coefficients $`\sqrt{\gamma}\,a_j`$ for $\langle Y\rangle$, where

$$
 a_j=\langle Yn_j+n_jY\rangle-2\langle Y\rangle\langle n_j\rangle .
$$

Itô's formula and the product identity for $\mathcal L$ give

$$
 v'=2\Re\,\mathbb E\big(\langle Y^\dagger B\rangle-\overline{\langle Y\rangle}\langle B\rangle\big)
 +\gamma\sum_j\mathbb E\langle[n_j,Y]^\dagger[n_j,Y]\rangle
 -\gamma\sum_j\mathbb E |a_j|^2 .
 \tag{7}
$$

Project the noise onto the unit vector $`(e^{iqj}/\sqrt L)_j`$. Writing $\delta D=D-\langle D\rangle$, this projection equals
$`\langle\delta A_q^\dagger\delta Y+\delta Y\delta A_q^\dagger\rangle`$.
Substitute $`A_q=Y-C`$. After expectation the $Y$ terms give $`v_t(Y)+v_t(Y^\dagger)=2v+o(1)`$ by convergence of the unconditional commutator to its trace. Each mixed term has modulus at most $`c\sqrt v+o(1)`$ by Cauchy–Schwarz and (6), also for adjoints. Jensen's inequality thus gives

$$
 \sum_j\mathbb E |a_j|^2\ge4(v-c\sqrt v)_+^2-o(1).
$$

All little-oh terms at this stage are as $t\to\infty$ at **fixed** $L,q$. Equations (6) and (7) imply

$$
 v'/\gamma\le 4 b_0 c\sqrt v+2c^2-4(v-c\sqrt v)_+^2+o(1).
 \tag{8}
$$

Put $`x=\sqrt{\limsup_{t\to\infty}v_t(Y)}`$. The continuous right side of (8) without the vanishing error must be nonnegative at $v=x^2$. Otherwise $v$ would have derivative bounded strictly below zero throughout a neighborhood of its limsup for all sufficiently large times. No stationarity of the trajectory ensemble is required. Taking a square root yields

$$
 x^2\le cx+\sqrt{c^2/2+b_0 c x}
 \le c/\sqrt2+(c+b_0/\sqrt2)x.
$$

In particular $`x\le\sqrt{c/\sqrt2}+c+b_0/\sqrt2`$. Since $`\sqrt{v_t}`$ is a seminorm, the density mode satisfies

$$
 \bar v_k:=\limsup_{t\to\infty}v_t(A_q)
 \le (x+c)^2\le\sqrt{s}\,r\omega+O_r(\omega^{3/2}).
 \tag{9}
$$

For the last inequality use the preceding bound on $x^2$ before expanding $`(x+c)^2`$. The constant is uniform in $L,k$ because $s\le1/3$ and $\omega\le2$.

## 5. From density modes to the half-chain and small entanglement eigenvalues

Set $`f_t(a)=\mathbb E |P_{i,i+a}|^2`$ for $a\ne0$. This does not depend on $i$. The combined operation of translating one site and particle–hole conjugation $`c_j\mapsto(-1)^jc_j^\dagger`$ fixes the initial ray and preserves $H$ on an even ring. Under this operation the centered occupations are negated and permuted, which preserves the law of the noises. Off-diagonal magnitudes are mapped to translated ones. In particular $`f_t(a)=f_t(L-a)`$.

For a Slater state the conditional covariance of the occupation variables has off-diagonal entries $`-|P_{ij}|^2`$ and diagonal entries $`\sum_{j\ne i}|P_{ij}|^2`$ by the projection identity. Thus

$$
 v_t(A_q)=\sum_{a=1}^{L-1} f_t(a)(1-\cos qa),\qquad
 V_t:=\mathbb E\,\mathrm{Var}_t(N_A)=\sum_a d_a f_t(a),\quad d_a=\min(a,L-a).
$$

The second sum counts the $`d_a`$ choices of starting site in the first half whose translate by $a$ is outside. Parseval applied to the difference of the half-interval indicator and its translate gives

$$
 d_a=\sum_{k\ {\rm odd}} w_k(1-\cos qa),\qquad w_k=\frac{4}{L\omega^2}
 \tag{10}
$$

with $`1\le k<L`$. Hence $`\limsup_t V_t\le\sum_{k\ {\rm odd}} w_k\bar v_k`$.

The entropy needs a separate estimate. At a site $i$ of $A$ let $`m_i`$ be the distance to its complement and $`u_i=(TT^\dagger)_{ii}`$. The function
$`g(u)=h((1-\sqrt{1-4u})/2)`$ is concave on $`[0,1/4]`$ since its derivative is $`2\,\operatorname{arctanh}(\sqrt{1-4u})/\sqrt{1-4u}`$, decreasing in $u$. Its derivative differs from $`\log(1/u)`$ by a bounded amount near zero. Thus $`g(u)\le u\log(1/u)+C u`$ there and on the full interval by continuity. Jensen on each diagonal entry gives

$$
 S_A=\operatorname{Tr}g(TT^\dagger)
 \le\sum_{i\in A}g(u_i)
 \le\sum_{i\in A}u_i(\log m_i+C)+\sum_{i\in A}\frac1{e m_i}.
$$

Here $`u\log(1/(mu))\le 1/(em)`$. Since each depth occurs at most twice, and $`m_i\le d(i,j)`$ across the cut,

$$
 \mathbb E S_A\le\sum_a d_a\log(d_a)f_t(a)+C V_t+O(1+\log L).
 \tag{11}
$$

For $`k'=\min(k,L-k)`$ the positive weights in (10) give

$$
 d_a\log d_a\le\sum_{k\ {\rm odd}}w_k(1-\cos qa)\log(L/k')+O(d_a).
 \tag{12}
$$

Indeed the excess on the left is at most $`C L\sum_{m>L/d_a}m^{-2}\log(md_a/L)`$, using $\omega\ge4k'/L$. Splitting into dyadic ranges above $`L/d_a`$ bounds this by $`C' d_a\sum_{j\ge0}(j+1)2^{-j}`$.

Finally $`1/\omega=L/(2\pi k')+O(k'/L)`$ uniformly. For $p=0,1$, inserting (9) gives

$$
 \sum_{k\ {\rm odd}}w_k\bar v_k\,\log^p(L/k')
 \le \frac{4\sqrt{s}\,r}{\pi}
   \sum_{\substack{m\le L/2\\m\ {\rm odd}}}\frac{\log^p(L/m)}m +O_r(1).
$$

There are at most two terms per $m$, since $L$ is even. The error from (9) is bounded by a constant times $`L^{-1/2}\sum_{m\le L/2}m^{-1/2}(1+\log(L/m))=O(1)`$. The odd harmonic sums for $p=0,1$ are $`\frac12\log L+O(1)`$ and $`\frac14\log^2 L+O(1+\log L)`$ by integral comparison. As $`\sqrt s=1/2+O(1/L)`$, equations (10)–(12) prove Theorem 2, with no exchange of time and size limits.
