# Twenty-two certified rank profiles in three sizes

The four answers for **one fixed size**, $`N=6`$, are

```math
(7,12,13,13),\quad(7,12,13,14),\quad(7,12,14,13),\quad(7,12,14,14).
```

All occur at entangled extreme points. This refutes the proposed bound. For comparison, Table II of Tura et al. reports the last two profiles at this size. The first two above have a two-qubit transpose of rank 13, outside that list. The accompanying `output.txt` lists eight profiles for $`N=7`$ and ten for $`N=8`$ as well. In particular the odd-size observation from the finite search of Tura et al. does not persist either. These are lower bounds on the numbers, with no exhaustion claim.

The specimens are defined exactly as unique roots in rational boxes. The attached `check.py` verifies them using integer arithmetic. In particular no tolerance for an eigenvalue to count as zero enters the proof. Run `python3 -IB check.py` alongside `centers.json`. The first four records alone give the six-qubit counterexample. The following details specify both the states and the certificate algorithm.

## 1. Cut matrices and the full face test

Let $`E_i`$ be the sum of all computational strings of weight $`i`$ on $`N`$ qubits, **without** normalization. Use a real symmetric coefficient matrix $`R`$ of order $`l=N+1`$ and set

```math
\rho=\frac{\sum_{ij}R_{ij}E_i E_j^\dagger}{\sum_i\binom Ni R_{ii}} .
```

The denominator is positive in every case below. For a matrix $`Y`$ of coefficients, define

```math
M_k(Y)_{(a,b),(c,d)}=Y_{c+b,a+d},\qquad
 0\le a,c\le k,\quad 0\le b,d\le N-k .
```

This follows by splitting each $`E_i`$ into products of the two unnormalized weight vectors and transposing the first factor. The physical partial transpose is a congruence by a rectangular matrix with independent columns. Positivity and rank therefore agree with those of $`M_k`$. The case $`k=0`$ gives the state coefficients. Permutations and total transposition cover all other cuts.

For each cut let $`K_k`$ have columns spanning $`\ker M_k(R)`$. A sufficient extremality test is that the following linear conditions on **arbitrary** $`l\times l`$ complex matrices have a one-dimensional solution space:

```math
M_k(Y)K_k=0,\qquad M_k(Y)^{\mathsf T}K_k=0\quad\text{for all }k .
```

Indeed, in a positive sum a kernel belongs to every summand's kernel, by evaluating the positive quadratic forms on it. Each summand of a proposed convex decomposition is supported on the symmetric space and has Hermitian coefficients. The left and right kernel conditions follow at each cut, since the certified kernels are real. The only possible direction is then $`R`$ itself. Normalization forces equality. These conditions test complex perturbations even though the state is real.

Such an extreme point of rank greater than one cannot be a mixture of products. Each pure product in a separable decomposition would belong to the symmetric support by positivity, and would itself be PPT and feasible. Extremality would leave only a single pure state.

## 2. Exact kernel charts

For the balanced cut $`2k=N`$, real symmetry of $`R`$ gives commutation of $`M_k(R)`$ with exchange $`(a,b)\leftrightarrow(b,a)`$. Use the diagonal basis vectors and unnormalized symmetric pair sums for the positive swap space, and pair differences for the negative space. This splits the positivity calculation into two blocks **only for constructing the state**. All other cuts have a single block. The routine `frames` specifies the basis order.

For each block apply the simultaneous row and column permutation `I` from the record. If `r` is the proposed block rank, partition the resulting real symmetric block as

```math
M=\begin{pmatrix}C&D_1\\D_1^{\mathsf T}&E\end{pmatrix},
 \qquad \dim C=r,\quad \dim E=c .
```

Here and below this block includes the possibly unnormalized change of basis by congruence. Introduce a real $`r\times c`$ variable $`X`$. Impose

```math
CX+D_1=0,\qquad
 (D_1^{\mathsf T}X+E)_{ij}=0\quad(0\le i\le j<c).
```

If $`C>0`$ the first equation determines $`X`$ and the second sets the entire symmetric Schur complement to zero. Thus the block is PSD of rank exactly $`r`$, and the columns of $`(X^{\mathsf T},I_c)^{\mathsf T}`$ are a kernel basis. Undo the permutation and map these columns through the indicated frame to obtain $`K_k`$ in the **original cut coordinates**. Empty kernels are allowed.

Take the upper triangle of $`R`$ in lexicographic order starting at zero. Vary just the entries whose indices are in `free`, along with their symmetric mates, and every entry of the charts $`X`$. The other state entries are fixed at the data values. The resulting equations $`F(z)=0`$ are square. The checker assembles each column of the kernel product in order, keeping the top rows and the upper triangle of the bottom rows. It computes the derivative $`J`$ by the product rule. Each block entry is a signed sum of at most four state entries.

## 3. A rational box proof

Each listed state entry `R` and chart entry `X` is an integer divided by $`D=10^{72}`$. Matrices are row-major. Let $`z_0`$ denote the specified variable centre, and take the closed max-norm box of radius $`\delta=10^{-32}`$. Use the induced maximum row-sum norm for matrices.

* For every block of order $`m`$, the checker proves $`C(z_0)-4m\delta I>0`$ by leading principal minors using fraction-free elimination. The division is exact by the bordered minor identity (the Bareiss recurrence). A block changes in row norm by at most $`4m\delta`$, so the pivot remains positive throughout.
* At the centre it proves $`\|F(z_0)\|_\infty<10^{-55}`$. For $`A=J(z_0)`$ it constructs a rational square matrix $`U`$ satisfying $`\|U\|_\infty<10^{14}`$ and $`\|I-UA\|_\infty<1/8`$. The rounded elimination in `inverse_seed` only proposes $`U`$. Separate integer products check both inequalities. The stored integer scales for $`F,J,U`$ are $`D^2,D,D`$ respectively.
* For the varying Jacobian, each of at most $`m`$ products per equation contributes at most $`4\delta`$ from changes to chart values in the state derivatives, and at most $`4\delta`$ from changes to state values in the chart derivatives. Thus $`\|J(z)-J(z_0)\|_\infty\le8l^2\delta`$, since $`m\le l^2`$.

Consequently $`z\mapsto z-UF(z)`$ has Lipschitz constant below $`1/4`$ there. Its displacement at the centre is below $`10^{14}10^{-55}<\delta/8`$, so it maps the box to itself. The contraction theorem gives a unique fixed point. The residual bound for $`UA`$ makes $`U`$ invertible, hence the fixed point is the unique zero. This simultaneously proves the existence of **exact** state entries, positivity and the ranks. The sum of the block ranks at each cut is computed by the checker.

## 4. Certifying extremality throughout the box

For each restored kernel vector assemble the rows of the two linear conditions of Section 1, using all $`l^2`$ matrix entries in row-major order. The second row for each output entry is obtained by transposing the coefficient indices of the first, since $`M_k(Y^{\mathsf T})=M_k(Y)^{\mathsf T}`$. Denote this full rectangular matrix by $`H`$. The checker deletes the first column and selects the rows listed in `minor`. For this square matrix of order $`l^2-1`$ at the centre it checks the very same rational inverse bounds.

Each restored kernel column varies in one-norm by at most $`2m\delta`$ because a frame vector uses at most two unit entries. Each equation row changes by at most that amount in row-sum norm. Therefore the selected minor at the exact root remains invertible by the geometric series criterion. The full kernel of $`H`$ has dimension at most one over the complex numbers. It contains $`R\ne0`$, proving precisely the face test. No reality, cyclic or swap constraint is imposed on the perturbation space.

There are also continuous families. In the real symmetric ambient space let the previously fixed state entries vary near the root. The solved Jacobian remains invertible. The implicit function theorem supplies a local graph over those entries, with charts uniquely determined by the state. Positivity of the pivots and the nonvanishing face minor are open conditions on the graph. Removing the positive scaling direction by normalization leaves dimension $`l(l+1)/2-\#\mathrm{free}-1`$, at least 20 in each six-qubit case.

## 5. Reproduction and search

The starting point of the search is the symmetric projector, whose unnormalized coefficients are diagonal with entries $`1/\binom Ni`$. To reach less generic faces I constrained trial directions by cyclic phase invariance, sometimes also by bit reversal of every qubit. At each step a traceless direction preserving the existing kernels is extended to the next loss of rank. The search diagnostics are floating point and may include spurious near-degeneracies. For certification I allowed all real symmetric entries, used pivoted QR to choose the chart and transverse coordinates, and refined the centre. I retained only records passing the integer checks. The full certificate data are small enough to inspect directly.

The optional `dense.py` independently embeds the centres into the computational basis and transposes tensor indices directly. It checks the observed ranks and dimension of the intersection of supports with a full complex matrix basis. That sanity check uses NumPy. Only the integer checker is needed for the proof. The search and refinement commands are recorded in the dated activity.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
