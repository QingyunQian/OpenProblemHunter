# A three-latitude Bell test for the noisy W state

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

## PC-010280 · Upper bound

Let $v_c$ denote the critical visibility for a fully local model of **all** single-copy binary qubit projective measurements on
$\rho_v=v|W\rangle\langle W|+(1-v)I_8/8$, with
$|W\rangle=(|001\rangle+|010\rangle+|100\rangle)/\sqrt3$.
I obtain

$$
\boxed{\displaystyle v_c\ \leq\ L/Q\ <\ 0.54772606.}
$$

Here $L=200000083$ is the exact local value of the integer Bell functional below, and $Q$ is its expectation on the pure W state. The new test has 16 settings per party and includes one- and two-party terms. The comparison is with the upper bound about $0.548236$ of [Designolle et al., Appendix E.4, Eq. (E16)](https://arxiv.org/pdf/2302.04721). I keep the fivefold symmetry of their pentakis-dodecahedral construction, change its three latitudes, and supply integer coefficients and an exhaustive certificate. The exact threshold and the question of optimality even for 16 settings remain open.

## Settings and functional

All three parties use the same list. Index 0 is the identity observable, hence a way to specify marginals. Index 1 is $\sigma_z$. Write $H=10^6$, and take

$$
(Z_0,Z_1,Z_2)=(822292,484141,230453),\qquad (h_0,h_1,h_2)=(0,1,0).
$$

For $t=0,1,2$ and $j=0,\dots,4$, the observable with index $i=2+5t+j$ is $n_i\cdot \sigma$, with

$$
z_i=Z_t/H,\qquad \phi_i=(2j+h_t)\pi/5,\qquad
n_i=(\sqrt{1-z_i^2}\cos\phi_i,\sqrt{1-z_i^2}\sin\phi_i,z_i).
$$

Set $z_1=1,\phi_1=0$. With $E_{ijk}$ the product expectation for the indicated observables, define
$F=\sum_{i,j,k=0}^{16}T_{ijk}E_{ijk}$. Ordered triples are counted once each. $T_{000}=0$. On all other triples the following rule completely specifies $T$ from the 130 integers **COEFF** at the top of [verify.py](verify.py).

* Use arbitrary party permutations and simultaneous relabelings on all three slots. Relabelings fix 0 and 1. On ring $t$ the new $j$ is
  $s+u j-{\bf1}_{u=-1}h_t\bmod 5$, with $s=0,\dots,4,\ u=\pm1$, using the same $s,u$ on all rings.
* Sort the orbits by their lexicographically smallest ordered triple. Attach the next integer to each orbit in that order. **Every** member gets that integer with no division by orbit size.

Thus coefficients stay fixed under a common rotation through a multiple of $2\pi/5$ or reflection of the azimuths, and under party permutations. These symmetries are used for the calculation. They impose no constraint on hidden-variable strategies.

## Exact local bound

On a finite measurement list any local model is a mixture of deterministic sign assignments. Indeed, conditional on the hidden variable one may sample the output for each possible setting of each party independently from its response law. Put $a_0=b_0=c_0=1$. For a fixed pair $a,b$, write

$$
 d_k(a,b)=\sum_{i,j=0}^{16}T_{ijk}a_i b_j .
$$
Maximizing over $c$ gives $d_0+\sum_{k=1}^{16}|d_k|$. In particular, replacing $d_0$ by its absolute value could change the bound.

A common relabeling permits taking $a$ to have the largest binary code in its orbit, where bit $i-1$ is 1 iff $a_i=-1$. There are 7072 such representatives. As a cross-check, the identity fixes $2^{16}$ words, each of the four nontrivial rotations fixes $2^4$, and each of the five reflections fixes $2^{10}$. The average is 7072. For each representative the verifier checks all $2^{16}$ second-party words. In pseudocode,

~~~
L = -sum(abs(T))
for a in representatives:
    M[j,k] = sum_i a[i] T[i,j,k]
    for b in all_words:
        d[k] = sum_j b[j] M[j,k]
        L = max(L, d[0] + sum(abs(d[k]) for k in 1..16))
~~~

The exhaustive integer calculation gives $L=200000083$. For a direct saturation check, take codes 0 and 63488 for the first two parties, then choose each free third-party sign to agree with the sign of its coefficient. The accelerated implementation splits $b$ into two blocks of eight signs, assigning the constant $b_0$ to the first block. Cartesian addition of the two partial sums therefore covers each word once. Every multiplication of an entry or a partial sum is by $\pm1$, and every intermediate sum or sum of absolute values is bounded in magnitude by $\sum |T|=1850996729<2^{31}$. This follows by grouping disjoint subsets of tensor entries. The verifier checks the norm using unbounded Python integers before using signed int32 arrays. A direct alternative iterates through the second-party words in Gray order using Python integers.

## Quantum value and visibility

For nonzero indices set $p_{ij}=\sqrt{(1-z_i^2)(1-z_j^2)}\cos(\phi_i-\phi_j)$.
The pure-state moments, up to party permutations, are

$$
 E_{00i}=z_i/3,\qquad E_{0ij}=(2p_{ij}-z_i z_j)/3,\qquad
 E_{ijk}=-z_i z_j z_k+\tfrac23(z_i p_{jk}+z_j p_{ki}+z_k p_{ij}).
$$

For the diagonal entries in the three single-excitation components, one sign among the three $\sigma_z$ eigenvalues is negative. This gives the factors $1/3,-1/3,-1$. A nonzero off-diagonal contribution interchanges two single-excitation components. Its two conjugate terms give $2p_{ij}/3$, with an additional factor $z_k$ when the third observable is present.

The verifier evaluates $Q=\sum T_{ijk}E_{ijk}$ with integer intervals. It takes $R=10^{18}$ and encloses $R\sqrt5$ and $R\sqrt{(H^2-Z_t^2)(H^2-Z_{t'}^2)}$ by adjacent integers using integer square roots, with the same formula at the pole. The distinct cosines from angles $0,\pi/5,\ldots,\pi$ are
$1,(1+\sqrt5)/4,(\sqrt5-1)/4,(1-\sqrt5)/4,-(1+\sqrt5)/4,-1$.
Taking all four products of interval endpoints bounds each transverse dot product with denominator $4R^2H^2$. The heights are nonnegative. After multiplying by the signed coefficients with appropriate endpoint reversals, the result with common denominator $12 R^2 H^3$ rounds outward to

$$
365146190.10468143\ < Q <\ 365146190.10468144.
$$

Every term included in $F$ contains at least one traceless observable, so its expectation at visibility $v$ is exactly $vQ$. The lower endpoint $Q_-$ is positive, and integer cross multiplication gives $L/Q_-$ strictly below the displayed cutoff. Any larger visibility violates this finite Bell inequality. A local model for the entire sphere would restrict to the finite list, proving the stated upper bound.

## Reproduction

Run **python3 verify.py** with NumPy, or **python3 verify.py --stdlib** for the much slower pure-Python enumeration. Neither path uses an optimizer or any data file. [The accompanying notes](sources.md) describe the search and verification separately.
