# Delayed nonadditivity at high Rényi orders

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

**Theorem.** For every integer $m\ge3$ and every integer $g\ge1$ there is one finite channel $\Phi$ and an integer $b$ such that, simultaneously for $m+1\le p\le\infty$,

$$
 S_{p,\min}(\Phi^{\otimes k})=kb \quad (1\le k<m),\qquad
 S_{p,\min}(\Phi^{\otimes m})\le mb-\frac{m+1}{m}g.
$$

The equalities actually hold at all orders $p\ge1$. For each prescribed $p>m$ the same proof works with a sufficiently large $b$. We use base-two logarithms.

For **$m=3$ and $g=1$**, take $b=292$. The first two minima are 292 and 584 bits. A specified input at three uses has min-entropy at most 656 bits, versus the additive 876. Its order-four entropy is at most $2624/3$ bits. The sizes are large. A finite terminating prescription for the entries is part of the proof.

**Scope and priority.** The existential question in [PC-90193](https://github.com/OpenRSI-Foundation/physics-commons/issues/1998) also admits an earlier affirmative answer. [Jinzhao Wang, Hexagon 2612.01559v1](https://hexagonmath.org/pdf/2612.01559v1), Theorem 1 with $\Delta=1$, gives arbitrary delay simultaneously for $0\le p\le1+\delta$ with a particular small $\delta>0$. Our contribution is the high-order regime including the min-entropy endpoint. We do not infer any bound here from the validity of that manuscript.

## 1. The matrices we need

Set
$$
 L=64^{m-1},\qquad b=(m+1)(12m(m-1)+g),\qquad r=2^b,\qquad
 t=r^m,\qquad n=t^2,\qquad q=4mt+1 .
$$

For each $a=1,\ldots,m-1$, take $r$ matrices $G^a_i$ of size $n$ with entries $n^{-1/2}$ times $q$-th roots of unity. Define $m$ lists of square matrices, all labeled by $1\le i\le r$,

$$
 B^a_i=G^a_i\quad(a<m),\qquad
 B^m_i=\bigotimes_{a=1}^{m-1}\overline{G^a_i}.
$$

The bar is entrywise conjugation. We will prove that one can choose the entries so that, for **every** ordered word $w=(w_1,\ldots,w_k)$ over these $m$ letters with $1\le k<m$, and every complex coefficient array $c$,

$$
 \left\|\sum_{i_1,\ldots,i_k} c_{i_1\ldots i_k}
 B^{w_1}_{i_1}\otimes\cdots\otimes B^{w_k}_{i_k}\right\|_{\rm op}
 \le L^k\|c\|_2 .\tag{1}
$$

Repeated letters are allowed. The norm on coefficients is Euclidean. The key is that any short word containing the last letter omits some other letter $a$. Conditional on all other lists, the last letter still contains the independent random matrices $\overline{G^a_i}$. At length $m$ a word can use every letter, permitting a different behavior.

## 2. A moment bound with repeated matrices

Suppose $H_1,\ldots,H_r$ are independent matrices of size $n$, with independent entries uniform on the scaled roots above. Fix $1\le s<m$, deterministic square matrices $D_I$ of common size $d$, indexed by $I\in\{1,\ldots,r\}^s$, and write

$$
 F=\sum_I D_I\otimes H_{i_1}\otimes\cdots\otimes H_{i_s},
 \qquad M^2=\sum_I\|D_I\|_{\rm op}^2 .
$$

We claim

$$
 \mathbb E\operatorname{Tr}(FF^*)^t
 \le d\,M^{2t} n^s 16^{2st} .\tag{2}
$$

The same estimate holds for the conjugate list. For scalar coefficients and several independent families assigned to the $s$ positions, it holds with $d=1$, even with repetitions within each family.

**Proof.** Normalize to $M=1$ by homogeneity, discarding the trivial zero case. Expand the trace into $2t$ alternating factors. Put $u_I=\|D_I\|_{\rm op}$. Each coefficient trace in absolute value is at most $d$ times the product of the $2t$ corresponding $u_I$'s. The other factors expand into $st$ ordinary entries and $st$ conjugate entries. A moment vanishes unless each individual entry, including its matrix label, occurs equally often on both sides, since $q>st$. In the balanced case its value is $n^{-st}$.

Majorize this indicator of balance by the number of bijections matching ordinary to conjugate occurrences with equal row, column and label. For each fixed bijection, the row and column constraints separate from the label constraints. The **label sum is at most one**. Indeed, make one vertex for each of the $2t$ coefficient factors and an edge for each matched pair of slots. Each edge joins an ordinary vertex to a conjugate vertex, even when the slots refer to different tensor positions. The edge labels vary freely, subject only to equality across each edge. The product over the ordinary vertices is a vector on this set of edge assignments with squared norm $(\sum_I u_I^2)^t=1$. The product over the conjugate vertices has the same norm, with permuted slots. Apply Cauchy–Schwarz. Extra coincidences of labels are allowed. With several families, use only bijections respecting the family at each position.

After this bound we may include all bijections in the sum of nonnegative row and column counts. This sum, including $n^{-st}$, is exactly

$$
 \mathbb E\operatorname{Tr}\!\left[(Z^{\otimes s}(Z^{\otimes s})^*)^t\right]
 =\mathbb E\left[\operatorname{Tr}((ZZ^*)^t)\right]^s
 \le n^s\mathbb E\|Z\|_{\rm op}^{2st}
$$

where the power $s$ is **inside** the expectation and $Z$ is a single matrix with independent circular complex Gaussian entries of variance $1/n$. To see the counting identity, an entry appearing $h$ times on each side has moment $h!n^{-h}$ by radial integration. The factorial counts exactly its possible matches. Unbalanced moments vanish.

For completeness, a Euclidean $1/4$-net of the complex unit sphere has size at most $9^{2n}$ by packing disjoint balls of radius $1/8$ inside a ball of radius $9/8$. Testing both vectors on this net recovers at least half the operator norm by the triangle inequality. The scalar tail for each fixed unit pair is $\Pr(|x^*Zy|>v)=e^{-nv^2}$. Thus for $u\ge12$,

$$
 \Pr(\|Z\|_{\rm op}>u)\le 9^{4n}e^{-nu^2/4}\le e^{-nu^2/8}.
$$

Integrating this bound for $\ell=st\le n$ gives

$$
 \mathbb E\|Z\|_{\rm op}^{2\ell}
 \le 12^{2\ell}+\ell!(8/n)^\ell\le 16^{2\ell}.
$$

This proves (2). In particular, for $M>0$,

$$
 \Pr(\|F\|_{\rm op}>32^s M)\le d n^s 2^{-2st} .\tag{3}
$$

## 3. Making the choice simultaneous and finite

Choose all the entries of the $m-1$ lists independently. For each length $k<m$ use the grid of coefficient vectors in the closed Euclidean unit ball whose real and imaginary coordinates are multiples of $1/(4t)$. Rounding each real component toward zero proves a covering radius at most $\sqrt{2r^k}/(4t)<1/2$. The grid size is at most $(9t)^{2r^k}$. Thus an operator-norm bound on the grid extends with factor two to the ball by linearity.

**Words using only the first $m-1$ lists.** For each grid vector require the norm on the left of (1) to be at most $32^k$. Equation (3) applies with $s=k$, scalar coefficients and independent families, allowing repeated letters. If all these tests pass, the bound for arbitrary vectors is $64^k\|c\|_2$. In particular every individual $G^a_i$ has norm at most 64.

**Words using the last list.** Fix such a word of length $k<m$ with $s\ge1$ occurrences of the last letter. Choose a missing letter $a<m$ and condition on all families except $G^a$. Reorder the tensor factors to extract the $s$ copies of $\overline{G^a}$. The other factors give the matrices $D_I$ in (2), indexed by the labels $I$ of the last-letter positions. Each $D_I$ is, up to permutation of factors, the tensor product of

- the $s(m-2)$ remaining conjugate matrices with labels fixed by $I$, and
- the sum over the $k-s$ ordinary positions with coefficient slice $c_{I,\cdot}$.

For no ordinary positions the sum is the scalar $c_I$. The bounds needed on these remaining factors depend only on the conditioned lists. If the first group of tests passes for all words omitting $a$ and the last letter, we have
$$
 M\le 64^{(m-2)s+k-s}\|c\|_2 .
$$
Require the grid bound $32^s64^{(m-2)s+k-s}$. For each grid vector, the probability that all first-group tests pass and this bound fails is at most $n^{(m-1)^2}2^{-2t}$. Indeed we may relax the first-group event to just the conditioned tests above and apply (3), since $dn^s=n^{(m-1)s+k-s}\le n^{(m-1)^2}$. If $M=0$ failure is impossible. This argument avoids conditioning the random family on its own success. When the grid bounds hold, the extension to the whole ball gives at most $64^{(m-2)s+k}\le L^k$.

There are fewer than $m^m$ words. The total failure probability is bounded by
$$
 m^m(9t)^{2r^{m-1}} n^{(m-1)^2}2^{-2t}<1.
$$
Indeed the base-two logarithm is at most
$$
 m^2+2r^{m-1}(4+mb)+2mb(m-1)^2-2r^m.
$$
Here $b\ge m\ge3$ and $b\ge292$. The positive terms are at most $10b^4 r^{m-1}$, while $10b^4<2^b$ for $b\ge292$ by induction. Thus a realization satisfies every grid test.

**A deterministic specification.** Order entries by family, label, row, column, then order phases by exponent $0,\ldots,q-1$ of $e^{2\pi i/q}$. Use the lexicographically first table passing the two groups of grid tests. All tests are finite algebraic comparisons. For example test $C^2I-F^*F\succeq0$ by nonnegativity of every principal minor, where $C$ is the indicated grid bound. The argument proves termination. This defines the matrices without an oracle or a sampling assumption. Enumerating the table in practice would be prohibitively expensive.

## 4. The channel and all shorter tensor powers

Let $\mathcal H_a$ have dimension $n$ for $a<m$ and $n^{m-1}$ for $a=m$. The input space is $\mathbb C\oplus\bigoplus_{a=1}^m\mathcal H_a$. The output is $\mathbb C^r\oplus\bigoplus_{a=1}^m\mathcal H_a$. Let $P_a$ extract input summand $a$ and $J_a$ embed output summand $a$, numbering the first summand zero. Define success Kraus operators
$$
 K_{a,i}=\frac{J_a B^a_i P_a}{L\sqrt r},\qquad a=1,\ldots,m,\quad 1\le i\le r.
$$
By (1) for $k=1$, $\|B^a_i\|\le L$, so $D=I-\sum_{a,i}K_{a,i}^*K_{a,i}\succeq0$. Include also
$$
 F_{u,v}=r^{-1/2}J_0|u\rangle\langle v|\sqrt D
$$
for every standard basis vector $u$ of $\mathbb C^r$ and $v$ of the full input. These operators contribute $D$ to the completeness relation and the output $(I_r/r)\operatorname{Tr}(D\rho)$ in summand zero. This is a completely positive trace-preserving channel. The one-dimensional input summand zero gives exactly the uniform output in summand zero.

For a word of $k<m$ specified successes the restricted Kraus list is the product list in (1) divided by $(L\sqrt r)^k$. On any pure unit input $x$, the largest eigenvalue of that output block is
$$
 \sup_{\|y\|=1} \sum_I|\langle y,K_I x\rangle|^2
 =\sup_{\|y\|=\|c\|=1}|\langle y,\sum_I c_I K_I x\rangle|^2
 \le r^{-k}.
$$
Here $K_I$ denotes the product Kraus operator, with the corresponding projections and embeddings, which are contractions. The same bound times the trace holds for every positive input.

Now fix a full output block with $j$ successes and $k-j$ failures. Each failure gives a separate factor $I_r/r$ and traces out its input using the effect $D\le I$. Applying all failure effects first leaves a positive operator of trace at most one, including for entangled inputs, by sandwiching with the square roots before taking partial traces. The success bound for length $j$ gives a total block norm at most $r^{-(k-j)} r^{-j}$, with the empty case interpreted as a scalar. The output is block diagonal, so its norm is at most $r^{-k}$.

Every output at length $k<m$ therefore has min-entropy at least $kb$. All Rényi entropies at orders $p\ge1$ are at least this large. The repeated summand-zero input attains equality simultaneously at every order.

## 5. A witness at the first longer block

Use input summands $1,2,\ldots,m$ in that order. Pair the $m-1$ ordinary inputs with their respective factors inside input $m$ by normalized maximally entangled vectors. In standard bases this is
$$
 |\psi\rangle=n^{-(m-1)/2}\sum_{x_1,\ldots,x_{m-1}=1}^n
 |x_1\rangle\cdots |x_{m-1}\rangle\,|x_1,\ldots,x_{m-1}\rangle .
$$
Test the output against the same vector in the corresponding success summands. Keep only the $r$ nonnegative contributions for which all Kraus labels agree. Each unscaled amplitude is
$$
 \prod_{a=1}^{m-1}\frac{\operatorname{Tr}[(G_i^a)^*G_i^a]}{n}=1
$$
by the prescribed entry moduli and the identity for $G\otimes\overline G$ on a maximally entangled vector. Consequently
$$
 \lambda_{\max}\ge r(L\sqrt r)^{-2m}=2^{-h},\qquad
 h=(m-1)b+12m(m-1).
$$

At $p=\infty$ the witness entropy is at most $h$. For finite $p>1$, its $p$-power trace is at least $2^{-ph}$ and its entropy is at most $ph/(p-1)$. For $p\ge m+1$ this is at most $(m+1)h/m$, whose difference below $mb$ is exactly $(m+1)g/m$. More generally $ph/(p-1)<mb$ if $(p-m)b>12pm(m-1)$, so every prescribed $p>m$ can be covered by increasing $b$. This proves the theorem.

For any longer length, at least one copy of the witness can be used alongside uniform-output inputs. Thus strict failure persists relative to the one-copy value. No optimality assertion about the witness or the channel dimensions is needed.
