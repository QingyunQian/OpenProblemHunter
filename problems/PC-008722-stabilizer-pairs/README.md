# PC-8722 · Sharp fidelity bound for products of arbitrary stabilizer pairs

[Question](https://openrsi.foundation/openrsi-physics/#commons/p/PC-8722) · Partial result. The unrestricted problem remains open.

Put $h=\cos(\pi/8)|0\rangle+\sin(\pi/8)|1\rangle$ and $c=\cos(\pi/8)$. A one-qubit Clifford takes the question's T state to $h$ by rotating the Y axis to Z and fixing X. We work in that frame.

**Theorem.** Partition the $n$ sites into blocks of any sizes. In each block choose a dictionary of stabilizer rays in which each ray has nonzero inner product with **at most one other** ray. Thus we may use any pair on a block, or any number of mutually orthogonal sectors of singles and pairs. There is no entanglement restriction within the block. For any $m$ products from these dictionaries, any complex coefficients, and their sum $v$ with those coefficients,

$$|\langle h^{\otimes n}|v\rangle|^2\le m c^{2n}\|v\|^2.$$

Consequently fidelity at least $1-\delta$ requires $m\ge (1-\delta)c^{-2n}$. Both the partition and the dictionaries may depend on $n$ and the proposed decomposition. They must be common to its terms. In particular **any two stabilizer rays on the entire register** obey this bound. A possible counterexample must fail the condition for every partition, including the single block. Nothing here says arbitrary stabilizer lists have this structure.

[Bravyi et al., Proposition 3](https://arxiv.org/pdf/1808.00128) treat strings from the two nearest single-qubit rays. The exponent is sharp in our class because it includes those strings. Indeed the uniform random nearest string $s$ has mean $c^n h^{\otimes n}$. Averaging $m$ independent draws and dividing by $c^n$ gives mean squared error $(c^{-2n}-1)/m$. Projecting onto the sampled span and normalizing gives infidelity at most that error for some draw. The extension here concerns arbitrary phases, nonmaximal overlaps and entangled pairs. For unrestricted bounds with a different exponent see [Labib and Russo](https://arxiv.org/pdf/2612.22763v1). We use no assumptions from those bounds.

## 1. The scalar inequality needed on a block

Write $F(s)=c^{-b}\langle h^{\otimes b}|s\rangle$ on a block of size $b$. Rephase the two unit rays $u,v$ to have $\langle u|v\rangle=r>0$ real. For distinct rays $r<1$. Write $a=F(u),\,d=F(v)$. We will prove $|F(s)|\le1$ on all stabilizers and

$$|a-d|\le \sqrt{(1-r)/r}\big(\sqrt{1-|a|^2}+\sqrt{1-|d|^2}\big). \tag{1}$$

Here is why (1) suffices. Draw a random partition independently on each block. Within each pair merge the labels with probability $r$ and separate them otherwise. Distinct sectors always stay apart. By (1) the two closed disks centered at $a,d$ with the respective radii on the right intersect. Choose $z$ in the intersection and assign value $z$ to the merged class. If separate, assign $(a-rz)/(1-r)$ and $(d-rz)/(1-r)$ to the two labels. The first value seen by a label has expectation $a$ and second moment

$$r|z|^2+|a-rz|^2/(1-r)=|a|^2+\frac{r}{1-r}|z-a|^2\le1.$$

The second label obeys the corresponding statement with $d$. Singletons have deterministic value $F(s)$. Rephasing is consistent because the pairs are disjoint, and phases can be absorbed in coefficients.

Use the product partition on the chosen list of $m$ strings. For each occupied class $D$, let $W_D$ be its coefficient sum and $Z_D$ the product of assigned values. Two labels land together with probability equal to their Gram entry, so $\mathbb E\sum_D|W_D|^2=\|v\|^2$. The product value seen by each fixed string has second moment at most one by independence. Counting each occupied class at least once therefore gives $\mathbb E\sum_D|Z_D|^2\le m$. Finally $c^{-n}\langle h^{\otimes n}|v\rangle=\mathbb E\sum_D W_D Z_D$. Cauchy–Schwarz proves the theorem. These estimates allow repeated products.

## 2. A gap for individual rays

Set $t=\tan(\pi/8)=\sqrt2-1$, $Q=2t$. Up to phase a stabilizer has flat amplitudes on a binary affine space. Use $k$ pivot coordinates $x$ so the remaining coordinates are affine functions $f(x)$. Phases relative to the first entry have the form $i^{\ell(x)}(-1)^{q(x)}$ with $\ell$ linear in the bits over the integers and $q$ a squarefree quadratic over the binary field. For completeness, diagonal Pauli constraints cut out the support coset. The X parts of the other generators translate transitively on it, since the translation rank is $k$ by rank-nullity on the stabilizer group modulo phases. Moving along each pivot direction multiplies the amplitude by a fourth root times a sign linear in the bits. Applying these moves in order gives the displayed phase form.

Using $(1+t)^k=2^{k/2}$, we get, up to overall phase,

$$F(s)=\mathbb E\,t^{|f(X)|}i^{\ell(X)}(-1)^{q(X)},\qquad
  \Pr(X_j=1)=p=t/(1+t),$$

with independent bits and Hamming weight in the exponent. This proves the unit bound. In fact, unless $s$ is a string of $|0\rangle,|+\rangle$,

$$|F(s)|\le Q. \tag{2}$$

If a dependent coordinate is nonzero as a function, it is one with probability at least $p$ by conditioning on all but one bit or by constancy. This gives $1-p(1-t)=Q$. If $f=0$ and there is a quadratic term, condition on all bits except its endpoints. The conditional phase average has modulus

$$\tfrac12|1+t(i^j+i^l)-t^2 i^{j+l}|\le Q,\qquad j,l\in\{0,1,2,3\}.$$

This finite inequality is checked by squaring in $\mathbb Z[\sqrt2]$ in the accompanying script. The pair $(0,0)$ attains the bound. For a nonconstant linear phase alone the bound is $\sqrt{(1-p)^2+p^2}\le Q$. The remaining constant phase gives a nearest string.

If $|a|=1$, apply Hadamards on the plus sites, which fix $h$, and a common phase so $u=|0^b\rangle$. Then $v$ has support through zero with pivot dimension $k$ and positive amplitude $r=2^{-k/2}$ there. In the above expectation the all-zero pivot contributes $r$ to $d$. Hence $|d-r|\le 1-r$, exactly (1) after squaring and rearranging. Interchange the labels if $|d|=1$.

## 3. Proof of (1) away from the nearest strings

By (2), both moduli are at most $Q$. A Clifford takes this pair to $|0^b\rangle$ and $|+^k0^{b-k}\rangle$ up to common phase. Indeed first send $u$ to zero, remove the pivot phases of $v$ by inverse phase gates and controlled Z, then clear its dependent linear bits by CNOTs. The nonzero overlap ensures zero belongs to the support. In these coordinates restrict the transformed functional $F$ to the first $k$ qubits with the rest fixed at zero and absorb any common phase. Call this functional $L$. Its two values are $a,d$ and $|L(s)|\le1$ on every $k$-qubit stabilizer by the original unit bound. We do not assume $L$ has product form. Now $r=2^{-k/2}$.

* For $k\ge4$, the left side is at most $2Q$ and the right side is at least $2\sqrt{3(1-Q^2)}\ge 2Q$.
* For $k=2$, $|00\rangle-|++\rangle$ is itself a unit stabilizer with one positive and three negative entries of magnitude $1/2$. Thus the left side is at most one. The right side is at least $2\sqrt{1-Q^2}>1$.
* For $k=3$, for every binary plane $P$ through zero let $s_P$ be the normalized equal sum on $P$. The difference $|000\rangle-s_P$ is the preceding two-qubit stabilizer embedded by a linear reversible circuit. Averaging over all seven planes uses each nonzero vector three times. Applying $L$ gives

$$\left|\tfrac57 a-\tfrac{3\sqrt2}{7}d\right|\le1.$$

Applying all three Hadamards first interchanges $a,d$. Subtracting the two expressions and using the triangle inequality gives

$$|a-d|\le \frac{14}{5+3\sqrt2}=10-6\sqrt2=2\sqrt{(2\sqrt2-1)(1-Q^2)}.$$

* For $k=1$, let $D$ be the squared norm of $L$. If nonzero, its normalized representing qubit has some Bloch coordinate of magnitude at least $1/\sqrt3$. A Pauli eigenstate therefore has squared overlap at least $(1+1/\sqrt3)/2$ with that qubit. The unit bound implies $D\le 2/(1+1/\sqrt3)<4/3$. Inverting the two-by-two Gram matrix gives

$$|a-d|^2=\frac{1-r}{r}\big((1+r)D-|a|^2-|d|^2\big).$$

Since $(1+r)4/3 < 2+2(1-Q^2)\le2+2\sqrt{(1-|a|^2)(1-|d|^2)}$, (1) follows. This also covers the zero functional.

This proves (1) at every block size.

## Reproduction

Run **python3 check.py** with NumPy and assertions enabled. The first part uses integer pairs to check the constants including the exact identity for the seven planes at $k=3$ and all 16 conditional phase tables. A separate floating-point diagnostic generates the full Clifford orbits through three qubits by gate closure and checks (1) on nonorthogonal pairs. It counts orthogonal pairs separately. The all-size proof above does not extrapolate the diagnostic.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. External sources retain their respective terms. The trajectory records selected commands and results in UTC with third-party excerpts and unrelated material omitted.
