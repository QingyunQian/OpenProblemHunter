# Exactly five alternating phase elements for three bins

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

**Theorem (PC-006938, three-mode case).** Write $D$ for a freely programmable diagonal unitary and $C$ for a freely programmable circulant unitary, independently at every occurrence. In the cyclic model,
$$
DCDCD=U(3),\qquad DCDC\ne U(3).
$$
Conjugation by the Fourier transform gives the same counts for the other fixed orientation. Shorter alternating products are contained in a four-element stack by padding with identities. The argument gives an entrywise test for the four-element image, a quantitative hole in that image and an exact synthesis procedure for five elements. No dimension count or approximate universality is used.

## Three-element lemma

Indices are modulo 3, $\omega=\exp(2\pi i/3)$, $Z=\mathrm{diag}(1,\omega,\omega^2)$ and $F_{jk}=\omega^{jk}/\sqrt3$. A unitary $M$ is in $DCD$ if and only if its probability matrix $P_{ij}=|M_{ij}|^2$ is circulant.

Necessity is immediate. For sufficiency, a circulant probability matrix has rows given by shifts of $(a^2,b^2,c^2)$ with $a,b,c\ge0$. Exactly two positive numbers are impossible because two rows of $M$ would share just one nonzero column. One positive number gives a phased cyclic permutation. In the positive case, orthogonality of the first two rows says that lengths $ac,ba,cb$ form a possibly flat triangle. Choose complex numbers $u,v,w$ of moduli $a,b,c$ such that
$$u\bar w+v\bar u+w\bar v=0.$$
Indeed, rotate a closed triangle of the indicated lengths by a common phase until the product of its three unit directions is one, then integrate these three phase differences around the cycle. The circulant with first row $(u,v,w)$ is unitary by shifts.

To see why the phases match, dephase this circulant and $M$ by left and right diagonals so that the first row and first column are positive. In each matrix, orthogonality to row zero determines row one up to complex conjugation by the cosine law, since the first summand is fixed. The third row is then unique by orthogonality and the positive first entry. Thus $M$ differs from the circulant or its complex conjugate only by outer diagonal masks. This includes the flat triangle.

In dimension three the circulant condition is just
$$
\sum_{i,j}\omega^{i+j}|M_{ij}|^2=0.
\tag{1}
$$
In fact row and column sums kill the four nonconstant Fourier coefficients with one zero index. Equation (1) and its conjugate remove the two same-sign coefficients, leaving only the constant and the two modes depending on $i-j$.

## Four-element image and separation

Given $U$, put $V=UF$, $B=V^\dagger ZV$ and $b_k=B_{k,k+1}$. Then
$$
U\in DCDC\quad\Longleftrightarrow\quad
2\max_k |b_k|\le\sum_k |b_k|.\tag{2}
$$
Indeed we must be able to put $M=V\operatorname{diag}(p)F^\dagger$ in $DCD$, with $|p_k|=1$. Substitution into (1) leaves precisely
$$\sum_k b_k p_{k+1}\bar p_k=0.$$
Necessity follows by the triangle inequality. Conversely choose three unit multipliers closing this triangle, allowing arbitrary choices on zero sides. Rotate all three multipliers until their product is one. They are then successive phase differences as required. The three-element lemma completes the construction, with the last circulant equal to $F\operatorname{diag}(\bar p)F^\dagger$.

Take $U_*=VF^\dagger$ with $V$ the real Hadamard on the first two coordinates, normalized by $\sqrt2$, and identity on the third. The lengths in (2) are $(\sqrt3/2,0,0)$. In fact $\|U_*-U\|_F\ge1/4$ for every four-element product of this orientation. The signed deficit $|b_0|-|b_1|-|b_2|$ changes by at most $\sqrt3$ times the Frobenius change in $B$, itself at most twice that in $U$ by telescoping.

## One additional mask always suffices

Test $U(t)=U\operatorname{diag}(1,e^{it},e^{2it})$ for $0\le t\le2\pi/3$. At the second endpoint $U(t)F$ is $UF$ with columns shifted cyclically. This rotates the three lengths in (2). If (2) were false everywhere, the unique index of a side strictly longer than the other two combined would be locally constant, hence constant along the interval. This contradicts the endpoint shift. Apply the four-element synthesis at a feasible $t$ and undo the rightmost diagonal. This is a fixed $DCDCD$ layout.

There is even a bounded-degree rule for selecting $t$. If zero fails, put $s_i=|b_i(t)|^2$ and solve
$$
 2(s_0s_1+s_1s_2+s_2s_0)-s_0^2-s_1^2-s_2^2=0
$$
on that arc. Heron's factorization gives a negative value initially and a nonnegative value somewhere by the preceding argument. A root, including a tangency, is sufficient. Each $b_i$ has Laurent degree at most two in $e^{it}$, so multiplication by $e^{8it}$ clears powers and gives a nonzero polynomial of degree at most 16. For algebraic matrix entries this permits exact real root isolation, e.g. by the half-angle substitution with denominator $(1+\tan^2(t/2))^8$.

## Scope

The count here is for three bins with independent phases. It leaves the general minimum and the four-mode six-mask question open. For related higher-dimensional bounds see [near-optimal Fourier decompositions](https://arxiv.org/abs/2508.20010), [Fourier absorption](https://arxiv.org/abs/2510.19397) and [two-basis switching](https://arxiv.org/abs/2610.17826). The numerical routine checks complete reconstructed products and the obstruction. The identities and the continuous argument above prove universality.
