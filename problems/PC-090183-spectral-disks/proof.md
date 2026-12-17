# A jump-space inequality for escape-rate spectral disks

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [Profile](https://github.com/QingyunQian)

I use the assumptions and notation of [PC-90183, #1950](https://github.com/OpenRSI-Foundation/physics-commons/issues/1950), a fixed-dimension question from [Chruściński et al.](https://arxiv.org/abs/2611.23556). The upper bounds in the table below apply to every finite list of complex traceless jumps without a Hamiltonian term. The exact optima remain open.

| $n$ | mixing numerator | new upper bound | previous upper bound in #1950 |
|---:|---:|---:|---:|
|3|2339|$68821750921/48252240000$|$271441/177120$|
|4|2159|$12579641281/7977240000$|$48841/29520$|
|5|2071|$51172321369/29428000000$|$588747/328000$|
|6|2019|$3542511361/1857853125$|$53824/27675$|
|7|1985|$10527005/5065344$|$1215245/578592$|
|8|1961|$55392569067/24596320000$|$207507/91840$|

## 1. The orthogonal pair and the deficit

Here are the inputs from the [pair argument](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/f2b4db135f76414da29c0e21764eabdf2d453a1c/disk/pair.md). For a nonzero mode take the conjugate eigenvalue $\lambda$ of the Hilbert–Schmidt adjoint. Its disk radius is unchanged by conjugation. Center its eigenmatrix by a best scalar approximation in operator norm, then normalize the difference to obtain a contraction $Y$ of norm one. There are orthogonal unit vectors $u,v$ with $Yv=u$ and $Y^\dagger u=v$. Indeed zero belongs to the numerical range of the compression to the top right singular space. Otherwise compact convex separation provides a scalar direction strictly decreasing the squared norm on every maximizing vector, and hence on a neighborhood while there is uniform slack on the compact complement. This contradicts best approximation. A maximizing vector with zero expectation supplies $v$.

Put $G=\sum_j V_j^\dagger V_j$, $g=(u^\dagger Gu+v^\dagger Gv)/2$. In the $(u,v)$ entry the scalar shift disappears, giving
$$
 \lambda+g=\sum_j(V_j u)^\dagger Y(V_j v),\qquad |\lambda+g|\le g.
$$
Thus $\Re\lambda<0$. Write $r=|\lambda|^2/(-2\Re\lambda)$, $\ell=g-r$. Then
$$
 g-|\lambda+g|\le 2\ell ,
$$
by factoring $g^2-|\lambda+g|^2=2(-\Re\lambda)\ell$ and using $-\Re\lambda\le g+|\lambda+g|$.

Write the compression to the pair as
$$
 \begin{pmatrix}a_j+d_j&b_j\\c_j&a_j-d_j\end{pmatrix}.
$$
Use bold-free letters for vectors indexed by jumps. Define
$$
 A=\|a\|^2,\quad S=(\|b\|^2+\|c\|^2)/2,\quad B=\|d\|^2+S,\quad
 \delta=S-|\langle c,b\rangle|.
$$
For $Q=I-uu^\dagger-vv^\dagger$, let $C=\tfrac12\sum_j(\|QV_j u\|^2+\|QV_j v\|^2)$. Thus $g=A+B+C$. The [earlier mixing estimate](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/f2b4db135f76414da29c0e21764eabdf2d453a1c/disk/refined.md) used $\delta\le2\ell+2\sqrt{BC}$. The new ingredient is a different bound, free of $B$:
$$
 \boxed{\sqrt\delta\ \le\ \sqrt C+\sqrt{2\ell}.} \tag{1}
$$
We prove it by retaining the common contraction across all jumps rather than bounding its cross terms separately.

## 2. Proof of the jump-space bound

The contraction maps $v^\perp$ into $u^\perp$. In the tensor product of the jump index space with these respective physical spaces, form
$$
 X=\sum_j |j\rangle\otimes(c_jv+QV_j u),\qquad
 W=\sum_j |j\rangle\otimes(b_ju+QV_j v).
$$
The first vector has physical part in $u^\perp$, the second in $v^\perp$. Set $M=S+C=(\|X\|^2+\|W\|^2)/2$. Let $P$ be the largest modulus of $\langle X,(I\otimes U)W\rangle$ over unitary maps $U:v^\perp\to u^\perp$. This also bounds the modulus for any contraction between the same spaces. In a singular value decomposition each singular value in $[0,1]$ is a convex combination of signs, giving a convex mixture of unitaries. The scalar part $|\langle a+d,a-d\rangle|$ is bounded by $A+\|d\|^2$. The other cross terms with these diagonal components vanish by the singular pair identities. Consequently
$$
 0\le m:=M-P\le g-|\lambda+g|\le2\ell .
$$

Choose a maximizing unitary and phase so that $W'=(I\otimes U)W$ has inner product $P$ with $X$. Let $D$ be the Hermitian sign of $cc^\dagger-bb^\dagger$ on the jump space (zero on the kernel). Then $\|D\|\le1$ and
$$
 \operatorname{Tr}D(cc^\dagger-bb^\dagger)
 =2\sqrt{S^2-|\langle c,b\rangle|^2}
 =2\sqrt{\delta(2S-\delta)}.
$$
Indeed the two possibly nonzero eigenvalues have sum $\|c\|^2-\|b\|^2$ and product $|\langle c,b\rangle|^2-\|c\|^2\|b\|^2\le0$, with a zero padded if necessary.

Expectations of $D\otimes I$ are unchanged by $U$. In each vector the leading physical direction is orthogonal to its leakage. Thus the leakage terms in the difference of expectations have total magnitude at most $2C$. Polarization now gives
$$
\begin{aligned}
 2\sqrt{\delta(2S-\delta)}-2C
 &\le \langle X,(D\otimes I)X\rangle-\langle W',(D\otimes I)W'\rangle\\
 &\le \|X+W'\|\,\|X-W'\|=2\sqrt{m(2M-m)} .
\end{aligned}
$$

If $\delta\le C$ we are done. Otherwise put $d_0=(\sqrt\delta-\sqrt C)^2$. For $S\ge\delta>C$ one has
$$
 (\sqrt{\delta(2S-\delta)}-C)^2\ \ge\ d_0[2(S+C)-d_0].
$$
The difference vanishes at $S=\delta$. Its derivative in $S$, holding $\delta,C$ fixed, is
$2[\delta-C\sqrt{\delta/(2S-\delta)}-d_0]\ge 2(\delta-C-d_0)\ge0$.
Both sides of the preceding unsquared comparison are nonnegative and $x(2M-x)$ is increasing on $[0,M]$. Hence $m\ge d_0$, proving (1). This includes the cases of dependent leading vectors and vanishing leakage.

The intermediate inequality $m\ge d_0$ for $\delta>C$ is sharp as a vector statement. Take two jump indices with leading vectors $c=(1,0)$ and $b=(0,1)$, leakage vectors $(0,z)$ and $(z,0)$ along a single orthogonal physical direction, $0\le z<1$. Swapping the two physical coordinates gives $P=2z$ (each contributing entry is bounded by one), so $m=(1-z)^2$. This does not assert optimality of a generator.

## 3. From the vector bound to the six disks

Use $k=n-2$, $H=(n/k)^2$. Average pure-state escape on $\sqrt t\,x+\sqrt{1-t}\,e^{i\theta}y$ where $y$ is uniform in the unit sphere of the complement, the relative phase is uniform and all draws independent. With probability $1-\alpha$ draw $x$ uniformly on the pair sphere. Otherwise draw it equiprobably from $(u\pm e^{i\phi}v)/\sqrt2$ with $\phi$ chosen to minimize the squared expectation of the traceless pair blocks. The two choices have identical mean projector. Their mean squared expectations of those blocks are $B/3$ by the second moment of the uniform qubit and $\delta/2$ by minimizing $\|e^{i\phi} b+e^{-i\phi}c\|^2/4$, respectively.

For clarity, let $D_1$ be the summed squared Frobenius norm of the complement-to-pair blocks divided by $k$, and $F$ the same normalized quantity for the traceless complement compressions. By tracelessness the complement means are $-2a_j/k$. Averaging the relative phase separates the two cross harmonics. The scalar variance contributes $Ht(1-t)A$, the cross harmonics subtract $t(1-t)(C/k+D_1/2)$, and the traceless complement subtracts $(1-t)^2 F/(k+1)$, as in #1950. The resulting coefficients of $D_1,F$ are $(1-t)(1-t/2)$ and $(1-t)(1-(1-t)/(k+1))$, both nonnegative. Dropping these gives
$$
 \nu\ge Ht(1-t)A+t(1-ht)B+t[1-(1-t)/k]C-\alpha t^2\delta/2,\qquad h=(1-\alpha)/3.
$$

Choose $\alpha$ from the table's numerator divided by 10000. Put
$$
 t=\frac{H-1}{H-h},\qquad \beta=Ht(1-t)=t(1-ht),\qquad
 f=h-\frac{1-t}{kt},\qquad g_0=\frac{\beta}{t^2}.
$$
Subtracting $\beta r$ and using (1) yields
$$
 \frac{\nu-\beta r}{t^2}\ge f C+g_0\ell-\frac{\alpha}{2}(\sqrt C+\sqrt{2\ell})^2.
$$
This form is positive semidefinite if $f,g_0>0$ and $2fg_0\ge\alpha(g_0+2f)$ by weighted Cauchy–Schwarz. [check.py](check.py) verifies these conditions strictly with fractions, checks $1/2<t<1$, and compares all six rational values $1/\beta$ against the previous bounds. Taking the maximum over nonzero modes proves the table. If there is no such mode the radius is zero.

The argument concerns all finite jump lists and makes no normality, unitality, commutation or simple-spectrum assumption. No value at a disappearing mode is inferred by continuity.
