# Sharp leading PPT irreversibility gap for arbitrary orthogonal noise in every fixed dimension

Qingyun Qian and Huai-Ming Yu

## The gap and a pointwise test

Use the cost $C$ and yield $D$ of PC-9649 in ebits, with vanishing global trace error and completely PPT-preserving operations. Fix $d\ge2$, $P=\Phi_d$ the normalized maximally entangled projector, and $q=1-\mathrm{Tr}(P\rho)$. For any state, even with off-diagonal blocks, define $c=(d+1)^2$. Choose $0<A<c/2$ with $q<A(1-A/c)$ and put
$$
 L_d(A)=\frac{A}{2\ln 2}\left[\ln(2c/A)+1\right].
$$
We prove
$$
 C-D\ \ge\ S(\rho)-q\log_2(d+1)-L_d(A). \tag{1}
$$
Here $S$ uses bits. One can optimize the choice of maximally entangled vector. A positive right side certifies irreversibility.

For the entire family $\rho=(1-q)P+q\sigma$, $\sigma P=0$, we prove uniformly in $\sigma$ as $q\downarrow0$,
$$
 C=\log_2d-\tfrac12 q\log_2(1/q)+O_d(q),\qquad
 D=\log_2d-q\log_2(1/q)+O_d(q).
$$
In particular the leading irreversibility gap is positive with coefficient $1/2$. Orthogonal noise may be entangled, nonuniform and non-Bell-diagonal. These are NPT states for $1-q>1/d$, by the PPT overlap bound. We do not assume an exact-cost formula.

## Distillation

The isotropic comparator $\tau=P/d+(I-P)/(d(d+1))$ is PPT by $P^\Gamma=S_{\rm swap}/d$. Relative entropy against $\tau$ upper bounds distillation directly. Test a protocol output versus the desired rank-$M$ maximally entangled state. On $\rho^{\otimes n}$ the test passes with probability $1-o(1)$, and on $\tau^{\otimes n}$ with probability at most $1/M$ by positivity after partial transpose. Data processing for the binary test gives
$$
 (1-o(1))\log_2 M-1\le n\,D_{\rm rel}(\rho\Vert\tau)
 =n[\log_2 d+q\log_2(d+1)-S(\rho)].
$$
In the orthogonal family $S(\rho)=h_2(q)+qS(\sigma)$. Twirl by conjugate local unitaries to the isotropic state at the same overlap. Its reduced entropy is $\log_2d$, so the Devetak–Winter hashing inequality gives
$$
 D\ge\log_2d-h_2(q)-q\log_2(d^2-1).
$$
LOCC protocols are allowed. This brackets the claimed yield.

## Formation converse

We adapt the disk comparison in [our earlier two-qubit proof](https://github.com/QingyunQian/OpenProblemHunter/blob/777df7d1b944481e5f48c8a156a8696d8876ce9d/problems/PC-090454-ppt-spectrum/proof.md). For a dilution output $\omega_n$ from rank $M$ one has $\|\omega_n^\Gamma\|_1\le M$ by trace-norm contraction of the conjugated channel on the partially transposed input. Write
$$
 G(z)=\operatorname{Tr}\omega_n[P+z(I-P)]^{\otimes n}.
$$
It is a probability generating polynomial, with $G'(1)/n\to q$ because the normalized count observable is bounded by one. The two swap eigenspaces give
$$
 |G(it)|\le M d^{-n}(1+ct^2)^{n/2}.
$$
Hence $u=-\ln|G|/n$ is nonnegative in the unit disk and on its imaginary diameter it is at least $\ln d-(\ln M)/n-ct^2/2$.

Set $a=\sqrt{2A/c}<1$ and let $\mu$ have density $2\sqrt{a^2-t^2}/(\pi a^2)$ on $[-a,a]$. Compare $u$ with
$$
 v(z)=A\int\ln\left|\frac{1+itz}{z-it}\right|d\mu(t).
$$
This potential is continuous (the density is bounded and the logarithmic singularity integrable), harmonic off the slit $i[-a,a]$ and zero on the circle. On the slit Jensen gives $\int\ln(1-ty)d\mu(t)\le0$, and
$$
 -\int\ln|y-t|d\mu(t)=\ln(2/a)+1/2-y^2/a^2 .
$$
For the latter identity write $y=a\cos\phi,t=a\cos\theta$. The density becomes $(1-\cos2\theta)/\pi$. Expanding the two logarithms from the sine product for the cosine difference leaves just the constant and $-\cos(2\phi)/2$. In detail the expansion of $-\ln|\cos\phi-\cos\theta|$ has constant $\ln 2$ and terms $2\cos(j\phi)\cos(j\theta)/j$. Insert a factor $s^j$ and let $s\uparrow1$ under the integral using $|1-se^{ix}|^2=(1-s)^2+4s\sin^2(x/2)$.

If $\ln d-(\ln M)/n\ge L_d(A)\ln2$, then $u\ge v$ on the slit and therefore in the disk by the minimum principle, with zeros of $G$ giving positive singularities. Taking slopes on the real radius at one gives
$$
 G'(1)/n\ge A\int(1-t^2)/(1+t^2)\,d\mu(t)
 \ge A(1-a^2/2).
$$
The last step uses the second moment $a^2/4$. This contradicts the choice of $A$ eventually. Hence $C\ge\log_2d-L_d(A)$, proving (1). Taking $A=q(1+q)$ for small $q$ gives the required asymptotic lower bound.

## Formation protocol without a common eigenbasis

Put $b=\operatorname{Tr}\sigma^2$, $W(z)=P+z\sigma$, $X=W(z)^\Gamma$. Unlike in the Bell calculation, $X$ need not be normal. For $|z|=t$, let $R=|X|$ and $L=|X^\dagger|$. Then
$$
 \operatorname{Tr}R=\operatorname{Tr}L\le d\sqrt{1+t^2 b},
 \qquad \|R-I/d\|_2=\|L-I/d\|_2\le t\sqrt b .
$$
The norm here is Hilbert–Schmidt. The trace bound follows from rank at most $d^2$ and $\|X\|_2^2=1+t^2 b$ by orthogonality. For the second inequality the nearest scaled unitary to $X$ at scale $1/d$ is its unitary polar factor divided by $d$, by maximizing the real trace pairing in singular coordinates. The swap divided by $d$ is an admissible competitor. Since partial transpose preserves this norm, **both** $R^\Gamma,L^\Gamma$ are positive when $t\sqrt b\le1/d$.

Let $\tau_k=\binom nk^{-1}[z^k]W(z)^{\otimes n}$. It is the normalized fixed-count state. Over the $N=n+1$ roots $\zeta$ of unity evaluate $X,L,R$ at $t\zeta$ and put
$$
 Y=\frac{\sum_\zeta (L^{\otimes n}+R^{\otimes n})/2}{N\binom nk t^k}.
$$
Then $Y,Y^\Gamma\ge0$ and $-Y\le\tau_k^\Gamma\le Y$. Indeed for each node
$$
 \begin{pmatrix} L^{\otimes n}&\zeta^{-k}X^{\otimes n}\\
 \zeta^k (X^\dagger)^{\otimes n}&R^{\otimes n}\end{pmatrix}\ge0
$$
by singular value decomposition. Sum and divide by $N\binom nk t^k$. The upper off-diagonal block becomes $\tau_k^\Gamma$ by Fourier extraction, which is Hermitian. Compress onto the equal and opposite diagonals to get the claimed order bounds. This argument takes the two moduli **before** averaging and keeps both tensor powers.

With $T=\mathrm{Tr}Y$ prepare $\tau_k$ upon projecting the input onto $\Phi_M$, and $Y^\Gamma/T$ otherwise. The conjugated map measures the symmetric/antisymmetric input sectors and outputs $(\pm\tau_k^\Gamma+(M\mp1)Y/T)/M$. These are states whenever $M\ge1+T$. Thus both maps are CPTP. The cost bound uses
$$
 T\le\frac{[d\sqrt{1+t^2 b}]^n}{\binom nk t^k}.
$$
For $0<q\le1/(d^2+1)$ take $t^2=q/(b(1-q))$. The positivity condition holds. Draw $k$ from $\mathrm{Bin}(n,q)$ conditioned on $|k/n-q|\le n^{-1/3}$, using a common input rank large enough for every retained count. The mixture approaches the full product in trace norm by the vanishing discarded mass. Stirling uniformly on the window gives
$$
 C\le\log_2 d-\tfrac12[h_2(q)+q\log_2(1/b)].
$$
Rounding up to a power of two costs a vanishing rate. Together with the converse this proves the uniform limits since $1/(d^2-1)\le b\le1$. The explicit criterion (1) also applies beyond this block-diagonal family.

## Sources

- [PC-9649](https://openrsi.foundation/openrsi-physics/#commons/p/PC-9649)
- [Qian and Yu, PC-90454 proof, Sections 2–4](https://github.com/QingyunQian/OpenProblemHunter/blob/777df7d1b944481e5f48c8a156a8696d8876ce9d/problems/PC-090454-ppt-spectrum/proof.md)
- [On PPT entanglement distillation](https://arxiv.org/abs/2610.12454)
- [All about entanglement cost](https://arxiv.org/abs/2612.27193)
- [Devetak and Winter, hashing inequality](https://arxiv.org/abs/quant-ph/0306078)
