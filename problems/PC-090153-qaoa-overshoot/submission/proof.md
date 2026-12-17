# A depth-one counterexample for finite spin glasses

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [GitHub](https://github.com/QingyunQian)

**Scope and attribution.** [Zhang and Cui, #2035](https://github.com/OpenRSI-Foundation/physics-commons/issues/2035) previously posted the example and family below. See [their proof](https://github.com/DelicateNorman/pc-90153/blob/2288ff9e6e4f333c9d845723521d15fda1b1e45f/proof.md). This derivation supplies the exact Poisson construction for the [new size theorem](sizes.md).

**Claim.** In the ordered, repeated-index Gaussian model of [Physics Commons PC-90153](https://github.com/OpenRSI-Foundation/physics-commons/issues/1756), take

$$p=1,\qquad q=100\,000\,000,\qquad n=120\,000.$$

There is a global maximizer $(\gamma_*,\beta_*)$ of the infinite-size energy density at this fixed $q$ for which

$$ v_n(\gamma_*,\beta_*)-v_\infty(\gamma_*,\beta_*)>3\cdot 10^{-10}.$$

This disproves the universal finite-size inequality in the question. Repeated indices and the quantifier over **all** positive $n$, including $n<q$, matter. The argument makes no claim for a model of distinct indices or for all sufficiently large $n$ at each fixed $q$.

The depth-one formula and the reduction of the infinite-size optimization below build on [Khan et al.](https://arxiv.org/abs/2612.19258) and [the proposers’ notes, §§1–3](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/6a9e9aca95d0d7fcb07c6bc106178c30889755ea/qaoa/README.md). The key change is a probabilistic expression for the entire finite-size attenuation factor. This permits bounds uniform in a regime where $q$ greatly exceeds $n$.

## 1. An exact random-sign formula

Write $\theta=2\beta$, $t=4\gamma^2$, $a=e^{-t/2}$, $c=\cos\theta$, $s=\sin\theta$. Let $S$ be the set of sites with odd occupancy in $q$ independent draws with replacement from the $n$ sites. Independently, let $M$ have Poisson mean $\lambda=tn/(4q)$. Make $qM$ further independent uniform draws with replacement, writing $\xi_i=(-1)^{N_i}$ for the parity sign of the number $N_i$ of further draws at site $i$. Then

$$
v_n =\frac{2\gamma}{q}\,\mathbb E\sin\!\left(\theta\sum_{i\in S}\xi_i\right). \tag{1}
$$

To see this, for spin strings $x,y,z$ set $R_{xy}=x\cdot y/n$ and $m(z,x)=\langle z|e^{-i\beta B_n}|x\rangle$. The energies $C_x$ are centered Gaussian with covariance $(n/q)R_{xy}^q$. In the ket–bra expansion, the Gaussian expectation is

$$
\mathbb E[C_z e^{i\gamma(C_y-C_x)}]
=\frac{i\gamma n}{q}(R_{zy}^q-R_{zx}^q)
e^{-\lambda(1-R_{xy}^q)}.
$$

Multiply by $m(z,x)\overline{m(z,y)}$ and sum with factor $2^{-n}/n$. Simultaneously flipping the signs of $x,y,z$ at a site leaves the summand unchanged, so fix $z$ all positive and cancel $2^{-n}$.

Now $R_{zx}^q=\mathbb E\prod_{i\in S}x_i$, and the last exponential equals $\mathbb E[R_{xy}^{qM}]$. Conditional on the further draws, the corresponding monomial is $\prod_{i:N_i\ {\rm odd}}x_i y_i$. Summing the two local signs at each site, the unmarked sites give 1. A marked site in the $x$ insertion gives $c+i s\xi_i$ since the equal-sign terms give $c$ and the unequal ones give $i s\xi_i$. The $y$ insertion gives its conjugate. Their difference times $i\gamma/q$ proves (1).

For fixed $q$, the probability that $|S|=q$ tends to one as $n$ tends to infinity. For any fixed subset of $d$ marked sites,

$$
\mathbb E\prod_{i\in D}\xi_i =
\exp\left[-\lambda\left(1-(1-2d/n)^q\right)\right]\longrightarrow a^d .
$$

Expanding the finite product of $c+i s\xi_i$ thus gives

$$v_\infty=\frac{2\gamma}{q}\Im(c+i a s)^q. \tag{2}$$

In this limit the order $q$ is held fixed, even for our large example.

## 2. A global optimizer and a coarse bracket

We recall the first-lobe reduction in the [proposal notes](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/6a9e9aca95d0d7fcb07c6bc106178c30889755ea/qaoa/README.md). In absolute value, it suffices to take $\gamma>0$ and $0\le\theta\le\pi/2$ by reflection and periodicity. For fixed $q$, (2) tends uniformly to zero as $\gamma\to0$ or $\gamma\to\infty$ (each imaginary term has at least one factor $a$). Positive values exist, hence a global absolute maximum is attained.

At fixed $t>0$ put $z=c+ias$ and $\phi=\arg z$. The absolute value in (2), divided by $\sqrt t/q$, is

$$
|\sin(q\phi)|\,[1+(e^t-1)\sin^2\phi]^{-q/2}.
$$

The envelope is strictly decreasing. Replacing $\phi$ by $\arcsin|\sin(q\phi)|/q$ preserves the sine magnitude and cannot reduce the objective. The right endpoint of this first half-lobe has negative derivative and the left endpoint gives zero. Thus choose a global optimizer with $0<q\phi<\pi/2$, where (2) is positive, also maximizing the signed objective.

Differentiating at this interior maximum in $\theta$ and $t$, respectively, gives

$$
s\Im z^{q-1}=ac\Re z^{q-1},\qquad
\Im z^q=qtas\Re z^{q-1}.
$$

The first equality gives $\Im z^q=(a/s)\Re z^{q-1}$. Consequently

$$
qt s^2=1,\qquad x:=\tan\phi=\frac{a}{\sqrt{qt-1}},\qquad
\frac{\tan((q-1)\phi)}{\tan\phi}=qt-1. \tag{3}
$$

These identities characterize the chosen angles without any local numerical optimization. Equivalently $t$ is the unique root on the first lobe of
$$
(q-1)\arctan\!\left(\frac{e^{-t/2}}{\sqrt{qt-1}}\right)
=\arctan\!\left(e^{-t/2}\sqrt{qt-1}\right).
$$
Indeed, existence follows from the maximum above. In (3) the ratio is nondecreasing in $\phi$ since $\sin(2(q-1)\phi)\le(q-1)\sin(2\phi)$, and $\phi$ decreases strictly in $t$. The right side $qt-1$ increases strictly. Take $\gamma_*=\sqrt t/2$ and $\beta_*=\arcsin(1/\sqrt{qt})/2$.

For $q=10^8$ we only need $14<t<16$. Use $8/3<e<11/4$ and $3.14<\pi<3.16$.

* If $t\le14$, then $x>u=1/(1200\cdot40000)$ since $e^7<1200$. Hence $(q-1)\phi>(q-1)u/(1+u^2)>1.58$, impossible.
* If $t\ge16$, then $(q-1)x<(q-1)/(2550\cdot39999)<1$ since $e^8>2550$. For $0\le r\le1$, $\tan r\le2r$ by $\cos r\ge1-r^2/2$. Thus (3) implies $qt-1\le2(q-1)$, impossible.

It follows from $\sin\theta\le\theta\le\tan\theta$ that $1/40000<\theta<1/37000$.

## 3. Strict separation

Normalize both densities by the same positive factor $q/\sqrt t$, calling them $W_n,W_\infty$. Equation (2) gives

$$
W_\infty\le |z|^q
=\left(1-\frac{1-e^{-t}}{qt}\right)^{q/2}
\le\exp\!\left(-\frac{1-e^{-t}}{2t}\right)
<\frac{32000}{32999}<0.97 .
$$

Here $e^{-t}<1/1000$ and $e^r\ge1+r$.

For $n=120000$, let $J=|S|$. On $M=0$, the sine in (1) is $\sin(\theta J)$. Changing this value on the complementary event can cost at most $2\Pr(M>0)\le2\lambda$. Each pair of distinct occupancy signs in the first $q$ draws has product mean $(1-4/n)^q$, so

$$
\mathbb E(J-n/2)^2=\frac{n+n(n-1)(1-4/n)^q}{4}<\frac n2,
$$

since $(1-4/n)^q\le e^{-4q/n}<1/n$. Furthermore $|\theta n/2-\pi/2|<0.08$. Using $1-\cos r\le r^2/2$ and $(u+v)^2\le2u^2+2v^2$ yields

$$
\begin{aligned}
W_n&\ge \mathbb E\sin(\theta J)-2\lambda\\
&\ge 1-(\theta n/2-\pi/2)^2-\theta^2\mathbb E(J-n/2)^2-2\lambda\\
&>1-0.08^2-\frac{n}{2\cdot37000^2}-\frac{16n}{2q}
=\frac{336759}{342250}>0.98 .
\end{aligned}
$$

Thus $v_n-v_\infty>0.01\sqrt{14}/10^8>3\cdot10^{-10}$. These are bounds on the disorder average at the **same globally maximizing schedule**.

## 4. Why the reversal persists

There is also a family of counterexamples. Take each sufficiently large integer $q$ and its folded global optimizer, then choose the nearest integer $n$ to $\pi/\theta$. The first-lobe bound on $x$ in (3) forces $t\to\infty$ (if $t$ stayed bounded on a subsequence then $x$ would be at least a constant times $1/\sqrt q$). For large $q$, $t\ge\log q$ would give $(q-1)x\le1/\sqrt{t-1/q}<1$ and hence the same contradiction as above. So $t=O(\log q)$, $\theta\sim1/\sqrt{qt}$ and $n\sim\pi\sqrt{qt}$.

The finite-size estimate now gives $1-W_n=O(t^{3/2}/\sqrt q)=o(1/t)$, while $W_\infty\le\exp(-(1-e^{-t})/(2t))=1-(1+o(1))/(2t)$. Thus the overshoot occurs for all sufficiently large orders with these sizes. It is compatible with a negative leading $1/n$ correction in the different limit of fixed order followed by large size.
