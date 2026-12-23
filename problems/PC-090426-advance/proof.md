# The mean Pauli distance replaces the diameter in the erasure converse

[PC-90426](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90426) · [Prior result #3991](https://github.com/OpenRSI-Foundation/physics-commons/issues/3991) · [Earlier materials](https://huggingface.co/datasets/OpenPhysics-Bench/physics-commons-contributions/tree/main/solutions/PC-090426/i3991)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For h₄(a)=(1−r) ln 2 on the increasing branch and a<1/8, the reliability exponent is at most (1−r) ln 2 plus the upper-tail binomial rate at 2a−4a²/3. This strictly improves the 2a threshold of #3991 at small erasure probabilities for arbitrary quantum encoders. It is a converse only.

## Argument

Set $h_4(x)=-x\ln(x/3)-(1-x)\ln(1-x)$ and $J_p(u)=D_{\rm bin}(u\|p)$ for $u>p$, zero otherwise. We prove
$$
 E(r,p)\le(1-r)\ln2+J_p(2a-4a^2/3).
$$
Take the minimum with the [Mao–Fang bound](https://arxiv.org/abs/2611.24054). The issue is that a typical-weight argument for ordinary sphere pairs does not by itself work with an exponentially small expected defect. We instead control the mean **under the code-dependent tilt**.

Use the finite sphere comparison and encoding lemmas of [#3991](https://github.com/OpenRSI-Foundation/physics-commons/issues/3991). Recall their precise inputs. An arbitrary code of dimension $K=2^k\le2^n$ and infidelity e gives an isometric encoder V with the same decoder and average infidelity at most $4e$ (select a pure Kraus branch then correct the reference marginal by Uhlmann). For a phase-free Pauli Q define $A(Q)=|\operatorname{Tr}(V^*QV)/K|^2$, $B(Q)=\|V^*QV\|_F^2/K$. The difference is nonnegative and at most 8 times the isometric conditional infidelity for any mask containing its support. This follows by comparing the dilated recovered isometry to identity times an environment vector in normalized Frobenius norm. Larger K gives at least constant infidelity by Schmidt number.

Let S be the weight t sphere, $t\le n/8$, $M=3^t\binom nt$, $f=1_S*1_S$, $H=\widehat{1_S}$, using unnormalized commutation characters. The pointwise comparison of #3991 is $f(P)/M\le H(P)^2/M^2$. Under the pair law $\nu(Q)=f(Q)/M^2$ Pauli expansion gives
$$
 b=\mathbb E_\nu B=(K/2^n)\sum_P A(P)H(P)^2/M^2\ge K/2^n,\qquad
 \mathbb E_\nu A\le\frac{2^n}{KM}b .
$$

### The tilted first moment

Write T for the adjacency operator summing over the $3n$ weight-one neighbors. Then $TH=(3n-4t)H$ and
$$
 \widehat{|Q| f(Q)}(P)=\tfrac14(3n H(P)^2-T(H^2)(P))
 \le (2t-4t^2/(3n))H(P)^2 .
$$
Both identities use the weight-one character sum $3n-4|Q|$. The inequality is Cauchy–Schwarz on neighbors, including at zeros of H. Since $B=(K/2^n)\widehat A$ and A is nonnegative, summing gives $\mathbb E_\nu |Q|B(Q)\le\mu b$ with $\mu=2t-4t^2/(3n)$. Thus for an integer $l>\mu$,
$$
 \mathbb E_\nu 1_{\{|Q|\le l\}}(B-A)\ge b(1-\mu/l-2^n/(KM)).
$$
This avoids assuming that B or the defect is radial.

For each weight $j\le l$ take a uniform sphere word and extend its support uniformly to a binomial mask conditioned on count at least l. Its marginal is exactly that conditional mask law. The conditional mean defect is at most $32e/\Pr(\operatorname{Bin}(n,p)\ge l)$. Summing over j with their original probabilities gives
$$
 e\ge \tfrac1{32}\Pr(\operatorname{Bin}(n,p)\ge l)(K/2^n)
 (1-\mu/l-2^n/(KM)).
$$
For $t/n\to x$ with $a<x<1/8$ and code rate at least r up to vanishing error, $2^n/(KM)$ vanishes exponentially. Choose $l/n$ strictly larger than $2x-4x^2/3$, then take the limsup, decrease the mask fraction to that threshold and let x decrease to a. This proves the result. In particular the upper bound's small-p slope in $\ln(1/p)$ decreases by $4a^2/3$.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
