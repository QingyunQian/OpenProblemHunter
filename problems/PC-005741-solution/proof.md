# Strict signs at all orders in the two-variable expansion

All comparisons below are coefficientwise at the origin. Work with the exact tree amplitude in the question. Define

```math
q=-\mu^2/M^2,\quad h=\frac{2q}{1-q},\quad
 A=2M^2(1-q),\quad x=\frac{s}{A},\quad b=1-\sqrt{1-hx}.
```

The sign reversal is formal. In particular no physical medium with negative squared chemical potential is needed. I first treat $`h,x`$ as independent indeterminates. Then $`b`$ is a nonnegative series in $`hx`$, with

```math
2b=hx+b^2.
```


## 1. Reducing the five-term amplitude

Put $`D=1-h-b`$, $`P=1-h-x`$, $`Q=1+x-2b`$. The identity underlying the proof is

```math
\frac{\mathcal M(s,0)}{2\lambda}
 =\frac{1}{D^2}\left(2b^2+\frac{(x+b)^2}{P}+\frac{x^2}{Q}\right).
 \tag{1}
```

To verify this starting from Eqs. (4.8)–(4.11) in the source, use $`c_s^2=1/(1-h)`$, $`\Delta^2=A(1-h)`$, $`y=-hx`$ and $`u/A=2b-x`$. The prefactor outside the five terms, apart from $`\lambda`$, is $`(1-b)^2/D^2`$. Multiplication of each $`A_i`$ there by $`(1-b)^2`$ gives in order

```math
\begin{aligned}
 &-\tfrac12(2-b)^2(2-P^{-1}-Q^{-1}),\\
 &-2(2-b)h/P,\\
 &-hx\left(3(-P^{-1}+1+Q^{-1})+2(x-1)/(xP)-1\right),\\
 &-6bh/P,\\
 &-\tfrac32 b^2(1-3(P^{-1}+1+Q^{-1})).
\end{aligned}
```

The apparent $`1/x`$ cancels immediately. Collecting terms using $`hx=2b-b^2`$, the sum divided by two is

```math
-2+2b^2+\frac{1-h+2b^2-2bh}{P}+\frac{(1-2b)^2}{Q}.
```

Divide the last term as $`1-2b-x+x^2/Q`$. The other numerator minus $`(1+2b+x)P`$ equals $`(x+b)^2`$. This proves (1).

## 2. Controlling the crossed denominator

Write $`S=P^{-1}`$, $`U=Q^{-1}`$ and $`T=(1-x-2b)^{-1}`$. For a series $`V`$ let $`|V|_{\rm coeff}`$ replace each coefficient by its absolute value. By the geometric series,

```math
|U|_{\rm coeff}\preceq T .
```

Although $`h-2b`$ has negative terms, multiplication by $`S`$ compensates for all of them. Indeed

```math
S-T=ST(h-2b)=T\big[h+S(h^2-b^2)\big].
```

For the second equality use $`h-2b=h(1-x)-b^2`$. I claim

```math
b^2 S\preceq h^2 S.
```

Write $`b^2=\sum_{j\ge2} d_j(hx)^j`$. The $`d_j`$ are nonnegative and sum to one, by taking the increasing real limit $`hx\uparrow1`$ in $`(1-\sqrt{1-hx})^2`$. Put $`s_{i,m}=\binom{i+m}{i}`$ for nonnegative indices and zero otherwise. These are the coefficients of $`S`$, nondecreasing in each index. Therefore

```math
[h^i x^m] b^2 S=\sum_{j\ge2} d_j s_{i-j,m-j}
 \le s_{i-2,m}=[h^i x^m]h^2 S.
```

Consequently

```math
S+U\succeq S-T\succeq hT\succeq h/(1-x).
```

This provides strictness even for the odd energy powers, where the two poles at zero density cancel.

## 3. Extracting the coefficients

In (1) the bracket is $`2b^2+(2xb+b^2)S+x^2(S+U)`$. Also $`D^{-2}\succeq1`$. Hence

```math
\frac{\mathcal M(s,0)}{2\lambda}\succeq\frac{h x^2}{1-x}.
```

Substituting $`h,x`$ in terms of $`q,s`$ preserves the order since both substitutions have nonnegative coefficients and zero constant terms. The $`s^n`$ coefficient on the right is $`2^{1-n}q/(M^{2n}(1-q)^{n+1})`$ for every $`n\ge2`$. Thus for $`k\ge1`$

```math
(-1)^k b_{k,n}\ \ge\
 \frac{\lambda}{M^{2n}}\, 2^{2-n}\binom{n+k-1}{k-1}>0 .
```

At $`q=0`$, (1) is $`\mathcal M/(2\lambda)=2x^2/(1-x^2)`$, giving zero on odd powers and the expected positive even coefficients. This proves the double-series conjecture without using a sign assertion at fixed positive density.

## Independent checks

The script evaluates the original five terms and (1) on a rational parametrization of the dispersion relation. It also expands the direct and crossed terms over the rationals, converts back to $`q,s`$ by the binomial theorem, compares both series in Eq. (4.27) through $`q^5`$ and checks a larger finite coefficient grid. These tests supplement the all-order proof.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
