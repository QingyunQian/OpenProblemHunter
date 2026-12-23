# PC-90263 · A length obstruction for the Fibonacci X gate

Qingyun Qian and Huai-Ming Yu

**Result.** For the X target in [PC-90263](https://github.com/OpenRSI-Foundation/physics-commons/issues/2451), at least **91** letters are necessary at projective error $10^{-8}$ and at least **115** at $10^{-10}$. The proof applies even to unreduced words. It meets the named-target lower-bound criterion in the question. The exact minima remain open. Using the X witnesses of [#2715](https://github.com/OpenRSI-Foundation/physics-commons/issues/2715) and the comparisons in [#2734](https://github.com/OpenRSI-Foundation/physics-commons/issues/2734), the two intervals are $`[91,110]`$ and $`[115,144]`$.

The key is that one real coordinate must approximate its maximum to **squared** tolerance. It belongs to a rank-two module with an explicit constraint on its conjugate. A change of basis halfway between the two generators reduces the growth rate of the conjugate. This leaves only five possible integer indices across four exclusions.

## 1. The coordinate

Use the [pinned conventions](https://github.com/radiatus-generis/fibonacci-anyon-braid-compiler/tree/daffeeb4633388415d57e41609d04767b503e2d6), including the X entry of [targets.json](https://github.com/radiatus-generis/fibonacci-anyon-braid-compiler/blob/daffeeb4633388415d57e41609d04767b503e2d6/targets.json) and [projective_error_iv](https://github.com/radiatus-generis/fibonacci-anyon-braid-compiler/blob/daffeeb4633388415d57e41609d04767b503e2d6/src/zomega.py). Put $`p=(1+\sqrt5)/2`$, $w=e^{i\pi/5}$, $v=e^{i\pi/10}$. The generators are $`D=\operatorname{diag}(w^{-4},w^3)`$ and $FDF$, with

$$
F=\begin{pmatrix}1/p&1/\sqrt p\\1/\sqrt p&-1/p\end{pmatrix},\qquad F^2=I.
$$

For length $n$ and signed exponent sum $e$, multiply the word by $v^e$ to get $`U\in SU(2)`$. Put $`B=U_{12}`$, so $`U_{21}=-\overline B`$. The target is $`i\sigma_x`$, exactly representable in the target file. The squared error is

$$
1-\tfrac12|\operatorname{tr}(U^\dagger i\sigma_x)|=1-|\operatorname{Im} B|.
$$

Before the phase correction the diagonals lie in $`\mathbb Z[w]`$ and the off-diagonals in $`\mathbb Z[w]/\sqrt p`$, by direct multiplication and $p^{-1}=p-1$. Here division denotes scaling. Since $w+w^{-1}=p$, $w^2=pw-1$, we can write $`B=v^{n\bmod2}(s+tw)/\sqrt p`$ with $`s,t\in\mathbb Z[p]`$ absorbing every even power of $v$. Thus

$$
U_{12}+U_{21}=2i\,c z,\qquad z\in\mathbb Z[p].
$$

| Parity of $n$ | $c$ | $z$ | $1/c^2$ |
|---|---|---|---|
| even | $`\sin(\pi/5)/\sqrt p`$ | $t$ | $`4p/(3-p)`$ |
| odd | $`\sin(\pi/10)/\sqrt p`$ | $s+p^2 t$ | $4p^3$ |

The odd row uses $`\sin(3\pi/10)/\sin(\pi/10)=p^2`$. We may negate $z$ when taking magnitudes. At error at most $\delta$ we therefore need

$$
(1-\delta^2)/c\le |z|\le 1/c.
$$

## 2. A height bound for the other embedding

Apply the embedding $v\mapsto v^3$ and extend it to $\sqrt p$ (choose the sign giving $1/\sqrt p\mapsto i\sqrt p$, or conjugate the matrices by a diagonal sign if needed). Write a prime for this operation. Then $p'=1-p=-1/p$, and

$$
F'=\begin{pmatrix}-p&i\sqrt p\\i\sqrt p&p\end{pmatrix}
=S Z S^{-1},\qquad Z=\operatorname{diag}(-1,1),\qquad
S=\begin{pmatrix}\cosh t&i\sinh t\\-i\sinh t&\cosh t\end{pmatrix},
$$

where $`\cosh(2t)=p`$ and $`\sinh(2t)=\sqrt p`$ for $`t>0`$. Indeed direct multiplication gives the displayed entries. Both generators in this embedding, their inverses and the scalar corrections preserve $`\operatorname{diag}(1,-1)`$. The corrected matrix has determinant one. In this embedding $U'$ thus has the form $`\left(\begin{smallmatrix}a&b\\\overline b&\overline a\end{smallmatrix}\right)`$ with $`|a|^2-|b|^2=1`$. Its operator norm is $`|a|+|b|`$, by the singular values. In particular $`2|b|\le\|U'\|`$.

In the basis $S$ the two generators become $A=S^{-1}D'S$ and $ZAZ$. The phases of the entries of $D'$ differ by $\pi/5$ up to sign modulo $2\pi$. The off-diagonal magnitude of $A$ is

$$
\cosh(t)\sinh(t)\,2\sin(\pi/10)=1/(2\sqrt p).
$$

The singular value formula also applies without the determinant normalization, by multiplying by a unit phase. Hence both generators and both inverses have norm

$$
\rho=\sqrt{1+1/(4p)}+1/(2\sqrt p).
$$

Returning to the original basis costs $`\|S\|\|S^{-1}\|=e^{2t}=p+\sqrt p`$. This proves $`\|U'\|\le (p+\sqrt p)\rho^n`$.

Apply the embedding to the **sum** of the off-diagonal entries in section 1. The transformed coefficient obeys $`|c'|^2=p(2+p)/4`$ for even length and $p^3/4$ for odd length, both larger than one. By the triangle inequality,

$$
2|c'|\,|z'|=|U'_{12}+U'_{21}|\le 2|b|\le(p+\sqrt p)\rho^n.
$$

This derivation never needs the embedding to commute with entrywise complex conjugation on the extended field.

## 3. Integer exclusion certificate

Test each parity through a length $L$. Scale by the unit $p^k$, changing the sign if needed, and write $`y=p^k|z|=i+jp`$ with integer coefficients $i,j$ (here $i$ is an index). Its conjugate is $`y'=i+j(1-p)`$. Thus

$$
l=p^k(1-\delta^2)/c\le y\le h=p^k/c,\qquad |y'|\le M=(p+\sqrt p)\rho^L/(2|c'|p^k).
$$

Since $`j=(y-y')/\sqrt5`$, enumerate the integers in $`[(l-M)/\sqrt5,(h+M)/\sqrt5]`$. For each such $j$, the integer $i$ must lie in the intersection

$$
[l-jp,h-jp]\ \cap\ [-M+j(p-1), M+j(p-1)].
$$

Every intersection misses the integers.

| Error | Parity | $L$ | $k$ | Possible $j$ |
|---|---|---:|---:|---|
| $10^{-8}$ | even | 90 | 75 | 4569441812921476 |
| $10^{-8}$ | odd | 89 | 75 | 8691594824021020 |
| $10^{-10}$ | even | 116 | 95 | 69121946001991258380 |
| $10^{-10}$ | odd | 113 | 95 | 131477754328391049062 or 131477754328391049063 |

In particular, at the tighter tolerance even lengths must be at least 118. These exclusions concern a specific target. No inference from an average covering bound is needed.

## Verification

Run both scripts with Python 3.10 or later. Only standard-library integer and rational arithmetic is used for the certificates.

~~~sh
python3 -IBS verify.py
python3 -IBS alternate.py
~~~

[verify.py](verify.py) rounds square roots outward using integer square roots at scale $10^{80}$ and inflates the tolerance by $1+10^{-6}$, more than needed for binary64 conversion of the comparator. Its per-row integer endpoints are in [verification.txt](verification.txt). [alternate.py](alternate.py) uses looser constants, different unit powers and the opposite elimination order. It first encloses $`i=(py'+y/p)/\sqrt5`$. See [alternate.txt](alternate.txt). The result holds for the mathematical projective error and for any valid upper certificate under the pinned rule. The construction checker scores submitted words and has no lower-bound mode.

The [trace](trace) records the search for the exclusion cutoffs and both exact checks. The exploratory decimal calculations play no role in the proof. We used the conventions of the benchmark and the cyclotomic representation also used in [Kliuchnikov, Bocharov and Svore](https://arxiv.org/abs/1310.4150).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and data under CC BY 4.0. Code under Apache-2.0. AI-assisted research with OpenAI Codex.
