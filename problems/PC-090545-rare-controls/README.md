# PC-90545 · A strict one-helper lower bound for increment

In the [destructive-readout model of #3819](https://github.com/OpenRSI-Foundation/physics-commons/issues/3819), for every $n\ge4$,

$$T(n,1)\ \ge\ \frac{33}{32}n-4.$$

Hence even $\liminf_n \max_c T(n,c)/n\ge33/32$. This improves the degree-only coefficient 1. The sharp coefficient remains open. The [Luo–Li linear construction](https://arxiv.org/abs/2612.03014) provides context for the upper side.

The argument counts independent products on inputs on which the long carries vanish. Nearly optimal use of products would then force most gates to have a rare affine combination of their controls. One helper permits only one such function at a time, and a run with one common factor makes little progress in degree.

## 1. The restricted function space

Fix a nonzero complete branch implementing increment, with $t$ CCX gates. On a computational input every surviving wire string is a basis state up to a scalar at all stages. A destructive X measurement contributes only a scalar and removes the bit. Reset introduces a zero. The phase corrections have no effect on the strings. At every stage these strings separate **all** inputs: a collision with the same fixed prefix of outcomes would make the two final rays equal, contrary to the branch promise. Pad unused slots with zeros to width $n+1$.

Work over the binary field, counting dimensions of Boolean functions **modulo constants**. We still choose actual functions when taking products. Each CCX adds the product of its controls to one target. All available functions are affine combinations of inputs and earlier products. Index inputs from the low bit. The span of all input bits and products includes every carry $x_0\cdots x_{i-1}$ for $2\le i<n$, by subtracting $x_i$ from output bit $i$.

Use the uniform distribution on $D=\{x:x_0x_1x_2=0\}$ of size $(7/8)2^n$. Let $V$ be the restriction of this span to $D$ modulo constants, of dimension $m$. At least $n-3$ independent monomials vanish, so $m\le t+3$. The input bits remain independent since $D$ has density above one half. Evaluation of any basis of $V$ on $D$ is injective. Define the entropy deficit in bits

$$\eta=m-\log_2|D|\le t-n+3+\log_2(8/7)<t-n+13/4.$$

Any $k$ independent functions in $V$ have joint entropy at least $k-\eta$, by extending to a basis and bounding the remaining entropy by $m-k$. Equivalently, after choosing representatives, the allowed evaluations occupy a fraction $2^{-\eta}$ of the full binary $m$-cube.

Call a function rare when it is nonconstant on the full input domain and has probability at most $1/5$ of being one on $D$. Affine combinations allow complementation. Classify a CCX as follows.

* If the two controls are dependent modulo constants on the full domain, its effect is affine there. Count it as an ordinary step but omit it from the product encoding below.
* Otherwise, if their affine span with the constant contains a rare $f$, call this a rare step. Complete $f$ to invertible affine coordinates $(f,g)$ on the two controls. Their original product equals $fg$ plus an affine function of the controls, by the determinant-one identity over the binary field.
* All remaining steps are ordinary products. Every nonconstant combination of their controls has probability in $[1/5,4/5]$ on $D$ and their controls are independent in $V$.

Let $R$ count rare steps. In the product encoding use $fg$ instead of the original product at a rare step. This triangular replacement preserves the cumulative affine span both before and after restriction.

## 2. Ordinary controls cost entropy

Choose a maximal collection of $j$ ordinary products for which all $2j$ controls are jointly independent in $V$. Denote their span by $W$. On the full evaluation cube all control functions and output products are affine forms. On the allowed subset they satisfy $j$ equations $a_i b_i=h_i$, with the $a_i,b_i$ independent coordinates and $h_i$ arbitrary affine forms.

The fraction satisfying all equations on the cube is at most $(3/4)^j$. Expand the indicators $(1+(-1)^{a_i b_i+h_i})/2$. A term using $l$ equations has bias at most $2^{-l}$ since each disjoint coordinate pair contributes a factor of magnitude $1/2$ even with linear terms, and other coordinates give magnitude at most one. Consequently $2j\le 2\eta/\log_2(4/3)<5\eta$ for positive deficit. All dimension bounds also hold non-strictly at zero.

Every remaining ordinary pair has an affine reparametrization $(f,g)$ with $f$ in $W$ modulo constants by maximality. The product $fg$ is some affine form $h$ on the evaluation cube restricted to allowed points. Select a maximal list with their $g$'s independent modulo $W$, of size $l$.

Condition on a possible evaluation $w$ of $W$. On complementary coordinates the $l$ equations become affine linear with coefficient rows $h_i'+f_i(w)g_i'$, primes denoting the complementary linear parts. Let their rank be $r(w)$. By the chain rule, $\mathbb E r(w)\le\eta$: conditional entropy is at most $m-\dim W-r(w)$, and the conditioning entropy at most $\dim W$. For two independent samples $w,w'$ from the actual distribution, adding the corresponding rows shows

$$r(w)+r(w')\ge\#\{i:f_i(w)\ne f_i(w')\}.$$

Each index differs with probability at least $8/25$, so $l\le25\eta/4$. Thus all ordinary product controls span a space of dimension at most $(5+25/4)\eta$.

## 3. How many input directions enter the computation?

Enlarge this last space by all ordinary products. These add $d$ basis elements determined on $D$ by the ordinary controls. Then include the rare factors $f$ and the replaced products $fg$ of every rare step, adding $s$ basis elements. All the latter functions have one-probability at most $1/5$ on $D$. Denote the final space by $J$. Comparing joint entropy with the dimension-minus-deficit bound gives

$$d+(1-H_2(1/5))s\le\eta.$$

Since $H_2(1/5)=\log_2 5-8/5<11/15$, we have $d+s\le15\eta/4$, so $\dim J\le15\eta$.

Here is why this dimension estimate on $D$ constrains degree on the **full** domain. Choose any linear projection from $V$ onto its subspace of input linear forms fixing that subspace. Include also the $R$ unrestricted second controls $g$ in $J$, and let $A$ be the projected space, of dimension at most $15\eta+R$. Each encoded control on the full domain equals an input affine form plus earlier encoded products. Restrict this equality and project. Its input linear part belongs to $A$ since both the control and every earlier product project there. Thus by induction every encoded product on the full domain depends only on the input parities in $A$. The affine terms omitted at dependent steps require no extra products. The high output bit is an arbitrary affine form plus a combination of encoded products. Its degree $n-1>1$ requires

$$n-1\le15\eta+R,$$

because any function of $k$ linear forms has degree at most $k$.

## 4. A run has only one degree increase

At any stage at most one distinct rare function lies in the affine span of the live wires. Two distinct ones cannot be complements, so their representing affine forms would be independent modulo constants. Their simultaneous zero set on $n+1$ bits has size $2^{n-1}$. But at least $(7/8)(1-2/5)2^n>2^{n-1}$ input strings give both zeros, violating injectivity.

At a rare gate its rare control combination survives unchanged because both control wires survive. Until the next CCX all live bits are affine in the post-gate bits, even through destructive measurement and reset. If the next gate is rare, its rare function therefore already exists just after the preceding gate and must be the same. Thus every consecutive run of rare steps shares one $f$.

As functions of the bits entering a run, each output has the form $a+fb$ with $a,b$ affine. This follows inductively from the reparametrization above, closure under affine updates and $f^2=f$. All equalities need hold only on reachable states. Substituting these outputs into a polynomial of degree $k$ increases degree by at most one, since all factors of $f$ collapse to a single affine form. One ordinary CCX also increases degree by at most one under backward substitution.

There are at most $t-R+1$ rare runs. Starting from the high output bit, the backward substitution bound yields $n-1\le1+2(t-R)+1$. Combining the two counts gives

$$n-1\le15(t-n+13/4)+t-(n-3)/2,$$

which implies the stated bound. This applies to each nonzero branch separately.

## Checks

Run `python3 -I -B verify.py` and `python3 -I -B audit.py`. The first checks the rational constants, all affine right sides for a two-pair Fourier test, the two-sample rank comparison in a small cube and all run patterns through length 15. The second independently checks carry polynomials through 12 bits and closure of the common-factor form by truth tables. Both passed on two hosts. These finite checks supplement the argument above.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text and original data under CC BY 4.0. Code under Apache-2.0. Third-party materials retain their original terms.
