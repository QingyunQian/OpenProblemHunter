# A readout bound on the closed Linden–Winter face

For finite-dimensional states put
\[
 g=I(AB:C)-I(C:D),\quad
 t=I(A:B|C),\quad r=I(A:B|D),\quad
 s=I(A:C|B)+I(B:C|A).
\]
Let $d_A$ be the regularized loss of correlation with $C$ when measuring $A$ alone,
\[
 d_A=\inf_{m\ge1}\left[I(A:C)-\frac1m\sup_{A^m\to X} I(X:C^m)\right],
\]
on i.i.d. copies with finite classical outcome $X$. Define $d_B$ likewise. For every integer $k\ge1$,
\[
 \boxed{\quad g\le r+(k+1)(s+d_A+d_B)+t/k .\quad} \tag{1}
\]
Consequently the closed-face assertion holds if the two losses are negligible on the scaling of the question. This includes sequences classical on $A,B$ with **arbitrary quantum** conditional states on $CD$. No trace-norm closeness to an exact Markov state, fixed dimension, or vanishing absolute CMI is required.

### First prove (1) for classical A and B

Extend the state by $k$ auxiliary systems $F_1,\ldots,F_k$. In each classical block $a,b$ keep the original joint state on $CD$ and append $k$ independent copies of its **marginal** on $C$. This is an extension defined from the density operator, with no cloning channel presumed. Write $F=F_1\cdots F_k$. Then
\[
 I(C:D)\ge I(C:F)-I(C:F|D),\qquad
 I(C:F|D)\le I(ABC:F|D)= I(AB:F|D)
\]
by the chain rule and conditional independence given $AB$. Bound the latter term by
\[
 I(AB:F|D)=r-I(A:B|DF)+I(A:F|BD)+I(B:F|AD)
 \le r+ k s .
\]
Indeed $I(A:F|BD)\le I(AD:F|B)=I(A:F|B)$ by the extension, and $S(F|B)\le\sum_j S(F_j|B)$ by strong subadditivity while $S(F|AB)$ adds exactly. Exchange $A,B$ for the other term.

It remains to control $I(AB:C)-I(C:F)=I(AB:C|F)$. In the marginal without $D$ the $k+1$ systems $C,F_1,\dots,F_k$ are exchangeable and product conditioned on $AB$. The successive increments of information about $AB$ are nonincreasing. Indeed the conditional entropy given previous copies decreases by strong subadditivity and the further-conditioned entropy given $AB$ stays fixed. The final increment is at most the average of increments two through $k+1$. But
\[
 I(AB:CF)\le I(A:B)+(k+1)s,\qquad
 I(AB:C)=I(A:B)+s-t .
\]
The first bound repeats the preceding calculation with $D$ trivial. Subtraction gives $I(AB:C|F)\le s+t/k$, proving the result.

### General states

First measure $A,B$ locally into $X,Y$. Put $\ell_A=I(A:C)-I(X:C)$, similarly for $\ell_B$, and $\ell=I(AB:C)-I(XY:C)$. The losses are nonnegative, $g'=g-\ell$, $s'=s+\ell_A+\ell_B-2\ell$, and $r',t'$ can only decrease by local data processing. Substitution into the classical-register bound actually gives
\[
 g\le r+(k+1)(s+\ell_A+\ell_B)+t/k-(2k+1)\ell .
\]
Drop the last term. Apply this to $m$ copies, dividing through by $m$. The two measurements can independently approach both infima on a common multiple of their block sizes by repeating each block measurement. This proves (1).

### Consequences for a putative counterexample

Set $u=s+d_A+d_B$. Choosing $k=\max(1,\lceil\sqrt{t/u}\rceil)$ for $u>0$ yields $g\le r+2u+2\sqrt{tu}$, with the same bound by a limit if $u=0$. Under positive rescaling all terms have degree one. If limiting rescaled $g=G>0$, $t=T$ and the three defects vanish relatively, the liminf of the rescaled **sum of regularized losses** must be at least
\[
 \left((\sqrt{T+2G}-\sqrt T)/2\right)^2 .
\]
This is also a criterion in terms of entanglement cost. For a purification of $AC$ with complement $R$, $d_A=S(C)-S(AC)+S(A)-S(C)+E_C(C:R)=E_C(C:R)-S(C|A)$, with $E_C$ the regularized entanglement of formation. Indeed rank-one readout of the purifier $A$ generates precisely the pure ensembles of $CR$ by the purification ensemble theorem. Refining a readout cannot decrease its information. Minimizing average conditional entropy and regularizing gives the formula (Koashi–Winter). The other loss uses the corresponding complement of $BC$.

This restriction involves data beyond the four-party entropy vector. It does not prove the remaining regularized losses small on the whole face.
