# A two-block basis for the exceptional path equation and exact widths through twelve

Qingyun Qian · The Hong Kong University of Science and Technology (Guangzhou) · [profile](https://github.com/QingyunQian)

This is a second result at $z=-1$. It uses the path reduction of [Yuteng Chen, #2312](https://github.com/OpenRSI-Foundation/physics-commons/issues/2312) and the word basis of [Zhang and Cui, #2211](https://github.com/OpenRSI-Foundation/physics-commons/issues/2211). The [free Lie algebra theorem](free-lie.md) does not need the path reduction.

## 1. The path equation

Let $W_m$ be the independent binary strings on an open path of length $m$, including the one empty string for $m=0$. A function on $W_m$ is extended by zero on illegal strings. Let
$$
 L_m a(w)=\sum_{y\in W_m:\,y\cap w=\varnothing}(-1)^{|y|}a(y).
$$
Use the following maps into functions on $W_{m+2}$, with one-based inclusive slices,
$$
 S_m a(u)=[u_1=0] L_m a(u_{3:m+2}),\qquad
 U_m b(u)=[u_{m+1}=0] b(u_{1:m}).
$$
These are Chen's [two injections](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/5de614367163271bd99b555b11958981e3ada466/PC-90214/hard/end.md) specialized to $-1$. The first is injective since $L_m=Z_m J_m Z_m^t J_m$ is invertible and one can prepend $00$. The second can be read on suffix $01$.

Denote by $H_m$ the largest subspace with $S_m H_m=U_m H_m$. It exists by taking sums. On this space write $b=D_m a$ for the uniquely determined vector with $S_m a=U_m b$. The map $D_m$ is bijective.

Define two indicator vectors, each a sum of distinct coordinate vectors,
$$
 A=0000+0100+0010,\qquad B=00010+01010 .
$$
Concatenation is extended bilinearly. The blocks have zeros at both outer ends.

**Path theorem.** A basis of $H_m$ consists of all ordered concatenations of $A,B$ of total length $m$. In that basis $D_m$ acts by $(-1)^{\text{number of blocks}}$. In particular $d_m=\dim H_m$ satisfies
$$
 d_0=1,\qquad d_m=0\ (m<0),\qquad d_m=d_{m-4}+d_{m-5}\ (m\ge1).
$$

### Prefix constraints

Both $a$ and $b$ range over $H_m$. On suffix $01$ the equation forces every element to vanish on initial one, and for $m\ge2$ its value on initial zero is independent of the second bit whenever both choices are legal. At $m\ge2$, evaluating on $00w$ gives
$$
 L_m a(w)=[w_{m-1}=0]\, b(00w_{1:m-2}). \tag{1}
$$
For vectors $b$ satisfying those first two prefix conditions this is equivalent to the full equation. Indeed $u_1=1$ gives zero on both sides, and changing $u_2$ to zero at $u_1=0$ leaves both sides unchanged.

Compare (1) on $v00$ and $v01$. Their difference is, up to sign, $L_{m-2}$ applied to $a(\cdot\,01)$, so every vector vanishes on last bit one. The left side of (1) is independent of $w_1$ on legal choices because $a$ vanishes on first bit one. Taking $w$ with final $00$ shows that the third bit of $b$ after $00$ is free on legal choices when $m\ge3$.

For $m\ge5$, setting $w_2=0,w_3=1$ forces $L_m a(w)=0$. The input has third bit zero, so the two possible second bits cancel. Apply (1) to $w=001v00$ for any legal prefix $00001v$ of length $m$ to get $b(00001v)=0$. The second and third bit freedoms then force every vector to vanish when its fifth bit is one, since the fourth bit would be zero. Thus the fourth bit determines which of the two blocks starts an allowed input, and
$$
 a=A\,x+B\,y,\qquad b=A\,x'+B\,y'.
$$
Here $x,x'$ have length $m-4$ and vanish on initial one. The vectors $y,y'$ have length $m-5$. Each decomposition is unique since the blocks have different fourth bits.

### Stripping a block

For a legal $w$, the signed sum over the first four sites of the $A$ term contributes $1-[w_2=0]-[w_3=0]=-[w_2=w_3=0]$. The first five sites of the $B$ term give $-[w_2=1,w_4=0]$. There is no interaction across the join because the final block bit is zero. Hence
$$
 L_m a(w)=-[w_2=w_3=0]L_{m-4}x(w_{5:m})
          -[w_2=1,w_4=0]L_{m-5}y(w_{6:m}).
$$
For $w_2=0$ take the free word $u=w_{3:m}$ in (1). For $w_2=1$, legality forces $w_1=w_3=0$ and the free word is $u=w_{4:m}$. Substitution gives exactly
$$
 S_{m-4}x=-U_{m-4}x',\qquad S_{m-5}y=-U_{m-5}y'.
$$
The coordinate images of $H_m$ under extraction of $x$ and $y$ are the same as those under extraction of $x'$ and $y'$, respectively, by bijectivity of $D_m$. The two smaller image spaces therefore have equal $S$ and $U$ images and lie in the corresponding $H$ spaces. Conversely any such $x,y$ from the smaller $H$ spaces can be concatenated and satisfy the displayed identities with $x'=-D_{m-4}x$, $y'=-D_{m-5}y$. The right sides give a vector with the required first two prefix conditions. The displayed transform and (1) prove the converse.

At $m=0$ the two maps agree. At $m=1$ evaluate on $010$ to eliminate the remaining initial-zero entry. At $m=2,3$ the terminal zero constraint and the second and third bit freedoms force zero. At $m=4$ those same constraints leave only the span of $A$, and (1) gives $D_4 A=-A$. This proves the theorem, including the empty concatenation.

## 2. Consequence for charges

Write $\mathcal C_r$ for eventual translation-summed charges of width at most $r$, modulo scalars. For $r\ge9$ and $m=r-5$,
$$
 \dim(\mathcal C_r/\mathcal C_{r-1})\le 2d_m^2. \tag{2}
$$
We give the precise inputs from the earlier reduction to specify where the exceptional specialization is used.

* Use the two matrices extracted from the families $UD\,w\,UD$ and $DU\,w\,DU$ with $|w|=m+1$. For the first, $q$, take interior matrix row $a0$ and column $0b$ with $a,b\in W_m$. Reversing the chain gives the other matrix with reversed indices. The passage from words to these entries is invertible by the containment basis. The two matrices detect the top layer by Chen's [boundary recursion](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/5de614367163271bd99b555b11958981e3ada466/PC-90214/hard2/boundary.md), [interior argument](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/5de614367163271bd99b555b11958981e3ada466/PC-90214/hard/bridge.md) and [closing lemma](https://github.com/Yuteng-Chen/openrsi-physics-solutions/blob/5de614367163271bd99b555b11958981e3ada466/PC-90214/hard2/close.md).
* In detail, decompose into the two eigenspaces of $Q^\sharp=JQ^t J$. This involution preserves charges and width. The transformed width bound and mixed endpoint recursion use only the replacement identities and nonzero activity. If the two families vanish, the interior comparison forces the mixed families of the transformed operator to vanish too. The closing lemma removes all the other top coefficients. Applying the decomposition is valid when the original two matrices vanish because transposition interchanges their families.
* For each sector, Chen's equal-image argument gives $S_m\operatorname{col}q=U_m\operatorname{col}q$. In its notation $J_R(z)=U_m$ at $z=-1$, and $Z_{m+2}J_L(1)J_m Z_m^t R_m=-S_m$ with $R_m=J_m$. These formulas follow before any division by $1+z$. Equivalently see the two insertion identities (12)–(13) in [Borisov's proof](https://github.com/unnir/pc-90214-hard-squares/blob/87783db3ce3fdd18e5297d2c499d9ce153bc059b/proof.tex) with $\alpha=1$. Only the transport identities are used. Consequently the columns lie in $H_m$ for both sectors and for their sum.
* Reflection followed by $\sharp$ sends the first family to itself, with interior matrix $R J_m q^t J_m R$, where $R$ reverses path strings. This follows by interchanging row and column and reversing the $m+1$ internal sites. The four exterior flips have even parity. Thus the transpose has columns in the fixed space $J_m R H_m$. The first matrix has at most $d_m^2$ free parameters. The reflected orientation has the same bound, proving (2).

No lifting claim for arbitrary path data is required. The [finite classification by Zhang and Cui](https://github.com/DelicateNorman/pc-open-questions-20261216/blob/a273f64d40f29fd4430cf1324846f724d16511a8/square/finite.md) gives dimension two from width five through eight and zero below five. The next four path dimensions, at $m=4,5,6,7$, are $1,1,0,0$. This bounds the new dimensions at widths $9,10,11,12$ by $2,2,0,0$.

The [exact checks](verify.py) certify two charges of width nine and two of width ten. At each width their full $U$ to $D$ symbols are nonzero and proportional, while their opposite symbols have the opposite proportionality sign. Thus the pair is independent modulo shorter widths. The upper bounds are attained and the cumulative dimensions are
$$
 \boxed{\dim \mathcal C_r=0\ (1\le r\le4),\quad
 2\ (5\le r\le8),\quad 4\ (r=9),\quad 6\ (10\le r\le12).}
$$
The upper bound (2) continues to hold at larger widths. Determination of the full charge algebra there remains open.
