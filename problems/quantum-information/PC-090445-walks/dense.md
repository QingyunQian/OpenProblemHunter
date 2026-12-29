# A five-term matrix with dense inverse columns

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

For every positive multiple $m$ of eight let $H$ be the dihedral group of order $8m$ with rotation $h$ of order $4m$ and reflection $f$. Use the elementary abelian group
$$
 A=V\oplus\langle t\rangle,\qquad V=\mathbb F_2[x]/(x^m-1)
$$
additively, with $t$ fixed by $H$. Put $G=A\rtimes H$ and $g=2^{m+1}8m$. Let $u\in V$ be the polynomial 1. We choose the action so that the group-algebra element
$$
            M=1+(1+[u])[h]+(1+[t])[f]                         \tag{1}
$$
has an inverse whose every column has weight at least $g/96$. The elements $h,f$ need not act faithfully on $V$. They are distinct from their images as operators on $V$, and all group addresses retain the full $H$ coordinate.

## Constructing the action

Let $a^*=a(x^{-1})$ in $V$. Use $h(a)=xa$ and $f(a)=va^*$, where $vv^*=1$. These maps satisfy $h^{4m}=1$, $f^2=1$ and $fhf=h^{-1}$. We require the coefficients $v_i$ of $v$ to satisfy
$$
        \det(v_{b+c})_{0\le b,c<j}=1,\qquad 1\le j\le m/8.     \tag{2}
$$
Take $v=1+(1+x^{m/2})s$ with $s=s^*$. Since $(1+x^{m/2})^2=0$, this gives $vv^*=1$. Start with $s=0$, so $v_0=1$. For $j=2,\ldots,m/8$, if necessary toggle the summand $x^{2j-2}+x^{-(2j-2)}$ of $s$. Among coefficients of $v$ with indices from 0 to $2j-2$ only the last changes, since $2j-2<m/4$. Its cofactor in (2) is the preceding determinant, equal to one. This proves existence by induction.

## Inverse support

Call the two nonconstant summands in (1) $P,Q$ respectively. A word containing two copies of $Q$ vanishes because the marker $t$ is fixed and the repeated factor squares to zero. Hence at most $k+1$ words of length $k$ survive. The [walk theorem](walks.md) gives $L\le\sum_{k\ge0}(k+1)2^{-k}=4$ and an inverse adder of linear size and logarithmic depth.

Apply the inverse to the identity address. Fix $1\le j\le m/8$ and put $i=m-j$. Consider $P^i Q P^j$ at projected address $h^{i-j}f$. Its directions in $V$ are
$$
       1,x,\ldots,x^{i-1},\qquad x^iv,x^{i-1}v,\ldots,x^{i-j+1}v .
$$
Indeed passing the reflection applies $f(x^c)=x^{-c}v$. In rows of degrees $i,\ldots,m-1$ the second list has matrix $(v_{b+c})_{0\le b,c<j}$. Thus all $m$ directions are independent. Together with $t$ they give the whole fiber of $2^{m+1}$ points.

Any other contributing word at this projected address must be $P^{i'} Q P^{j'}$ with $i'+j'\le m$ by dimension. Since the rotation has order $4m$, equality of the projected addresses forces $i'-j'=i-j$ as integers. Thus $i'=i-r,j'=j-r$ for an integer $r\ge1$. Such a word has support at most $2^{m+1-2r}$. Even if all these terms cancel distinct points, at most a third of the fiber is lost. The $m/8$ chosen addresses are distinct. Therefore the column has weight at least
$$
                \frac{m}{8}\cdot\frac{2}{3}\cdot 2^{m+1}=g/96 .
$$
Right translation gives the same bound for every column.

There is also a four-site input fixed by $M$ and $M^{-1}$. Take the indicator of $\langle h^{-1}u,t\rangle$ in $A$. The first translation by $h$ makes it invariant under $u$, and the translation by $f$ preserves its invariance under $t$. Both nonconstant summands annihilate it. This illustrates why checking only single columns would miss some low-weight inputs. The dihedral quotient here is a circuit example. It is not the expanding tower used for the good codes in #4694.
