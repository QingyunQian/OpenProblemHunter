# A linear Boolean degree lower bound for the two-dimensional hidden linear function

Qingyun Qian and Huai-Ming Yu

## The obstruction

Write $D$ for the maximum degree over the output coordinates in multilinear algebraic normal form over $\mathbb F_2$. A two-input gate has degree at most two in its arguments, so a depth-$h$ circuit has $D\le 2^h$. Input restrictions to constants or other input bits never increase degree.

On the cycle of length eight number the sites 0 through 7. Edge $j$ joins $j$ to $j+1$ modulo eight. Fix diagonal ones exactly at sites 0,1,2. Write masks as decimal integers with bit 0 least significant. The following pairs are edge mask $a$ and kernel mask $x$.

~~~
3 32     6 64     8 64     8 128   17 3     20 128
31 43    34 6     39 11    41 3    48 80    62 86
64 8     64 16    78 22    82 6    100 160  120 168
129 16   132 32   143 150  147 134 152 40   160 8
199 75   201 67   227 166  241 83  255 253
~~~

Each pair satisfies $A(a)x=0$ in the binary field. All right sides $q_a(x)/2$ are zero modulo two except the last. For each subset $S$ of at most two edges, the XOR of the listed $x$ over rows with $S\subseteq a$ is zero. These are just 37 vector tests, explicitly replayed in [verify.py](verify.py). Thus summing all 29 equations $x\cdot z(a)=q_a(x)/2$ cancels every coordinate monomial of degree at most two, yet gives one on the right. Every solution on this cycle requires degree at least three.

## Odd paths and product fibers

Replace each edge independently by a path of $2L-1$ edges. Its vertices have indices $0,\ldots,2L-1$ in path order. From left to right the edge bits alternate $t_1,1,t_2,1,\ldots,1,t_L$. Internal diagonals are zero. Set the corresponding coarse bit $a=\prod_i t_i$ separately on each path.

Given any coarse kernel vector with endpoint values $u,v$, place on the path
$$
x_{2j}=u\prod_{i=1}^j t_i,\qquad
x_{2j+1}=v\prod_{i=j+2}^L t_i,\qquad 0\le j<L.
$$
At each internal vertex the two neighbor contributions agree. At each endpoint the contribution from the path equals $a$ times the opposite endpoint bit. Thus this is a kernel lift. The edge bit times the two incident vector bits equals $auv$ on every edge. Since the path length is odd, its total quadratic contribution modulo four is $2auv$, as required. Diagonal terms are unchanged.

Let $z(t)$ be any valid fine output, with all coordinates of degree at most $D$. In its dot product with the lifted kernel vector collect the coefficients of the eight coarse vertex bits. The resulting vector $w(t)$ has degree at most $D+L-1$. For each fixed coarse edge mask, **every** fine assignment in its product fiber gives a valid coarse vector $w(t)$.

Take the XOR of $w(t)$ over that fiber to obtain a function of the eight coarse bits. The fiber size is odd since each block has either one or $2^L-1$ choices. All affine equations with the same right side therefore still hold. For a multilinear monomial, the XOR factors across blocks. In a block where it uses $j<L$ variables its sums over the one and zero fibers are respectively $1$ and $2^{L-j}-1$, both one modulo two. If it uses all $L$ variables the result is the coarse bit itself. Hence the resulting degree is at most $\lfloor(D+L-1)/L\rfloor$. By the obstruction it is at least three, giving $D\ge 2L+1$.

## Embedding and depth

For $R,C\ge2$ put $M=2\lfloor R/2\rfloor C$. The grid contains a cycle of every even length from 4 to $M$. Start with the perimeter of two rows and two columns, extending one end by a column at a time. Once two complete rows have been used, replace a bottom horizontal edge by a two-vertex detour into the next row. Extend that detour into the next row again, with four new vertices relative to the original edge. The two new rows can then be filled one column at a time by extending the vertical edge at their right end. Repeat for each pair of rows. Each stage adds two vertices and leaves a bottom edge available at the left for the next pair.

Choose $L=\lfloor(M+8)/16\rfloor$ for $M\ge8$. The stretched cycle has $16L-8\le M$ vertices. Freeze unused edges and diagonals at zero and extend kernel witnesses by zeros off the cycle. Any grid solution would restrict to a cycle solution. Consequently depth is at least $\lceil\log_2(2L+1)\rceil$. The transposed rectangle also works. For square grids the lower bound is $2\log_2 N-3-o(1)$. This gives a linear lower bound on degree in the number of grid vertices. It does not show that one output must depend on all input bits.

## Sources

- [PC-90490](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90490)
- [Proposal #3693](https://github.com/OpenRSI-Foundation/physics-commons/issues/3693)
- [Bravyi, Gosset and König, Quantum advantage with shallow circuits](https://arxiv.org/abs/1704.00690)
- [QArena HLF depth lower-bound track, finite benchmarks](https://qarena.ai/b/hlfdepthlb)
