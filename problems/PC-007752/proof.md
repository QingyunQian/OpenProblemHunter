# Two boundary failures with a reflection-positive interaction

Under reflection positivity in the plane parallel to the tested edge, neither LTO2 nor LTO4 follows from bulk local indistinguishability. The LTO4 example has no uniform extension buffer, however large one chooses the global constant. I use interaction reflection positivity as in [Definition 4.1](https://arxiv.org/abs/2510.20662) for that reflection. I do not assume positivity in a second perpendicular cut or a boundary extension axiom. The boundary definitions are those of [PC-7752](https://openrsi.foundation/openrsi-physics/#commons/p/PC-7752), compare [section 2 and section 4.4 here](https://arxiv.org/abs/2605.10693). I leave LTO3 open.

## A reflection-positive realization of a free edge Hamiltonian

Each lattice site has two registers called up and down, each with a reference letter 0. Put $N=1-|0\rangle\langle0|$. On each vertical bond from a lower to an upper site take the single positive interaction
$$
N_{\rm lower,up}+N_{\rm upper,down}.
$$
This is a bond term in the specified interaction: it is included only when the entire bond is present. If a term with genuine two-site support is preferred, use instead
$$
N_{\rm lower,up}+N_{\rm upper,down}-N_{\rm lower,up}N_{\rm upper,down}.
$$
Use this latter projection henceforth. On every horizontal row apply the same real, translation-invariant, finite-range, positive frustration-free word interactions to each register chain separately, with the all-zero word a ground vector.

Reflect in any horizontal line between rows, swap up and down and complex conjugate. The side interactions are interchanged. The only crossing terms are the displayed projections, precisely of the form $K+\Theta K-\Theta(O)O$ with $K=O=N$ on the facing register. This gives the reflection-positive interaction property, including for the cuts used to expose the boundary. Equivalently the Gibbs reflection form is positive by product expansion of the crossing exponential and paired half-Hamiltonians, then by the zero-temperature limit on symmetric finite volumes. The bulk state is itself a reflection-positive product.

In a rectangle of height at least two every register is frozen to zero except the top up and bottom down chains. The ground space is exactly their two independent word kernels tensored with frozen registers. This follows by imposing the vertical projections first and using the all-zero ground property on each frozen row. The model is frustration free and any observable buffered one row from both edges compresses to a scalar on the ground space. The required two-dimensional bulk condition follows for any larger buffer. There is no translation breaking in the interaction.

## LTO2 fails even for commuting projections

Use horizontal bits with the sole constraint forbidding adjacent 11. Let $X$ share its full top interval $I$ with a much larger $Y$, buffered on all other sides. Let $a$ flip the top up bit at the left endpoint of $I$. Compare the all-zero ground word and the word with just a 1 immediately to the left of $I$. They agree throughout $X$. The compression $p_Y a p_Y$ sends the former vector to a unit vector and annihilates the latter. No $x p_Y$ with $x$ supported on $X$ can do that: on these two product ground inputs its output norms are equal. This disproves exhaustion even before the commutator requirements on $x$ are imposed.

## LTO4 fails with arbitrarily large buffers

Here the horizontal terms need not commute. Use letters $0,x,y,M,a,b,A,B,R$. Impose nearest-neighbor diagonal prohibitions with the following complete successor list:
$$
\begin{array}{c|c}
0&0\\
x,y&x,y,M\\
M&a,b,A,B\\
a,b&a,b,A,B,R\\
A&A,R\\
B&B,R\\
R&0
\end{array}
$$
Also forbid $xMB$ and $yMA$. Add rank-one projectors onto the differences of each of the following pairs of local words (normalize by $\sqrt2$):
$$
xy\leftrightarrow yx,\quad ab\leftrightarrow ba,\quad xMa\leftrightarrow yMb,
$$
and, for $c\in\{M,a,b\}$,
$$
caR\leftrightarrow cAR,\quad cbR\leftrightarrow cBR,\quad
caA\leftrightarrow cAA,\quad cbB\leftrightarrow cBB .
$$
All interactions have range at most three sites. The guard $c$ prevents splitting a tagged suffix. Each local difference enforces equality of amplitudes in every fixed exterior context, including when one word is forbidden. All rules preserve the positions of the markers $M,R$.

Consider a row sector with $p$ sites to the left of $M$, $k\ge1$ sites between $M$ and $R$, then arbitrary zero padding. The successor rules force a left word over $x,y$ and a right word over $a,b$ possibly ending in a homogeneous tagged suffix. The suffix can always be untagged one site at a time. Count $A$ as $a$ and $B$ as $b$. Write $i$ for the number of $x$ letters and $j$ for the number of $a$ letters. The invariant is $d=i-j$.

Before imposing the two three-letter prohibitions, the equality components are exactly the sets of fixed $d$. Indeed both untagged words can be freely permuted. Whenever $i,j>0$ bring $x,a$ to the marker and reduce both counts by one. The inverse increases both when $i<p,j<k$. This connects each integer diagonal of the count rectangle. All these moves respect the successor rules in this sector, as do the guarded tags.

If $d>0$ one can reach $j=0,i>0$, tag the entire right side $B$, and put an $x$ by the marker. The component vanishes. If $d<p-k$ one reaches $j=k,i<p$ and can similarly form $yMA$. Conversely those two violations require the respective strict inequalities, since the tagged suffix starting at the marker fills the whole right word. Hence exactly $p-k\le d\le0$ survive and the marked dimension is
$$
\max(0,k-p+1).
$$
Each survivor gives the uniform vector on its equality component. The [enumerator](verify.py) independently checks this by connectivity through $k=5$.

Choose $I$ from $M$ through $R$ inclusive, length $k+2$, and $X$ of this width and arbitrarily large height. The top up marker test $E$ at the two endpoints commutes with every ground projection, since it commutes with all local terms. Set $x=p_X E p_X$. For every allowed larger rectangle $Z$ with this interface, $p_Xp_Z=p_Z=p_Zp_X$ and $[E,p_Z]=0$. Thus $x$ satisfies the defining boundary commutators and $x p_Z=E p_Z$.

Take $Y_1$ with $k$ extra columns at left, at least $k$ at right and at least $k$ extra rows below, and obtain $Y_2$ by adding just one further left column. At $Y_1$ the test acts nontrivially by the dimension formula at $p=k$. At $Y_2$ it vanishes by the formula at $p=k+1$. Other rows can be taken all zero. Both have precisely the same interface with $X$. Since $k$ is arbitrary this contradicts injectivity for any proposed constant buffer. It is a statement about a genuine boundary element, not merely a loss of a particular chosen basis state.

These examples can also be stacked by tensor product. They concern the implications of bulk indistinguishability with a specified reflection, not stronger assumptions such as commuting projections for the LTO4 example, positivity in every lattice orientation, or extendability of boundary words.
