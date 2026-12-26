# Doubling the last obstruction of a chiral decoration

## Claim and conventions

In the invertible decoration construction of [the question's source](https://arxiv.org/abs/2512.25069), let $x$ be any decoration specified through the complex-fermion layer, so the two lower obstructions have been canceled. Write $n=t n_1$, $s=s_1$, $w=\omega_2$, $a=n\bmod 2$, and use additive notation $\mathbb R/\mathbb Z$ for phases, with the sign action specified by $s$. Then
$$ 8[O_5(x)]=0\quad\text{in } H^5(G_b,(\mathbb R/\mathbb Z)_s). \tag{1} $$
Consequently sixteenth roots suffice and **sixteen is not sharp for classes**. I do not assert optimality of eight or a microscopic phase denominator. The argument applies regardless of the choice of the two lower trivializations.

The proof compares **stacks** with the same lower data. Plugging multiples of an integer into an unknown formula for $O_5$ would not justify this comparison.

## 1. The comparison rule

Here are the precise structural facts about invertible decorations used below. They concern partially defined decorations, before asking for a solution of the final phase equation. A level-one choice carries the signed integer layer. At the next two levels the choices of trivialization differ, with the preceding data identified, by Kitaev chains and by complex fermions respectively. The relative coefficient groups at those levels are both $\mathbb Z/2$. The next freedom on four-simplices is a phase. These are the layers of the obstruction equations (3)–(8) in the source. Write $x_{\le j}$ for forgetting the choices above level $j$.

We spell out the rule to avoid assuming an additive coordinate formula for any cochain.

1. If two choices agree through level $j-1$, identify that common skeleton first. The relative filling on each $j$-simplex is obtained by gluing a filling to the reverse of the other along its boundary. It is an invertible decoration with trivialized boundary, hence a coefficient at level $j$. Changing the identification one level lower adds a coboundary. If the two fillings pass the next compatibility condition, the relative coefficients are a cocycle, by cancellation on common faces. In a stack of two copies of the comparison, use the **stacked boundary identification**. On each simplex the relative class then doubles. This follows by gluing each copy to its own reverse in parallel. Thus for $j=2,3$ the doubles can be identified through level $j$. Null identifications here are choices, which need not agree at the next level. At $j=1$ equal signed cohomology classes suffice to start, by a vertex change of trivialization.
2. The obstruction to extending a fixed partial choice stacks by addition in the obstruction group. Indeed take product fillings on all already filled faces. Their boundary on the next simplex is the stack of the two boundaries. For the parity obstruction the parity of the tensor product is the sum modulo two. For the final obstruction the two composites are made of parity-preserving moves, since the fermion parity constraint has already been solved. The graded interchange sign between two even maps is $+1$. In tensor order by copy, the product around the super-coherence relation therefore gives the product of the two scalars. A change to a simplex ordering conjugates internal maps by the graded ordering isomorphisms, which cancel in the composition. Changing the chosen four-face identifications rephases them by a four-cochain, hence changes this answer by its twisted coboundary. Antiunitary transport conjugates both factors. This proves additivity for the **class** and invariance under identification through level three. In particular it works even if neither stack admits a final trivialization.
3. Restriction of group labels, including a change to an equivalent representative of the fermion-parity extension by relabeling lifts, respects the comparison. These operations pull back the simplex labels and intertwine the boundary compositions.

Equivalently these are the elementary relative-filling and connecting-map rules for the Postnikov stages of invertible phases under stacking (for context see [Gaiotto and Johnson-Freyd](https://arxiv.org/abs/1712.07950)). The argument uses the given invertible layers and their obstructions. It needs neither classification of all microscopic Hamiltonians by a spectrum nor a splitting of the filtered group. In particular two choices of level two need not coincide after just *one* copy, and there can be a residual change at level three after level two has been identified.

## 2. A universal comparison stack

Let
$$ B=D\times K,\quad D=B(\mathbb Z\rtimes_{-1} C_2),\quad K=K(\mathbb Z/2,2). $$
Write $s$ also for the reflection character, $N$ for the signed integer cocycle $(m,e)\mapsto m$, $A=N\bmod2$, and $W$ for the tautological class on $K$. A map $f:BG_b\to B$ classifies our data by the homomorphism $g\mapsto(n(g),s(g))$ and the class $w$. For the moment use universal obstruction data on $B$. Section 4 gives the argument entirely on discrete groups if one only defines the moves there.

Start with $2N$. Its mod-two reduction vanishes, so the first obstruction $(w+s a)a$ of Eq. (8) vanishes. Choose a level-two lift $y$ of $2N$. Its next obstruction has coefficients $\mathbb Z/2$, so the stack $2y$ has zero obstruction by the parity rule. Choose *any* level-three lift $L$ of $2y$. Put $c=[O_5(L)]$. We do not need to know this class.

On the original data, $2x_{\le 2}$ and $f^*y$ have the same level one. Doubling the relative level-two filling identifies $4x_{\le 2}$ with $f^*(2y)$. Thus $4x$ and $f^*L$ can differ at level three. Doubling this last comparison identifies $8x$ with $2 f^*L$ through level three. Hence
$$ 8[O_5(x)] = f^*(2c). \tag{2} $$
In particular no natural choice of a trivialization of the first obstruction for the original $n$ is required. The residual factor of two in (2) matters.

## 3. The only possible double vanishes on admissible data

With $j:\mathbb F_2\to(\mathbb R/\mathbb Z)_s$ sending one to a half, we claim
$$ 2 H^5(B,(\mathbb R/\mathbb Z)_s)\ \subseteq\
 \{0,\ j_*(A W^2)\}. \tag{3} $$

Here is a low-degree computation. For $K$ the integral homology in degrees one through five is $0,\mathbb Z/2,0,C,\mathbb Z/2$, with $C$ cyclic of order at most four. Moreover $W^2$ detects the mod-two reduction of a generator of $C$. For details, the positive groups are finite 2-groups by finite type and the path-loop fibration with fiber $BC_2$ over fields of odd characteristic and over the rationals. By [Serre's calculation](https://yinfenglu.com/files/Thesis.pdf) the mod-two cohomology in the indicated range has bases
$$ -, \ W,\ V=Sq^1W,\ W^2,\ (WV,Sq^2V), $$
and $V^2\ne0$. Universal coefficients give the stated cyclicities and $H_3=0$. The degree-five group has order two because $Sq^1(WV)=V^2$ is nonzero. Indeed the integral Bockstein lands in $H^6(K,\mathbb Z)=\mathrm{Ext}(H_5(K),\mathbb Z)$, and an order-two element of a larger cyclic 2-group reduces to zero. For degree four the doubling map of $K$ is null. The diagonal of a degree-four class has, besides the two end terms, only a tensor in $H_2\otimes H_2$ by integral Künneth. Applying addition shows that twice the class has order at most two. This also proves the required exponent without a choice of normalization for a Pontryagin square.

For $D\simeq BC_2\vee BC_2$, use the sign system on both summands. In positive degrees each summand has differential $-2$ in odd degrees and zero in even degrees. Sharing the zero-cell gives $H_1(D,\mathbb Z_s)=\mathbb Z$, $H_0=\mathbb Z/2$, and vanishing odd groups above one. The difference of reflection edges generates $H_1$, and $A$ takes value one on it (use reflections $(1,1),(0,1)$).

Apply the split, noncanonically, integral Künneth sequence to the free chains with the sign system on the first factor. In total degree five the only tensor summand possibly of exponent above two is $H_1(D,\mathbb Z_s)\otimes C$. All Tor summands have exponent two or vanish. Since the circle is divisible, the cohomology in (3) is the character group of this twisted homology, by dualizing its free chains. Thus its doubles form a group of size at most two. To identify the possible nonzero double one must also rule out a component on the Tor summands. One way is to lift $j_*(A W^2)$ itself to a half. Lift $W^2$ to a class $P$ with $\mathbb Z/4$ coefficients. This is possible because the obstruction is $Sq^1(W^2)=0$. Then $N P$ followed by $1\mapsto1/4$ is a twisted circle class whose double is $j_*(A W^2)$. The latter pairs nontrivially with the product of the difference of edges and a degree-four generator. This proves (3), including the character identification.

For the pullback, the lower obstruction equation gives $aw=sa^2$ in mod-two cohomology. Thus
$$ a w^2=s a^2 w=s^2 a^3 . $$
The expression on the right comes from $D$ alone. After applying $j$ it vanishes because $H_5(D,\mathbb Z_s)=0$ and the circle is divisible. Consequently $f^*(2c)=0$. This uses the antiunitary term in the first obstruction and does not treat the orientation character as trivial.

## 4. Ensuring that the comparison only requires discrete symmetry groups

There is a small domain issue with using $K$ in Section 2. It can be removed without any extension of the physical obstruction rule beyond discrete groups. Replace $f$ by a simplicial pair $X\subset Y$ modeling its mapping cylinder, $X\simeq BG_b$, $Y\simeq B$. For example take simplicial models and a simplicial mapping cylinder with subdivisions, or triangulate the CW pair up to homotopy. Apply [Leary's metric Kan–Thurston theorem](https://arxiv.org/abs/1009.1540) to the inclusion. This gives aspherical spaces $T_X\subset T_Y$ over the pair, with local homology isomorphisms to $X,Y$. Only functoriality for inclusions is used. They induce isomorphisms in the twisted circle cohomology used here by dualizing sign chains, and in mod-two cohomology by field duality.

Carry out the construction of $y,L$ on the **discrete group** $\pi_1 T_Y$, pulling back $s,N,W$ from $Y$. Its class $c$ corresponds to some class on $B$ by the preceding isomorphism. Pull back $x$ to $\pi_1 T_X$ along the map to $G_b$. The two comparisons now take place on that group. Equation (2) there is the pullback of the displayed equation on $X$ by the commutative square and the identification of $c$. Injectivity on the left allows descent to $X$. Signed degree-one classes can throughout be represented by crossed homomorphisms, and degree-two mod-two classes by central extensions. No universal natural formula for a choice of $n_2$ or $n_3$ is used.

## 5. Rephasing

For the actual additive five-cocycle $o$, choose a twisted four-cochain $b$ with $8o=\delta b$ by (1). Pick an eighth part $b'$ simplex by simplex. Then $o-\delta b'$ takes values in the kernel of multiplication by eight. This operation respects the sign system because multiplication by eight intertwines the sign action. It is exactly a four-cochain rephasing. It says nothing about the possible phases of individually normalized microscopic moves.
