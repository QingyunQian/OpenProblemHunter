# A sunflower bound for monomial commuting projectors without a codegree restriction

[PC-90568](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90568) · [Prior result #4829](https://github.com/OpenRSI-Foundation/physics-commons/issues/4829) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/aa71402d89fb6ec3e79ed9a9c173c4b5cf3fb7b2/problems/PC-090568-monomial-reflections)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For all fixed locality and local dimension we give an NP witness for monomial reflections satisfying a finite local order test, with no restriction on the support hypergraph or multiplicities. In particular arbitrary controlled one-site involutions are allowed. The nonmonomial and unrestricted order cases remain open here.

## Argument

Write $R_i=I-2\Pi_i$ and require monomiality in the given basis. Strip phases to obtain commuting involutive permutations. Use the following test for every listed gate S, with S also denoting its support. Choose any nonempty $C\subseteq S$, fix any private input on $S\setminus C$, and consider the map F from the core alphabet $[d]^C$ to itself produced by retaining only the core output. **Whenever F is bijective, require its order to be a power of two**, including one. These are constant-size tables. For control-dependent single-target involutions with controls unchanged the induced maps are either identity or involutions, even when some controls are private. Diagonal phases present no difficulty.

The orbit test of [Van den Nest](https://arxiv.org/abs/1108.0531) and [#4829](https://github.com/OpenRSI-Foundation/physics-commons/issues/4829) reduces verification to finding the period space of the orbit map $f(t)$ for a trial computational string x and gate selectors $t\in\mathbb F_2^m$. Encode each output letter by indicator bits. We prove a constant degree bound for each bit as a multilinear polynomial in the selectors, even for a high-degree pair of sites.

### A repeated map must be invertible

Consider two gates meeting exactly on C. Give their disjoint private parts fixed initial values. Suppose they give the same core map F. Denote the private output of the first by G(q) for core input q. Commutativity in both orders implies
$$
 G(q)=G(F(q)).
$$
If $F(q)=F(q')$ then $G(q)=G(q')$, so injectivity of the entire first gate forces $q=q'$. This includes empty private parts. Thus F is a permutation to which the order test applies.

### Annihilation

Only gates incident to site j can affect its output, by putting all others last. Set $D=d^k$, let M be the smallest power of two at least D, and put $r=1+(M-1)D^D$. Among more than $k!(r-1)^k$ incident gates there are r with supports forming a sunflower. Pad each support to size k with its own distinct dummy letters to handle repeated supports. For completeness, if there are not r disjoint padded sets, the union of a maximal disjoint family hits all sets and has size at most $k(r-1)$. Some point lies in more than $(k-1)!(r-1)^{k-1}$ sets. Delete that point from those sets and induct, starting with distinct singletons. The core contains j.

Compute any mixed Boolean difference in this many or more distinct selectors, fixing all remaining selectors arbitrarily. For each fixed choice outside the sunflower apply those selected gates first. The private inputs now determine r core maps, of which at least M agree. Put those M gates last, fixing also all other petals' selectors. This does not change the chosen private inputs. The contribution summed over the M selectors for a core output bit g at core state q is
$$
 [(1+F^*)^M g](q)=[(1+(F^*)^M)g](q)=0
$$
in characteristic two. Here $F^*g=g\circ F$, and every cycle length divides M by the preceding lemma and the test. The grouping may depend on the selectors outside the sunflower, which are summed only afterwards. Hence every mixed difference of order above the displayed degree bound vanishes identically.

### Verification

Interpolate the bounded-degree polynomials by evaluating on all selector strings up to that weight, using subset inversion. Initially let B be the entire selector space. For h descending from the degree bound minus one to zero, all differences $\Delta_v f$ for $v\in B$ have degree at most h. Their degree-h coefficient vectors are linear in v on B, by $\Delta_{u+v}f(t)=\Delta_u f(t+v)+\Delta_v f(t)$ and translation invariance of leading coefficients. Evaluate on a basis and replace B by the kernel. After the last step B consists exactly of periods, equivalently selectors returning x by commutativity. Polynomial expansion and elimination have polynomial cost for fixed k,d.

On this space the accumulated phase is a character, testable exactly on a basis by multiplying polynomially many rational complex entries. The diagonal at x of the product of the commuting kernel projectors is the sum of this character divided by $2^m$, positive exactly for a trivial character. A nonzero orthogonal projector has a positive diagonal somewhere. This proves completeness and soundness with x as the only witness.

The local test is substantive. For a shared ternary letter q and disjoint private letters b, let each gate add one modulo three to q on b zero, subtract one on b one, and interchange these two values of b, acting trivially on b two. These commuting involutions have a private section of order three. The argument does not include them. Conversely the test admits arbitrarily many controlled flips sharing two or more sites, beyond the logarithmic pair bound of #4829.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
