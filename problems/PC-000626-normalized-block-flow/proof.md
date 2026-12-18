# A compact critical domain, finite-order Banach linearizations and an instability test

Use the infinite-volume **measure** option in the question. Effective states are laws, with no requirement on their conditional specifications. Blocks sum the actual order parameter. The normalization is chosen by the state, so the map is nonlinear even on laws. Aggregation and self-similar fields are classical. The point here is the combination of a compact invariant critical domain, a compatible differentiable hierarchy without a closure approximation, and an instability certificate applying even at unknown non-Gaussian fixed laws.

## State space

Use stationary real fields on $\mathbb Z^d$ with $\mathbb E X_0^2=1$, entrywise nonnegative raw second moments and some two-sided exponential moment at one site. Include any bounded stationary ferromagnetic Ising state with these second moments. For example the zero-field periodic-limit states have nonnegative correlations by Griffiths' inequality at every temperature. In fact the same construction without entrywise positivity works on the forward domain where every iterated block sum has positive second moment. Finite-temperature Ising Gibbs measures in arbitrary phases have this property by finite energy.

Fix an integer $b>1$, $B=[0,b)^d\cap\mathbb Z^d$, $m=b^d$. Put
$$Y_i=\sum_{u\in B}X_{bi+u},\quad q=\mathbb E Y_0^2,\qquad R X=Y/\sqrt q$$
in law. Then $m\le q\le m^2$ on the positive domain, all defining properties persist by positivity and Hölder, and $R^k$ is the one-step rule at size $b^k$ by cancellation of the scalar factors. In particular products of $q$ along an orbit give exactly the second moment of the growing block magnetization. Every finite marginal follows by pushforward, consistently, including when no summable potential exists.

There is a useful compact invariant part $K$. Impose spin inversion symmetry and for every finite nonnegative vector $a$ require
$$\mathbb E\exp(t a\cdot X)\le \exp(t^2\mathbb E(a\cdot X)^2/2),\quad t\in\mathbb R.$$
This includes zero-field finite-volume ferromagnets (periodic or free) in the infinite-volume limit, in particular the cubic nearest-neighbor critical state obtained this way. Indeed the GHS inequality says the third derivative of log partition function along the positive field ray is nonpositive for $t\ge0$. Integrate from zero twice for the bound, using symmetry for the other half. Finite-dimensional limits keep it. The block rule preserves it because the pulled-back coefficients remain nonnegative.

In the topology of finite-dimensional weak convergence, the one-site tail bound gives tightness on the countable product (allocate summable tail budgets), uniform integrability of every local polynomial and, by Hölder, of every fixed exponential of a finite linear combination. Thus all conditions close under limits. This proves compactness and continuity of $R$ on $K$, including at criticality. Each orbit has a nonempty compact omega-limit set mapped onto itself. For instance any subsequential limit of empirical orbit measures is invariant and integrates $\log q$ to the corresponding subsequential limit of the logarithm of the large-block second moment divided by the iteration count. This follows by telescoping and continuity. No uniqueness assumption enters.

## Exact differential

Use symmetric translation-invariant moment arrays $M_j$ on all $j$-tuples including repeats. They separate laws by exponential integrability (finite-dimensional moment generating functions agree near zero). On $K$ their coordinate topology agrees with the preceding compact topology. At each order through $r\ge2$ use the product of sup-norm Banach spaces of bounded arrays. All arrays lie there by Hölder. Write $A_j$ for summing over independent offsets in $B$ on each index after dilation by $b$, of norm at most $m^j$. Set $Q(H)=(A_2 H_2)(0,0)$. On the ambient open half-space $Q(M)>0$ the formula is analytic with
$$F_j=Q(M)^{-j/2}A_j M_j,\qquad
D F_j[H]=Q(M)^{-j/2}A_jH_j-\frac{j Q(H)}{2 Q(M)}F_j.$$
This follows by scalar Taylor expansion with a quadratic remainder on bounded sets away from zero at every finite order. The extensions and derivatives commute with every order projection. Thus they define a smooth map in the sense of continuous iterated directional derivatives on the countable product of these Banach spaces. This stronger topology need not be compact. In the weaker coordinate topology the formulas still have continuous directional derivatives since each coordinate uses finitely many inputs. Neither claim assumes an open ball of realizable moment arrays.

One can now ask ordinary Lyapunov stability relative to $K$ (for either topology), solve fixed equations at every order with realizability, or study Jacobian powers at any order. The equations lose no higher-order feedback. At a fixed point the iterate derivative is given by the same formula at size $b^k$ with denominator $q^k$. A spectrum on arbitrary signed arrays by itself need not diagnose physical stability.

## A realizable expanding direction

Let $X$ be **any** fixed law in $K$ with $q<m^2$. Adjoin an independent standard normal $Z$ shared across all sites and define $X(t)=(X+\sqrt t Z)/\sqrt{1+t}$ for $t\ge0$. These laws are in $K$ by multiplying the bounds. Their moments are analytic at zero at each order in sup norm by the finite binomial expansion with odd Gaussian moments zero. Direct blocking gives
$$R X(t)\ \stackrel{law}= X(m^2 t/q).$$
The tangent is nonzero since at second order it is $1-M_2(i,j)$ and some within-block correlation is below one. It is a one-sided realizable eigenvector of all compatible derivatives with eigenvalue $m^2/q$. More strongly, initial $t=(q/m^2)^k$ tends to zero but lands at the same distinct law $X(1)$ after $k$ steps. This proves nonlinear instability even in the compact topology. Equality $q=m^2$ forces a spatially constant field by equality of all within-block correlations and translation invariance. Such fields are fixed, as is iid standard Gaussian with $q=m$.

This is instability in the stated measure domain. Common noise is a long-range perturbation. The test gives no claim of instability within a particular family of short-range Hamiltonians, identification of thermal exponents, or convergence of the cubic critical trajectory. The problem asks for a framework without that convergence theorem.

## Finite regression

The script checks the derivative on the white-noise to common-noise arc, including coincident indices, and the exact scale composition at two block sizes.
