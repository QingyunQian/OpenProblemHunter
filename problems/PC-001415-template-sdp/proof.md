# Two reference tests, one Gibbs state and a query separation

Consider simultaneous certification against two pure templates, e.g. a near-field phase pattern and a far-field phase pattern on a binary Hadamard optical network. How large a **common** pass probability can any density matrix attain? This is also a feasibility bound for conflicting fidelity claims. For $P=|u\rangle\langle u|$, $Q=|v\rangle\langle v|$, maximize $t$ subject to $X\succeq0,\ \mathrm{tr}X=1,\ \mathrm{tr}PX,\mathrm{tr}QX\ge t$. A scalar nonnegative block can hold $t$ and trace equality uses two inequalities. Only the scalar optimum is requested.

## Solver

For $c=|\langle u,v\rangle|$, the equal-weight mixture $M=(P+Q)/2$ has largest eigenvalue $(1+c)/2$ by diagonalizing the two-template Gram matrix. This upper bounds the minimum pass probability. It is attained by the phase-aligned sum, also when $c=0$. In fact the thermal approximation $\rho=\exp(\beta M)/Z$ has equal pass probabilities by the unitary exchanging the aligned vectors. Thus it incurs loss at most $\log N/\beta$ by the entropy bound on log-sum-exp. There is no iterative dual search: symmetry fixes the weights. Choose $\beta=4\log N/\epsilon$, $0<\epsilon<1/4$.

Here is an explicit preparation for real templates given by controlled preparation circuits and their inverses, including the nearly dependent case. Put $z=\langle u,v\rangle$ **signed**. Prepare a coherent choice of the two states and Hadamard the label. The outcomes $\pm$ occur with probabilities $p_\pm=(1\pm z)/2$ and give the normalized sum and difference when nonzero. Their eigenvalues under $M$ are $p_\pm$. The required mixture has the following unnormalized classical weights:
$$N\text{ on }I/N,\quad e^{\beta p_+}-1\text{ on the sum},\quad e^{\beta p_-}-1\text{ on the difference}.$$
This positive background avoids having to prepare the orthogonal complement.

Estimate the Bernoulli parameter $p_+$ within $\delta=\epsilon/(256\beta)$ by $O(\delta^{-2}\log(1/\alpha))$ calls with failure at most $\alpha/2$ and set the other estimate by complement. Drop any branch with estimate below $2\delta$. Its true weight is at most $e^{3\beta\delta}-1$. For retained branches approximate weights using the estimates. In units of the true normalizer, the sum of all absolute weight changes is at most
$$2(e^{3\beta\delta}-1)+(e^{\beta\delta}-1)(e^{\beta p_+}+e^{\beta p_-})/Z<\epsilon/16,$$
since $N\ge2$. Normalizing gives TV at most this quantity. Each retained projection succeeds with probability at least $\delta$. After $\lceil\log(32/\epsilon)/\delta\rceil$ failures substitute a fixed state. With another $\epsilon/32$ budget for classical probability rounding the trace distance is below $\epsilon/8$. The exponentials can be evaluated after subtracting the largest log weight, with polynomial precision cost in $\log N,1/\epsilon$ (Taylor with range reduction suffices). The templates used below need only exact Hadamards and phase queries.

Measure a random one of the two tests by inverse preparation and a zero check on fresh outputs. Hoeffding with $O(\epsilon^{-2}\log(1/\alpha))$ trials estimates their mean to $\epsilon/4$ except with probability $\alpha/2$. Thus total additive error is below $\epsilon$ with confidence $1-\alpha$. State preparation, training statistics, classical weights and output are all polynomial in $\log N,1/\epsilon,\log(1/\alpha)$ when preparation circuits have such cost. Estimating the overlap and returning the analytic answer directly is cheaper still. The speedup does not require that Gibbs preparation be optimal.

## Matched input model and limit

Let $N=2^n$, supply sign arrays $f,g$ through ordinary indexed value oracles, and take $u=f/\sqrt N,\ v=H^{\otimes n}g/\sqrt N$. The quantum algorithm pays for coherent queries to these same arrays, implemented with phase kickback and $O(n)$ other gates per preparation. No amplitude table is supplied. The overlap is exactly two-fold Forrelation. Under the Aaronson–Ambainis promise $|z|\le .01$ versus $z\ge .6$ the optima are at most $.505$ versus at least $.8$. Even $\epsilon=.1$ at constant confidence above $2/3$ distinguishes them. Their randomized query lower bound $\Omega(\sqrt N/\log N)$ therefore applies to **every** classical value algorithm in this model. This is an oracle speedup for a motivated family, not a claim that experimental patterns typically satisfy a hard promise. If coherent access requires loading $N$ fresh entries the end-to-end polylogarithmic bound no longer applies. Providing free transformed entries to the classical solver would also change the model.

## Check

Numerically check the mixture identity in the eigenbasis, including vanishing weight, negative overlap and the entropy margin at several dimensions.
