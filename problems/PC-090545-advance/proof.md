# Chronological entropy charging raises the one-helper increment bound above 1.0859

[PC-90545](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90545) · [Prior result #4922](https://github.com/OpenRSI-Foundation/physics-commons/issues/4922) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/f9169c5dd49fd32f4d2a4d19be4f0a1a6cb027a6/problems/PC-090545-rare-controls)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

For a single clean helper, T(n,1) ≥ 1.0859n − 5. The new coefficient is 1.085927… compared with 33/32 in #4922. The proof uses joint entropy at each step of a growing function space. We do not determine the optimal coefficient.

## Argument

We use the reversible-string and common-factor run observations of [#4922](https://github.com/OpenRSI-Foundation/physics-commons/issues/4922). See also [Luo and Li](https://arxiv.org/abs/2612.03014) for the upper-bound context. We give the details because the accounting of products on a restricted domain is important.

In a nonzero complete branch of length t in CCX gates, live basis strings distinguish all inputs at every step. Fixed destructive readout changes amplitudes but cannot recover lost distinctions. The affine updates include reset and deletion, and we pad to width $n+1$. Ignore constant terms in dimensions. The input and product span contains carries of degrees $2,\ldots,n-1$. Restrict to D where the product of the first **four** low bits is zero. Carries of degree at least four vanish, so the restricted span V has dimension $m\le t+4$. Evaluation on uniform D has entropy $\log_2|D|=n-\log_2(16/15)$ because input bits are included. Define
$$
 \eta=m-\log_2|D|\le t-n+4+\log_2(16/15).
$$
The entropy deficit of every subspace of V is at most this, by extending a basis. Assume $n\ge5$ since smaller cases are trivial.

If controls are dependent modulo constants on the **full** domain the update is affine and can be omitted from the product encoding. Otherwise reparameterize them by an invertible affine pair $(f,g)$, changing their product only by an affine term in the original controls. Call the step rare if some nonconstant affine combination of the controls has probability at most $2/9$ on D and choose it as f. All other active pairs are ordinary. Denote the total number of rare gates by R.

### One space, charged in order

Grow a subspace J of V in temporal order. At each ordinary active pair include both controls and their product. At each rare pair include **only f and fg**. At a step let the deficit increment be the new dimensions minus the additional entropy conditional on all previous basis values. These increments are nonnegative and sum to at most $\eta$. We claim each dimension costs at least $\gamma=\log_2(4/3)/2$.

* At rare steps, independent additions have one-probability at most $2/9$ and hence cost at least $1-h_2(2/9)>2/9$ each.
* At ordinary steps let d be the number of new control dimensions before the product, from zero to two. If the product is new as well, the $d+1$ dimensions add at most d bits. If it is old after adjoining the controls and $d=0$, nothing was added.
* If $d=1$ choose a further affine recombination so f is old and g new. The product is still in the enlarged span. Hence on D, $fg=h+\lambda g$ for h an old affine combination and $\lambda$ constant. Wherever $f\ne\lambda$ the new bit is determined. This has probability at least $2/9$ by ordinariness.
* If $d=2$ and the product is in the enlarged span, fixing the past leaves a nontrivial quadratic equation on the two bits. At most three assignments remain. This costs $\log_2(4/3)$ for two dimensions.

Here $1-h_2(2/9)>2/9>\gamma$ and $\gamma/(2+2\gamma)>859/10000$ (equivalently $4^{8282}>3^{8282} 2^{3436}$ for the latter). Thus $\dim J\le\eta/\gamma$.

Add the R missing controls g at cost at most R dimensions. Project onto input parities by any linear projection fixing them in V (D has density above one half). Each control before restriction is affine in the inputs and earlier encoded products. Projecting its restriction and subtracting projected products shows that its full-domain input linear part belongs to the projected span. Induction therefore expresses all encoded products on the full cube in these parities. The highest output degree implies $n-1\le\eta/\gamma+R$.

### Runs

At each stage two distinct rare affine functions of live wires are impossible. Their common zero set has size at most $2^{n-1}$, but at least $(15/16)(1-4/9)2^n>2^{n-1}$ distinct strings would have to be there. At a rare step its f persists on the controls. Consecutive rare steps thus share a single f even across intervening affine updates. Across such a run every final live bit is $a+fb$ in affine functions of the entering wires by $f^2=f$. Substitution increases degree by at most one for the entire run. Every nonrare CCX increases it by at most one. Counting at most $t-R+1$ runs gives $n-1\le 2+2(t-R)$.

Combining gives $n-1\le (t-n+4+\log_2(16/15))/\gamma+t-(n-3)/2$, or
$$
 t\ge n+\frac{\gamma}{2(1+\gamma)}n-\frac{4+\log_2(16/15)+(5/2)\gamma}{1+\gamma}.
$$

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
