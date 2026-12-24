# Finite-order Wilson constraints with species-resolved numerator lifts

## Revised result

The coefficient obstruction is a left-kernel projection after imposing crossing on the polynomial ansatz. Distinct species with identical color are matched by a sum and retain an explicit pairing. This tests a fixed presentation and does not classify arbitrary Wilson towers.

### Inputs and quotient

Fix external representations, dimension, species, coupling orders, a finite list of arities, derivative caps and a finite sewing prescription. Use the [usual propagator matrix](https://arxiv.org/abs/1909.01358) and [tree double copy](https://arxiv.org/abs/1004.0476) as inputs. The point here is to retain the species variables while imposing the constraints on the finite coefficient space.

Take each color tensor at the supplied rank, evaluating it on all external color components. Row reduction gives the actual constant identities, including single- and multi-trace mixing. Within each specified duality block write the color columns in a basis $`W_b`$. Impose $`n_b=W_b^t x_b`$ inside this block. If two internal species have identical tensor and topology but can have independent numerators, give them separate blocks. With $`S_b`$ embedding block colors in the physical space, denominators $`D_{bi}`$ and common multiple $Q$, the matching equation is

$$
\sum_b S_b W_b\,\mathrm{diag}(Q/D_{bi})W_b^t x_b=Q A .
$$

At a given order build the amplitude vector $`\mathcal A(O)`$ of an interaction list from all connected trees, including exchange, lower-order insertions, wave-function factors and induced contacts. Fix physical masses, asymptotic states and input couplings across representatives. With common multiples $`Q_j`$ and radical saturated ideals $`I_j`$ of the physical charts use the equivalence

$$
O\sim O'\iff \operatorname{NF}_{I_j}\big[Q_j(\mathcal A_j(O)-\mathcal A_j(O'))\big]=0\quad\text{for every } j.
$$

Total derivatives vanish by momentum conservation. Local invertible changes of fields preserving those states leave the S-matrix invariant. Infinitesimally the equation-of-motion insertion cancels an internal propagator against the induced vertex, with external terms removed by on-shell reduction and the external-state normalization. Iterate consistently through the truncation. This operational quotient can identify more operators if the supplied arities or polarizations are incomplete.

A supplied bilinear $n^t P\tilde n$ specifies propagator factors and allowed species pairings. For two identical columns with denominator $s$, the amplitude sees $`(n_1+n_2)/s`$ but diagonal pairing gives $`(n_1\tilde n_1+n_2\tilde n_2)/s`$. Replacing both by summed numerators would add both crossed terms. The diagonal pairing changes by $`h(\tilde n_1-\tilde n_2)/s`$ under $`(h,-h)`$, so that operation cannot be inferred from the matched amplitude.

Use all component monomials through the assigned caps, multilinear in each external polarization or wavefunction. Impose the linear equations for the Lorentz Lie algebra on the tensor and leg indices (sufficient for the connected complex group on a finite representation), discrete symmetries separately, and on the **full color-dressed on-shell amplitude** impose $`A|_{\epsilon_j\mapsto p_j}=0`$ for each gauge leg (likewise on physical residues). Gauge-dependent individual off-pole numerators are allowed, cf. [Eqs. (2.73), (2.74) and (3.9)](https://arxiv.org/abs/1909.01358). In the two helicity polarizations the factors $\langle rj\rangle$ and $`[jr]`$ in the respective denominators are retained in the chart's common multiple. Use a different reference on their zeros. Saturate by the product required nonzero in that chart, and check agreement on overlaps including reference independence for physical amplitudes. The component polynomial cap is assigned before rational polarization substitution. In spinor charts enforce the assigned little-group weights and wave equations and use ordered external fermion components with permutation parity. Impose functional graph automorphisms and crossing as $`n_{\pi i}(\pi p,\pi e)=\chi_\pi n_i(p,e)`$, distinct from constant color identities. Use the appropriate representation matrices when the basis mixes. Averaging is safe for a lift-independent pairing of matched data under the imposed symmetry. For a lift-dependent pairing require the constraints simultaneously, since two separate averages generally change the bilinear.

Take the radical of the kinematic equations saturated by the nonvanishing chart denominators on each component used. For massless complex three-point data include both angle- and square-collinear branches with their own nonzero complementary minors. On larger spaces obtain components by primary decomposition, retaining all physical components and all allowed pivot charts. Vanishing means vanishing on each dense chart, hence on its closure. If the charts are supplied without an exhaustion proof, completeness is relative to that list. Use fresh charts on factorization divisors before clearing denominators there.

### Elimination

Normal-form reduction of finite monomials after denominator clearing produces a numerical linear map $L$ from the symmetry-constrained lift coefficients. Keep lower Wilson parameters $c$ on the right in $`a(c)`$. With fixed numerical propagators the condition is exactly $`Za(c)=0`$ where the rows of $Z$ span the left kernel. This is necessary by multiplication and sufficient by finite-dimensional image/kernel duality. A pivot solution plus $\ker L$ gives all lifts. Work where rational input denominators are nonzero. Numerical $L$ has fixed pivots. Additional pivot strata in $c$ arise only for parameter-dependent matrices or subsequent bilinear elimination. If an input denominator vanishes one needs a separately defined input on that locus. Ordinary uncapped module membership with symbolic parameters would ask for a polynomial identity, not the locus. We make no such inference.

For each factor pair impose on these lifts the prescribed product, pole residues from all lower order partitions and a remainder in the allowed contact space. Clear denominators and keep the simultaneous polynomial witnesses, or eliminate over real algebraic data by real quantifier elimination. At a finite cap necessity is by substitution and sufficiency by reading the witnesses back into the specified sewing equations. No all-arity extension follows.

Explicitly write all surviving numerators as $`n=n_0(c)+Hh`$ and $`\tilde n=\tilde n_0(\tilde c)+\tilde H\tilde h`$. For each target choose a rational completion $R$ of the required pole data (check every physical channel with the lower-point state sums), and a basis $`C_\alpha`$ of allowed local remainder amplitudes. For a common multiple $Q'$ including all propagators, input and chart denominators, stack the coefficients of

$$
\operatorname{NF}_{I_j}\left[Q'\left(\sum_{i,k} (n_{0i}+H_i h)P_{ik}(\tilde n_{0k}+\tilde H_k\tilde h)-R-\sum_\alpha C_\alpha w_\alpha\right)\right]=0.
$$

Thus with $B$ the stacked first two terms including $-R$, and $T$ the stacked contact columns, require $`Z_T B=0`$ for a basis of the left kernel of $T$. Keep $Tw=B$ if target coefficients are prescribed or shared, or stack before projection using the same column for each shared coefficient. The same $h,\tilde h$ must work for every target. Changing a pole completion by an allowed contact is absorbed into the free coefficients. The additional test beyond ordinary rational propagator-matrix orthogonality is simultaneous existence under the polynomial caps **and** the specified species pairing. For example two species with matched sums one in each copy, and two target pairings selecting respectively first and second species against the other copy's sum, have pole coefficients $x,1-x$. Each can separately be one, but both cannot. These are prescribed pairings, not a universal new double-copy law.

### Two small separation tests

For a one-color two-channel presentation $`W=(1,1)`$ with denominators $s,t$ the paired numerator is forced equal in the two channels. Matching a unit contact requires $`(s+t)x=st`$. A rational lift exists, but setting $t=-s$ rules out any polynomial lift. This is a presentation test, not a claim that every color theory realizes these two channels alone. At degree one write $x=as+bt$. In the ordered quadratic basis the image columns are $`(1,1,0)^t,(0,1,1)^t`$, giving the left obstruction $`(1,-1,1)`$. For $`st+c(s^2+t^2)`$ the locus is exactly $2c=1$. Here the target is $QA$, so $`A=s/(2t)+1+t/(2s)`$ has poles on both axes. Only the earlier unit target is a pure contact. For a further independent tensor with one contact graph of unit denominator the matrix gains a unit diagonal block, so that obstruction persists in the enlarged presentation.

### A four-gluon EFT sector with an exact coefficient test

Take SU(2), all momenta outgoing and $`(s,t,u)=(s_{12},s_{23},s_{13})`$. Orient the three independent graph slots as $`12|34,23|14,31|24`$ and write $`c_{ij|kl}=\epsilon_{ije}\epsilon_{kle}`$ on the corresponding color labels. Then $`c_s+c_t+c_u=0`$. Put $`d=\sum_{\rm pairings}\delta_{ij}\delta_{kl}`$ and $`K=\sum_{\rm pairings}(F_i:F_j)(F_k:F_l)`$ with $`F_i=p_i\wedge e_i`$. Consider the local four-field contact sector

$$
A=K\{a(-t c_s+s c_t)+b\Lambda^2 d\}
$$

with a nonzero fixed scale (set to one in the code). It is realized by the multilinearized $D^2 F^4$ and $F^4$ operators obtained by contracting four field strengths as in $K$ with these invariant color tensors and replacing each $`s_{ij}`$ by $`-2D_i\cdot D_j`$ on the indicated slots, then symmetrizing with unit total weight. The signed crossing check below ensures this symmetrization preserves the vertex. There is no cubic vertex at these deformation orders.

Test a pure adjoint cubic lift with common $K$ factored out, polynomial coefficients of degree at most two in Mandelstams. The color-1111 component forces $b=0$. For arbitrary $a$ an explicit crossing-covariant lift divided by $aK$ is

$$
(N_s,N_t,N_u)=\tfrac13(s(u-t),t(s-u),u(t-s)).
$$

The sum vanishes. For an identical sector in the other copy the product divided by $a\tilde a K\tilde K$ is $`\sum_i N_i^2/s_i=-stu`$ with zero residues. Thus a single free contact $stu K\tilde K$ must carry coefficient $-a\tilde a$ in this normalization. Adding independent symmetric color graphs would change the test. This explicit sector demonstrates the finite algorithm and makes no claim of a new classification of EFTs.

Run `python3 revision_check.py` with SymPy. The script computes the obstruction even before restricting crossing, then supplies a crossing lift on the entire surviving locus. It checks all 81 color choices, all 24 permutations, one physical nonzero polarization sample with Ward replacements and polynomial sewing.

[Revision checks](revision_check.py) · [Expected output](revision_output.txt) · [Revision record](trace/revision.jsonl)

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
