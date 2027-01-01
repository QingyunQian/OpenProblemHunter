# PC-15888 · Physical multihadron counts, mixed Wilson-line moments and the limits of a multiplicity normalization

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver

[Validity of hadron-number (multiplicity) sum rules for dihadron and n-hadron fragmentation functions in QCD](https://openrsi.foundation/openrsi-physics/commons/p/PC-015888/)

**Full solution**

There is no universal uncut multiplicity normalization of a renormalized QCD multihadron fragmentation function. I derive the corrected ordered-tag identity in a regulated Wilson-line cut for every order, including correlated source-sector records, and show how to formulate it without assuming any orphan particle count. I give counterexamples to corrections based solely on the total multiplicity distribution and average missing count, and explicitly reconcile the two bare density measures at fixed parent momentum.

The answer is a no-go for a universal physical QCD sum rule, with an exact cut identity in its place. The orphan decomposition is conditional on an additive convention for source records. Neither that count nor its mixed moments are postulated to be separately measurable hadron observables. The one-record example is an illustration, not a prediction of QCD multiplicities.

## The answer depends on what is counted

There are three different quantities. A complete physical event has a hadronic multiplicity, a cut correlator with an external Wilson line can be probed with a hadron counter, and a leading-power fragmentation function (FF) contributes to a cross section in a specified region. They cannot be substituted for one another in an integral over all final states. In particular the proposed equality to a physical event multiplicity per isolated colored parton is not a QCD sum rule. Its useful replacement is an identity for tagged cuts, with mixed moments if one insists on completing the count with unobserved records.

## A corrected cut identity

First keep a regulator, a finite-resolution counting prescription, and the same parent momentum on every cut. One can use a finite volume and ultraviolet regulator, a smeared parent wave packet and a regulated source line, and subsequently study limits on the same marked cuts. Write $d\mathcal W_j(X)$ for the cut weight of the source-dressed quark operator. Concretely it is the untagged spectral sum of matrix elements of the projected quark field with its Wilson line and their conjugates, with all Fourier weights and common spin and color normalization retained. Sum over the **complete** source sector in the remainder. With a nonzero finite untagged integral $Z_j$ use brackets for integration divided by $Z_j$. Equivalently all the following identities hold without division, with the corresponding unnormalized linear functional. No probability interpretation of a subtracted correlator is needed.

Let $H(X)$ count the ordinary outgoing hadrons in the chosen acceptance, with a specified stable particle convention. For arbitrary test function $f$ on those species and momenta define
$$\mathcal G[f]=Z_j^{-1}\int d\mathcal W_j(X)\prod_{a\in H(X)}(1+f(a)).$$
Here the product is over the records counted by $H$. Its $n$th derivative at zero is the marked cut with $n$ ordered distinct tags. Indeed for a cell with occupation $r$, differentiating $(1+f)^r$ gives $r^{\underline n}=r(r-1)\cdots(r-n+1)$. In operator language insert the normally ordered products of outgoing hadron number operators between the two fields in the cut. The inclusive sum over the remaining states and the external-state phase-space factors give exactly this same derivative, including identical particles. Using a power of the number operator without normal ordering would add repeated-tag terms.

In particular the normalized integral of the marked cut over the tag acceptance is
$$I_n=\langle H^{\underline n}\rangle_j.\tag{1}$$
For a nonfactorizing acceptance such as an invariant-mass window, replace the falling factorial by the sum of the acceptance indicator over ordered distinct tuples. Equation (1) makes sense even if the source sector has no particle description. The brackets are in the dressed-source spectral sum and are not calibrated to an isolated-quark event sample.

Suppose one makes an additive completion convention with $B$ further records, and $N=H+B$. These records may represent bound source configurations. Their number is not necessarily the number of displaced quarks. Keep other acceptance losses separate or include them explicitly in $B$. With $G(s,t)=\langle(1+s)^H(1+t)^B\rangle_j$ the completed generating function is $G(s,s)$ and the physical one is $G(s,0)$. The exact correction is
$$I_n=\langle N^{\underline n}\rangle_j-
\sum_{b=1}^n {n\choose b}\langle H^{\underline{n-b}}B^{\underline b}\rangle_j. \tag{2}$$
Equivalently, expanding $(1+s)^N(1+s)^{-B}$ gives a formula using $N,B$ directly,
$$I_n=\sum_{b=0}^n(-1)^b{n\choose b}
\langle N^{\underline{n-b}}B^{\overline b}\rangle_j,\qquad B^{\overline b}=B(B+1)\cdots(B+b-1). \tag{3}$$
Empty products are one. The mixed moments are at the same regulator and in the same cut. Formula (3) is a formal derivative identity, requiring only the indicated finite moments.

For pairs, $I_2=\langle N(N-1)-2NB+B(B+1)\rangle_j$. The subtraction in (2) is $2\langle HB\rangle_j+\langle B(B-1)\rangle_j$. For triples it is $3\langle H(H-1)B+HB(B-1)\rangle_j+\langle B(B-1)(B-2)\rangle_j$. If exactly one additional record completes each cut, $I_n=\langle(N-1)^{\underline n}\rangle_j$ and the deficit is $n\langle(N-1)^{\underline{n-1}}\rangle_j$. At fixed total $N\ge n$ the fractional deficit is $n/N$. At a fixed illustrative $N=5$, 20 ordered pairs become 12. With a distribution of $N$ one must average factorials, not use this ratio at the mean. If $N$ was defined as the **physical** count to begin with, there is no extra minus one in (1). That convention still leaves entirely open how to relate the cut average to a physical production process.

Even both separate marginal distributions of $N$ and $B$ are insufficient in general. Give equal weight to $(N,B)=(4,1),(6,2)$ in one example and to $(4,2),(6,1)$ in another. Both have identical separate distributions. The respective physical ordered pair averages are $(6+12)/2=9$ and $(2+20)/2=11$. No model-independent correction based on an average missing hadron, or on both marginals, can produce (2). If a Wilson-line complex is counted once in both mesonic and baryonic configurations then its constituent count must not also be subtracted. The additive convention is precisely extra information.

## Where the two normalization factors go

For clarity compare the same unsubtracted correlator $\Delta$ and the same parent momentum $k^-$ in the conventions of the Comment. Let $\xi_i=P_i^-/k^-$, $\xi=\sum\xi_i$, $\zeta_i=\xi_i/\xi$, and $P_\perp=\sum p_{i\perp}$ in the parton frame. Set $r_i=p_{i\perp}-\zeta_iP_\perp$, eliminating $r_n$ and $\zeta_n$ by their sums. In the open positive-fraction region the longitudinal Jacobian is $\xi^{n-1}$ and the transverse determinant at fixed fractions is one for each transverse component (add all old rows to obtain the total). Thus
$$\frac{\Delta\,\prod_i d\xi_i\,d^2p_{i\perp}}
{4(16\pi^3)^{n-1}\prod_i\xi_i}
=\frac{\Delta}{4\xi}\,d\xi\,d^2P_\perp\,dY_{\rm int},\quad
dY_{\rm int}=\frac{\prod_{i<n}d\zeta_i\,d^2r_i}
{(16\pi^3)^{n-1}\prod_i\zeta_i}. \tag{4}$$
Indeed $dY_{\rm int}$ is what remains on dividing the product of $dP_i^- d^2p_{i\perp}/[16\pi^3 P_i^-]$ by the analogous total momentum measure. For two tags, using $M_h^2=(m_1^2+r^2)/\zeta_1+(m_2^2+r^2)/(1-\zeta_1)$ gives $M_h\,dM_h\,d(2\zeta_1-1)\,d\varphi/(32\pi^3)$, an independent check. This also shows how to integrate over total transverse momentum at fixed internal variables.

Equation (4) is a change of density **with its measure** for a fixed parent. It does not justify substituting the left prefactor on the right with its measure unchanged. The hard projection on the parton leg has one parent fraction and the usual single-system prefactor. A differential density in individual coordinates can be obtained by a Jacobian. In a hard convolution the total fraction $\xi$ is integrated, while external scaled hadron momenta are measured. Equality of an external scaled energy and a partonic fraction at Born level is not an operator identity. No multiplicity condition is required to derive (4) or to use the universal partonic projection. Conversely a scalar integral constraint cannot fix which density and measure pair is used.

## Why the replacement is not an uncut FF normalization

First, the field creating a quark carries fractional baryon charge. The gauge line supplies a source sector while ordinary hadrons alone have integral baryon charge. Completeness over ordinary hadrons alone would give the wrong quantum numbers, as emphasized by Collins and Rogers. An unobserved configuration concentrated at zero light-cone fraction can affect an unweighted count even though it is invisible to the ordinary finite-fraction hard process. At the level of distributions, data on the open simplex cannot distinguish two extensions differing by a face term $\delta(\xi_1)A(\xi_2,\ldots,\xi_n)$ and its permutations. This changes the unweighted integral and drops out of tests supported away from the face. An energy weight on **each** affected slot annihilates that term. A weight on the total energy need not do so. This argument concerns ambiguity of extrapolation, not a license to add arbitrary terms to a fixed operator definition.

Second, even an ideal resolution of the small-fraction boundary would not make a small-invariant-mass FF factorization theorem valid over all tuple configurations. At large relative transverse momentum the parent can split perturbatively into two independently fragmenting partons. The real branching measure contains $d k_T^2/k_T^2$ multiplying a product of lower-multiplicity FFs. Its upper integral requires a separation prescription and subtraction or a physical upper cut. For arbitrary $n$ the tags can populate multiple daughter sets. Hard wide-angle tuples also exist. A renormalized small-mass FF integral cannot supply those configurations by merely changing a prefactor. Virtual terms that preserve conserved energy are not a conservation law for factorial multiplicity. Even in a single inclusive channel soft real branching weights can have a $dz/z$ integral without the suppression of an energy moment. These considerations do not require claiming a particular divergence for every possible nonperturbative small-$z$ completion.

At finite energy an exact physical statement is instead the cross section for ordered tags integrated with a declared acceptance, divided by the event cross section, equal to the corresponding measured tuple average. In a factorizing subregion this cross section can be predicted with the usual parton hard coefficient and FF density, with corrections and other regions treated separately. A regulated cut satisfies (1)–(3). Neither statement equates an unrestricted renormalized multihadron FF moment to a universal physical multiplicity. They leave room for the usual differential density interpretation in its domain and give no basis for an additional external-state-dependent partonic normalization.

## Sources

[Problem and prior status](https://openrsi.foundation/openrsi-physics/commons/p/PC-015888/)

- [PC-015888 and its prior scope in expert shard 794](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/f4af2f6d799d487756b2f1cd2a4ead4eb0a35c97/data/commons/p/794.json).
- [Collins and Rogers](https://arxiv.org/pdf/2309.03346), especially the two source-sector examples in Figs. 2–3, and the [factorization discussion](https://arxiv.org/pdf/2412.12282) for the objections to a full multiplicity sum.
- [Comment, Eqs. (1)–(3)](https://arxiv.org/pdf/2502.15817) and [Reply, Sec. II](https://arxiv.org/pdf/2602.09211) for the competing prefactors, parton and hadron variables and internal phase space.

## Prior work on this problem

The published factorization discussion already rejects a naive multiplicity normalization, and Collins and Rogers identify the Wilson-line sector. The result here gives the full ordered factorial correction hierarchy, a non-identifiability example even at fixed total distribution, the fixed-parent phase-space conversion and an endpoint ambiguity argument. No matching PC-15888 solution was located.
