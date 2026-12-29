# A radial gauge obstruction to the proposed Born experiment

There is no nonzero finite-norm state in the specified unreduced Cartesian prescription. The obstruction already occurs at a single dust time, before solving the Wheeler–DeWitt equation. Consequently neither a transition probability nor a prohibition on topology change follows in this prescription.

The distinction between an unreduced and a physical norm matters here. The reference is [De Lorenci, Martin, Pinto-Neto and Soares](https://arxiv.org/pdf/gr-qc/9701024), in particular the momentum generator and the integral in (56). The argument below uses just one local gauge flow and a bounded probe of radial lengths. It also applies if the formal integral is implemented via a unitary representation of the radial gauge transformations.

## What is required of the integral

At a fixed reading $\xi(\chi)=\tau$ the proposed law on configurations is
$$
   dP_\tau=Z^{-1}|\Psi(\alpha,\beta,\phi;\tau)|^2
              \,\mathcal D\alpha\,\mathcal D\beta\,\mathcal D\phi ,
       \qquad 0<Z<\infty.                                       \tag{1}
$$
The integral runs over metric functions, prior to dividing by the radial gauge group. On any regular interior coordinate interval the radial metric gives the length element $e^\alpha d\chi$. We only need a measurable positive length measure, finite on compact subintervals and positive on open ones. This includes all the nonsingular metrics in the question, with no bound on their sizes. No assumption that a randomly chosen configuration is homogeneous is involved.

A literal Cartesian volume on a separable infinite-dimensional Banach space of fields cannot even be a nonzero locally finite translation-invariant Borel measure. Indeed a ball of finite measure contains infinitely many disjoint translates of a fixed smaller ball by the separated unit-vector construction (Riesz's lemma). The small ball must have zero measure and countably many translates cover the space. We will **allow** a putative definition of (1) without assuming such a volume separately exists. The only Cartesian change of variables used will be an invertible affine reparametrization with a field-independent Jacobian. We give an alternative formulation below that dispenses with all Jacobians.

## The gauge flow

Take a compact interval $I$ well inside a radial coordinate patch, away from the origin and all identification surfaces. It can be taken inside the injective neighborhood of the center so that there is no angular boundary issue. In a fixed coordinate domain this is a coordinate choice independent of the metric functions. If the domain or topology varies, one can condition on an invariant class of positive probability admitting a common $I$. For example use the countable exhaustion by rational intervals within the uncut central chart, whose endpoints of identification lie outside the support of the transformations. The radial transformations below are identity near the ends and leave such domains unchanged.

Remove the invertible multiplicative metric factor in the momentum equation, and smear the lower-index constraint with $N\in C^\infty_c(\operatorname{int} I)$. The ordering with momenta acting on the state gives, apart from a nonzero scalar,
$$
 D_N\Psi=\int_I\left((N\alpha'+N')\frac{\delta\Psi}{\delta\alpha}
             +N\beta'\frac{\delta\Psi}{\delta\beta}
             +N\phi'\frac{\delta\Psi}{\delta\phi}\right)d\chi=0.   \tag{2}
$$
The $N'$ term follows by integrating the derivative of the $\alpha$ momentum by parts, cf. the corresponding action equation (46). The dust term vanishes because $\xi'=0$. A homogeneous dust reading fixes the clock while leaving this full radial freedom.

For the flow $f_s$ of $N$ the finite action is
$$
 T_s(\alpha,\beta,\phi)=
 (\alpha\circ f_s+\log f_s',\,\beta\circ f_s,\,\phi\circ f_s).
$$
Differentiating gives precisely (2), also at every transformed configuration. Thus $\Psi(T_s q)=\Psi(q)$ for solutions along characteristics. The same conclusion holds almost everywhere for weak transport solutions in flow coordinates, by the one-dimensional distributional equation $\partial_s\Psi=0$ on the flow lines.

The linear part of $T_s$ is simply three copies of composition by a fixed diffeomorphism. It is independent of $q$. Hence the formal Cartesian substitution in (1) gives $P_\tau(T_s A)=c_s P_\tau(A)$ for all measurable $A$. There is no need to set the formal determinant to one. Evaluating on the whole space forces $c_s=1$. An infinite or undefined factor would itself fail to implement (1) with $0<Z<\infty$. Equivalently, if the constraint is implemented by a unitary gauge group on the unreduced Hilbert space, a vector in the kernel of its generator is fixed by that group. Conjugating configuration multiplication operators in its expectation then gives exactly the same invariance of the Born law. This second argument also covers half-density conventions for the generator.

## The contradiction

Choose a smooth function $\eta$ supported inside $I$ with $\eta'=-1$ on a nonempty open subinterval $J$, and $N\ge0$ a nonzero smooth function supported in $J$. Define the bounded configuration function
$$
 B(q)=\frac{\int_I\eta\,dL_q}{L_q(I)},\qquad dL_q=e^\alpha d\chi .
$$
It need not be a physical observable. Any probability on the **unreduced** configurations defines the expectation of this bounded measurable function. Since $L_{T_s q}=f_s^* L_q$ and $f_s(I)=I$,
$$
 \left.\frac{d}{ds}B(T_s q)\right|_{s=0}
 =-\frac{\int_I\eta' N\,dL_q}{L_q(I)}
 =\frac{\int_I N\,dL_q}{L_q(I)}>0 .                           \tag{3}
$$
Indeed the numerator before differentiation is $\int_I\eta(f_{-s}(x))\,dL_q(x)$. The difference quotient of the ratio is bounded in absolute value by $\|\eta' N\|_\infty$. Hence dominated convergence makes the derivative of its expectation strictly positive. Invariance makes it zero. This contradiction requires neither pointwise evaluation of a random field nor finiteness of expected total length.

Even at the level of formal integration by parts the same test shows the problem. In a normalized Cartesian integral the divergence of the vector field in (2) is a field-independent trace. Applying the Ward identity first to $|\Psi|^2$ forces this constant to vanish, then applying it to $B|\Psi|^2$ contradicts (3). A regulator with an anomalous, field-dependent substitution rule or failed gauge constraint would change the prescription.

## Consequences

The contradiction applies for every common clock value at which a standard Born distribution is required. It rules out a simultaneous nonzero normalizable solution irrespective of the factor ordering of the other constraint. The zero vector has no such probabilities. A minisuperspace wave function, even an exact one there, cannot supply the requested extension. Moreover an integral on a lower-dimensional locus generally does not test integrability in its ambient space.

Dividing out gauge volume, fixing a radial coordinate with the associated measure, or constructing a separate physical inner product for distributional constraint solutions can pose different questions. The proof leaves such questions open. In particular it supplies no selection rule against the three-sphere or any other individual topology.
