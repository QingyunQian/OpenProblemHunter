# PC-6245 | A boundary membership test at fixed orders for a conformal spectator EFT

We give a constructive classification for a specified scalar sector. It returns a finite list of response functions and equations on their coefficients. No assumption that cuts determine the analytic terms is needed. A four-point loop illustrates the integrated test, including a removable apparent singularity. This is a **recursive** bootstrap. It can involve integrations at intermediate steps.

## Data and Ward identities

Take a real conformally coupled spectator on spatially flat inflationary FRW in the gravity decoupling limit. Use the late-time rescaled perturbation $X=a\phi$ and its canonical momentum $\Pi$. Remove the free local endpoint phase. Its free Hamiltonian in conformal time is $`\frac12\int(\Pi^2+|\nabla X|^2)`$. The output is the connected field correlator with its momentum delta removed. Multiply by $a^{-n}$ at the external time for $\phi$. We allow a preferred clock, spatial parity and $X\mapsto-X$. There are no lapse, shift, spin or adiabatic-mode constraints in this field choice.

Specify finite derivative order $D$ and clock expansion order $B$. One concrete input class uses the following rule.

* List parity-even rotational contractions of $m$ factors $X$ or $\Pi$ with total derivative count $d\le D$, counting $\Pi$ as one derivative. Take $m\ge4$ even. Use real Weyl ordering. Form the momentum polynomials in scalar products, symmetrize over identical slots, impose momentum conservation, spatial integration by parts and the three-dimensional Gram identities. Equivalently form polynomials in three Cartesian components of each of $m-1$ independent momenta and row reduce there. This is a local Hamiltonian convention with no higher time derivatives.
* In exact de Sitter use $`(-\eta)^{m+d-4}`$ and at breaking order $j\le B$ allow its products with $`\log^r(-\mu\eta)`$, $0\le r\le j$, with independent real coefficients. The constant quartic and the powers from spatial derivatives of physical fields are included. Finite specified additional clock profiles can be appended. Counting is in the spurion and derivative expansion, with the usual induced terms retained when eliminating a redundant operator. Fix the free quadratic normalization. Include induced lower-degree counterterms and the local subtractions specified below.
* In position space translations and rotations give $`\sum_i\partial_i G=0`$ and $`\sum_i(x_i^a\partial_i^b-x_i^b\partial_i^a)G=0`$. Impose the same scalar rotation on all momenta and Bose symmetry on the stripped answer. At zero breaking and with scale-covariant subtraction, $`G'_n`$ has degree $3-2n$ in momenta at the boundary. Indeed scaling $`(\eta,\mathbf x)`$ together gives weights $1,2$ for $X,\Pi$ and the vertex power above cancels the measure. At a finite time the generator is $`\sum\mathbf k_i\cdot\partial_{\mathbf k_i}-\eta\partial_\eta`$. Include $`+\mu\partial_\mu`$ and the scaling derivatives of other dimensional subtraction scales when they are treated as spurions. Moving these derivatives to the right gives the logarithmic Ward source at fixed scales. In particular $`\mu\partial_\mu`$ on a clock log of degree $r$ lowers it with coefficient $r$. Renormalized field factors and running coefficients must also be differentiated if they vary in the chosen convention. With only spatial isometries and the clock there is no independent fixed-coupling special conformal identity. Exact de Sitter covariant subfamilies require restricting the vertices accordingly.

We define the perturbative test first with mode integrals regulated, a final time $`\tau<0`$ and the BD contour. One can work at a finite Wilsonian scale. For continuum answers use a fixed local renormalization prescription, including the definition of the measured field. Take the renormalized limit at generic nonexceptional momenta, keeping late-time logs if prescribed. Existence of that limit is part of the test. No claim of automatic infrared finiteness is needed.

## Recursion and its inverse

Write $`\Psi_\tau=\exp(-W/\hbar)`$, $`W=W_0+w`$ with free quadratic kernel $`k=|\mathbf k|`$. Use Taylor kernels with $1/n!$ and powers $\hbar^\ell$ in $w$, discarding only the field-independent normalization. Denote the sum of external lengths by $K$. For a potential interaction $V$ the exact equation is

$$
 (K-i\partial_\tau)w_{n,\ell}
 =\left[V-\tfrac12\int w_Xw_X+\tfrac{\hbar}{2}\operatorname{Tr}w_{XX}\right]_{n,\ell}
 = S_{n,\ell}.
 \tag{1}
$$

The subscripts $X$ are functional derivatives. For example the trace uses
$`\frac12\int d^3q/(2\pi)^3\,w_{n+2,\ell-1}(\mathbf k_1,\ldots,\mathbf k_n,\mathbf q,-\mathbf q)`$.
The product sums over labelled partitions with opposite internal momenta. For momentum interactions replace $V$ by
$`\exp(W/\hbar)H_{\rm int}[X,-i\hbar\delta_X]\exp(-W/\hbar)1`$.
This follows by conjugating each momentum into $`i W_X-i\hbar\delta_X`$ in the original ordering. It includes ordering contacts. Both rules follow by inserting the exponential into the Schrödinger equation.

The unique incoming-vacuum inverse at positive real $K$ is

$$
 {\cal I}_K S=i\int_{-\infty(1-i0)}^\tau
       e^{iK(t-\tau)}S(t)\,dt .                                      \tag{2}
$$

A homogeneous term $c\,e^{-iK\tau}$ would grow at the past end on this contour. This excludes freely added folded or excited-state data. For the potential sector, applying the left side of (1) and undoing the two displayed lower-order terms must leave precisely a polynomial source in the allowed spatial basis with the chosen time functions. For general vertices subtract the conjugated lower-order contributions and test the remaining source against their free symbols. This gives a local inverse test on a boundary trajectory. The test below needs only the final field shapes.

Generate (1) with *formal indeterminates* for the independent real couplings. Order by the number of interaction insertions for interaction terms, by loop order for a same-insertion trace, and split products into two smaller nonempty parts. A connected contribution with $n$ legs, $L$ loops (including final-time loops) and vertices of valence $`m_v`$ and counterterm order $`\ell_v`$ obeys

$$
 \sum_v(m_v-2+2\ell_v)=n-2+2L .                                     \tag{3}
$$

Count internal lines twice and use the connected Euler identity to prove it. Consequently $m\le n+2L$ and the list is finite. Any quadratic perturbation of loop order zero must carry positive breaking order or be included in the free kernel. Truncate total breaking order as well. This avoids a spurious infinite hierarchy of independent sources.

## Passing to the measured boundary, and the classification

On the real final slice set $`U=w+w^*`$. Generate the connected functions by

$$
 \hbar\log\frac{\left\langle \exp[(JX-U)/\hbar]\right\rangle_0}
                        {\left\langle \exp[-U/\hbar]\right\rangle_0},
 \qquad \langle X_{\mathbf k} X_{-\mathbf k}\rangle'_0=\hbar/(2k).
 \tag{4}
$$

Read ordinary connected moments with the corresponding source factors of $\hbar$. Reality of the Hamiltonian with Hermitian ordering, opposite prescriptions, and this single common real field are the unitarity constraint. At a finite regulator differentiating the norm using the Schrödinger equation gives zero by integration by parts. Equivalently the two equal-time end evolutions cancel in $`U_{\rm evol}^\dagger U_{\rm evol}`$. Treating the two cut sides as independent complex couplings would enlarge the answer incorrectly.

For continuum subtraction, expand UV divergent subintegrations in the external momenta and time separations at coincidence, subtract subdivergences first by the forest rule and use local countervertices with the corresponding tensor and clock structures. For ordinary four-dimensional scalar graphs a bulk superficial degree before subtractions is $`4-n+\sum_v(m_v+d_v-4)`$ by line counting. Include derivatives on clock coefficients when expanding at coincidence. At a boundary include local endpoint and composite-operator terms allowed by the prescription. One can equivalently renormalize the glued in-in expansion, avoiding the interpretation of divergences of the separate halves as independent observables. At a fixed truncation include the induced terms even if they are outside the original tree basis. Finite real parts of independent local coefficients are additional variables, with divergent parts fixed by subtraction. Pure endpoint phases cancel in (4). A change of field coordinates acts on the measured field too. It is invalid to discard an equation-of-motion term while leaving its induced endpoint and higher vertices unchanged.

Here is a membership criterion formulated entirely on output functions. It can use all desired lower orders simultaneously.

1. Generate the responses $`F_\alpha`$ to each surviving **monomial** $c^\alpha$ by (1)–(4), with subtractions made before taking limits. Keep a vector index for all tested correlators. Use one shared coefficient for each interaction across all recursions. In a scheme requiring relations between the bare coefficients impose those relations first.
2. Select a maximal independent subset $`B_i`$ on the physical momentum domain. An intrinsic version uses the Gram matrix of the finite list on a countable dense collection of compact nonsingular test regions with strictly positive summable weights chosen to make the integrals finite. Its nullspace is the exact set of relations by continuity. Include distributional contact terms by pairing with separating test functions. This quotient also eliminates invisible phases and on-shell degeneracies. Write $`F_\alpha=\sum_i T_{i\alpha}B_i`$.
3. Pick as many test evaluations $`l_j`$ as there are basis elements such that $`D_{ji}=l_j(B_i)`$ is invertible. These exist since separating evaluations span the dual of a finite-dimensional subspace. For proposed shapes $G$ let $`v=D^{-1}l(G)`$. Require **both**

$$
 G-\sum_i v_i B_i=0\quad\hbox{as functions or distributions},\qquad
 v_i=\sum_\alpha T_{i\alpha}c^\alpha\quad\hbox{for one real }c .
 \tag{5}
$$

The second condition is a finite real polynomial feasibility problem. The first is an identity, not agreement at a finite sample. The construction does not assume an efficient symbolic independence oracle.

Necessity follows by the evolution equation and gluing. Conversely any real witness defines a local Hermitian Hamiltonian and the allowed finite counterterms. The contour inverse fixes its successive coefficients uniquely, (4) gives its correlators, and (5) identifies them with the input. This proves sufficiency within the specified EFT. For example a measured tree contact and the nonlocal loop response quadratic in it cannot be chosen independently. A linear span with arbitrary coefficients misses this restriction.

## Singularities and a nontrivial integrated check

Equations (2) and (4) specify analytic germs, not just lists of candidate discontinuities. To see their singularity prescription explicitly, order the times on each half contour and rotate the damped intervals. Free kernels are exponentials. Differences of ordered times give integrals $`\int_0^\infty t^b e^{-Et}dt=\Gamma(1+b)E^{-1-b}`$, where $E$ is the sum of energies crossing that interval. Polynomial time numerators expand in the intervals. For logs use auxiliary exponents on the original times and differentiate at zero, or keep the convergent ordered integrals. Internal magnitudes are lengths of sums of momenta. Use (4) before deciding whether a singularity survives. At loop level continue the regulated momentum contours from positive external lengths. Apart from explicit external powers and endpoint terms, loss of analyticity requires a nondeformable pinch or failure of uniform convergence at an integration boundary. On a uniformly dominated deformed contour holomorphy follows by integration. Potential singularities need not all survive. Equations (2)–(5) fix their actual germs and subtractions without postulating a polylogarithmic alphabet.

For a check take $V=\lambda X^4/4!$ in the time-independent rescaled theory, with the tadpole mass tuned away. Suppress $\hbar$ and amputate the factors $`1/(2k_i)`$. The tree answer is $-2\lambda/K$. For the bubble in the $`12|34`$ channel set $`A=k_1+k_2`$, $`B=k_3+k_4`$, $K=A+B$, $`P=|\mathbf k_1+\mathbf k_2|`$. Gluing the two half lines gives the full Euclidean kernel $`e^{-q|t-t'|}/(2q)`$ by Gaussian composition. Writing $`q'=|\mathbf q+\mathbf P|`$ and $C=q+q'$, split the two times according to equal or opposite signs. Their integral is

$$
 \int_{\mathbb R^2}dt\,dt'\,e^{-A|t|-B|t'|-C|t-t'|}
 =\frac{2}{K}\left(\frac1{A+C}+\frac1{B+C}\right)
  +\frac{2}{(A+C)(B+C)} .
$$

In $`d^3q/[(2\pi)^3\,4qq']`$ change angle to $q'$ and integrate $q$ from $`(C-P)/2`$ to $`(C+P)/2`$. This leaves $`dC/(16\pi^2)`$ for $C\ge P$. Subtract $`(4/K)\int_0^\Lambda dC/(C+\mu)`$ inside the spectral result with the same upper cutoff. Its lower endpoint is zero so it is a local quartic shift. With symmetry factor $1/2$ the finite channel is

$$
 \frac{\lambda^2}{32\pi^2}
 \left[
 \frac2K\log\frac{\mu^2}{(A+P)(B+P)}
 +\frac{2}{B-A}\log\frac{B+P}{A+P}\right].
$$

Add the two permutations and the independent finite local shift $-2\delta\lambda/K$. There are actual logarithmic thresholds, a total-energy pole and a removable divided difference at $A=B$ for generic $A+P$, where the second term tends to $`2/(A+P)`$. The three explicit scale derivatives cancel the scale derivative of the tree result for $`\mu\,d\lambda/d\mu=3\lambda^2/(16\pi^2)`$ in this scheme. [Independent quadrature](check.py) checks both time and spectral integrals including coincident sums.

## Relation to previous work

The evolution method is established in [On the time evolution of cosmological correlators](https://arxiv.org/abs/2009.07874). See also [cosmological cutting rules](https://arxiv.org/abs/2103.09832), [all-loop signal factorization](https://arxiv.org/abs/2308.14802), [wavefunction renormalization](https://arxiv.org/abs/2603.08794) and the [cluster bootstrap](https://arxiv.org/abs/2603.08670). Our construction combines a bounded-valence source recursion with a quotient and a common real polynomial test on **glued** data. It does not claim that symmetries alone determine the time dependence of arbitrary Wilson functions, or classify gravity and spinning sectors.

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
