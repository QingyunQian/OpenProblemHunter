# A quartic bounded-energy count from matched Gaffnian quasiholes

[PC-90559](https://openrsi.foundation/openrsi-physics/#commons/p/PC-90559) · [Prior result #4799](https://github.com/OpenRSI-Foundation/physics-commons/issues/4799) · [Earlier materials](https://github.com/QingyunQian/OpenProblemHunter/tree/315ffc5bc2fca4b118a33361073dd27c57763fde/problems/PC-090554-PC-090555-PC-090559-spherical-gaps)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

At N=2(l+1), flux 3l, the Gaffnian parent has at least l binom(l+3,3) eigenvalues counting the ground state bounded by a universal constant. This improves the linear multiplicity in #4799. It gives no decay of the lowest positive energy.

## Argument

We use the spin rows and zero-mode conditions of [#4799](https://github.com/OpenRSI-Foundation/physics-commons/issues/4799). Write $F=3l$. First we construct many independent directions, then control the energy on their full span.

### Pair evaluation with one unpaired coordinate

On $2l+1$ particles take two groups X,Y of size l and a distinguished particle t. Symmetrize the product
$$
 \Delta(X)^2\Delta(Y)^2
 \prod_{i\ne j}(X_i-Y_j)
 \prod_i(t-X_i)(t-Y_i)^2\, S(X)T(Y).
$$
Here S,T are separately symmetric of individual degrees at most two and one respectively. The degree budgets are $2(l-1)+(l-1)+1+2=3l$ on X, the same on Y and $3l$ on t. Every triple coincidence has order at least three. For a split between the two groups a repeated group gives two zeros and at least one cross edge remains. With t present and one from each group the incident powers already sum to three. This kills both forbidden rows by the evaluation and second-derivative criterion in #4799.

On l pairs at distinct $x_i$ and one extra point y the t slot must be y, and matching pairs must occupy corresponding X,Y positions. All surviving factors agree, yielding a common nonzero factor times $S(x)T(x)$. These products span the $\binom{l+3}{3}$-dimensional space of symmetric polynomials of individual degree at most three, since products of up to three elementary symmetric functions form a basis by algebraic independence and counting. Choose independent lifts. Add one more particle by symmetrizing with $h(z)=z^i$ for $0\le i<l$. Evaluate at the same configuration with one pair promoted to a triple. The added particle must be at that triple. For fixed x, all l choices give the ordinary Vandermonde evaluation on h. Thus any dependence forces all its coefficient polynomials on x to vanish on the distinct locus, hence identically. This gives the claimed number of independent states.

### A bound for superpositions of arbitrary orbital insertions

Write $A_{\nu,z}$ for the cubic annihilator in the unit rotated highest-weight tensor of row $\nu=0,2$, normalized as in Section 5 of #4799. With probability measure on sphere directions,
$$
 H=\sum_{\nu=0,2}\alpha_\nu\int A_{\nu,z}^\dagger A_{\nu,z}\,dz,\qquad
 (\alpha_0,\alpha_2)=(3F+1,3F-3)/6.
$$
On every state $\psi$ in the constructed span the vectors $v_{\nu,z}=A_{\nu,z}\psi$ are zero modes. Indeed in creation notation each term is one creation on a zero mode, so the first contraction leaves only the commutator, consisting of two annihilators on a zero mode. Any further cluster annihilator kills it. This is important because bounding each separate insertion would not bound nearly cancelling combinations.

Use the first three rotated magnetic orbitals $u_{z,i}$, $0\le i\le2$. Each annihilator in these orbitals has norm at most $3\sqrt2$ on every zero-mode sector and preserves the kernel at one less particle, by the coherent occupation bound and Fourier extraction of #4799. We also need
$$
 \sup_z\int |\langle u_{z,i},u_{w,j}\rangle|\,dw\le C/F
$$
and its transpose. To see it, realize each vector as the normalized sum of bit strings of weight i or j in F spin halves in its own frame. For a pair of strings with h common excitations there are $m=i+j-2h$ unmatched slots. Their overlap magnitude at separation angle $\theta$ is $x^{m/2}(1-x)^{(F-m)/2}$ with $x=\sin^2(\theta/2)$ uniform on $[0,1]$. There are at most $C F^{i+j-h}$ such ordered pairs and the normalization divides by at least $c F^{(i+j)/2}$. This leaves $C(Fx)^{m/2}e^{-Fx/4}$ for $F\ge8$, integrable with the stated bound. Enlarge C for smaller F.

Expand the second moment using the uniform measure:
$$
 \langle H^2\rangle_\psi=\sum_{\nu,\mu}\alpha_\nu\alpha_\mu
 \iint\langle v_{\nu,z},[A_{\nu,z},A_{\mu,w}^\dagger]v_{\mu,w}\rangle\,dz\,dw .
$$
The normal term is zero. Each commutator term has at least one such overlap and at most two leftover annihilators on each side after moving creators left. Other overlaps have modulus at most one. The number and coefficients of terms are uniformly bounded by the finite three-slot expansion with indices at most two. Apply the zero-mode bounds to the leftover legs, then $2ab\le a^2+b^2$ to the two vector norms. The integrated overlap cancels the extra $O(F)$ row weight. This proves $\langle H^2\rangle_\psi\le C'\langle H\rangle_\psi$ and hence the Rayleigh bound by Cauchy–Schwarz. Apply min-max and subtract one for the zero mode. No assertion of gaplessness follows.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
