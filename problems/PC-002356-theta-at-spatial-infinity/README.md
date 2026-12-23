# PC-2356 | Three domains at spatial infinity

The component group of the transformations alone gives the wrong answer when the space of allowed gauge fields is changed at the same time. There is an explicit enlarged, connected group for which the old integer survives. We give the topological argument and the self-adjoint domain test. Statements about the continuum Hamiltonian are relative to existence of the usual local Yang–Mills dynamics. The domain construction is literal with a configuration-space regulator.

## Charges before topology

Use radial compactification to a ball $B$ with sphere $S$ of directions at infinity. Fix a point $p$ on $S$ to remove constant frame stabilizers. Use smooth fields and transformations or Sobolev completions with trace and continuous evaluation. The generator $\int_B\mathrm{tr}(E^iD_i\xi)$ restricts on Gauss' law to $\int_S\mathrm{tr}(\xi E^n)$ including the area density. Thus varying angular transformations can be null directions only if the corresponding charge variations vanish. With nonzero variable boundary flux they act as physical symmetries unless compensated by additional boundary fields. Finite energy alone does not set that surface term to zero.

A sufficient neutral sector on $\mathbb R^3$ takes a pure gauge angular leading connection and, in that frame, Cartesian $A=O(r^{-1-\delta})$, $E=O(r^{-2-\delta})$ for $\delta>0$, with corresponding differentiated falloffs and variations. The leading pure gauge is time independent in temporal gauge. Take compatible smooth asymptotic expansions. The symplectic integral with even an $O(1/r)$ variation converges as $\int^\infty dr\,r^{-1-\delta}$. The magnetic energy variation at infinity vanishes since $F=O(r^{-2-\delta})$. One may first use data pure gauge outside a compact set and compactly supported electric data, preserved at finite times up to growth of that set. See [Hamiltonian asymptotics](https://arxiv.org/abs/2006.07268) for issues in weaker falloff classes.

## The quotient calculation

Let $G=SU(N)$, $N\ge2$. Denote by $\mathcal A_0$ the affine space with zero limiting angular potential and by $\mathcal U_0$ transformations equal to the identity at $S$. Its components are $\pi_3(G)=\mathbb Z$ by collapsing $S$. The based action is free by parallel transport. Thus $\pi_1(\mathcal A_0/\mathcal U_0)=\mathbb Z$ by the bundle sequence. Equivalently quotient first by the identity component and retain the deck transformations. Allowing a direction-independent global rotation in the singlet sector leaves the winding character invariant.

Now impose only **flatness** of the limiting angular connection and call the field space $\mathcal A_f$. Enlarge to $\mathcal U=\{g:B\to G,\ g(p)=1\}$. It is contractible by contracting $B$ to $p$. Nevertheless

$$
 \boxed{\quad\mathcal A_f/\mathcal U\simeq\mathcal A_0/\mathcal U_0.\quad}
$$

Indeed a flat connection on the simply connected sphere has a unique based trivialization. Extend it to the ball using $\pi_2(G)=0$. Two extensions differ by a transformation identity on the sphere. Conversely two representatives with vanishing angular connection can be related only by a transformation constant on the sphere, hence based identity there. This is also a topological equivalence. Restriction of maps to the boundary has local sections, obtained by extending small Lie-algebra variations in a collar. Therefore the inverse constructed with local extensions is continuous in the quotient. Equivalently the field space now fibers with affine fiber over $\operatorname{Map}_*(S^2,G)$. Its fundamental group is $\pi_3(G)$, precisely the integer lost from the component count.

In particular, contracting a winding transformation with a moving boundary does not contract the corresponding loop in the quotient. Concatenate the original interpolating path with the moving-frame gauge orbit returning to the initial potential. Its boundary trivializations describe a loop of based sphere maps of that winding, up to orientation. The orbit segment projects to a point. This identifies the step that would fail in an argument using only Gauss' law and connectedness.

For comparison, if **all** boundary connections are allowed, the affine space and the based ball group are both contractible and the corresponding free quotient has trivial fundamental group. Assuming all such transformations are neutral redundancies and no extra sector is supplied, this quotient has no flat winding character. This is a different boundary problem. It also requires a well-defined variational principle. For example on a finite ball the covariant Neumann condition $n_\mu F^{\mu\nu}=0$ on the timelike wall removes the Yang–Mills surface variation and electric charge and permits variable tangential connections. One cannot infer this choice at infinity from the flat-boundary problem.

## Hamiltonian test and selection

On the first two quotients use the flat Hermitian line with character $n\mapsto e^{-in\theta_{\rm inv}}$. In a cut fundamental region both the wavefunction and its transported normal derivative obey the same unitary transition (opposite signs for **outward** normals). Thus the Green boundary pairing cancels. Cancellation alone would prove only symmetry. For self-adjointness use the closed semibounded form obtained by completing smooth compactly supported sections in the norm of

$$
 q[\psi]+\|\psi\|^2=\tfrac12\int(\|\nabla^{\rm flat}\psi\|^2+
                  \|B_{\rm mag}\|^2|\psi|^2)+\|\psi\|^2 .
$$

The metric and integration measure are the reduced kinetic ones. On a smooth finite-dimensional regulated orbit space the local covariant gradient is closable by integration by parts, as is multiplication by the nonnegative potential's square root. The Friedrichs operator is self-adjoint. Use the same choice at other ends for each character. Equivalently retain a winding coordinate in the cover, or restrict the line to finite-dimensional smooth configuration families in the quotient containing the generator loop. A regulator which eliminates that loop cannot test this domain choice. On the loop itself the domains reduce to the familiar quasi-periodic Laplacian with eigenvalues $(2\pi j-\theta_{\rm inv})^2$ for unit length. This last calculation checks the domain, not the four-dimensional energy spectrum.

The bare angular transformation need not act with a nontrivial phase in the enlarged description. Holonomy is carried by a line over configuration space. Requiring ordinary single-valued scalar wavefunctions **and** zero local flat connection in one global frame instead sets this holonomy to one. That is the extra selection. A local change of frame can trade a transition phase for a connection in the Hamiltonian, but cannot change a holonomy. Even CP invariance of the character would permit both $0$ and $\pi$ modulo $2\pi$.

Thus specifying admissible flux, limiting curvature and the quantum line or equivalent global domain is independent physical input. This comparison does not construct the interacting four-dimensional continuum Yang–Mills measure, establish a mass gap or predict a neutron dipole moment. For the motivation and competing prescriptions see [Ai et al.](https://arxiv.org/abs/2403.00747), [the strong CP review](https://arxiv.org/abs/2609.00620) and [Perspectives](https://arxiv.org/abs/2601.07165).

## Contributors

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver<br>
Huai-Ming Yu | Independent researcher | [https://github.com/hmyuuu](https://github.com/hmyuuu) | hmyuuu | solver

Text licensed under CC BY 4.0. See the [research record](trace/log.md).
