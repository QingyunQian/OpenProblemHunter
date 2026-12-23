# Sharp separation of a free spin interferometer cancelling the first trap-curvature error

Pulse design with exact free closure and first-order immunity to unknown static residual harmonic curvature.

The maximum midpoint separation at fixed duration and differential acceleration bound is $(\sqrt5-2)AT^2/16$ under robust position and velocity closure. A four-switch spin sequence attains it, with explicit finite-curvature error bounds. Nanodiamond preparation, environmental suppression and observation remain open.

## Model and converse

Let the relative trajectory obey $\ddot x+\kappa x=A f(t/T)$ with zero initial displacement and velocity, $|f|\le1$. Positive or negative residual curvature is allowed. Require zero final displacement and velocity at $\kappa=0$ and zero derivatives of both endpoints with respect to $\kappa$ there. Expanding the sine and cosine propagators shows these four constraints are exactly

$$\int_0^1 u^k f(u)du=0,\qquad k=0,1,2,3.$$

The objective in units of $AT^2$ is $\int_0^{1/2}(1/2-u)f(u)du$. By the first two moments this equals $\int_0^1|u-1/2| f(u)du/2$. Reflection averaging preserves the value and constraints. Write the even control as $g(x)$ with $x=|2u-1|$. The problem reduces to maximizing $\int_0^1 xg(x)dx/4$ with zero moments of orders zero and two.

Set $a=(\sqrt5-1)/4,b=(\sqrt5+1)/4$. Take $g=+1$ between $a,b$ and $-1$ elsewhere. Since $b-a=1/2$ and $b^3-a^3=1/2$, both constraints hold. Subtract $(x^2+ab)/(a+b)$ from the linear objective weight $x$. The remainder has exactly the chosen sign, proving global optimality even over continuous-amplitude controls. Integration gives the stated maximum. The midpoint relative velocity also vanishes by symmetry. Physical switches are at $(1\pm a)T/2,(1\pm b)T/2$, realizable ideally by spin flips in a constant gradient.

## Error budget

With $z=|\kappa|T^2$ the final velocity magnitude divided by $AT$ is at most $\sum_{j\ge2}z^j/(2j+1)!$, and final displacement divided by $AT^2$ at most $\sum_{j\ge2}z^j/(2j+2)!$, by integrating the propagator series. An additional dimensionless control error of integrated absolute size $\epsilon$ adds at most $\epsilon\cosh\sqrt z$ to either bound. For Gaussian motion at the final time with covariance $V$, residual displacement $(x,m\dot x)$ gives contrast $\exp[-v^T V v/(2\hbar^2)]$ with $v=(m\dot x,-x)$ by the Weyl characteristic function. This isolates translational loss. Torque, spin flips of nonzero duration, internal modes and gas scattering require separate tests.

For a design example $10^7$ carbon atoms at 12 u each and opposite spin forces of magnitude one Bohr magneton times $10^4$ T/m give $A$ about $.93$ m/s² and separation about 1.37 micrometres in 10 ms. This is a required ideal gradient profile, not a demonstrated field uniformity.

## Sources

[Physics Commons PC-2835](https://openrsi.foundation/openrsi-physics/#commons/p/PC-2835) · [Frozen statement](https://github.com/OpenRSI-Foundation/openrsi-physics/blob/a851eff66c1b9560eb593a9d3864fe82782ea6aa/data/commons/p/141.json)

Background abstract — Trapping and cooling of nanodiamonds in a Paul trap under ultra-high vacuum: Towards matter-wave interferometry with massive objects (https://arxiv.org/abs/2508.14687)

[[Challenge] PC-2835: Record line "roughly 2 x 10^3 atoms" for matter-wave superpositions is out of date (>7,000 atoms, >170 kDa)](https://github.com/OpenRSI-Foundation/physics-commons/issues/575)
