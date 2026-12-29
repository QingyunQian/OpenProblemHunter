# An exact pressure-memory closure for cross-scale reconnection

## Form of the answer

A causal pressure closure exists if memory, known kinetic preparation and arbitrarily many precomputed coefficients are allowed. Here is one with **no evolved velocity-space or fine-grid variables in the fluid equations**. It gives an identity with a specified resolving Vlasov–Maxwell simulation for every box size, initial condition and finite number of explicit stages. Its offline construction can be extremely expensive. This distinction matters if the aim is a fast production model. Neither a short universal relaxation time nor an efficient truncation is asserted.

Consider periodic, nonrelativistic, collisionless two-species dynamics, in two or three space dimensions and three velocity dimensions. Use a spatial Fourier projection or a periodic mesh with a commuting coarse filter. Use a velocity Galerkin scheme retaining at least second moments and preserving the first two balance laws, for example tensor Hermite modes through total degree $p\ge 2$ with exact projection. There is no upper bound on $p$ or on the fine spatial resolution. Specify all preparations, e.g. a perturbed drifting Harris distribution, **before** generating any trajectory. Its discarded initial coefficients are constitutive parameters. Different beams at the same density and current can have different initial pressure gradients, so a prescription universal in those two instantaneous moments alone would already fail at time zero.

## Pressure and fields to be closed

Write $n_s=\int f_s$, $M_s=\int vf_s$, $K_s=\int vv^T f_s$ and use an overbar for the retained spatial modes. Keep
\[
 y=(\bar n_s,\bar M_s,\bar E,\bar B) .
\]
Take one fixed spatial filter for the linear terms, retaining the constant mode. Products below are the fine kinetic solver's projected products. In units with light speed, permittivity and permeability one, the fluid equations are
\[
 \dot{\bar n}_s=-\nabla\cdot\bar M_s,\qquad
 \dot{\bar M}_s=-\nabla\cdot\bar K_s+
 \frac{q_s}{m_s}\overline{n_s E+M_s\times B},
\]
\[
 \dot{\bar E}=\nabla\times\bar B-\sum_s q_s\bar M_s,\qquad
 \dot{\bar B}=-\nabla\times\bar E .
\]
These follow by integration against $1,v$ and spatial projection. For positive coarse density the effective pressure is
$m_s(\bar K_s-\bar M_s\bar M_s^T/\bar n_s)$, including subfilter streaming. The conservative formulation itself needs no division. We give kernels for **both** $\bar K_s$ and the filtered force. Using a pressure alone with products of the coarse means would generally violate the second equation.

For clarity the kinetic matrices needed *once* to construct kernels can be generated as follows. Use moments with polynomial generating function $\exp(\xi\cdot v-\sigma_s^2|\xi|^2/2)$ in the exponential series convention. The velocity multiplication matrix acting on the moment column is
\[
 (V_i f)_\alpha=f_{\alpha+e_i}+\sigma_s^2\alpha_i f_{\alpha-e_i},
 \qquad (D_i f)_\alpha=\alpha_i f_{\alpha-e_i}
\]
with missing indices set to zero. The kinetic RHS has streaming $-\sum_i\partial_i V_i f$ and force
\[
 \frac{q_s}{m_s}\left(\sum_i E_iD_i f+
 \sum_{i,j,k}\epsilon_{ijk} B_k D_i V_j f\right).
\]
The force sign follows by integration by parts. The raw second moment is the corresponding degree-two coefficient plus $\sigma_s^2 n_s$ on the diagonal. Together with Maxwell's equations these data specify a finite vector field $F(z)=A z+D(z,z)$ in the full coefficient vector $z$, with $D$ bilinear. A known additive drive is allowed. A larger moment cutoff changes only the matrices. The same algebra applies to other polynomial kinetic discretizations obeying the displayed balances.

## Eliminate the unresolved sector offline

Index all stages, including internal Runge–Kutta stages, chronologically. Any explicit method of this type can be written
\[
 z_j=z_0+\sum_{i<j} a_{ji} F_i(z_i).
\]
Coefficients include step sizes and preceding completed steps. Let $Pz=y$ be retained coordinates, $T$ a fixed injection with $PT=I$ and $Q=I-TP$. To construct the memory kernels introduce **independent commuting indeterminates** $Y_{i,b}$ for resolved stage $i$, component $b$. Form a coefficient table $w_{j,\alpha}$ indexed by monomials in the indeterminates. Use $\delta_{j,b}$ for the multi-index of a single variable. The recipe is
\[
 w_{j,\alpha}= Q z_0\,{\bf1}_{\alpha=0}
 +\sum_b T e_b\,{\bf1}_{\alpha=\delta_{j,b}}
 +\sum_{i<j}a_{ji}Q\left[A_i w_{i,\alpha}
  +\sum_{\beta+\gamma=\alpha} D_i(w_{i,\beta},w_{i,\gamma})\right].
\]
Add any known drive at degree zero. Missing entries are zero. The table is finite since degree is at most $2^j$ by induction. It is independent of the evolving coarse data. One can leave the initial unresolved moments as more indeterminates so a single table covers multiple preparations.

For every scalar component of the required outputs write its fine definition as $O(z)=Lz+C(z,z)$ and store **only scalar coefficients**
\[
 k_{O,j,\alpha}=Lw_{j,\alpha}+\sum_{\beta+\gamma=\alpha}
 C(w_{j,\beta},w_{j,\gamma}).
\]
Here $L$ includes the projection of the density-corrected degree-two Hermite moment for $\bar K_s$, while $C$ performs the known filtered products for the force. Include also magnetic and electric interpolation coefficients at diagnostic resolution if the rate diagnostic needs them. Discard the $w$ table. At run time use the following constitutive law in the coarse balances at every stage:
\[
 \boxed{\widehat O_j=\sum_\alpha k_{O,j,\alpha}
          \prod_{i\le j,b}(y_{i,b})^{\alpha_{i,b}}.}
\]
This discrete Volterra series is evaluated on the fluid history alone. It needs neither a supplied kinetic trajectory nor a remaining orthogonal evolution problem. In particular it is possible to compute one pressure component by scalar additions and multiplications only. No prediction of the reconnection rate is inserted in any coefficient.

## Reproduction and feedback theorem

Evaluate the generating polynomial $W_j=\sum_\alpha w_{j,\alpha}Y^\alpha$ on arbitrary fluid histories. The coefficient rule says exactly
\[
 W_j=T y_j+Qz_0+\sum_{i<j}a_{ji}QF_i(W_i).
\]
This identity proves causality and gives a factored evaluation option. Set $y_0=Pz_0$. If the coarse scheme agrees with the projected kinetic stages through $j$, induction gives $W_j=z_j$. All the output polynomials at that stage therefore equal their fine definitions. The displayed fluid balances then give $PF_j(z_j)$ componentwise. Applying the same stage coefficients proves agreement at $j+1$. This proves simultaneous agreement for **all** pressures, flows, fields and diagnostics. The coefficients of $Y$ in $Q D(TY,W)$ and $Q D(W,TY)$ explicitly carry resolved changes back to the discarded layer moments, with subsequent streaming and Lorentz forces returning them to the retained fluxes. Using a fixed pressure learned from an unperturbed history would lose this dependence.

For example in two dimensions let $B_\perp=(\partial_y\psi,-\partial_x\psi)$ with $\partial_t\psi=-E_z$ up to a spatial constant. At smoothly tracked critical points $X,O$ the derivative of $\psi(O)-\psi(X)$ is $E_z(X)-E_z(O)$, since the two spatial gradients vanish. Store the linear interpolation data for the fine $\psi,E_z$ fields as outputs, including any needed gauge convention for the zero mode. The same critical-point selection, differencing and upstream normalization therefore produce the same rate. When points bifurcate, use the same tie-breaking or flux diagnostic in both calculations. The same argument covers a three-dimensional field-line diagnostic by reconstructing its field inputs. Repeating the construction at any system size $L$, with the appropriate derivative matrices and initial coefficients, gives $R_{\rm closure}(L,t_j)=R_{\rm kinetic}(L,t_j)$ pointwise. Hence every finite-size comparison, and every converged limit along any specified sequence of resolving simulations, is inherited. This states the dependence relative to kinetic calculations as asked. No universal size-independent numerical rate or global regularity theorem for continuum Vlasov–Maxwell is required.

For a possible cost reduction normalize history variables by bounds $|y_{i,b}|\le b_{i,b}$. Dropping a set of monomials costs at most $\sum_{\rm dropped}|k_{O,j,\alpha}| b^\alpha$ at fixed history. For propagated errors let $F^{\rm red}_i$ be the exact history RHS, $\delta_i$ a uniform truncation error on the box and $L_{i,\ell}$ upper bounds on its partial Jacobian norms there, obtained by the same absolute sum after differentiation. The stage errors obey
\[
 e_j\le\sum_{i<j}|a_{ji}|\left(\delta_i+\sum_{\ell\le i} L_{i,\ell}e_\ell\right).
\]
Use boxes enclosing both histories, verifiable successively from the reduced stages and the bound. This is a checkable approximation criterion. There is no guarantee that many coefficients pass it.

## Independent implementation check and scope

The supplied small test uses two species, a periodic double current layer with a seeded island, three velocity dimensions, degree-four Hermite truncation, centered spatial differences and explicit midpoint stages. Only the lowest wave numbers of density, first moments and fields are retained. The code evaluates the kernels in factored form by re-contracting each history from its initial unresolved component for every stage. This saves expanding an enormous table in the test and deliberately uses fine temporary vectors. The separate reference advances every kinetic coefficient directly. The runs at $L=12,24,48$ compare all retained modes, reconstructed states, off-diagonal moments and an electric-field contrast between the two symmetry points. They check the elimination identity. These short small-grid checks alone would be inadequate to measure an asymptotic physical reconnection rate. The general comparison to resolving simulations is by the exact stage theorem.

The cost can exceed the parent simulation, especially with long memory or high resolution. The prescription solves the constitutive and feedback question with prescribed kinetic preparation. A transferable low-cost approximation independent of that preparation would be a stronger requirement.
