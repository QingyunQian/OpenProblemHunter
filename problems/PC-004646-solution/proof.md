# Two yields in a field-assisted orientation-locked FCC suspension

The full particle stress and balancing applied field torque are reported below and in torque.txt. Stress is nonsymmetric in the sticking interval. The modulus and Hessian assume the body axes remain locked.

[Review](https://github.com/OpenRSI-Foundation/physics-commons/issues/9007#issuecomment-8102872134) identified the required external torque and estimated a reduced homogeneous modulus near 0.8 on relaxing a common rotation without prestress. That estimate concerns a different constraint.

## Interaction and preparation

Here is a candidate with a local history variable for each of two coatings on a particle. The model is for a single loading ramp. The particles are orientationally locked (for example, by uniform aligning fields fixing two body axes). The fields provide no positional pinning. Orientation locking permits a contact to transmit tangential forces without simulating a rolling degree of freedom. This is important to the result.

Use a hard core of diameter $`.80`$, surrounded by a collapsible, sticking mechanical shell of diameter 1 and a weaker, sacrificial **noncontact** attraction at center separation $`d_0=1.015`$. Each particle starts with both coatings intact.

1. For a pair with both weak coatings intact, use a central well of stiffness $`.1`$ about $`d_0`$. Initially neighbors belong to the well. One can take it to be $`\tfrac12(.1)[(r-d_0)^2-.005^2]`$ within $`|r-d_0|\le.005`$ and zero outside. When an occupied well reaches either rim, deactivate the weak coating at both ends irreversibly, removing their weak interactions. This models cooperative loss of a surface layer. No weak force operates at contact. The well can represent an osmotic interaction across solvent.
2. For intact mechanical shells, on first inward crossing of $`r=1`$ store the current separation vector $`d_*`$ in the locked frame. The sticking contact energy is $`|d-d_*|^2/2`$ for current separation vector $`d`$. The positional Hessian is the identity. This is an equal-stiffness normal and tangential elastic contact with a fixed rest frame. Keep it while compressed. At $`|d-d_*|=.05`$ the shell fails at both incident particles, removing all their shell contacts permanently. For completeness remove any unfailed contact upon outward exit at $`r=1`$. No such exit occurs on this ramp.
3. Update all simultaneously triggered sites from the same pre-break configuration. Damage is dissipative. For the weak bonds one can account for the negative well offsets by assigning an intact coating a positive stored chemical energy sufficient for the loss of its wells, e.g. $`12(.1)(.005)^2/2`$ per particle on this trajectory. Energies reported in the simulation are elastic strain energies only. The two coating changes depend solely on local deformation, with no trigger on imposed strain.

The hard core is inactive on the trajectory. After shell failure it remains as the only steric repulsion. The model is idealized and requires neither frictional Coulomb sliding nor thermal activation. Its feasibility as a particular chemistry is a separate issue.

## Periodic strain-controlled simulation

Use an FCC crystal in a solvent, with primitive vectors $`(0,1,1),(1,0,1),(1,1,0)`$ times $`d_0/\sqrt2`$ and $`n^3`$ periodic cells. The shell volume fraction is $`.7081341`$, below FCC contact. For $`p=(1,1,1)/\sqrt3`$, $`q=(1,-1,0)/\sqrt2`$ use shear axes $`e_x=(p+q)/\sqrt2,\ e_y=(-p+q)/\sqrt2`$ and complete a right-handed frame. In this frame shear by $`F=1+\gamma e_x e_y^T`$ at fixed volume up to $`.14`$. Use overdamped drag relative to the sheared solvent, no additional noise, and quote particle stress only. Start at rest relative to the flow.

Each site has opposing bonds of every occupied type, including opposite stored vectors. Hence all particle forces cancel on the homogeneous trajectory even at a damage update. The affine motion solves the overdamped equations with every position free. Event integration thus needs only the affine bond trajectories and local thresholds. The [simulation](check.py) computes these events, reconstructs the periodic positions and forces and diagonalizes the full positional Hessian for $`n=4,6,8`$. The next neighbor shell and above stay beyond $`\sqrt2 d_0(1-.14)>1.1`$ by the reverse triangle inequality.

Use one representative of each opposite pair. The six directions are the three primitives and their cyclic differences. With $`v=d_0^3/\sqrt2`$ the volume per site, particle shear stress and pressure are

```math
\sigma=\frac1v\sum_j \partial_{d_x} U_j\, d_{j,y},\qquad
 P=-\frac1{3v}\sum_j \nabla_d U_j\cdot d_j .
```

The three difference directions lengthen. The three primitives shorten and are still shortening at the last failure. All active shell forces have compressive normal projection.

| strain or event | mechanical contacts per site | shear stress | pressure |
|---|---:|---:|---:|
| 0 | 0 | 0 | 0 |
| .00982819, just before weak failure | 0 | .00065427 | −.00000556 |
| after weak failure through .04502081 | 0 | 0 | 0 |
| .07101806, second contact direction enters | 4 | .012074 | .003739 |
| .08567956, third direction enters | 6 | .019907 | .007145 |
| .10 | 6 | .044848 | .011206 |
| .13034351, before shell failure | 6 | .097695 | .019026 |
| after shell failure | 0 | 0 | 0 |

The first peak comes entirely from the separated colloids. At the first rim crossing each particle loses its weak coating and the initial structure sheds all restoring stress. No touching pair has yet appeared. The first mechanical contacts form at $`.04502081`$ and the last family necessary for rigidity forms at $`.08567956`$. The first shell rupture is determined by minimizing $`\gamma_j+.05/|d_{j,y}|`$ over the three birth strains $`\gamma_j`$. The failing family touches every particle, so the network and shear stress collapse together. Both drops dissipate stored strain energy and neither layer is restored by reversing the strain.

## Field reaction and full stress

Use tensile-positive Cauchy stress in the instantaneous shear frame. The first index is the force component. With one representative per opposite bond pair the particle contribution and the applied constraint torque per volume are
$$
 \Sigma=\sum_j\nabla U_j\otimes d_j/v,\qquad
 \tau_{\rm field}=-\sum_j d_j\times\nabla U_j/v
 =(\Sigma_{yz}-\Sigma_{zy},\Sigma_{zx}-\Sigma_{xz},\Sigma_{xy}-\Sigma_{yx}).
$$
Indeed an infinitesimal common body rotation rotates each stored vector by $\delta\theta\times d_*$. The contact torque on the body axes summed per bond is $d_*\times\nabla U=d\times\nabla U$. The field constraining those axes must supply the opposite torque. A central well has symmetric stress and zero torque. With intact shell contacts only, $\Sigma$ has just the first row, given exactly by $\sum_{j\ {\rm active}}(\gamma-\gamma_j)d_{j,y}d_j^T/v$, with all other entries zero. This and the central-force expression above specify the tensor at every point on the ramp. Both vanish after each complete failure until new contacts form.

| strain | $\Sigma_{xx}$ | $\Sigma_{xy}$ | $\Sigma_{xz}$ | $\tau_y$ | $\tau_z$ |
|---:|---:|---:|---:|---:|---:|
|.060|−.00653949|.00695690|−.00695690|.00695690|.00695690|
|.080|−.01750309|.01687246|−.01543716|.01543716|.01687246|
|.100|−.03361919|.04484769|−.01756372|.01756372|.04484769|
|.13034351 left limit|−.05707855|.09769524|−.01756372|.01756372|.09769524|

Here $\tau_x=0$. [torque.py](torque.py) checks the two torque expressions and prints [full tensors](torque.txt), including the weak branch. Run it with the same environment as check.py. Stress excludes the external apparatus. A rotation of positions alone changes the vector mismatch with the locked axes and generally costs energy. Even the homogeneous modulus below is for those fixed axes. With normal springs only, ignoring prestress, a Bloch wave varying along just one primitive index sees a rank-one stiffness and two zero polarizations. Thus six geometric contacts do not establish this rigidity without tangential constraints.

## Rigidity test

The displacement Hessian of each sticking bond on its relative coordinate is exactly $`I_3`$. After the weak coating is gone, $`m`$ active primitive directions give $`n^{3-m}`$ connected components and $`3n^{3-m}`$ zero modes. In particular finite stress in the intermediate chain and layer stages alone would give a false positive. For $`n=8`$ the measured nullities at $`.02,.06,.08,.10`$ and immediately after final failure are $`1536,192,24,3,1536`$. At $`.10`$ the smallest positive eigenvalue is $`.58578644`$.

For the full contact network the Bloch eigenvalues are $`4\sum_{\alpha=1}^3\sin^2(\pi k_\alpha/n)`$, each threefold. This leaves precisely translations. The incremental shear modulus is $`\sum_{j=1}^3 d_{j,y}^2/v=1.7416423`$. It survives relaxation since mixed strain–particle derivatives vanish by opposite-pair cancellation. More generally the elastic form on a homogeneous increment $`H`$ is proportional to $`\sum_{j=1}^3|H d_j|^2`$, strictly positive for nonzero $`H`$ because these vectors span space. Thus system-spanning rigidity and a finite modulus coexist with positive pressure through the open jammed interval.

As a pre-yield stability check the code samples the weak-lattice Bloch Hessian on 101 strains at each of the three simulated sizes. Its smallest nontranslation eigenvalue exceeds $`.029`$. For $`r\ge1.01`$, $`|\partial_\gamma d|\le1.015`$, the bond Hessian $`.1[I-(d_0/r)(I-\hat d\hat d^T)]`$ changes at norm rate below $`.4`$ by differentiation. Six Bloch weights are each at most four, so nearest-sample interpolation costs less than $`.00048`$. There is no unresolved weak-stage instability for these cells.

This establishes the requested sequence in an ordered, orientation-constrained, damageable colloidal model. All three events occur in the same loading history. No claim about disorder tolerance or ordinary freely rotating spheres is needed.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
