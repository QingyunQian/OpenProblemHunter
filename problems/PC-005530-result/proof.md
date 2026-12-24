# A pump-written Chern interface with a common-shift tolerance and finite flight bound

A lossless photonic coupled-mode construction with engineered differential shifts and a conditional small common-mode error bound.

At zero common shift the interface has unit velocity at the crossing, with an explicit finite-strip error. A common shift c retains the shared internal gap at the original probe for absolute c below one in this example. The same-sign Kerr case is outside this regime.

## Coupled modes and local measurement

Take two probe modes per resonator and a separate undepleted pump amplitude $`P`$. In the rotating frame include the number-conserving four-wave term $`-2 P^*P(a^*a-b^*b)`$ at each cell. This is the cross-Kerr channel of third-order mixing, with opposite differential shifts and other frequency conversions detuned. A common optical carrier can be taken arbitrarily high. Choose nearest-neighbor directed hoppings $`(\sigma_z-i\sigma_x)/2`$ and $`(\sigma_z-i\sigma_y)/2`$ acting on the forward neighbors and their adjoints backwards. With bare detuning $`-\sigma_z`$, local periodic completion gives

```math
d\cdot\sigma=\sin k_x\,\sigma_x+\sin k_y\,\sigma_y+(M+\cos k_x+\cos k_y)\sigma_z,\quad M=-1-2|P|^2.
```

In a homogeneous interior measure the finite-cell invariant by closing the two outgoing links to the cell with twists $`k_x,k_y`$. Use $`i\,{\rm tr}\,P_-[\partial_xP_-,\partial_yP_-]/(2\pi)`$ integrated over twists for the negative band at probe detuning zero. Pauli multiplication gives the degree of $`\hat d`$. The north pole has only the positive preimage $`(0,0)`$ for pump off and none for unit pump. Distance to zero is at least one in both cases, since $`|d|^2`$ is bilinear in the two cosines and minimized at corners. The local label is stable to twisted-cell perturbations of norm below one.

## Open finite strip

Take $`1\le x\le N`$, a periodic $`y`$ of large finite circumference $`L`$, and illuminate $`x<a`$. In a $`y`$ Fourier sector $`k`$ use the $`\sigma_y`$ eigenvectors $`(1,\pm i)/\sqrt2`$. On the positive spinor the forward hopping gives the negative spinor and backward hopping vanishes. Set $`q=1-\cos k`$, $`p=3-\cos k`$. The positive-spin profile

```math
u_x(k)=\begin{cases}p^{x-a}&x<a,\\ q^{x-a}&x\ge a\end{cases}
```

has eigenvalue $`\sin k`$ except for a single residual in the negative spinor at $`N`$ of magnitude $`q^{N-a+1}`$, by the recurrence $`u_{x+1}=-(M_x+\cos k)u_x`$. Its norm is at least one. At zero it is exact. There the opposite spinor at $`N`$ is also a zero mode. These exhaust the nullspace since the off-diagonal bidiagonal matrix with superdiagonal ones has rank at least $`N-1`$. The first derivative on the doublet is diagonal with entries $`+1,-1`$ from $`\sigma_y`$, so the other crossing runs back at the external edge. Continuous momenta can be probed by a boundary twist.

## Actual steering

Superpose normalized profiles with squared Fourier weights summing to one, supported in $`|k|\le w<1`$. Compare exact evolution to translating the initial packet in $`y`$ by time $`t`$ via Fourier phases $`e^{-ikt}`$. Orthogonality, Duhamel's integral and $`|\sin k-k|\le w^3/6`$ give norm error at most

```math
|t|\big[(w^2/2)^{N-a+1}+w^3/6\big].
```

One can use equal weights on consecutive allowed momenta centered at zero, phased to start at $`y_0`$ (the geometric sum has main lobe width of order $`1/w`$). For example $`w=0.05`$, $`L=8192`$, $`N=64`$, $`a=16`$ or $`48`$, $`t=1000`$ gives error below 0.021. Moving the written step changes the output lane by 32 sites. The same transverse input port at $`x=a`$ couples to the mode with power at least $`1/(1+1/3+(w^2/2)^2/(1-(w^2/2)^2))`$ in each sector. For fixed injection coordinates one can instead mirror the illuminated side about that port. Spatial reflection of the recurrence with the negative spinor then gives the opposite velocity and sends the packet to the other longitudinal output. No adiabatic switching assumption during propagation is needed.

## Common detuning and prior optical switching

Add $`c|P|^2 I`$ to the cell operator. The unit-pump domain now has frequencies $`c\pm |d(-3,k)|`$ and keeps zero in its **internal** gap precisely for $`|c|<1`$. More generally the half-gap $`\min_k |d(M,k)|`$ is one-Lipschitz in $`M`$ by the triangle inequality. For a change $`\Delta M`$ crossing a gap closure from a gapped initial mass, the final half-gap is strictly smaller than $`|\Delta M|`$. Hence $`|c|<|\Delta M|`$ is necessary for the same zero probe to lie in both internal gaps when the initial center is zero. It is not sufficient. The two onsite shifts $`c\pm\Delta M`$ must have opposite signs. If zero lies beyond both final bands it is outside the internal gap as well. None of this proves nonexistence of other interface resonances.

The perturbation of the finite device has norm at most $`|c|`$. Duhamel on the same initial packet adds at most $`|t c|`$ to the flight error stated above. For example at $`t=1000`$ a common shift at most $`10^{-5}`$ in magnitude raises the error bound by at most $`0.01`$. This estimate is sufficient, and need not remain useful throughout the shared-gap interval.

Leykam, Mittal, Hafezi and Chong (arXiv:1802.02253, Phys. Rev. Lett. 121, 023901) already analyze reconfigurable phases including pump-induced cross-phase modulation in coupled rings. The novelty claimed here is limited to the specified two-band Chern construction with a translated written step, analytic finite-strip residual, packet translation bound and common-shift tolerance. The earlier switching principle is not new here.

## Context and sources

In response to the [review of #6631](https://github.com/OpenRSI-Foundation/physics-commons/issues/6631), I add the common shift condition and credit prior pump-induced topological switching in coupled rings. The motivating work 2509.12651 routes with a non-resonant polariton reservoir. Here a third-order optical mixing term directly modulates the differential detuning, with a closed-form interface solution. The passive two-band hopping is the standard Qi-Wu-Zhang texture.

[Problem card](https://openrsi.foundation/openrsi-physics/#commons/p/PC-5530) · [arXiv 2509.12651](https://arxiv.org/abs/2509.12651) · [arXiv cond-mat/0505308](https://arxiv.org/abs/cond-mat/0505308) · [arXiv 1802.02253](https://arxiv.org/abs/1802.02253)
