# An all-depth amplitude-damping regime on repeated matchings

For every fixed $0<\gamma<1$, including arbitrarily small constants, I give a fixed continuous full-support two-qubit gate ensemble and a connected nearest-neighbor schedule such that the output with ordinary amplitude damping $\gamma$ after every gate admits a polynomial-time classical sampler at **every** depth. The ensemble and the constant repetition length are chosen for $\gamma$. Almost surely every individual two-qubit unitary is entangling. There is no access to the noise record.

The result covers, in particular, logarithmic-depth two-dimensional circuits on even tori. It makes no claim about the uniform Haar ensemble. For context see the [non-unital random-circuit problem](https://arxiv.org/abs/2612.01582) and [monitored simulation](https://arxiv.org/abs/2306.16455). The useful reset here appears only at the level of a repeated-gate slab.

## 1. An interior channel after alternating spin flips

On one wire write $q=1-\gamma$. Amplitude damping after an X gate maps the Bloch vector to $(\sqrt q x,-\sqrt q y,-qz+\gamma)$. Two steps give $(qx,qy,q^2z+\gamma^2)$. The fixed state $\tau$ has Bloch coordinate $z_*=\gamma/(2-\gamma)$ and least eigenvalue $m=q/(2-\gamma)>0$.

Write $J$ for the Choi state formed with a **normalized** maximally entangled input. After $2h$ ideal flip/damp steps the one-wire channel differs from replacement by $\tau$ in Choi operator norm by at most $q^h$. Indeed its Choi difference is the Pauli sum with coefficients $q^h,-q^h,q^{2h},-z_*q^{2h}$ divided by four on $X\otimes X,Y\otimes Y,Z\otimes Z,I\otimes Z$, respectively, with reference first.

On a pair set $\mathcal R(\rho)=\operatorname{Tr}(\rho)\tau\otimes\tau$, a product replacement. Its normalized Choi minimum is $m^2/4$. A slab of $2h$ occurrences of $X\otimes X$ with independent damping on both wires differs from $\mathcal R$ in Choi operator norm by at most $2 q^h$, by telescoping the tensor product. Replacing each unitary by one within operator distance $r$ changes the final Choi state in trace norm by at most $4hr$ by contractivity and the one-gate bound $2r$.

Set $\theta=1/64$. Take $h\ge1$ large enough that $4q^h\le\theta m^2/32$, and $r=\theta m^2/(128h)$. For any such near-flip slab with composite channel $\Phi$,
$$
 J(\Phi)-(1-\theta)J(\mathcal R)\succeq
 (\theta m^2/4-2q^h-4hr) I\succ0.
$$
Consequently $\Phi=(1-\theta)\mathcal R+\theta\Psi$ for a computable CPTP channel $\Psi$. Complete positivity follows from the displayed inequality and trace preservation by subtraction and rescaling. This avoids assuming that a single amplitude-damping channel contains a positive reset component.

## 2. An iid distribution and a bounded-degree graph

Choose gates independently. With probability $\alpha=1/(256h)$ draw a full Haar unitary. Otherwise draw an absolutely continuous law supported in the radius $r/2$ ball about $X\otimes X$, for example a small Hermitian random rotation times the flip. This mixture is absolutely continuous and has full support. The sampler only needs the gates, not their mixture labels. Accept as near any gate certified to lie within $r$, using enough fixed precision to accept all those within $r/2$. A slab is good when every gate passes. For each good slab independently draw the above mixture of channels. Bad slabs retain their full channel.

Use layers of perfect matchings, repeating each matching $2h$ times before changing it. In two dimensions cycle the two horizontal and two vertical offsets. The schedule is geometrically local and its union connected once these offsets have occurred. In a slab mark a pair vertex active if its channel is not replaced. Under the joint law of circuits and sampler coins these events are independent across vertices, with probabilities at most
$$
 s=\theta+2h\alpha=3/128<1/16.
$$
Pair vertices in successive slabs sharing a wire are neighbors. This graph has maximum degree four. A replaced vertex traces out both inputs and emits two independent states. No wire or shared random label passes between the incident components. The remaining active components therefore suffice for exact simulation conditional on these coins.

An incomplete last slab can be treated as a layer of final pair measurements with arbitrary pair channels. For connectivity, join its two predecessor vertices directly along that pair, when distinct. This uses at most one edge per terminal wire in place of a forward edge, so the maximum degree is still at most four. If one or both predecessors are replacements the corresponding input is a known independent state. With no complete slab the entire network is a matching.

## 3. Complexity

A connected set of $k$ vertices containing a specified root can be encoded by a depth-first walk of $2(k-1)$ steps, with at most $4^{2(k-1)}$ choices. In a graph of $M$ slab vertices the probability that any active component reaches size $k$ is at most $M(16s)^k$ by the union bound. Abort and output an arbitrary string above $k=O(\log((M+2)/(\epsilon\delta)))$ chosen to make this at most $\epsilon\delta/2$. By Markov's inequality on the conditional abort probability, at least $1-\delta$ of circuit instances have conditional error at most $\epsilon/2$ from aborts. Every remaining component can be simulated by density matrices on $O(k)$ wires, including partial traces into replacement vertices and final pair measurements. This costs $2^{O(k)}$ per component, polynomial in $n$, depth and both inverse tolerances.

For computable noise and input gates to adequate precision the channel arithmetic has constant dimension. The strict Choi margin tolerates rounding. Equivalently first replace each gate by a nearby exactly specified unitary at error $O(\epsilon/(n(d+1)))$ with a sufficiently small prefactor and extra precision relative to $r$. Classify with a buffer inside the radius $r$. The channel error adds by telescoping and the rescaling $1/\theta$ is constant. Compute the small-component output tables to total additional variation below the remaining tolerance by rounding to inverse-polynomial entry error divided by the table sizes.

The weak-noise limit is nonuniform: $h$ grows and the gate distribution concentrates near the repeated flip. The proof supplies no hard regime or general depth transition for all distributions.
