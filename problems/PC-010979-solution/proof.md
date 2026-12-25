# Finite Alice and Bob port charts for a three-visit Lugano circuit

**Partial result.** I add two clock-and-position controlled realizations and an explicit finite unitary between Alice and Bob history ports to the known three-visit circuit of Wechs, Branciard and Oreshkov and its time-stamped presentation in Example 6 of Salzger and Vilasini. The circuit, its violation of acting once and the causal game are prior work. The two charts have common exterior ports and reproduce the same contracted unitary on the prescribed reference inputs, with coherent access to Charlie's dilation and inverse. I do not identify Charlie's logical time-delocalized subsystems in these charts or establish a perspective localizing his logical operation.

The question expressly permits a relaxation of the fine-grained closed-laboratory assumptions. I use that option. This is an ideal finite quantum network in ordinary acyclic spacetime with clocks, movable stations, delay lines and coherent control. I do **not** give a one-visit implementation, a test against arbitrary multi-round causal networks, or a model of dynamical gravity. The underlying time-delocalized circuit is due to Wechs, Branciard and Oreshkov. The construction below equips the visits with two physically correlated reference systems and couples the routes to them. It also gives a direct check of the composed map even with private memories.

## Interventions and bare map

Let a bit wire and arbitrary finite private memory at each lab undergo a chosen unitary $`U_J`$. The whole dilation of an instrument is used coherently. All pointers are read only at the end. Charlie can run the same device forwards, backwards and forwards again, on the very same memory. In particular this is not access to the inverse of an unknown channel. All visits are scheduled independently of the classical choices of settings. The laboratory programs are local and may differ freely between labs. No intermediate Charlie record is exported.

For $`o=(a,b,c)`$ put

```math
w(o)=((1-b)c,\ a(1-c),\ (1-a)b).
```

Use the permutation from past bits $`p`$ and slot outputs $`o`$ to future $`o`$ and slot inputs $`p\oplus w(o)`$. Write $`J_{ij}=\langle i|U_J|j\rangle`$ as operators on the corresponding memories. The contracted matrix from $`p`$ to $`o`$ must be

```math
A_{a,p_1\oplus (1-b)c}\otimes
 B_{b,p_2\oplus a(1-c)}\otimes
 C_{c,p_3\oplus (1-a)b}.
```

Verifying this amplitude, even off diagonal in the input, avoids mistaking a classical simulation of the game for a process implementation.

First apply $`U_C`$ to the third wire. Use its output $`c`$ coherently to route the other two wires.

* On zero, do $`U_A`$, XOR $`a`$ into wire two and do $`U_B`$.
* On one, do $`U_B`$, XOR $`1-b`$ into wire one and do $`U_A`$.

Use a controlled router, with identity on the unused paths. Return all which-route information to blank using the unchanged control before any further operation on it. The first two factors above are now correct and the last is $`C_{c,p_3}`$. On the output sector $`a=0,b=1`$ the first two factors are precisely $`A_{0,p_1}\otimes B_{1,p_2}`$, **independent of the control**, for both branches. Run $`U_C^\dagger`$ unconditionally, flip the third wire just on that sector, then run $`U_C`$. On the complement this cancels. On the sector the last factor becomes $`C_{c,p_3\oplus1}`$, by the stated independence. This proves the identity for the entire matrix, including arbitrary initial correlations of the memories and external references. The order of the irreversible readout matters.

## Two clock and position systems

Here is one set of explicit spacetime coordinates. Time units can be stretched uniformly to implement transport by finite-speed nearest-neighbor swaps. There is a past slice at 0 and future slice at 20. A physical offset qubit $`s`$ can start in $`|+\rangle`$. It controls the displacement of Charlie's station and delays of his three visits. In the two charts, outside the middle window, Charlie is at $`x=3+s`$ during his laboratory intervals and the three visits are at $`1+s,14+s,17+s`$. The sector-controlled flip takes place at 16. The initial third wire can be routed out and back by a controlled swap chain, including its memory. His offset stays available for reversing the transport. Use smooth or piecewise linear excursions beginning and ending at a common dock, with the stated plateaus at visits.

At 3 the first Charlie output is available. From 3 to 13 use two arrays of synchronized reading registers, each with an origin station and a spatial scale. In the A chart the A station is at 0 and the B station at $`d_c=(-1)^c`$ during the middle visits. In the B chart these are $`-d_c,0`$. The pair of charts records the following **same** two intersections of signal and laboratory worldlines.

| $`c`$ | A visit in A chart | B visit in A chart | A visit in B chart | B visit in B chart |
|---|---|---|---|---|
| 0 | $`(8,0)`$ | $`(12,1)`$ | $`(4,-1)`$ | $`(8,0)`$ |
| 1 | $`(8,0)`$ | $`(4,-1)`$ | $`(12,1)`$ | $`(8,0)`$ |

Place the intervening XOR at the temporal and spatial midpoint in each description. For an explicit model take a spatial grid with half-unit spacing. In the A chart B's station departs the common dock at 3, reaches $`d_c`$ by 4, stays until 12 and returns by 13. Let this position be $`h_c(t)`$. Other stations and propagating systems transform with the same origin shift. The B clock reads $`g_c(t)`$ obtained by piecewise linear interpolation between the matched pairs of times in the table together with $`(3,3),(13,13)`$, ordered by their first coordinates. Extend by identity outside the window and put $`h_c=0`$ there. Both maps are strictly increasing, and each has the stated midpoint property. The B coordinate rule is

```math
(t,x)\longmapsto (g_c(t),x-h_c(t)).
```

Each frame localizes its own intersection and gives two times and two positions to the other one. The different **relative orders** cannot be removed by a common translation. Charlie's worldline also has coherent spacetime alternatives. Relabeling his three physical visits is different from localizing a single logical slot. I leave the latter question open.

### Physical coupling and reversible change of description

For specificity take an ordinary laboratory tick register with a shift at each microstep. Use two additional digital clocks and position registers on the station carriers. At the chosen ticks let the first read $`t,0`$ and the second $`g_c(t),h_c(t)`$. At each step from $`t`$ to $`u`$ advance the B register pair by controlled modular additions of $`g_c(u)-g_c(t),h_c(u)-h_c(t)`$. Advance the A clock by $`u-t`$. Before the branch exists and after it is erased the readings are common. Include all breakpoints and gate ticks and clear rational denominators by choosing finer units. Pick moduli larger than the ranges with signed positions offset into the register. These are unitary clock transports. A position register can literally be a single excitation on a rail of sites, with its translations realized by swaps. Private station data move with it. The same construction using $`s`$ moves Charlie. Copies of a computational routing control used at distant switches are made by coherent controlled additions and reversed before the corresponding control is changed. It suffices to pad each interval by enough microsteps for these round trips.

Use the actual readings as triggers. For A and B route the payload to the local station by address-controlled swaps and apply the local unitary at its own reading 8 on coincidence with the payload, identity on vacuum. The two paths bring the payloads at just the entries of the table. Equivalently, at a physical port $`x`$ the gate is $`I+\Pi\otimes(U_J-I)`$ with $`\Pi`$ the coincidence of the laboratory position, its clock reading and a live payload flag, all preserved by the gate. For Charlie the corresponding triggers use the delayed visit readings above and a forward or inverse port. The XOR and transports use the indicated intermediate ports. A path from port to port can use adjacent swaps followed by idle steps. Auxiliary routes carry vacuum back to their initial modes. The reference systems thus participate in the interaction. Changing a clock's initial reading while keeping the supplied signal route fixed can cause a missed gate.

No visit time or position is measured. At 13 both clocks are at 13, both origins at the dock, and the branch-dependent position and timing scratch registers are clear. This is essential because $`c`$ will be coherently mixed again. At 20 only the fixed clock advances and the retained offset remain on the reference systems. For either offset the induced operator on matter is exactly the matrix proved above, so any offset superposition is preserved, including its off-diagonal terms. One can check interference by recombining the two offset paths and testing $`X_s`$. For the middle superposition, the undo on the exceptional sector uses interference between $`c`$ paths. For example a Hadamard Charlie, $`p_3=0`$ and fixed $`a=0,b=1`$ yield the pure third-wire state $`H|1\rangle`$ there. Dephasing $`c`$ after the first call instead gives a maximally mixed third wire on this example.

### An explicit finite change of ports

Example 6, Eq. (69) of [Salzger and Vilasini](https://arxiv.org/abs/2605.08351) already represents the forward, inverse and forward Charlie interactions by time-stamped ports. The extra structure here is the correlated pair of station readings, the position-dependent interaction projectors, and a specified finite change of basis for two choices of origin and time. These are ideal digital reference devices in a background network. No claim about a unique physical realization of the chart transformation is needed.

Use time and clock registers modulo 23 and doubled spatial coordinates modulo 19. Denote a port by
$`p=(t,x,a,u,b,v,l,w)`$. The first pair labels the signal, the other three pairs give named clock and position registers for Alice, Bob and Charlie. These lower-case letters here are register values, independent of the earlier notation for outputs. In the middle, Charlie is docked in A coordinates, with clock reading the A time. It is a spectator clock. The same physical reading is carried over to the other description.

Use the following permutations on the time register, acting as identity on all other labels.

| input | 4 | 6 | 8 | 10 | 12 |
|---|---:|---:|---:|---:|---:|
| $`\pi_0`$ |10|12|4|6|8|
| $`\pi_1`$ |8|10|12|4|6|

Let $`D_c(t)=2(-1)^c`$ on these five labels and zero elsewhere. For the offset $`s`$, the unchanged third bit $`c`$ and the spectator matter and memory data $`m`$, define

```math
W|s,c,m;t,x,a,u,b,v,l,w\rangle
=|s,c,m;\pi_c(t),x-D_c(t),a,u-D_c(t),b,v-D_c(t),l,w-D_c(t)\rangle .
```

Each permutation preserves the five-label set. Reversing the sign of the shift and using $`\pi_{1-c}`$ therefore inverts it on **every** register vector. On multiple rail modes apply the induced permutation of the port factors, including vacuum. The offset is a retained qubit, never a sampled classical parameter. This unitary fixes the two boundary ports at 3 and 13 and all exterior ports even on arbitrary register values. The two unused times per branch complete a permutation. They need not be ordered. The populated edges in both charts remain strictly forward. The finite permutation agrees with the interpolating change above on the occupied event set. It does not demand a monotone bijection of all ticks of a finite grid.

### The B circuit

Write $`D(t)=(t,0,t,0,t,0,t,0)`$ for a dock port. In either chart start at $`D(3)`$, pass successively through the three entries in a row below and return to $`D(13)`$. The middle entry is the controlled XOR. All positions below are doubled.

| chart and control | first gate | XOR | last gate |
|---|---|---|---|
| A, 0 | A (8,0) | (10,1) | B (12,2) |
| A, 1 | B (4,−2) | (6,−1) | A (8,0) |
| B, 0 | A (4,−2) | (6,−1) | B (8,0) |
| B, 1 | B (8,0) | (10,1) | A (12,2) |

More explicitly the two B rows use the following triples of physical ports in the order $`(t,x,a,u,b,v,l,w)`$.

```text
0    (4,-2,8,-2,4,0,8,-2)  (6,-1,10,-2,6,0,10,-2)  (8,0,12,-2,8,0,12,-2)
1    (8,0,4,2,8,0,4,2)     (10,1,6,2,10,0,6,2)     (12,2,8,2,12,0,8,2)
```

On the actual B time slices, run Alice at 4 on branch zero, its XOR into wire two at 6, Bob at 8 on both branches, the inverted-control XOR into wire one on branch one at 10, then Alice on that branch at 12. All laboratory firings require clock 8 and position coincidence. Thus changing charts moves the common gate from Alice to Bob. Reversing the order of gates within a fixed branch would change the bare process and is not the question being tested.

For an edge from prescribed port $`p_j`$ to $`p_{j+1}`$ the controlled modular translation by $`p_{j+1}-p_j`$ is a unitary transport. On the routed input space the B transport sends $`Wp_j`$ to $`Wp_{j+1}`$ and the B gate acts by exactly the carried A gate, by the table and invariance of the clock and coincidence tests. These equalities intertwine each step including its matter output. Induction proves equality for any coherent superposition of routed inputs. If an intertwiner on all misinitialized ports is desired, use $`W T_A W^\dagger`$ for each B transport there and on the populated inputs. The simple B translations used in the test need only agree with this completion on the populated inputs.

For both charts the common outer circuit starts at $`D(0)`$. A Charlie encounter scheduled at $`t_0+s`$ uses all clocks at that time, the signal and Charlie at $`6+2s`$, and Alice and Bob docked. Translate first to this port for $`t_0=1`$, then to $`D(3)`$. After $`D(13)`$ use the corresponding inverse encounter for $`t_0=14`$, the flip at $`D(16)`$, the forward encounter for $`t_0=17`$ and finally $`D(20)`$. All are reversible conditional translations retaining the offset. They couple the reference registers to the actual trigger tests. This constructs two perspectives on a circuit with three physical visits. A subsystem identification of Charlie's single logical input and output and a possible localization or impossibility theorem for his perspective remain open.

## Records and the closed-laboratory obstruction

Choose independent uniform bits $`x_J`$ in private memories, swap them with each incoming bit, and read the memories at the end. With $`p=000`$ the future wires are $`x`$ and the records are $`w(x)`$. All three answers are correct with probability one. For a causal distribution the first party, chosen before the settings, has no information about the two remaining uniform independent bits, so can guess its prescribed answer with probability at most $`3/4`$. This is attainable for all three jointly by letting the first guess zero and the others exchange the needed settings in a suitable adaptive order. For example with A first, if $`x_A=0`$ let B answer zero and transmit $`x_B`$ to C, and if $`x_A=1`$ let C answer zero and transmit $`x_C`$ to B.

The ordinary directed network is acyclic. The **logical** Charlie laboratory uses three temporally separated live interactions, with access to the same memory even after the A/B outputs have been produced. This explicitly fails acting once, as anticipated by Salzger and Vilasini. The records cannot be used to reject ordinary multi-visit circuit models. Perfectly distinguishable labels and an acyclic common background are compatible with this construction precisely because of the permitted relaxation. No conditioning on successful paths, nonunitary deletion of records, closed timelike curve or one-use black-box inverse is invoked.

The new standard-library test represents the signal port, three station clocks and positions, the offset and six matter bits explicitly. It checks the inverse factor by factor and compares independently specified A and B histories through $`W`$ after **each** transport and gate. For complex Fourier gates with phases it tests all 128 input columns on the routed subspace, then a coherent superposition with a relative offset phase. The final amplitude comparison with the contracted formula checks for residual route records. Separate swap tests verify all eight game settings. Negative controls displace the clock or the station and use the wrong chart. The archived NumPy regression adds random private-memory tests of the contracted matter map alone.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
