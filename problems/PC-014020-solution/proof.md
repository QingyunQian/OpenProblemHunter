# Which implementation can an external tester rule out?

## Statement and quantifiers

There is **no** separator of the kind specified. Work with a realization in ordinary quantum mechanics on an acyclic spacetime network. This is precisely where the distinction arises between physical contacts and one use on a time-delocalised subsystem. Include every accessible port, the clock, path and vacuum degrees of freedom available to the experimenter, and every setting and outcome. Preserve the stipulated spacetime locations and trusted parts of the experiment.

By an ordinary multi-round strategy I mean a network of local operations on incoming carriers and private memories, sending systems through the permitted ports, with any initially allowed resources. Local maps can differ at different visits. Taking a fixed set of known maps, even ones satisfying special identities, is allowed. This is the unrestricted communication explanation one has to exclude in a device-independent test. In particular it need not be classical, measure the carriers, record which path was taken, broadcast the settings or use any additional channel. Settings are classical. There is no trusted *unknown operation* supplied behind the device boundary that must be used as a black box.

For each physically realized time-delocalised strategy $`D`$, there is **one** such ordinary strategy $`M_D`$, chosen independently of the monitoring protocol, such that

```math
\forall T,\ \forall h,\qquad \rho^{D}_{T,h}=\rho^{M_D}_{T,h}.
```

Here $`T`$ is any admissible external network, including adaptive interventions, and $`\rho`$ is the subnormalized state of its registers on a classical history $`h`$. This is equality of complete experiments, not a simulation of their unmonitored setting-outcome tables. In particular no extra conditioning on successful runs is used.

## Compilation on physical ports

1. Leave the monitored wires open. Use the physical spacetime realization *before* identifying any time-delocalised factors. Choose a topological ordering of the physical events. Keep incomparable local regions separate. The physical maps between successive cuts are ordinary quantum operations. Retain internal quantum wires across cuts as private memories and keep all external systems as ports. Local measurement records can be retained in registers. A classically supplied setting can be copied at its arrival and used as a program for subsequent maps in its future. Earlier maps do not receive that program. An external controller or shared infrastructure stays where it was.

2. For each local event implement its channel directly, for example using a Stinespring isometry followed by discarding the indicated environment. With a setting register use a controlled selection of these circuits. One can tabulate the local maps for each legal setting history. This compilation never queries a time-delocalised logical operation as a primitive. For example, if one contact evaluates a setting-dependent unitary, a later contact cancels it and another applies a modified gate, the corresponding physical gates can be built separately. Their numerical relation imposes no constraint on what circuits an untrusted manufacturer may install. In a coherent routing experiment compile the **whole** map, including coherences between empty and occupied modes. There is no classical visit test. When a purification is accessible it is an output port, not a discarded environment.

3. Even the physical memory representations can be changed. On each private quantum wire $`e`$ put an arbitrary unitary $`W_e`$ after its producer and $`W_e^\dagger`$ before its consumer. Absorb them into those maps. This gives a family of different local implementations. Keep all wires that can be intervened on unchanged. A private memory can be a collection of wires. No step combines spacelike events or moves information to an earlier time.

To verify this construction, connect an arbitrary tester, leaving any final reference untouched. Induct across the physical cuts. Initially the states agree. Assume equality up to the private wire frames on a cut, including the tester's quantum memory. At a device event the input frames cancel and only the new output frames remain, by channel equality tensored with the identity on the rest. At a tester event the same completely positive map for each recorded outcome acts on the same systems and commutes with the private frames. The induction works for trace-decreasing maps, with no renormalization. This proves the equation after tracing private systems. It also works for coherent testers by deferring their measurements. It covers joint tests on several runs by treating the entire interaction as the network, without independence assumptions.

In finite dimensions this is equivalently equality of the open strategy tensors before any tester is connected. The proof also applies to normal channels with arbitrary memory on finitely many cuts. If a protocol is specified by consistent causal truncations, implement its physical evolution on all the cuts, keeping its memory and taking identity frames where needed. The equality holds on each finite prefix, hence on the generated history sigma algebra and on limits of those tests. The construction does not assert a spacetime realization of an abstract cyclic process with no such realization supplied.

## Why a violation matters

The strategy just constructed is a communication implementation with exactly the original available directions and rounds. For a violation it cannot reduce to a fixed one-way ordering of whole parties. To see this, suppose the communication network could be ordered in that way. Joint outcome probabilities for a prefix would be independent of settings outside that prefix, by tracing out future trace-preserving maps and using free choices. The chain rule, with arbitrary conditionals for zero-probability prefixes, would yield a causal distribution. A random choice of such orders independent of the settings still gives one. More generally, a causal sequential choice of the next unused party gives the usual recursive causal decomposition.

In more detail, draw an arrow between distinct parties for any directed path from an event of one to an event of the other in the physical network, including paths through routing nodes and memories. If that graph were acyclic, a topological party order would give the prefix argument because no later setting could be in the physical past of a prefix outcome. A violation requires a cycle in this party graph. Since the fine graph is acyclic, the cycle uses a party at different physical events. Where external controllers mediate both directions, those directions are part of the communication network. This is the multi-round loophole. It need not allow perfect bidirectional signalling between a particular pair of settings and outcomes. The proof does not infer signalling on each available wire from the graph.

As an illustration, in a convention for the Lugano game the required outputs for independent fair bits $`x,y,z`$ are

```math
((1-y)z,(1-z)x,(1-x)y).
```

Any first party, even given its own bit, guesses its required output with probability at most $`3/4`$. A process supplying all three correctly with certainty therefore violates this causal bound. If a physical implementation supplies that score, the compilation supplies it with exactly the same monitoring statistics. Exchanging all three settings by an extra channel would give no such guarantee.

## Actual use versus an available description

There is a subtle issue of overlapping classes. The above equality is an inclusion of operational behaviors. A device in the unrestricted class can be deliberately fine-tuned. It may **also** admit a representation with one use on a time-delocalised factor. Demanding evidence against all unrestricted implementations already fails on this inclusion. To see why counting actual internal calls is even less accessible, consider the following strengthening.

At a private programming point replace a classical read of a deterministic setting source by two separate reads of the same source. Select the programmed strategy for the common value when they agree. On disagreement select another allowed local behavior, for instance a forced output bit, and keep a private disagreement flag. The comparison and the reads are local, after the setting has arrived. This can also be done with two copies of a private setting-controlled circuit preparing a bit. For every deterministic setting and every externally randomized choice of setting the agreement branch is certain. All external open maps are exactly as before. Yet as a circuit in the private source this implementation cannot be a single use. Replace that source counterfactually by two calls to the same memoryless preparation channel giving a fresh Bernoulli variable of parameter $`r`$ each time. The flag has probability $`2r(1-r)`$, impossible for a one-slot circuit, whose output is affine in the inserted channel by linear contraction. Even an outcome of a future nontrivial output register can be changed on disagreement. At a fixed test, its distribution for this replacement differs from the affine interpolation whenever the forced distribution differs from the average of the two diagonal distributions. Such a forced distribution can always be chosen for a nontrivial classical output. This extra example concerns an actual hidden interface. It is **not** needed to establish the presence of multiple physical carrier contacts, which comes from the physical compilation and the violation.

A promise of access to that private interface, a trusted operation oracle, or a specified internal decomposition would change the problem. Conversely, if “single use” means only that the observed family *admits* some one-slot factorization, no construction with the same complete family can turn that existential property false. Full process tomography could in principle test a specified representation constraint. It still could not exclude the ordinary implementation above. Defining the alternative by explicitly prohibiting every behavior that admits the desired representation would replace unrestricted device independence by a disjoint promise.

Finally, the equality gives a quantitative obstruction. If a tester accepts a particular cyclic realization with probability $`p`$, the supremum of acceptance over ordinary strategies is at least $`p`$, with the same score and acceptance jointly. On positive-probability accepted histories the conditional statistics agree as well. The distinguishing advantage is zero even if the monitoring is invasive. This does not apply to the task of certifying a more restrictive fine-grained acting-once condition in an acyclic test that does not retain a causal-inequality violation of all parties.

## Independent checks

The small check compares all open amplitude entries of a two-turn quantum strategy with those of a changed memory implementation, including arbitrary endpoint memory indices. It also enumerates the hidden two-read test and the first-party game bound. The proof is independent of these examples.

## Contributor

Qingyun Qian | The Hong Kong University of Science and Technology (Guangzhou) | [https://github.com/QingyunQian](https://github.com/QingyunQian) | QingyunQian | solver
