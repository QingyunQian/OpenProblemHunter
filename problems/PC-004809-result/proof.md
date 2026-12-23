# Multiplicative sampling hardness on one connected Haar chain by sublinear planting

[PC-4809](https://openrsi.foundation/openrsi-physics/#commons/p/PC-4809)

Qingyun Qian and Huai-Ming Yu

## Improvement and scope

Yes. For every fixed a>0 an all-outputs multiplicative sampler with exceptional mass at most exp(−an) on the architecture below would collapse PH. The architecture is connected, nearest-neighbor and anticoncentrating. Only a small part of the chain is programmed in the reduction. No conjecture on shifted anticoncentration is needed.

## Argument

The two quantifiers used here are exponential reliability in the **total** number of qubits and relative accuracy simultaneously for every output. We do not claim hardness for additive error or a polynomial failure fraction. Compare the interpolation approach of [Bouland, Datta, Fefferman and Hernandez](https://arxiv.org/abs/2411.04566). Related question [#4153](https://github.com/OpenRSI-Foundation/physics-commons/issues/4153) asks about a prescribed grid and different error requirements. We use freedom to specify the architecture.

### A counting test with one output event

For a Boolean circuit on h input bits with s satisfying strings, and $0\le j\le 2^h$, form a Boolean predicate on h+1 bits. On branch zero accept the original satisfying strings, and on branch one accept integers strictly below $2^h-j$. Implement its sign reversibly with clean scratch and sandwich by Hadamards on those h+1 bits. The all-zero amplitude is $(j-s)/2^h$ by summing signs. This construction has polynomial size using classical reversible gates, phase flips and Hadamards. Toffoli gates admit fixed exact one- and two-qubit decompositions, and a one-qubit gate can be tensored with identity. Thus the probability is either zero or at least $4^{-h}$.

We recall the complexity step to be used below. On a fixed classical sampler description, the probability of an efficiently testable output event is a fraction of accepting random tapes. Stockmeyer approximate counting in randomized polynomial time with an NP oracle estimates this fraction to within factor two, with high confidence including zero, without waiting for the event to occur. See also the sampling reductions of [Aaronson and Arkhipov](https://arxiv.org/abs/1011.3245). If the equality test $s=j$ belongs to this class then a threshold comparison belongs to NP with such an oracle, by guessing j above the threshold and checking equality. Equivalently the exact counting function can be reconstructed by polynomially many threshold queries. By the relativized inclusion of BPP in the second level, this oracle stack lies at a fixed level of PH. Toda's theorem then collapses PH. The equality test itself need only have bounded error on each worst-case input.

### One fixed architecture

For sufficiently large n choose the largest even $t\le n^{1/8}$. Divide a chain into t active and $n-t$ padding sites. Start with a single gate across the cut. In the active interval perform $20t^2$ full alternating sweeps of the path edges, one even and one odd matching per sweep. Independently use $20n^2$ such sweeps in the padding interval. End on each interval with a matching covering all sites except possibly the last site of the padding interval. All locations carry independent Haar U(4) gates. The union of edges is connected. For the reduction take $n=t^8$ and choose even t polynomial in the input length, exceeding the gate count and width of the counting circuit plus h and a fixed constant. Adjacent swaps, one desired gate and undoing the swaps use at most $2t+1$ successive edge operations. An arbitrary edge appears once per sweep, so there is ample room for all gates. Target the bridge and all unused active gates to identity. In this ideal programming the active zero event has exactly the stated probability, regardless of padding.

### Second moment on the unconditioned architecture

On l sites write the collision observable on two copies as the sum of projectors onto identical computational strings. Averaging backward through the final perfect matching gives a positive sum of swap strings. Each matched pair contributes $(I+F)/5$, with F swapping that pair across copies. Indeed each of four columns has second moment $(I+F)/20$ by unitary invariance on the symmetric subspace. For an unmatched site bound its collision observable above by identity, increasing total trace by at most two.

Under a two-site Haar twirl, equal swap bits are unchanged and differing bits are replaced by $(2/5)(I+F)$. The latter follows by matching trace and trace against F in the two-dimensional commutant, since a one-site swap has both traces eight on the two-copy pair space. Coefficients remain positive with sum initially at most one. In each full sweep, every nonconstant string must encounter a differing pair before it can persist to the end, so nonconstant mass contracts by at least the factor 4/5 in the sense of an upper bound. Constant strings never create nonconstants. To control the two constant coefficients one needs both trace invariants.

For precision, the full swap on l sites has trace $2^l$, not $4^l$. To bound **both** coefficients, also use trace against the full swap, preserved by the same twirls. The initial two traces are at most $2\cdot2^l$. Adding them gives the rigorous sum bound $4\cdot2^l/(4^l+2^l)$, or $2\cdot2^l/(4^l+2^l)$ with no unmatched site. This joint-trace argument supplies the bound needed here. After the sweeps the operator norm is at most $5\cdot2^{-l}$ since every permutation has norm one. The two independent intervals therefore have joint expected collision probability at most $25\cdot 2^{-n}$ even on a state entangled by the bridge. This verifies anticoncentration at the actual, untilted Haar law.

### Change of measure and decision

Let G count all active and bridge gates, $G=O(t^3)$. Draw these gates by taking independent complex Gaussian four-by-four matrices conditioned entrywise to real and imaginary intervals of radius $\delta=2^{-10t}$ about the corresponding target entries, then using QR with positive diagonal. One can use uniform draws in the boxes instead. The Gaussian density there is bounded below by an absolute positive constant, so the latter law has likelihood ratio at most $(C/\delta)^{32}$ relative to a standard Gaussian per gate. Its pushforward has the same bound relative to Haar. Gram–Schmidt in fixed dimension near an orthonormal frame gives operator error $O(\delta)$, uniformly by compactness. Padding gates retain their original law. The whole likelihood ratio is at most $\exp(O(t^4))=\exp(o(n))$. Consequently the exceptional set of any hypothesized sampler still has probability $o(1)$.

By telescoping products of unitaries the active-zero probability changes by at most $O(G\delta)$, less than $4^{-h}/100$ for large t. This is an event, so relative error for every full string implies the same relative error for its sum. Run the sampler at tolerance at most 1/10. The factor-two counting estimate is below $4^{-h}/5$ in the equality case and above it otherwise, except with small probability over the draw and the counting coins. This proves the required collapse. Small lengths may be padded further.

### Finite descriptions

We use the usual bit model for Haar sampling, with polynomial-precision rounded gate entries supplied to the algorithm and the target defined by the underlying Haar gates. The argument also works with polynomially many requested bits of the entries. Simulate to the description precision plus $O(n^2)$ guard bits. Under the original law each real coordinate has bounded density, so a union bound over rounding boundaries and coordinates costs at most a polynomial times $2^{-\Omega(n^2)}$ before the likelihood ratio. This remains negligible after tilting. Gaussian QR can be computed to this precision in polynomial time except on a negligible set. Conditional on previous columns a fresh Gaussian column has exponentially small probability of distance below $2^{-n}$ from their span by projection onto one normal direction. Gaussian magnitudes above $2^n$ are negligible too. Four normalizations therefore lose only $O(n)$ extra bits. Uniform-box QR is uniformly conditioned. Gaussian draws can use the polar transform of two uniforms, truncating exponentially small tails. Thus a discrete implementation couples to the ideal rounded inputs with vanishing failure, with no assumption of continuity of the sampler itself.

## Reproducibility

Run `python3 check.py` here. The test checks finite examples or numerical consequences. The argument above carries the general claim.
