"""Research note at the exterior-power construction. No search over alpha."""
print("Use m fermion slots at B and D, one at C. A purifies the whole (2m+1)-wedge.")
print("BC and CD have flat rank binom(d,m+1), versus d*binom(d,m) on a diagonal target.")
print("Use that the signed permutations on V twirl the (2m+1)-wedge exactly, to prepare any state in A tensor that wedge by finite LOCC.")
print("Take Phi = EPR_AC tensor eta_BD in wedge 2m. (2m+1)P Phi=Phi-sum Swap_{iC} Phi.")
print("Each correction has a cheap AB or AD cut, rank <= binom(d,m-1), and is prepared along a 3-edge path.")
print("Highly entangled eta could use Steiner systems. Simpler: Haar in the wedge gives expected purity <=2/binom(d,m), so filter to a constant fraction of full rank at constant probability.")
print("One coherent erasure with probabilities 1/2 and 1/(4m) suffices. Main cost ratio O(m^(2alpha-1)). Take d large after m. Thus no order in the entire open window.")
