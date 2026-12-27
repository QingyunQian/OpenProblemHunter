# Independent checks and limitations

Run `python3 verify.py` with assertions enabled. Exact rational tests passed on 1,024 directed transitions including zero-frequency pairs. An additional even-parity test checks dependent syndrome labels. The small example tests the transition identities only. The temperature threshold in the proof comes from BDL and may need far more flag spins.

The ground space is extensively degenerate. The construction uses a particular admissible bath with additional local couplings at the same temperature. Robustness under arbitrary changes of this bath and cold initialization of the original Pauli Hamiltonian remain open here.
