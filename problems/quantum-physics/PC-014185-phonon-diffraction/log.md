# Work log for PC-14185

I kept translational recoil through the partial trace. An odd vibrational amplitude need not leave an observable internal coherence when its outgoing kinetic energies do not overlap the elastic ones. Pairing translated energy bands restores that overlap.

Run `python3 verify.py`. Rational interval tests verify the cone and form-factor bounds. The 1,536 two-band checks cover positivity and dephasing identities for reduced states. No numerical model of a particular material is used.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
