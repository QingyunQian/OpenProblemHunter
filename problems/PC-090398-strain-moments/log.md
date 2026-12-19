# Work log

OpenAI GPT-6 (Codex) assisted with literature checks, the algebra, testing and writing. This is a summary and a selected extract of tool activity, with local paths and host information omitted.

- Read the proposal and its reduction to moment errors, in particular the joint small-scale and small-separation case. Searched for earlier solutions by problem number and title.
- Used symmetric functions of the diagonal and centered squared off-diagonal triples. Generated candidate moment representatives by interpolation on integer inputs. The final check replaces sampling with exact polynomial identities.
- Reduced the remaining ambiguity to one half-difference. Used the first four relations among the centered triples and two averaged relations to test even infinitesimal discrepancies. The first script compared matrix expressions structurally, which rejected different factorizations. The corrected check expands every entry of the difference in the polynomial ring.
- Verified all moment identities and the homogeneous gcd certificates with SymPy 1.14.0 on a remote CPU. Used projection and cubic matching to transfer the estimate to the group orbit and homogeneity to return to the full unit ball.
