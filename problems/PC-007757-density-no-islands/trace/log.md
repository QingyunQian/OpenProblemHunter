# PC-7757 · Research log

Selected public records of tool requests, returned excerpts and proof drafts. UTC on 22 December 2026. The timestamps before the first draft describe approximate windows. Unrelated queries, credentials and machine paths omitted. This file is not a full session export.

## 04:08 UTC | Question and relevant work

Read PC-7757. Its criterion is L¹_loc convergence of finite-box ground-state densities with the same periodic additional potential in L^(3/2)_loc. Official file had no matching solution. The all-state GitHub search for PC-7757 returned only #2865, a different problem proposal. Opened arXiv:2603.21200, introduction, on the missing inverse potential in the thermodynamic limit.

## 04:09–04:10 UTC | Draft local comparison

A pointwise equation after removing a particle has two unbounded terms, the background field and the conditional pair potential. A uniform local comparison is needed instead. Start with an island of density separated by a vacuum annulus. An IMS cutoff on configurations permitting a fixed empty shell cannot alone exclude rare configurations with many electrons, since the density weights events by the local count. Use a dyadic label K of the inner occupation, a moving cutting radius and a gap of order R/K. Divide the ground-state cutoff identity by K to bound the weighted error. Inside the cut replace positions by radial probabilities that do not change the field at any exterior point.

## 04:11 UTC | Fermionic replacement

Web literature search on canonical kinetic bounds and density representability returned Lewin, Lieb and Seiringer arXiv:1903.04046, Theorem 3. A grand-canonical trial alone would not suffice. Construct a density matrix using phase-modulated packets on layers at scale l R, with at most C K l centers per layer. Momentum radius m^(1/3)/(l R) controls the norm. Round the occupation eigenvalues with negative pair correlations to preserve exact particle count. Newton's theorem preserves the cross energy even for the exterior state conditioned on the inside coordinates.

## 2026-12-22 04:11:32 UTC

Checked the powers independently in the proof draft. For m_l ≤ C K l, the kinetic sum per layer is bounded by C K^(5/3) l^(−1/3) / R², summing to C K²/R² down to l of order 1/K. The selected cutoffs have k ≤ 8K. Either K ≥ 4, where the core pairs save order K²/r, or Hardy controls the bounded K cases. Take r below a universal small multiple of R². The moving-cut derivative after the 1/K weight integrates to a geometric sum of order (K l)^(−2) per annular particle. Weak (1,1) in one radial variable leaves a positive set of good cuts. No limit of pair densities or local energies is assumed.

## 2026-12-22 04:13:12 UTC

Revision. Dividing the cutoff identity only by K yields an annular comparison deteriorating as 1/r. Instead divide by 1+rK. Keep the K/r² Hardy gain and the K²/r pair gain together. The inner cutoff has a 1/K² derivative cost already, while the two shell errors become O(A/(rR²)) ≤ O(A/r²). This gives a uniform comparison and allows a smooth density positive except at one lattice orbit. Checked separate K < 4 cases and the exact number constraint.
