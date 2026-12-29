# Bond polarity and relative size in zero-label elemental transfer

## Benchmark and controls

Use [JARVIS-DFT 3D](https://jarvis-tools.readthedocs.io/en/develop/_modules/jarvis/db/figshare.html), 12 December 2022, with at most 24 atoms per cell (70,685 OptB88vdW entries). Use the supplied formation energies in eV/atom without changing elemental references. For each target, exclude **every** structure containing it from that fit. Test on all its occurrences. Each task has its own training set, so that, for example, an oxide without fluorine can be a training structure in the fluorine task. No target-containing energy is used to train, tune or center the model for that target. All five feature sets and all predictions are computed before scoring. No choice of the best variant is fed back to training.

Use a single graph architecture and regularization. Connect each atom to all nonzero periodic images up to 5 Å. For site \(i\) let \(m_i\) be the minimum edge length, \(u_{ij}=\exp[-(r_{ij}-m_i)/.25]\), \(C_i=\sum u_{ij}\) and \(G_{ij}=u_{ij}/C_i\). Distances are in Å. An empty neighbourhood uses \(m_i=5,C_i=0\) and zero messages. The inputs are central and \(G\)-averaged neighbour vectors with two additional local descriptors \((m_i-2.6)/1.2,\ln(1+C_i)/2\). The five variants use the same padded input length, random projection, 192 hidden tanh units, global mean pooling divided by \(\sqrt{192}\), and regression readout with a free intercept and ridge coefficient .08 on the summed squared loss. Only the readout is trained. See the seed and feature order in the verifier.

* Identity uses one-hot atomic numbers.
* Atomic uses \((Z/50-1,(\chi-2)/1.6,(R-2)/.75,(I-10)/8)\) from [PubChem](https://pubchem.ncbi.nlm.nih.gov/periodic-table/) for atomic number, electronegativity, tabulated atomic radius in Å and first ionization energy in eV. Missing electronegativity is assigned 1.5. None is missing for H/F/O. The radius is a scale proxy, not an assumed equilibrium bond length.
* P adds weighted local polarity moments. For \(d=|\chi_i-\chi_j|\), average \(d/2,d^2/4,1-\exp(-d^2/4)\) with \(G_{ij}\).
* S adds relative size moments. For \(s=r_{ij}/(R_i+R_j)\), average \(3(s-.7),8(s-.7)^2,d(.7-s)\). Thus S includes a size–polarity interaction.
* P+S adds both blocks to Atomic.

These variants make it possible to test whether a tabulated element's properties suffice or whether explicitly representing the chemical contrast and scale of its neighbours matters. The nonlinear edge averages are generally unrecoverable from separate means. For example \(\langle d^2\rangle=(\chi_i-\langle\chi_j\rangle)^2+\operatorname{Var}(\chi_j)\), so even at fixed mean chemistry there is additional information about unlike bonding partners.

## Results

Entries are MAE / mean signed residual, prediction minus DFT in eV per atom. Every test structure has weight one.

| Target | Train | Test | Identity | Atomic | Atomic + P | Atomic + S | Atomic + P + S |
|---|---:|---:|---:|---:|---:|---:|---:|
| H | 68,011 | 2,674 | .792 / −.663 | .797 / +.677 | .849 / +.786 | .675 / +.455 | 1.163 / +1.112 |
| F | 65,806 | 4,879 | .793 / −.624 | 1.041 / +.985 | .812 / +.706 | 1.315 / +1.266 | .972 / +.902 |
| O | 53,410 | 17,275 | 1.551 / +1.463 | .969 / +.894 | .675 / +.563 | .765 / +.676 | .585 / +.462 |

The verifier includes N, S, Se, Te, Cl, Br, Li and Na holdouts. With Atomic, errors for S/Se/Te are .390/.293/.336, for Cl/Br .436/.433 and for Li/Na .334/.353. Thus the nonmetal problem occurs in this architecture as well. It is not confined to these three elements (N is .826). The large positive biases with Atomic show that much of the error is systematic underbinding relative to the formation references. Identity reverses that sign on H and F.

Three quantitative distinctions explain where the descriptor failures concentrate.

1. H has a small tabulated radius of 1.20 Å and only moderate electronegativity (2.20). The average H-site nearest distance is 1.46 Å. In the bottom distance quartile (669 structures) Atomic errs by 1.158, against .626 in the top quartile (669). Including S cuts the short-contact error to .843. Conversely in the lowest polarity quartile the error increases from .622 to .656. A polarity-only rule misses essential contact geometry.
2. F has electronegativity 3.98, beyond all remaining entries, with a mean local gap of 1.99. Its typical environment differs from Cl (1.25) and Br (1.12). Atomic's error rises from .607 in the bottom F-fraction quartile to 1.617 in the top, where its signed bias is +1.611. Adding P lowers the latter MAE to 1.181. It helps especially in the **lower** local-gap quartile (1.435 to .960) and hurts in the upper (.635 to .705). The extreme elemental descriptor and target fraction matter even when the particular bond is less polar.
3. O has electronegativity 3.44 and mean nearest contact 1.87 Å versus 2.36–2.79 for S/Se/Te. In the shortest O-site quartile Atomic errs by 1.178, P reduces it to .633 and P+S to .584. In the highest O-fraction group the bias falls from +1.116 to +.611 with both blocks.

The quartiles refer to crystal means over target sites, use inclusive boundaries and can contain ties. These comparisons locate failure regimes and test feature interventions. Correlated crystal chemistry and structure prevent attributing a causal physical fraction of the error to any single atomic property. Li and Na in particular have large local electronegativity gaps yet much smaller errors. Gap alone is insufficient.

As a multiplicity check, weighting each reduced formula equally, the P+S minus Atomic MAE contrasts are +.356, −.107 and −.387 for H, F and O. The descriptive standard errors over 1,549, 2,692 and 10,178 formulas are .013, .008 and .003. These exclude training and inter-family correlation uncertainty.

**Scope.** Label-free local features can improve over the continuous atomic baseline in each case, through different descriptors. No tested augmentation beats both standard baselines for all three. In particular F's best augmented MAE is slightly worse than Identity's, and combining features is actively harmful for H. The table is a matched comparison, not an independently validated model-selection rule. There is no assertion of universal element rankings.

## Reproduction

The script downloads [JARVIS file 38521619](https://ndownloader.figshare.com/files/38521619) and [the PubChem periodic table CSV](https://pubchem.ncbi.nlm.nih.gov/rest/pug/periodictable/CSV). Alternatively set JARVIS_DATA_DIR to a directory containing 38521619.zip and elements.csv. It reads the cache without changing it, verifies both SHA-256 digests and fails on a changed upstream revision. Use one BLAS thread.
