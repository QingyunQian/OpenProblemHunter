# Resonance verification

Run each of scan.py and marked.py with the single argument atom and then hub. These repeat the current-insertion recurrences on the first grids in verify.py. Both the orthogonal sum and expanded expression are checked at each sampled frequency. The original verify.py and trace/check.txt cover the integer-harmonic refinements.

For the published comparison run pdftocairo -f 9 -l 9 -svg paper.pdf fig9.svg and likewise for page 10 of [the source](https://arxiv.org/pdf/2512.14174). Run measure.py in that directory. This extraction targets the path attributes and transformation matrices produced by the Poppler build used for this comparison. Other builds can require adapting the SVG parser. Calibrate the pixel or vector axes independently if the transforms differ. Treat the digitized values as approximate.

# Verification and scope

Direct and expanded photon moments agree. Checked the eight-site translation-sector intertwining and norm, two Hubbard step counts, and two atomic time and space resolutions. Both complete remote executions including optimized mode returned the same table.

Partial result. The original data were independent integer-harmonic calculations, not a pointwise reproduction of the published peak-selected data. The atomic propagation box and boundary differ, and its nearly cancelling lines remain sensitive to refinement.
