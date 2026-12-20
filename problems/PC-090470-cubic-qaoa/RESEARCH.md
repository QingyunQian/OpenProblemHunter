# Research record

This is a written record of the discovery process and associated computational outputs. It is not a raw AI session export. Times are on 19 December 2026 in UTC+8. The saved command outputs give UTC.

| Time | Work and evidence |
|---|---|
| 21:23–21:31 | Began with the girth-six case. The signs of the changes on and just outside a six-cycle differ. Corrected a missing odd imaginary phase in the connected corrections. |
| 21:31–21:44 | Added five-cycles. The Petersen graph check showed why just one direction of the bound on the off-edge cycle counts is appropriate. The tree contraction required the outermost leaf factors. |
| 21:44–22:03 | Included all bipartite cubic graphs and the three isolated-triangle shapes. Fixed double counting of a shared child denominator. Certified a stationary point near the rational center. See [first runs](verify.log) and [triangle results](triangles.log). |
| 22:12–22:18 | Reduced tree optimization to a two-by-two eigenvalue problem. Compressed the tree contraction using the odd spin characters and checked 61 angles against a full path sum. Derived the centered binomial bound for interpolation in the first angle. |
| 22:18–22:24 | The initial fixed-depth search left one subbox crossing the cutoff for the local argument. Used lower polynomial degrees at fine scales and a separate rational third derivative check. Increased the arithmetic allowance tenfold. The fresh run [excludes or localizes all boxes](tree-cert.log). |
| 22:27–22:34 | Enumerated all 123 branch skeletons and 930,449 representatives. The central edge shared by two triangles can have cut probability near 0.257. A uniform loss per triangle misses the compensating effect of neighboring edges. |
| 22:34–22:41 | Retained the third neighbor of each triangle and pentagon vertex. Fixed omission of single terminal neighbors when encoding the polygon type. Separated the total amount chargeable to an uncut edge from the amounts assigned to polygon and incident edges. The linear search compressed the constraints to 25,274 rows with 113 variables. A feasible solution remained after adding a probability margin of 0.00002 on nontree cones. |
| 22:44–22:45 | Rounded the coefficients to integer billionths. Reimplemented the incidence and charge test outside the search, regenerated all tensors, checked 347 statevectors and independently counted labeled extensions of each skeleton. See [graph check](allcert.log) and [counting check](coverage.log). |
| 22:51 onward | Ran the proof programs from fresh source copies on a second remote CPU with undefined-behavior instrumentation. See [separate build](cleancheck.log). |

## Discovery scripts

For auditing only, the following generates a candidate set of payments from scratch. The solution uses the checked-in payments, not reproducibility of a simplex basis. All temporary outputs go in a separate working directory on a remote CPU.

~~~sh
python3 skeleton.py > skels 2> descriptions
g++ -O3 -std=c++17 -ffp-contract=off table.cpp -o table
./table < skels > table.txt
g++ -O3 -std=c++17 charge.cpp -o charge
./charge < skels > rows
g++ -O3 -std=c++17 simplex.cpp -o fit
./fit 800 .02 < rows > dual
cp weights.txt candidate.txt
python3 freeze.py > candidate-payments.txt
~~~

The active feasibility search used the in-tree simplex program. The earlier alternative fit.py was not needed. The fixed-payment checker reads only payments.txt. Both certificates and every exploratory computation were run on remote CPUs.

