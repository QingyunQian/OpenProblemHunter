# Research record for PC-3675

[Start](trace/start.txt) and [run](check_output.txt) contain UTC timestamps. [Selected command events](trace/development.jsonl) contain intermediate code and original run outputs, with host and working directory redacted. This is a partial development record. Intermediate versions precede the idle reservation and reliability additions. Use the files in the pinned directory to reproduce the result.

* Checked the question against the planar CCZ and 3D T constructions. Chose to compare CCZ in both cases, using seven linear parities of three bits to combine the known quadratic blocks before any rotation.
* Kept data fixed. Used Gray-labelled patches, a binary independence filter on small cubes and a movable ancilla for each check. Included reservation of a qubit while a fresh neighbor is prepared.
* Checked each scheduled interaction, rank, phase identities and the distance-four count. A final-flip coset argument removes the need to assume that the lower-distance factory had perfect prior checks.
* Used a clean round plus direct-fault masks to prove a finite conditional bound. The probability of a bad accepted event is divided by a conservative no-fault lower bound. Added a separate budget for faults outside the pure check-dephasing model.
