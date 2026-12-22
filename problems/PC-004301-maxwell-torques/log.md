# PC-4301 · Work record

[Setup](trace/start.txt). The calculation starts with the two vacuum currents in the cited paper. The check focuses on the derivative of the moment arm, the necessary transverse projection in the complementary potential, and the stress carried by the longitudinal field.

[Symbolic run](check_output.txt). The script checks the two seed identities, then the complementary correction, dual sum and dipolar redistribution. The test distinguishes local differential identities from the boundary assumptions used to specify the inverse curl. The chosen polynomials give nonzero spin and orbital source terms.

[Proof](proof.md). A local oscillator realization separates internal torque from the support and bath terms, with explicit conventions for the assignment of field and matter.

[Recorded commands](trace/development.jsonl) contain source code, drafting commands and outputs with remote timestamps. The machine and directory are generalized. This is a partial trajectory without a complete native chat export.

Revision after review. Local balance in a specified transverse-potential convention with an electric dipole realization. The mechanical force is distinguished from the source of the reassigned angular current. Section 3 now distinguishes the physical kinetic torque from the shifted source. Opposite improvements leave the total density and flux unchanged.

Corrected bibliography links for Stewart and Nienhuis after checking the publishers. Equations and checks are unchanged.
