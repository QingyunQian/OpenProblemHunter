"""Register the candidate block sensitivity argument before testing."""
print("Hard prior: symmetric H, x iid white, p=Hx+delta*z. Pure Gaussian seeds.")
print("After a short batch block, condition on latent input vectors. Move H on the orthogonal complement of past inputs. Average the argument of the seed determinant on these lines.")
print("Second use: a perturbation supported on the complement of all inputs except one batch. Move only that batch's hidden x, by conditional Gaussian regression. The direction is independent of the moved x. The divergence is a trace term.")
print("Control the cost with the first bound since the direction still annihilates all inputs before its batch. A frame of these directions tests all of H.")
print("Group up to n/4 copies per block, treating larger batches as a single block. Need handle adaptive stopping/counting and end of blocks without conditioning on a decision.")
print("Target log log E gain bounded per block, by two geometric means of precision with delta.")
