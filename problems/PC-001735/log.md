# Work log for PC-1735

I checked the scope of the finite verifier and the single-mode test in the review. The bare finite alphabet would leave a local finite support. I added an alternating squeeze and two mixing layers and checked arbitrary cuts by restricting the Bargmann polynomial to two coordinates. I then separated passive covariance from active squeezing before bounding the finite channel. The source check used the polynomial isometry in `3.5 and the spread and stochastic lemmas in ``5–7 of the cited work.

* The two degree spaces have degrees 8 and 16, with length 25. The two classical correction margins are interchanged. The smaller of $\lfloor(25-16-1)/2\rfloor$ and $\lfloor16/2\rfloor$ is four. Evaluation at zero is distinct from every physical evaluation.
* A beam splitter on opposite squeezed signs has an off-diagonal covariance entry of magnitude $\tanh |r|$. A second layer mixing the two sides of consecutive pairs distributes each new intergroup link with no second path to cancel it. At $r=0$ the rank argument fails, as required.
* Slice audit from the output of a finite matrix to the next reload gives one loss, squeeze and one loss, two forward and two inverse passive layers with four more losses, then inverse squeeze and one loss. Thus the middle attenuator has transmissivity $(1-u)^5$. Moving the two squeezers through that attenuator instead would incorrectly predict no excitations for vacuum. For vacuum at entrance, the middle loss alone leaves mean $(1-(1-u)^5)\sinh^2r$ after inverse squeezing.
* For fixed $r$ put $K=2\sqrt{2}(2\sqrt{p-1}+\sqrt{5E})$. Taking $v<\eta_c/2$ and $\sqrt u<\eta_c/(3K)$ gives the required strict inequality. At zero loss a pure arbitrary finite input survives the reload exactly, so there is no residual error floor.
* The threshold concerns outcome probabilities averaged over the independently sampled frames. Conditioning on a single frame sequence could retain coherent noise.

[Recorded events](trace/events.jsonl) · [Proof](proof.md) · [References](README.md)
