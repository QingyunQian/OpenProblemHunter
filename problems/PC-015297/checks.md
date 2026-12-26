# Verification notes

* For a rank-one uniform vector in a polynomial block, its individual coordinates may all fail the original verification threshold. The weighted height construction still counts its mass.
* The rounding budget on the lower set is at most (1+θ)LDₐ, less than θMDₐ. The upper count uses j≥1 rather than an additive rounding error per coordinate.
* The union bound is over finite circuit descriptions and two sets per circuit. A separate existential basis per hash would invalidate it.
* The final upper slack is 10θ/(1−10θ), below ε. A query whose hash batch is bad is covered by the external failure probability.
