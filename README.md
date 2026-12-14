# sparseIBD

Plan, check and improve incomplete block designs: designs in which each block
holds only some of the treatments, with replicates and block sizes that may
differ from treatment to treatment and from block to block.

A design is measured by the average variance of the estimated difference between
two treatments. The package plans designs that make it small, reads and improves
existing designs, finds the best observations to add, and gives a lower bound that
no design with the same replicates and block sizes can beat, so you can see how
far any design is from the best possible one.

## Install

```r
remotes::install_github("NateOConnellPhD/sparseIBD", build_vignettes = TRUE)
```

## Plan a design

46 treatments and 26 blocks: 20 blocks of size 4 and 6 of size 3. Four of the
larger blocks might take one more treatment, which is not guaranteed.

```r
library(sparseIBD)
blocks <- data.frame(block = paste0("B", 1:26),
                     block_size = rep(c(4, 3), c(20, 6)),
                     optional = rep(c(1, 0), c(4, 22)))
d <- ibd_plan(treatments = 46, blocks = blocks, seed = 1)
d
assignments(d)    # one row per observation: treatment, block, status
```

Treatments and blocks keep whatever labels you give them. You can also set the
replicates, rule out treatment-block pairs (`exclude`) and fix pairs that must be
in the design (`keep`).

## Check an existing design

```r
e <- ibd_design(my_design, treatment = "my_treatment_column", block = "my_block_column")
summary(e)                                 # precision, bound, weak spots
ibd_improve(e, keep = already_observed)    # same replicates and block sizes
ibd_extend(e, n = 1, blocks = "B7")        # best extra treatment for block B7
```

`ibd_design()` also accepts a 0/1 matrix (treatments in rows, blocks in columns)
or a list giving the treatments in each block.

See `vignette("sparseIBD")` for a full walk-through, and
`vignette("paper-results")` for the results of the paper.
