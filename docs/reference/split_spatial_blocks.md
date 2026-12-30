# Strictly Geographically Disjoint Spatial-Block Train/Validation Split

Partitions sites into contiguous spatial blocks (via coordinate k-means
or spectral graph clustering of \`W\`) and assigns whole blocks to
training vs. validation so no neighbouring sites leak across splits.

## Usage

``` r
split_spatial_blocks(
  coords = NULL,
  W = NULL,
  n_blocks = 12L,
  prop_train = 0.5,
  seed = NULL
)
```

## Arguments

- coords:

  Optional \\N \times 2\\ coordinate matrix.

- W:

  Optional \\N \times N\\ adjacency matrix.

- n_blocks:

  Number of contiguous geographic blocks (default \`12L\`).

- prop_train:

  Fraction of blocks assigned to training (default \`0.5\`).

- seed:

  Optional integer random seed.

## Value

A list with \`train_idx\`, \`val_idx\`, \`block_id\`, \`train_blocks\`,
and \`val_blocks\`.
