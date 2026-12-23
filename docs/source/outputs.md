# Output files

`PREFIX` is `<labelB>_vs_<labelA>.<region>`, or what you give with `-o`.

| File | Content |
|---|---|
| `PREFIX.velocity.pdf`, `.png`, `.svg` | the figure; choose with `--formats`. Text in PDF and SVG stays editable |
| `PREFIX.bins.bed` | the displayed bins |
| `PREFIX.vectors.tsv` | arrows: one row per bin and layer |
| `PREFIX.flow.tsv` | flow style, instead of the arrows: one row per bin |
| `PREFIX.params.json` | everything needed to repeat the plot: files, region, bin size, layers or reach, maximum, notes and the command |
| `PREFIX.viewer.html` | with `--viewer`, instead of all files above |

`--no-tables` leaves out the BED, TSV and JSON files.

## Columns of `vectors.tsv`

| Column | Meaning |
|---|---|
| `chrom`, `bin_start`, `bin_end` | the bin |
| `signal_a`, `signal_b` | mean signal of the bin |
| `layer`, `layer_from_bottom` | layer number, counted from the top and from the bottom |
| `fill_a`, `fill_b` | how full the layer is (0 to 1) |
| `horizontal_H` | sideways part of the arrow; positive = to the right |
| `vertical_V` | vertical part and colour, from -1 to 1; positive = more signal in B |

## Columns of `flow.tsv`

| Column | Meaning |
|---|---|
| `chrom`, `bin_start`, `bin_end` | the bin |
| `signal_a`, `signal_b` | mean signal of the bin |
| `moved` | part of B - A explained by movement |
| `in_place` | part of B - A gained or lost in place; `moved` + `in_place` = B - A |
| `flux` | signal carried past the bin (signal × bp); positive = to the right |

Both parts depend on the reach, so do not report them without it.
