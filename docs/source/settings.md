# Choosing the settings

Everything has an automatic value, and every value can be set by hand. The command prints what it chose, and
`*.params.json` records it.

| What | Automatic value | Option |
|---|---|---|
| Bins across the region | a round bin size that gives about 80 bins, never finer than the bigWig itself | `-n 100` (number) or `-s 50` (bp) |
| Layers (arrows) | about one per 14 bins, between 3 and 10 | `-l 6` |
| Signal at the top layer | the highest bin of both tracks in the region | `--max 40` |
| Reach (flow) | a tenth of the region | `--reach 500` |
| Weakest change that takes part in movement (flow) | 4% of the maximum | `--min-move 0.1` |
| Arrow size | from the column spacing | `--arrow-width`, `--arrow-scale` |
| Smoothing of the drawn shape and lines | one bin wide | `--smooth none` or `--smooth 100` |

## Bins

Bins set the smallest change you can see. Aim for several bins across the feature you care about.

- **Broad marks** (H3K27me3, H3K4me3 domains): the automatic value is a good start.
- **Narrow signal** (PRO-seq, transcription factors): use a small region and small bins, for example a 700 bp window with
  `-s 10`.
- Bins smaller than the resolution of the bigWig only repeat values; the tool tells you when that happens.

The bins always cover the whole region. If its length is not a multiple of the bin size, they reach slightly past both
ends.

## Layers

5 to 7 layers suit 70 to 100 bins. More layers show finer steps in height but make the arrows smaller.

## Comparing several plots

By default, each region is scaled to its own maximum. Use the same `--max`, bin size and number of layers for all plots
you want to compare.

## Comparing settings

The [viewer](viewer.md) is the quickest way. For a printed overview, draw a contact sheet:

```bash
signalvelocity -a WT.bw -b KO.bw -r chr9:69035000-69039600 \
    --sweep-layers 4,5,6,7 --sweep-bins 60,80,100
```

## Why the grey shape can rise above the top arrow

The shape is a sliding average, one bin wide. The arrows use one average per fixed bin. Both agree at the centre of each
bin, but a narrow peak that falls across a bin edge is split between two bins and is lower there.
