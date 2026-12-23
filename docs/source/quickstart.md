# Quick start

## What you need

- **Two signal tracks**, one per condition, as bigWig (recommended) or bedGraph (`.gz` is fine).
- **A region**, as `chr:start-end` or a BED file.

:::{important}
SignalVelocity draws the difference between the tracks as they are. Normalise them first, in the way that suits your
experiment (sequencing depth, spike-in, ...). A global scaling error shows up as gain or loss everywhere.
:::

## Draw one region

```bash
signalvelocity -a WT.bw -b KO.bw -r chr9:69,035,000-69,039,600 --labels WT KO
```

`-a` is the reference and `-b` the comparison: **red = more signal in B**. The command writes
`KO_vs_WT.chr9_69035000_69039600.velocity.pdf` and `.png`, plus tables with all plotted values (see [](outputs.md)).

You do not have to bin the bigWigs or enlarge the region. The tool reads what it needs beside the region and does not
draw it.

## Draw many regions

Give a BED file. You get one figure per line; column 4 names the output:

```bash
signalvelocity -a WT.bw -b KO.bw -r loci.bed --labels WT KO -o plots/WT_KO
```

Each region is scaled to its own maximum. To compare regions on one scale, fix it with `--max`.

## Try the settings live

```bash
signalvelocity -a WT.bw -b KO.bw -r chr9:69,035,000-69,039,600 --labels WT KO \
    --genes gencode.gtf.gz --viewer
```

This writes one HTML page instead of a figure. Open it in a browser, move the sliders, then copy the command it shows
to make the final figure. See [](viewer.md).

## Draw lines instead of arrows

```bash
signalvelocity -a WT.bw -b KO.bw -r chr9:69,035,000-69,039,600 --labels WT KO --style flow
```

See [](flow.md).

## Try it with the data in the repository

The repository contains a small example (H3K4me3 at *FXN*, 50 bp bins):

```bash
signalvelocity -a tests/H3K4me3_DMSO.bwc.bin_50.bdg -b tests/H3K4me3_ST1.bwc.bin_50.bdg \
    -r chr9:69035300-69039300 --labels DMSO ST1
```
