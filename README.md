# SignalVelocity

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.17596297.svg)](https://doi.org/10.5281/zenodo.17596297)
[![License: MIT](https://img.shields.io/badge/License-MIT-yellow.svg)](./LICENSE)

SignalVelocity draws **velocity (quiver) plots** of how a ChIP-seq, CUT&RUN, ATAC-seq or
similar signal changes between two conditions over one genomic region. A peak that grows,
shrinks, broadens or shifts shows up as a field of arrows: red where condition B has more
signal than condition A, blue where it has less. The arrows sit inside the fused shape
(per-base maximum) of both tracks. A track panel underneath shows both signals and the
difference between them.

![Example: H3K4me3 at FXN, ST1 vs DMSO](docs/img/example_H3K4me3.velocity.png)

**[Examples from public data](https://forrest1988.github.io/signalvelocity/examples/)**: twelve examples from six GEO datasets, each as an interactive page that opens in
the browser and as PNG figures ([files](docs/examples)).

---

## Quick start

> This branch is the development version (0.3). The published version, v0.2.x, is on
> [`main`](https://github.com/forrest1988/signalvelocity/tree/main).

```bash
git clone -b dev/v0.3-easy-cli https://github.com/forrest1988/signalvelocity.git
cd signalvelocity
conda env create -f environment_minimal.yaml
conda activate signalvelocity
pip install -e .
```

One command, two bigWigs and a region:

```bash
signalvelocity -a WT.bw -b KO.bw -r chr9:69,035,000-69,039,600 --labels WT KO
```

Writes `KO_vs_WT.chr9_69035000_69039600.velocity.pdf` / `.png` plus provenance tables
(see [Outputs](#outputs)). You don't need to pre-bin bigWigs or pad the region with
flanks; the tool reads both tracks directly.

Several regions at once (one figure per BED line; column 4 names the output):

```bash
signalvelocity -a WT.bw -b KO.bw -r loci.bed --labels WT KO -o plots/WT_KO
```

## Interactive viewer

To find good settings, write a page instead of a figure and open it in any browser:

```bash
signalvelocity -a WT.bw -b KO.bw -r chr9:69,035,000-69,039,600 --labels WT KO \
    --genes gencode.gtf.gz --viewer
```

![The interactive viewer](docs/img/example_viewer_H3K4me3.png)

- **Arrows | Flow** switches between the published arrows and the [flow style](#flow-style).
- Sliders redraw the plot at once: bins, signal scale and panel height; layers and arrow size for arrows; reach, line
  density, line weight, small changes and shared signal for flow.
- Drag the plot to move along the genome; Ctrl (⌘) + scroll or the buttons to zoom; hover a bin to read its values.
- **Command for this view** is the `signalvelocity` call that draws the same plot as PDF/PNG with all tables.
  **Save SVG** and **Save PNG** save what you see (genes included).
- `KO_vs_WT.<region>.viewer.html` is one self-contained file: no server, installation or internet needed, so it can be
  copied to a laptop or sent to a collaborator. It contains the signal of the region plus one region length on each
  side, and the full paths of the two input files.
- With a BED file, one page holds all regions. `--genes` (GTF or BED, optional) is for the viewer only.

Arrows and flow are calculated in the browser by a port of the Python code; the tests check that both give the same values.

## Flow style

`--style flow` draws lines that follow the signal, similar to the stream plots of RNA velocity, instead of one arrow
per bin and layer:

```bash
signalvelocity -a WT.bw -b KO.bw -r chr9:69,035,000-69,039,600 --labels WT KO --style flow
```

![Arrows and flow for four simulated changes](docs/img/example_flow_simulated.png)

Lines that sink (blue) mark lost signal and lines that rise (red) mark gained signal. A line that runs sideways from
blue to red marks signal that is better explained by movement. Growth or loss in place gives vertical lines.
Colour marks only the part that differs, between the lower and the higher track. Below the lower track the signal is the
same in both conditions, and the lines are grey.

| What | Default | Override |
|---|---|---|
| Reach: how far signal may move before separate loss and gain become the simpler explanation | a tenth of the region | `--reach BP` |
| Weakest change that takes part in movement; weaker ones stay in place | 4% of the maximum | `--min-move 0.1` (0 = all) |
| Line density | 2.5 (lines about 0.05 in apart; 1 = 0.115 in) | `--line-density 2` |
| Line width | 0.15 (within a plot, thicker = stronger change) | `--line-weight 0.5` |
| Weakest change that gets a line | 1% of the maximum | `--min-change 0.04` |
| Lines in signal shared by both tracks | grey | `--unchanged hide` (no lines there) or `colour` |

**How to read it.** The flow is a different calculation from the published arrows, which remain the default. It shows
the *simplest explanation* of the change, not proof that the same molecules moved. **Reach** decides how much is
explained by movement, so state it with the figure and check that the conclusion holds for a shorter and a longer
reach (the viewer has a slider).

Signal can only leave a place that loses signal and only arrive at a place that gains it. If a region has only gains or
only losses, nothing is drawn as movement. A loss next to an unrelated gain still looks like a shift: the two tracks
cannot tell the difference.

The low default of `--min-change` also shows small differences, which can be noise between two similar tracks. How much
noise there is depends on the sequencing depth, so compare two replicates with the same settings before you interpret
small lines.

## Choosing the grid

The plot is a grid of **bins** (columns) × **layers** (rows). Everything is automatic, and
every value can be set by hand:

| What | Default | Override |
|---|---|---|
| Bins across the region | a round bin size giving ~80 bins (never finer than the bigWig's own resolution) | `-n/--bins 100` (exact number) or `-s/--bin-size 50` |
| Layers | about one per 14 bins, between 3 and 10 (5-7 for 70-100 bins) | `-l/--layers 6` |
| Signal per layer | maximum of both binned tracks in the region ÷ layers | `--max 40` (same scale across plots) |
| Hidden flank bins | 5 per side, read automatically beyond the region | (fixed by the method) |
| Arrow size | from the column spacing, with the proportions of the published plots | `--arrow-width`, `--arrow-scale` |

The bins always cover the full region. If the region length isn't a multiple of the bin
size, the bins are centred on it.

To compare settings side by side instead of re-running, make a contact sheet:

```bash
signalvelocity -a WT.bw -b KO.bw -r chr9:69035000-69039600 \
    --sweep-layers 4,5,6,7 --sweep-bins 60,80,100
```

The command prints the values it chose, and `*.params.json` records them, so a figure can
be reproduced or a choice pinned.

## Options

```
-a/--track-a A.bw        reference track (bigWig or bedGraph[.gz])
-b/--track-b B.bw        comparison track; red = more signal in B
-r/--region REGION       chr:start-end, chr:start:end, or a BED file
-o/--out-prefix PREFIX   default: <labelB>_vs_<labelA>.<region>
--labels A B             track names in the figure (default: file names)
-n/--bins N | -s/--bin-size BP
-l/--layers N
--max VALUE              signal represented by all layers together
--style arrows|flow      flow: lines instead of arrows; --reach BP  --min-move FRACTION  --line-density X
                         --line-weight X  --min-change FRACTION  --unchanged grey|hide|colour
--smooth bin|none|BP     sliding mean before drawing the fused shape and track lines
                         (default 'bin': one bin wide, i.e. what the arrows see)
--envelope fill|line|none   fused shape behind the arrows
--no-tracks              velocity field only
--legacy                 reproduce v0.2.0 numerics (published figures), see below
--formats pdf,png,svg    --dpi 300    --fig-width 7.5    --panel-height IN    --title TEXT
--sweep-layers L1,L2,...  --sweep-bins N1,N2,...
--viewer                 interactive HTML page instead of the figure; --genes GTF|BED adds genes
```

Run `signalvelocity --help` for the full list.

## Outputs

| File | Content |
|---|---|
| `PREFIX.velocity.pdf/.png/.svg` | the figure (PDF/SVG text stays editable in Inkscape/Illustrator) |
| `PREFIX.bins.bed` | the displayed bins |
| `PREFIX.vectors.tsv` | per bin and layer: both signals, layer fills, horizontal (H) and vertical (V) arrow components |
| `PREFIX.flow.tsv` | with `--style flow`, instead of the vectors, per bin: both signals; `moved` and `in_place`, the two parts of B − A; `flux`, the signal carried past the bin (signal × bp, positive = to the right) |
| `PREFIX.params.json` | inputs, region, displayed and fetched spans, bin size, layers, maximum, kernel, notes, command |

## With gene structure: a pyGenomeTracks track

The velocity plot is also a track type for
[pyGenomeTracks](https://pygenometracks.readthedocs.io), so it can be stacked with genes,
peaks, bigWigs, Hi-C and anything else pyGenomeTracks draws. The track is part of this
package; SignalVelocity itself does not need pyGenomeTracks.

![H3K4me3 at FXN with gene structure](docs/img/example_pygenometracks_H3K4me3.png)

```bash
conda install -c bioconda pygenometracks        # once, in the same environment

# write an INI: velocity track, both signals, genes, coordinates
signalvelocity-tracks ini -a WT.bw -b KO.bw --labels WT KO --genes gencode.gtf.gz \
    --region chr9:69035000-69039600 -o tracks.ini
# draw it; all pyGenomeTracks options work
signalvelocity-tracks --tracks tracks.ini --region chr9:69035000-69039600 -o figure.pdf
```

The lower panel (`file_type = signal_velocity_pair`) shows both signals on the y axis of the arrow panel, as
smooth lines: a sliding mean one bin wide. The grey shape behind the arrows is the higher of these two lines.
Two other views are available when writing the INI:

- `ini --steps` (`line_shape = bins`) draws exactly the bin values the arrows are computed from. Both views agree
  at the bin centres, but a narrow peak that falls across a bin edge is lower in the bins, so the smooth lines and
  the grey shape can rise above the topmost arrow there.
- `ini --full-resolution` draws ordinary bigWig tracks. These show single-base spikes (e.g. PRO-seq), so their
  maximum can be much higher than that of the arrow panel.

Setting `number_of_bins` on a bigWig track does not give the same values: pyGenomeTracks leaves
bases without data out of the mean, while the arrows count them as 0.

Add `--style flow` (and `--reach BP`) to the `ini` command for the flow style.

Already have an INI? `signalvelocity-tracks ini -a WT.bw -b KO.bw --base old.ini -o new.ini`
adds the velocity track below the two compared bigWigs and keeps everything else. Or write
the section by hand:

```ini
[signal velocity]
# A, reference
file = WT.bw
# B; red = higher in B
second_file = KO.bw
file_type = signal_velocity
title = KO vs WT
height = 5
label_a = WT
label_b = KO
# optional: number_of_bins or bin_size, layers, max_value (defaults as in the table above)
# style = flow, with reach (bp), min_move, line_density, line_weight, min_change
# envelope = fill|line|none, smooth = bin|none|<bp>, kernel = corrected|v0.2.0
# color, negative_color, show_layer_grid, show_legend, show_data_range, orientation = inverted
```

pyGenomeTracks cannot discover tracks from other packages, so its own command does not know
`signal_velocity`. `signalvelocity-tracks` is pyGenomeTracks with the track loaded. To make the plain
`pyGenomeTracks` command of an environment accept it, run `signalvelocity-tracks register` once; this
writes one small file into that pyGenomeTracks installation (`unregister` removes it, and updating
pyGenomeTracks may too).

Same tracks, region, bins and layers give the same arrows as the `signalvelocity` command (tested).
With `--decreasingXAxis` or `orientation = inverted` the arrows are mirrored with the axis.

## How it works

As in Brandon et al. (*Nat Cell Biol* 2026), Methods "Velocity plots" and Extended
Data Fig. 2:

1. Both tracks are averaged in equal bins over the region plus 5 hidden flank bins per side
   (per-base values, missing data = 0, the same rule as `bigwigCompare`).
2. Each bin's signal fills the layers from the bottom up. Every layer holds `max / layers`
   of signal, and the top one is filled partially.
3. The layer matrix of A is subtracted from that of B.
4. **Vertical component V** (also the colour) = the change in the cell or in the cell one
   layer above, whichever is larger in absolute value (range −1 to 1).
   **Horizontal component H** = |weighted change to the right| − |weighted change to the
   left| over the current layer and the two layers above, up to 5 bins away (weight
   matrix of Extended Data Fig. 2d).
5. Arrows are drawn with `matplotlib.quiver`. Opacity grows with |V| (opaque from 0.3),
   which looks the same as the original blue-white-red colour map on white.

The horizontal kernel reaches 5 bins to each side, so a bin needs 5 bins of context on each
side. That's why the flanks are fetched automatically and never drawn.

### Flow

Step 1 is the same, with wider hidden flanks (four times the reach). There are no layers. With *D* = B − A per bin, the
change is split into a flux *J* along the genome and a gain or loss in place *S*, so that d*J*/d*x* = *S* − *D*. Of all
solutions the model takes the one that minimises

&nbsp;&nbsp;&nbsp;&nbsp;Σ *J*² / ρ + reach² · Σ *S*² / ρ, with ρ = (A + B) / 2 plus 2% of the maximum,

a linearised form of unbalanced optimal transport, with one rule added: *S* lies between 0 and *D*, so signal only leaves
bins that lose it and only arrives in bins that gain it. Bins that change by less than `--min-move` keep *S* = *D*.
Movement over distances well below the reach is cheap; beyond it, loss here and gain there is usually cheaper. A line at height *y* moves sideways with *J* / ρ and up or down with *y* · *D* / ρ,
so it always sinks where signal is lost and rises where it is gained. Width shows the strength of the change.

## Changes from v0.2.0 and reproducing published figures

A review of v0.2.0 against the published method found four differences. They are fixed by
default. `--legacy` brings back the v0.2.0 numbers exactly, for example to redraw a
published figure. It is tested against `core.py` on the bundled data and against the
Extended Data Fig. 2 toy example.

| v0.2.0 | Now | `--legacy` |
|---|---|---|
| Kernel typo: one left-hand term of condition 2 divided by 8 instead of 64 (`core.getH`). Makes H slightly asymmetric. The published Extended Data Fig. 2e values were computed with it, but Fig. 2d shows 1/64. | weights exactly as in Fig. 2d; mirroring the input mirrors the arrows | typo kept |
| 6 bins dropped per side (Fig. 2d greys out 6), but the kernel needs only 5 | 5 hidden flank bins, fetched automatically | 6 |
| scaling maximum rounded up to an integer before dividing by layers. For signals below ~1 (e.g. CPM) most layers stay empty | exact maximum of the displayed bins | rounded, including flank bins |
| bedGraph bins matched by exact coordinates. deepTools merges consecutive equal bins into one row, so those bins were read as 0 | bigWigs read directly; bedGraph rows of any length expanded per base | (same reader) |

## v0.2.0 workflow (still supported)

The original two-step interface works unchanged:

```bash
# 1. bin each bigWig over the region (pad it yourself by 6 bins per side)
bigwigCompare -b1 X.bw -b2 X.bw --operation mean --binSize 50 \
    --region chr9:69035000:69039600 -o X.bwc.bin_50.bdg --outFileFormat bedgraph
# 2. plot
cd tests
python -m signalvelocity.cli H3K4me3_DMSO.bwc.bin_50.bdg H3K4me3_ST1.bwc.bin_50.bdg \
  --binSize 50 --layers 5 --width 0.017 --scale 6 --yMax 2.5 \
  --regionsBedFile regionOfInterest.bed --outfilePrefix ExpectedOutput.SignalVelocity_H3K4me3
```

The same result with the new interface (the bundled bedGraphs already cover the 6-bin
flanks, so the displayed region is 300 bp smaller on each side):

```bash
signalvelocity -a tests/H3K4me3_DMSO.bwc.bin_50.bdg -b tests/H3K4me3_ST1.bwc.bin_50.bdg \
  -r chr9:69035300-69039300 --bin-size 50 --layers 5 --legacy
```

## Tests

```bash
pytest tests
```

## Repository layout

```
src/signalvelocity/
  cli.py        command line (v0.3 and v0.2.0 interfaces)
  pgt_cli.py    signalvelocity-tracks: pyGenomeTracks with the velocity track, INI writer
  SignalVelocityTrack.py   the pyGenomeTracks track class
  pipeline.py   region -> bins -> signal -> field -> figure + tables
  tracks.py     regions, bin plans, bigWig/bedGraph reading
  engine.py     layering and arrow components (vectorised; legacy switch)
  flow.py       flow style: transport model and flow lines
  plotting.py   figure layout and style
  viewer.py     interactive viewer page (viewer_assets/: page, style, engine.js = port of the calculation)
  genes.py      gene models for the viewer
  core.py       v0.2.0 implementation, kept as the reference
tests/          engine, flow, track, CLI, pyGenomeTracks and viewer tests (viewer: needs Node.js, else partly skipped); v0.2.0 demo inputs and expected outputs
docs/           changelog, figures, examples/ (interactive pages and PNGs from public GEO data),
                source/ (documentation pages for Read the Docs)
```

## License
MIT, see [LICENSE](./LICENSE).

## Citation
If you use SignalVelocity, please cite the archived release and the paper:

**Rosikiewicz W. SignalVelocity (v0.2.0). Zenodo. https://doi.org/10.5281/zenodo.17596297**

Brandon CJ, Robinson-Thiewes S, Kaulage M, Rosikiewicz W, *et al.* BRD4 recruitment into
HP1 condensates desilences transcription without erasure of repressive chromatin.
*Nat Cell Biol* 28, 1846-1856 (2026). https://doi.org/10.1038/s41556-026-02044-1
