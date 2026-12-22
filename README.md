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

---

## Quick start

```bash
git clone https://github.com/forrest1988/signalvelocity.git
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
--smooth bin|none|BP     sliding mean before drawing the fused shape and track lines
                         (default 'bin': one bin wide, i.e. what the arrows see)
--envelope fill|line|none   fused shape behind the arrows
--no-tracks              velocity field only
--legacy                 reproduce v0.2.0 numerics (published figures), see below
--formats pdf,png,svg    --dpi 300    --fig-width 7.5    --panel-height IN    --title TEXT
--sweep-layers L1,L2,...  --sweep-bins N1,N2,...
```

Run `signalvelocity --help` for the full list.

## Outputs

| File | Content |
|---|---|
| `PREFIX.velocity.pdf/.png/.svg` | the figure (PDF/SVG text stays editable in Inkscape/Illustrator) |
| `PREFIX.bins.bed` | the displayed bins |
| `PREFIX.vectors.tsv` | per bin and layer: both signals, layer fills, horizontal (H) and vertical (V) arrow components |
| `PREFIX.params.json` | inputs, region, displayed and fetched spans, bin size, layers, maximum, kernel, notes, command |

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
  pipeline.py   region -> bins -> signal -> field -> figure + tables
  tracks.py     regions, bin plans, bigWig/bedGraph reading
  engine.py     layering and arrow components (vectorised; legacy switch)
  plotting.py   figure layout and style
  core.py       v0.2.0 implementation, kept as the reference
tests/          engine, track and CLI tests; v0.2.0 demo inputs and expected outputs
docs/           changelog, figures
```

## License
MIT, see [LICENSE](./LICENSE).

## Citation
If you use SignalVelocity, please cite the archived release and the paper:

**Rosikiewicz W. SignalVelocity (v0.2.0). Zenodo. https://doi.org/10.5281/zenodo.17596297**

Brandon CJ, Robinson-Thiewes S, Kaulage M, Rosikiewicz W, *et al.* BRD4 recruitment into
HP1 condensates desilences transcription without erasure of repressive chromatin.
*Nat Cell Biol* 28, 1846-1856 (2026). https://doi.org/10.1038/s41556-026-02044-1
