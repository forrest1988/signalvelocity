# Figures with genes (pyGenomeTracks)

The velocity plot is also a track for [pyGenomeTracks](https://pygenometracks.readthedocs.io). You can stack it with
genes, peaks, bigWigs, Hi-C and everything else pyGenomeTracks draws.

```{image} ../img/example_pygenometracks_H3K4me3.png
:alt: Velocity track with both signals and the gene
```

## A new figure

Write the settings file (INI), then draw it:

```bash
signalvelocity-tracks ini -a WT.bw -b KO.bw --labels WT KO --genes gencode.gtf.gz \
    --region chr9:69035000-69039600 -o tracks.ini
```

```bash
signalvelocity-tracks --tracks tracks.ini --region chr9:69035000-69039600 -o figure.pdf
```

The second command is the normal pyGenomeTracks with our track loaded, so all its options work.

Useful options of `ini`: `-n`, `-s`, `-l`, `--max`, `--style flow`, `--reach`, `--unchanged`, `--title`, `--height` (cm).

## Add the track to a figure you already have

```bash
signalvelocity-tracks ini -a WT.bw -b KO.bw --base old.ini -o new.ini
```

The velocity track is added below the two compared bigWigs; everything else is kept.

## The panel with both signals

| Option of `ini` | Lower panel |
|---|---|
| none | smooth lines; the grey shape behind the arrows is the higher of the two |
| `--steps` | the exact bin values the arrows are calculated from |
| `--full-resolution` | ordinary bigWig tracks, which show single-base spikes and can have a much higher maximum |

Setting `number_of_bins` on a normal bigWig track does not give the same values: pyGenomeTracks leaves bases without data
out of the average, while SignalVelocity counts them as 0.

## Writing the section by hand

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
```

| Optional key | Values |
|---|---|
| `number_of_bins` or `bin_size`, `layers`, `max_value` | as in [](settings.md) |
| `style` | `arrows`, `flow` |
| `reach`, `min_move`, `line_density`, `line_weight`, `min_change`, `unchanged` | as in [](flow.md) |
| `envelope` | `fill`, `line`, `none` |
| `smooth` | `bin`, `none` or a number of bp |
| `kernel` | `corrected`, `v0.2.0` (see [](published.md)) |
| `color`, `negative_color` | colours for higher and lower in B |
| `show_layer_grid`, `show_legend`, `show_data_range` | `true`, `false` |
| `orientation` | `inverted` |

`file_type = signal_velocity_pair` draws the panel with both signals. Give it the same files, bins and maximum. Its own
keys are `line_shape` (`smooth` or `bins`), `line_width`, `color` and `second_color`.

## Using the plain `pyGenomeTracks` command

pyGenomeTracks cannot find tracks in other packages. To make its own command accept the track, run this once per
environment:

```bash
signalvelocity-tracks register
```

It writes one small file into the pyGenomeTracks installation. `signalvelocity-tracks unregister` removes it. You may have
to repeat it after updating pyGenomeTracks.
