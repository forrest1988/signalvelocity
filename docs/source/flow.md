# Flow style

`--style flow` draws lines that follow the signal, similar to the stream plots of RNA velocity. It is a different
calculation from the arrows, not another drawing of them. The arrows are the published method and stay the default.

```bash
signalvelocity -a WT.bw -b KO.bw -r chr9:69,035,000-69,039,600 --labels WT KO --style flow
```

## What the lines show

The model looks for the simplest way to turn A into B out of two ingredients: signal that **moves along the genome**
and signal that is **gained or lost in place**.

- Lines **sink** (blue) where signal is lost and **rise** (red) where it is gained.
- A line that runs sideways from blue to red means that movement explains the change better.
- **Grey** parts lie below both tracks, where the signal is the same in A and B.

## Reach: the setting that matters

Reach is how far signal may move before a separate loss and gain become the simpler explanation. The default is a tenth
of the region.

```{image} figures/reach.png
:alt: The same shift drawn with a reach of 75, 300 and 900 bp
```

*The same simulated shift of 300 bp. With a short reach it looks like loss and gain in place, with a long one like
movement.*

:::{important}
State the reach with the figure, and check that your conclusion holds for a shorter and a longer one. The flow is the
simplest explanation of the change, not proof that the same molecules moved.
:::

## Settings

| Setting | Default | Option | In the viewer |
|---|---|---|---|
| Reach | a tenth of the region | `--reach BP` | Reach |
| Line density | 2 | `--line-density 3` | Line density (200%) |
| Line width | 0.5 | `--line-weight 1` | Line weight (50%) |
| Weakest change that gets a line | 1% of the maximum | `--min-change 0.04` | Hide weak changes |
| Lines in signal shared by both tracks | `grey` | `--unchanged hide` or `colour` | Shared signal |

Bins, `--max` and the look of the figure work as for arrows. Layers and `--legacy` do not apply.

### Shared signal

```{image} figures/unchanged.png
:alt: A gain drawn with grey, hidden and coloured lines in the shared signal
```

*A simulated peak that grows from 30 to 40.* `grey` shows the true size of the change and keeps the connection between
lost and gained signal. `hide` draws lines only where the tracks differ and is closest to the arrows. `colour` makes the
change look larger than it is and is kept for comparison with earlier plots.

### Weak changes and noise

At the default of 1%, two tracks that differ only by noise can get lines too. In a simulation with noise of about 1.5%
of the peak height, a cut-off of 1% drew 37 lines, 2% drew 19, 3% drew 7 and 4% none. A real 300 bp shift kept its lines
at every cut-off. If your tracks are very similar, use `--min-change 0.04` before you interpret small lines.
