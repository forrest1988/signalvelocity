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
- Signal only leaves places that lose it and only arrives at places that gain it. A pure gain or a pure loss is drawn with
  vertical lines.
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

Reach is a gradual scale and not a sharp limit. Narrow changes on a high, even background can be connected over several
times the reach.

## What the flow cannot tell

- **A loss beside an unrelated gain looks like a shift.** If one peak shrinks and another one nearby grows, lines connect
  them. The two tracks do not say whether the changes belong together.
- **It depends on the normalisation.** If one track is scaled too low, false losses appear, and they can feed a gain. This
  matters most where nearly the whole region goes up or down.
- **Weak lines can be noise.** See [below](#weak-changes-and-noise).
- **Lines can leave the plot.** They then lead to a change outside the region. Show a wider region to see it.

## Settings

| Setting | Default | Option | In the viewer |
|---|---|---|---|
| Reach | a tenth of the region | `--reach BP` | Reach |
| Weakest change that takes part in movement | 4% of the maximum | `--min-move 0.1` | Keep small changes in place |
| Line density | 2.5 | `--line-density 2` | Line density (250%) |
| Line width | 0.15 | `--line-weight 0.5` | Line weight (15%) |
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

Two settings deal with small changes, and they do different things:

- `--min-move` (4%) changes the **calculation**. Weaker changes count as gain or loss in place. Without it, the many tiny
  losses that noise produces can together feed a real gain. `--min-move 0` uses all changes.
- `--min-change` (1%) changes only the **drawing**: weaker changes get no line.

At the default of 1%, two tracks that differ only by noise get lines too. In 20 simulations with noise of about 1.5% of the
peak height, a cut-off of 1% drew 38 lines on average, 2% drew 19, 4% drew 2 and 6% none. A real shift of 300 bp kept its
lines at every cut-off. No value fits all data: with 1,000 fragments in a peak, the strongest random change is about 9% of the
maximum. Plot two replicates of one condition with the same settings, and only interpret changes that are clearly stronger.
