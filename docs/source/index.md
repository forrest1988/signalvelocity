# SignalVelocity

SignalVelocity shows how a ChIP-seq, CUT&RUN, ATAC-seq or similar signal changes between two conditions over one
genomic region. It is made for changes that two tracks side by side hide: a peak that **shifts**, **spreads** or
**shrinks to its core**, as well as peaks that simply grow or disappear.

```{image} ../img/example_H3K4me3.velocity.png
:alt: Velocity plot of H3K4me3 at FXN in two conditions
```

Red marks more signal in condition B, blue marks less. The arrows sit inside the shape of both tracks, and the panel
below shows the two signals.

**One command, two bigWigs, one region:**

```bash
signalvelocity -a WT.bw -b KO.bw -r chr9:69,035,000-69,039,600 --labels WT KO
```

Bins, layers, arrow sizes and the hidden sequence beside the region are chosen for you.

:::{note}
These pages describe the development version 0.3. The published version (v0.2.x) is on the
[`main` branch](https://github.com/forrest1988/signalvelocity/tree/main); see [](published.md) for the differences.
:::

## Where to start

| You want to | Go to |
|---|---|
| install the tool and draw a first plot | [](installation.md), [](quickstart.md) |
| understand a plot | [](reading.md) |
| try it without installing anything | [](examples.md) |
| find good settings | [](viewer.md), [](settings.md) |
| add genes, peaks or other tracks | [](pygenometracks.md) |
| describe the method in a paper | [](methods.md), [](citation.md) |

```{toctree}
:caption: Getting started
:hidden:

installation
quickstart
reading
examples
```

```{toctree}
:caption: User guide
:hidden:

viewer
flow
settings
pygenometracks
troubleshooting
```

```{toctree}
:caption: Reference
:hidden:

cli
outputs
methods
published
changelog
citation
```
