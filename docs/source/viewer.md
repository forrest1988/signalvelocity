# Interactive viewer

`--viewer` writes a web page instead of a figure:

```bash
signalvelocity -a WT.bw -b KO.bw -r chr9:69,035,000-69,039,600 --labels WT KO \
    --genes gencode.gtf.gz --viewer
```

The result, `KO_vs_WT.<region>.viewer.html`, is a single file. It needs no server, installation or internet, so you can
copy it to a laptop or send it to a colleague. [Open a live example](examples.md).

```{image} ../img/example_viewer_H3K4me3.png
:alt: The interactive viewer
```

## What you can do

- **Switch between arrows and flow** at the top left.
- **Change the settings** with the sliders. The plot is redrawn at once, and *Auto* returns to the automatic choice.
- **Move and zoom:** drag the plot, use the buttons or Ctrl (⌘) + scroll, or type a region.
- **Read values:** hover over a bin.
- **Save** the view as SVG or PNG, genes included.
- **Copy the command** that draws the same plot as PDF and PNG with all tables.

A good order of work is viewer first, figure second.

## Good to know

- `--genes` takes a GTF or BED file and is optional.
- With a BED file of regions, one page holds all of them, with a menu.
- Options such as `-n`, `-l`, `--max` or `--style flow` set the values the page opens with.
- The page holds the region plus one region length on each side. For another region, write a new page.

:::{warning}
The page contains the signal of the region and the **full paths of both input files**. Keep that in mind before you
share it.
:::

The browser calculates arrows and lines itself. The tests compare it with the command line, and both give the same
values.
