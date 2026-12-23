# Troubleshooting

**The plot is empty, or the tool reports that both tracks are empty**
: Check that the region and the bigWigs use the same genome build. `chr1` and `1` are treated as the same name.

**"negative values found"**
: Some tracks store the minus strand as negative numbers. SignalVelocity needs signal of 0 or more, so change the sign
  first. With deepTools:

  ```bash
  bigwigAverage -b minus.bw --scaleFactors -1 --binSize 1 -o minus.positive.bw
  ```

  A log2 ratio or a difference track is not suitable: use the two tracks it was made from.

**Everything is red, or everything is blue**
: The tracks are probably scaled differently. Check the normalisation, and look at a region that should not change.

**There are lines or small arrows where nothing should change**
: That is usually noise. Compare two replicates of one condition. For the flow style, raise
  `--min-change` until the lines between replicates are gone.

**The tool says that a bedGraph covers only part of the region**
: Arrows need 5 bins beside the region, and flow needs four times the reach. A bedGraph cut to the region does not contain them, and
  missing values count as 0. Use the bigWig.

**The region is too large**
: The limit is 30 Mb, including the hidden bins. The plots are meant for single loci.

**The drawn shape is cut off at the top**
: `--max` is lower than the signal. Raise it or leave it out.

**pyGenomeTracks does not know `signal_velocity`**
: Use the command `signalvelocity-tracks`, or see [](pygenometracks.md#using-the-plain-pygenometracks-command).

**pyGenomeTracks takes very long with a GTF**
: Give `--region` when you write the INI. The genes of that region are then copied to a small file.

**Something else?** Open an [issue on GitHub](https://github.com/forrest1988/signalvelocity/issues) with the command, the
message and, if there is one, the `*.params.json` file.
