# Version 0.2.0 and published figures

Version 0.3 keeps the published method but corrects four details of the v0.2.0 program. **`--legacy` brings back the
v0.2.0 numbers exactly**, for example to redraw a published figure.

| v0.2.0 | Version 0.3 | With `--legacy` |
|---|---|---|
| One weight of the sideways part is 1/8 instead of 1/64 (`core.getH`), which makes it slightly asymmetric. The values in Extended Data Fig. 2e were calculated with it; Extended Data Fig. 2d shows 1/64. | weights as in Extended Data Fig. 2d | as in v0.2.0 |
| 6 bins are dropped on each side, although only 5 are needed | 5 hidden bins, read automatically | 6 |
| The maximum is rounded up to a whole number. For signals below about 1 (such as CPM), most layers stay empty. | exact maximum of the displayed bins | rounded up, hidden bins included |
| bedGraph bins are matched by exact coordinates. deepTools joins neighbouring bins with equal values into one row, and those bins were read as 0. | every base is read | as in version 0.3 |

The effect of the weight is small: in the H3K4me3 example, the sideways values change by less than 0.25, and the vertical
values and colours do not change.

## The old commands still work

```bash
# 1. bin each bigWig (add 6 bins per side to the region yourself)
bigwigCompare -b1 X.bw -b2 X.bw --operation mean --binSize 50 \
    --region chr9:69035000:69039600 -o X.bwc.bin_50.bdg --outFileFormat bedgraph
# 2. plot
cd tests
python -m signalvelocity.cli H3K4me3_DMSO.bwc.bin_50.bdg H3K4me3_ST1.bwc.bin_50.bdg \
    --binSize 50 --layers 5 --width 0.017 --scale 6 --yMax 2.5 \
    --regionsBedFile regionOfInterest.bed --outfilePrefix ExpectedOutput.SignalVelocity_H3K4me3
```

The same values with the new command. The two example files already include the 6 extra bins, so the displayed region is
300 bp smaller on each side:

```bash
signalvelocity -a tests/H3K4me3_DMSO.bwc.bin_50.bdg -b tests/H3K4me3_ST1.bwc.bin_50.bdg \
    -r chr9:69035300-69039300 --bin-size 50 --layers 5 --legacy
```
