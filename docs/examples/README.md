# Examples from public data

Twelve examples from six public studies. Every example has an interactive page (HTML) and two figures (PNG): the
published **arrows** and the **flow** style. Red = more signal in condition B, blue = less, grey
flow lines = signal present in both.

The **Open interactive page** links below start the page in your browser. To keep a copy, download the `.viewer.html` file
from this folder; it works without internet or installation. See [Interactive viewer](https://github.com/forrest1988/signalvelocity/blob/dev/v0.3-easy-cli/README.md#interactive-viewer) and
[Flow style](https://github.com/forrest1988/signalvelocity/blob/dev/v0.3-easy-cli/README.md#flow-style) for how to read and tune the plots.

## Datasets

| Example | GEO series | Condition A | Condition B | Genome | Paper |
|---|---|---|---|---|---|
| [FXN, H3K4me3](#fxn-h3k4me3) | [GSE196619](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196619) | [GSM5896874](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5896874), [GSM5896875](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5896875), DMSO | [GSM5896894](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5896894), [GSM5896895](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5896895), SynGR1 | hg38 | [Brandon 2026, Nat Cell Biol](https://doi.org/10.1038/s41556-026-02044-1) |
| [FXN, H3K9me3](#fxn-h3k9me3) | [GSE196619](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196619) | [GSM9853421](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9853421), [GSM9853429](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9853429), DMSO | [GSM9853423](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9853423), [GSM9853431](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM9853431), SynGR1 | hg38 | [Brandon 2026, Nat Cell Biol](https://doi.org/10.1038/s41556-026-02044-1) |
| [FXN, HP1α](#fxn-hp1α) | [GSE196619](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196619) | [GSM5896882](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5896882), [GSM5896883](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5896883), DMSO | [GSM5896902](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5896902), [GSM5896903](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5896903), SynGR1 | hg38 | [Brandon 2026, Nat Cell Biol](https://doi.org/10.1038/s41556-026-02044-1) |
| [FXN, HP1γ](#fxn-hp1γ) | [GSE196619](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE196619) | [GSM5896890](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5896890), [GSM5896891](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5896891), DMSO | [GSM5896910](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5896910), [GSM5896911](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5896911), SynGR1 | hg38 | [Brandon 2026, Nat Cell Biol](https://doi.org/10.1038/s41556-026-02044-1) |
| [HOXA, H3K4me3](#hoxa-h3k4me3) | [GSE60240](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60240) | [GSM1468401](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1468401), WT | [GSM1468402](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1468402), CTCF site deleted | mm9 | [Narendra 2015, Science](https://doi.org/10.1126/science.1262088) |
| [HOXA, H3K27me3](#hoxa-h3k27me3) | [GSE60240](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE60240) | [GSM1468398](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1468398), WT | [GSM1468399](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1468399), CTCF site deleted | mm9 | [Narendra 2015, Science](https://doi.org/10.1126/science.1262088) |
| [SUV39H2, PRO-seq](#suv39h2-pro-seq) | [GSE144786](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144786) | [GSM4296314](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4296314), 0 h | [GSM4296315](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4296315), 1 h auxin (NELF-C degraded) | hg19 | [Aoi 2020, Mol Cell](https://doi.org/10.1016/j.molcel.2020.02.014) |
| [RAB8B, PRO-seq](#rab8b-pro-seq) | [GSE144786](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144786) | [GSM4296314](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4296314), 0 h | [GSM4296315](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4296315), 1 h auxin (NELF-C degraded) | hg19 | [Aoi 2020, Mol Cell](https://doi.org/10.1016/j.molcel.2020.02.014) |
| [FLCN, PRO-seq](#flcn-pro-seq) | [GSE144786](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE144786) | [GSM4296314](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4296314), 0 h | [GSM4296315](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4296315), 1 h auxin (NELF-C degraded) | hg19 | [Aoi 2020, Mol Cell](https://doi.org/10.1016/j.molcel.2020.02.014) |
| [YTHDC2, nuclear RNA](#ythdc2-nuclear-rna) | [GSE137727](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE137727) | [GSM4086000](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4086000), control | [GSM4086001](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4086001), auxin (CPSF73 degraded) | hg38 | [Eaton 2020, Genes Dev](https://doi.org/10.1101/gad.332833.119) |
| [LHX2, H3K27me3](#lhx2-h3k27me3) | [GSE147780](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE147780) | [GSM4445812](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4445812), K27M removed | [GSM4445791](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4445791), H3K27M | hg19 | [Harutyunyan 2020, Cell Rep](https://doi.org/10.1016/j.celrep.2020.108390) |
| [ZMYND8, H3K4me3](#zmynd8-h3k4me3) | [GSE104983](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE104983) | [GSM2813028](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2813028), untreated | [GSM2813034](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2813034), KDM5 inhibitor C70, 7 days | hg19 | [Hinohara 2018, Cancer Cell](https://doi.org/10.1016/j.ccell.2018.10.014) |

The signal is plotted as deposited in GEO, without further normalisation. Gene models are UCSC refGene. The pages contain
only the region and its surroundings; further out the signal is shown as 0. If you use these data, please cite the original papers.

The four *FXN* examples are the panels of Fig. 1c–f of the paper that introduced velocity plots, with the same region, bins (50 bp)
and layers (5). Each track is the mean of the two IP replicates listed, without subtraction of the input; with `--legacy` and the
region `chr9:69,035,300-69,039,300`, these tracks give the published arrows. GEO calls the compound SynTEF1. To make such a mean yourself:
`bigwigAverage -b rep1.bw rep2.bw -bs 1 -o mean.bw` (deepTools).

## FXN, H3K4me3

Lymphoblasts of a Friedreich ataxia patient (GM15850) after 24 h with SynGR1, which switches on the silenced *FXN* gene: H3K4me3 widens into the gene body. Total signal rises 1.2 times, and the summit stays in place.

`chr9:69,035,000-69,039,600` (hg38) · **[Open interactive page](https://forrest1988.github.io/signalvelocity/examples/FXN_H3K4me3.viewer.html)** · [arrows PNG](FXN_H3K4me3.arrows.png) · [flow PNG](FXN_H3K4me3.flow.png)

![FXN, H3K4me3: arrows](FXN_H3K4me3.arrows.png)

![FXN, H3K4me3: flow](FXN_H3K4me3.flow.png)

*Note:* The published figure describes a 3' movement into the gene body. The flow lines are vertical, because signal is gained on the right and hardly lost anywhere: the peak widens and does not shift.

## FXN, H3K9me3

The same cells and region: H3K9me3 rises 1.6 times, most of all between the promoter and the GAA repeat in intron 1.

`chr9:69,035,000-69,039,600` (hg38) · **[Open interactive page](https://forrest1988.github.io/signalvelocity/examples/FXN_H3K9me3.viewer.html)** · [arrows PNG](FXN_H3K9me3.arrows.png) · [flow PNG](FXN_H3K9me3.flow.png)

![FXN, H3K9me3: arrows](FXN_H3K9me3.arrows.png)

![FXN, H3K9me3: flow](FXN_H3K9me3.flow.png)

*Note:* Nearly all change is gain in place.

## FXN, HP1α

The same cells and region: HP1α rises 1.6 times over the promoter and the first intron.

`chr9:69,035,000-69,039,600` (hg38) · **[Open interactive page](https://forrest1988.github.io/signalvelocity/examples/FXN_HP1a.viewer.html)** · [arrows PNG](FXN_HP1a.arrows.png) · [flow PNG](FXN_HP1a.flow.png)

![FXN, HP1α: arrows](FXN_HP1a.arrows.png)

![FXN, HP1α: flow](FXN_HP1a.flow.png)

*Note:* Low signal (at most 5), so small features are partly noise. The flow lines that start in the blue part upstream of the gene rest on one small loss; most of the change is gain in place.

## FXN, HP1γ

The same cells and region: the HP1γ peak at the promoter doubles in height.

`chr9:69,035,000-69,039,600` (hg38) · **[Open interactive page](https://forrest1988.github.io/signalvelocity/examples/FXN_HP1g.viewer.html)** · [arrows PNG](FXN_HP1g.arrows.png) · [flow PNG](FXN_HP1g.flow.png)

![FXN, HP1γ: arrows](FXN_HP1g.arrows.png)

![FXN, HP1γ: flow](FXN_HP1g.flow.png)

*Note:* Nearly all change is gain in place. HP1γ is called HP1y in GEO.

## HOXA, H3K4me3

Mouse motor neurons without the CTCF site between Hoxa5 and Hoxa6: H3K4me3 extends across the lost boundary to Hoxa7.

`chr6:52,120,000-52,185,000` (mm9) · **[Open interactive page](https://forrest1988.github.io/signalvelocity/examples/HOXA_H3K4me3.viewer.html)** · [arrows PNG](HOXA_H3K4me3.arrows.png) · [flow PNG](HOXA_H3K4me3.flow.png)

![HOXA, H3K4me3: arrows](HOXA_H3K4me3.arrows.png)

![HOXA, H3K4me3: flow](HOXA_H3K4me3.flow.png)

*Note:* No spike-in. H3K4me3 is also about 1.2 times higher away from the boundary, so part of the gain may be scaling. The few flow lines that run from Hoxa5 to Hoxa7 rest on one small loss; most of the change is gain in place.

## HOXA, H3K27me3

The same cells and region: H3K27me3 retreats where H3K4me3 extends. The flow lines that leave the plot on the right lead to a small gain outside the region.

`chr6:52,120,000-52,185,000` (mm9) · **[Open interactive page](https://forrest1988.github.io/signalvelocity/examples/HOXA_H3K27me3.viewer.html)** · [arrows PNG](HOXA_H3K27me3.arrows.png) · [flow PNG](HOXA_H3K27me3.flow.png)

![HOXA, H3K27me3: arrows](HOXA_H3K27me3.arrows.png)

![HOXA, H3K27me3: flow](HOXA_H3K27me3.flow.png)

*Note:* No spike-in.

## SUV39H2, PRO-seq

Human DLD-1 cells after NELF-C degradation: the paused polymerase peak moves about 90 bp downstream (to the right).

`chr10:14,920,700-14,921,400` (hg19) · **[Open interactive page](https://forrest1988.github.io/signalvelocity/examples/SUV39H2_PROseq.viewer.html)** · [arrows PNG](SUV39H2_PROseq.arrows.png) · [flow PNG](SUV39H2_PROseq.flow.png)

![SUV39H2, PRO-seq: arrows](SUV39H2_PROseq.arrows.png)

![SUV39H2, PRO-seq: flow](SUV39H2_PROseq.flow.png)

*Note:* Plus strand, one library per time point, 10 bp bins.

## RAB8B, PRO-seq

The same experiment: the peak moves about 50 bp downstream (to the right).

`chr15:63,481,600-63,482,300` (hg19) · **[Open interactive page](https://forrest1988.github.io/signalvelocity/examples/RAB8B_PROseq.viewer.html)** · [arrows PNG](RAB8B_PROseq.arrows.png) · [flow PNG](RAB8B_PROseq.flow.png)

![RAB8B, PRO-seq: arrows](RAB8B_PROseq.arrows.png)

![RAB8B, PRO-seq: flow](RAB8B_PROseq.flow.png)

*Note:* Plus strand, one library per time point, 10 bp bins.

## FLCN, PRO-seq

The same experiment on the minus strand: downstream is to the left, and the peak moves about 100 bp.

`chr17:17,139,800-17,140,700` (hg19) · **[Open interactive page](https://forrest1988.github.io/signalvelocity/examples/FLCN_PROseq.viewer.html)** · [arrows PNG](FLCN_PROseq.arrows.png) · [flow PNG](FLCN_PROseq.flow.png)

![FLCN, PRO-seq: arrows](FLCN_PROseq.arrows.png)

![FLCN, PRO-seq: flow](FLCN_PROseq.flow.png)

*Note:* Minus-strand values are negative in the GEO files and shown here as positive values. SignalVelocity needs non-negative signal, so flip the sign before you use these two files yourself.

## YTHDC2, nuclear RNA

Human HCT116 cells after CPSF73 degradation: transcription continues past the gene end, while the total signal in the window stays the same (1.03 times).

`chr5:113,500,000-113,800,000` (hg38) · **[Open interactive page](https://forrest1988.github.io/signalvelocity/examples/YTHDC2_nuclearRNA.viewer.html)** · [arrows PNG](YTHDC2_nuclearRNA.arrows.png) · [flow PNG](YTHDC2_nuclearRNA.flow.png)

![YTHDC2, nuclear RNA: arrows](YTHDC2_nuclearRNA.arrows.png)

![YTHDC2, nuclear RNA: flow](YTHDC2_nuclearRNA.flow.png)

*Note:* This is RNA, so "movement" means read-through, not a moving protein or histone mark.

## LHX2, H3K27me3

Human glioma line DIPGXIII with the H3K27M mutation, compared with the same line after removing it: H3K27me3 is confined to its core.

`chr9:126,720,000-126,840,000` (hg19) · **[Open interactive page](https://forrest1988.github.io/signalvelocity/examples/LHX2_H3K27me3.viewer.html)** · [arrows PNG](LHX2_H3K27me3.arrows.png) · [flow PNG](LHX2_H3K27me3.flow.png)

![LHX2, H3K27me3: arrows](LHX2_H3K27me3.arrows.png)

![LHX2, H3K27me3: flow](LHX2_H3K27me3.flow.png)

*Note:* We chose this locus; the paper does not name it. GEO does not say how the "normalized" tracks were scaled, so the gain at the core may partly be scaling.

## ZMYND8, H3K4me3

Human MCF7 cells treated with a KDM5 inhibitor: H3K4me3 spreads and rises.

`chr20:45,970,000-46,000,000` (hg19) · **[Open interactive page](https://forrest1988.github.io/signalvelocity/examples/ZMYND8_H3K4me3.viewer.html)** · [arrows PNG](ZMYND8_H3K4me3.arrows.png) · [flow PNG](ZMYND8_H3K4me3.flow.png)

![ZMYND8, H3K4me3: arrows](ZMYND8_H3K4me3.arrows.png)

![ZMYND8, H3K4me3: flow](ZMYND8_H3K4me3.flow.png)

*Note:* The total signal rises 2.4 times, so an ordinary differential test would find this region too.

## Rebuild

[`make_examples.py`](make_examples.py) reads the needed windows from GEO and rebuilds all files in this folder (needs
pyGenomeTracks):

```bash
python docs/examples/make_examples.py
```

The command shown on each page names the original GEO files. To run it, download the files from the GEO samples above first (for FXN, average the replicates as shown above).
