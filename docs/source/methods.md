# Methods in detail

## In short

- Both tracks are averaged in equal bins. The bins beside the region that the calculation needs are read and not drawn.
- **Arrows** (published method): the signal is cut into layers. An arrow points up or down with the change in its cell and
  leans towards the side with the larger change within 5 bins.
- **Flow** (new in 0.3): the change is split into signal that moves along the genome and signal gained or lost in place.
  The split is the cheapest one for a given *reach*, under the rule that signal only leaves places that lose it and only
  arrives at places that gain it.
- Neither is a statistical test, and neither shows that individual molecules moved.

## Text for a methods section

Replace the values in brackets with those in `*.params.json`.

> **Arrows.** Velocity plots were drawn with SignalVelocity ([version]; Brandon et al., 2026). Signal was averaged in
> [n] bins of [size] bp and divided into [L] layers of [step] signal units each. Arrows show the change from [A] to [B]:
> the vertical component is the change within a layer, and the horizontal component points to the side with the larger
> weighted change within 5 bins.

> **Flow.** Flow lines were drawn with SignalVelocity ([version], `--style flow`). The difference between [A] and [B] in
> [n] bins of [size] bp was divided into movement along the genome and gain or loss in place by linearised unbalanced
> optimal transport with a reach of [reach] bp, in which signal can only leave bins with a loss and only arrive in bins with
> a gain. Changes below [4]% of the maximum were treated as gain or loss in place, and changes below [1]% are not shown.

## Reading and binning

1. The displayed bins cover the whole region. With an automatic bin size, the tool takes the round number (1, 1.5, 2, 2.5,
   3, 4, 5, 6 or 7.5 times a power of ten) closest to a region length / 80, and not finer than the tracks.
2. The bin value is the mean of the per-base values. Bases without data count as 0, the same rule as
   `bigwigCompare --operation mean` in deepTools.
3. Hidden bins are added on both sides: 5 for arrows, four times the reach for flow.
4. The scale *M* is the highest displayed bin of both tracks, or `--max`.

*Why 80 bins:* with 70 to 100 bins and 5 to 7 layers the arrows stay readable at the width of a journal page. This range
worked best when the plots were tuned by hand.

*Why missing data count as 0:* in coverage tracks, a missing value nearly always means no reads. Leaving these bases out of
the mean would raise the value of sparse bins.

## Arrows

As in Brandon et al. (2026), Methods, "Velocity plots", and Extended Data Fig. 2.

### Layers

Each of the *L* layers holds *M* / *L* of signal. The signal of a bin fills the layers from the bottom up, and the top one is
filled partly. A signal of 4.3 with a step of 1 gives 1, 1, 1, 1 and 0.3. The layers of A are then subtracted from
those of B, which gives a change *d* between -1 and 1 for every cell.

```{image} figures/layers.png
:alt: Binned signal, layers of A and B and their difference
```

*Simulated peak that moves to the right. Only cells between the two tracks change.*

### Vertical part and colour

*V* is the change in the cell or in the cell one layer above, whichever is larger in absolute value. *V* also sets the
colour: red above 0, blue below 0, and fully opaque from |*V*| = 0.3.

### Horizontal part

For the cell in layer *i* and bin *x*, the changes on each side are added up with weights *w*:

$$
R = \sum_{k=0}^{2} \sum_{j=0}^{5} w_{k,j}\, d_{i+k,\;x+j}, \qquad
L = \sum_{k=0}^{2} \sum_{j=0}^{5} w_{k,j}\, d_{i+k,\;x-j}, \qquad
H = |R| - |L|
$$

Here, *k* counts layers upwards and *j* counts bins away from *x*. Layers above the top count as 0. The weights fall with
the distance:

```{image} figures/kernel.png
:alt: Weights of the horizontal part by layer and distance
```

*H* > 0 means that the change is larger on the right. It does not matter whether that change is a gain or a loss. This is
why *H* must not be read as a direction of movement.

### Drawing

Arrows are drawn with `matplotlib.quiver`, centred on their cell. Their size follows from the column spacing (shaft 0.18
and unit length 1.72 times the spacing), which gives the proportions of the published plots at any number of bins.

### Number of layers

One per 14 bins, at least 3 and at most 10. This keeps the panel about 5.4 times as wide as high, and gives 5 to 7 layers
for 70 to 100 bins.

## Flow

### Why the arrows are not simply joined into lines

This was tried first. For a simulated shift, lines through the arrows leave the middle in both directions, because *H*
points to the larger change and not from loss to gain. Lines need a quantity that says where signal goes, so the flow has
its own calculation.

### Model

Per bin, let *D* = *B* - *A*. It is explained by a flux *J*, the signal carried past a point (positive = to the right), and
a source *S*, the signal gained or lost in place:

$$ \frac{dJ}{dx} = S - D $$

Many pairs of *J* and *S* fulfil this. The model takes the one with the lowest cost

$$ \sum \frac{J^2}{\rho} \;+\; r^2 \sum \frac{S^2}{\rho}, \qquad \rho = \frac{A + B}{2} + 0.02\,M $$

where *r* is the reach, under one rule: *S* lies between 0 and *D* in every bin. In a bin that loses signal, movement can
only take signal away, and in a bin that gains signal, it can only bring signal. Bins with a change below `--min-move` (4%
of the maximum) do not take part: there, *S* = *D*.

This is a linearised form of unbalanced optimal transport, a framework also used for single-cell trajectories. Moving
signal over distances well below the reach is cheap; over longer distances, loss here and gain there is usually cheaper.

*Why the rule:* without it, the cheapest solution takes a little signal from places that lose none, because this spreads a
gain over more bins. In a simulation in which one peak doubled beside a stable one, lines then ran from the stable peak to
the growing one although nothing had moved. With the rule, a change in one direction contains no movement at all.

*Why small changes do not take part:* noise makes small losses everywhere, and together they could feed a real gain. In
the same simulation with 1,000 fragments per peak, the false movement was 9 bp without a limit and 3 bp with 4%. A true shift
of 100 or 300 bp lost no movement through the limit.

- *ρ* makes movement cheap where there is signal and expensive where there is none. The added 2% of the maximum prevents
  division by zero.
- No signal passes the outer ends of the hidden bins, so signal further away is not seen. In simulations with random peaks
  everywhere, this changed *J* near the edges by about 0.3% of its full strength in the median, by up to 2.2% in 95% of the
  cases and by 7.5% at most. Do not interpret faint lines at the edge of a plot.
- The solution is unique, because the cost is strictly convex. It is found in a few Newton steps, each of which solves one
  tridiagonal system of equations.
- The part explained by movement is *D* - *S*. It adds up to 0 over all bins, because movement neither creates nor
  destroys signal.

### Lines

A point at height *y* moves sideways with *J* / *ρ* and up or down with *y* · *D* / *ρ*. Lines therefore always sink where
signal is lost and rise where it is gained. An earlier version let the lines follow the outline of the peak instead; they
then rose inside peaks that were losing signal, which was misleading.

Lines are evenly spaced and stay inside the shape of both tracks. With the strength
*s* = √((*J* / *r*)² + *D*²) / *M*:

- a line is drawn where *s* is at least `--min-change`;
- its width grows with √*s*;
- its colour runs from grey (*D* = 0) to full red or blue at |*D*| = 0.15 *M*;
- below the lower of the two tracks it is grey by default (`--unchanged`), because this signal is present in both.

### Why there is no "percent moved"

The share explained by movement depends on the reach. For the same simulated shift of 300 bp it is 34%, 66% or 88% with a
reach of 5, 10 or 20% of the region. A single number would suggest a precision that is not there. The two parts per bin are in `*.flow.tsv`, to be used together with the reach.

## The grey shape and the signal lines

Both tracks are smoothed with a sliding mean one bin wide, and the shape is the higher of the two at each position. It is
not a sum or an average: where the tracks overlap, the overlap is counted once. `--smooth none` shows the values per base.

## How it is tested

The test suite (`pytest tests`) checks, among others, that

- `--legacy` gives the same numbers as the v0.2.0 program and the toy example of Extended Data Fig. 2;
- 5 hidden bins give exactly the same arrows as more;
- mirrored input gives mirrored arrows;
- the flow solution is the cheapest one that obeys the rule, a pure gain or loss contains no movement, and simulated shifts, spreads, gains and losses give the expected picture;
- the viewer and the pyGenomeTracks track draw the same as the command line.
