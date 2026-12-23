# Reading the plots

## The parts of a plot

| Part | Meaning |
|---|---|
| Grey shape | the higher of the two tracks at each position |
| Red arrow or line | more signal in condition B |
| Blue arrow or line | less signal in condition B |
| Panel below | both tracks, with the difference in red and blue |

## Arrows

The region is cut into bins (columns) and the signal height into layers (rows). An arrow belongs to one bin and one
layer.

- **Up or down:** signal is gained or lost at this height. Pale arrows mark small changes.
- **Left or right:** the arrow leans towards the side where the change is larger, looking 5 bins to each side.
- **No arrow:** nothing changes there. Below the lower of the two tracks both conditions have the same signal, so
  arrows appear only where the tracks differ.

:::{warning}
A sideways arrow does not say that signal moves that way. It compares the *size* of the change on the two sides.
:::

## Four typical changes

```{image} ../img/example_flow_simulated.png
:alt: Arrows and flow for a simulated shift, spread, gain and loss
```

*Simulated data. Top: arrows; middle: [flow style](flow.md); bottom: the two tracks.*

| Change | Arrows | Flow |
|---|---|---|
| Shift | a blue group next to a red group | lines sink in the old peak, cross over and rise in the new one |
| Spread | blue at the summit, red on both flanks | lines run from the centre outwards |
| Gain in place | red, pointing up and towards the summit | nearly vertical red lines |
| Loss in place | blue, pointing down | nearly vertical blue lines |

## Before you draw conclusions

- **One plot is one region and one pair of tracks.** It shows no replicates and no significance. Use a differential
  analysis for that, and the plot to show *how* the signal changes.
- **"Lost here, gained there" is not proof of movement.** The plots describe the signal, not individual molecules.
- **Check a control.** Plot two replicates of the same condition with the same settings. What you see there is noise.
- **Check the normalisation.** If everything around your region is slightly red or blue, the tracks may be scaled
  differently.
- **Try other settings.** A real effect stays visible with somewhat more or fewer bins and layers.
