# Changelog

Newest first.

## 0.3.0.dev0 (unreleased, development branch `dev/v0.3-easy-cli`)

### Added
- Flow: signal can now only leave places that lose signal and only arrive at places that gain it. Before, an uneven gain
  was partly drawn as movement from a place that had lost nothing. A pure gain or a pure loss now has only vertical lines.
  Flow figures drawn with earlier development versions change; arrows do not.
- `--min-move` (viewer: *Keep small changes in place*, pyGenomeTracks: `min_move`): changes below this fraction of the
  maximum (default 4%) do not take part in movement, so noise does not feed a real gain.
- Flow lines are finer and closer by default: `--line-weight` 0.15 (was 0.5) and `--line-density` 2.5 (was 2). The viewer
  slider for the line weight starts at 5%.
- Flow uses hidden bins of four times the reach (was two), because signal further away has more influence with the new rule.
- Documentation pages for Read the Docs: `docs/source/` (Sphinx, Markdown), `.readthedocs.yaml`, `docs/requirements.txt`.
  Build locally with `pip install -r docs/requirements.txt . && sphinx-build -W docs/source docs/build/html`.
- `--unchanged grey|hide|colour` for the flow style (also in the viewer and as `unchanged` in the pyGenomeTracks track).
  New default `grey`: flow lines have colour only between the lower and the higher track, where the conditions differ.
  Before, lines kept their colour down to 0, which made small changes on high signal look large. `colour` = old look.
- `docs/examples/`: the four *FXN* panels of Fig. 1c–f of the paper (H3K4me3, H3K9me3, HP1α, HP1γ), drawn from the GEO files.
  `make_examples.py --only NAME` rebuilds single examples.
- `docs/examples/`: eight regions from five public GEO datasets as interactive pages and PNG figures (arrows and
  flow), with accession numbers; `make_examples.py` rebuilds them from GEO. Online: https://forrest1988.github.io/signalvelocity/examples/
- One-command interface: `signalvelocity -a A.bw -b B.bw -r chr:start-end`. Reads bigWig
  or bedGraph directly, so the bigwigCompare pre-binning step is no longer needed.
- Hidden flank bins (5 per side, what the kernel needs) are read automatically beyond the
  region; the displayed bins always cover the whole region.
- Automatic grid: round bin size giving ~80 bins (not finer than the track resolution),
  layers ≈ bins/14 (3-10); `-n/--bins`, `-s/--bin-size`, `-l/--layers`, `--max` override.
- Arrow width and length derived from the column spacing (proportions of the published
  plots); `--arrow-width`, `--arrow-scale` override.
- New figure: arrows drawn over the fused signal shape max(A, B), genomic x-axis, signal
  y-axis with layer guides, a track panel with both signals and a red/blue difference
  band, title, subtitle and arrow key; editable text in PDF/SVG.
- `--smooth` (default: one bin wide) for the fused shape and track lines, so the drawn
  shape matches the resolution of the arrows.
- `--sweep-layers` / `--sweep-bins` contact sheet for choosing parameters.
- BED input with several regions (one figure each).
- Provenance outputs: `*.bins.bed`, `*.vectors.tsv`, `*.params.json`.
- `--legacy` reproduces v0.2.0 numerics exactly (tested against `core.py`).
- `pyproject.toml` with a `signalvelocity` console script; pytest suite (engine vs.
  Extended Data Fig. 2 toy example, legacy equivalence, kernel symmetry, flank
  sufficiency, binning, bedGraph handling, CLI).

- pyGenomeTracks track type `signal_velocity` (`SignalVelocityTrack.py`) and the
  `signalvelocity-tracks` command: pyGenomeTracks with the track loaded, `ini` to write an INI or
  add the track to an existing one, `register`/`unregister` for the plain `pyGenomeTracks`
  command. Optional dependency (`pip install .[tracks]`). Arrows are identical to the
  `signalvelocity` command and follow inverted axes.

- pyGenomeTracks track type `signal_velocity_pair`, the lower panel written by `signalvelocity-tracks ini`:
  both signals on the y axis of the velocity track, by default as the smooth lines whose maximum is the
  grey shape (`line_shape = smooth`). `ini --steps` (`line_shape = bins`) gives the exact bin values of
  the arrows, `--full-resolution` ordinary bigWig tracks.

- Interactive viewer: `--viewer` writes one self-contained HTML page with sliders for bins, layers, scale and
  arrow size, moving and zooming, values on hover, optional genes (`--genes`), SVG/PNG export and the
  command that reproduces the view. The calculation is ported to JavaScript (`viewer_assets/engine.js`) and
  tested against the Python code.

- Flow style: `--style flow` draws evenly spaced lines instead of arrows, from a new model that splits the change into
  signal moving along the genome and signal gained or lost in place (`flow.py`, linearised unbalanced optimal
  transport). `--reach`, `--line-density`, `--line-weight` and `--min-change` tune it; `*.flow.tsv` holds the numbers.
  Also in the viewer (Arrows | Flow switch with its own sliders) and in the pyGenomeTracks track (`style = flow`,
  `ini --style flow`). Arrows stay the default and are unchanged.

### Changed
- `--panel-height` is used as given (values outside 0.9-5 in were clipped before).

### Fixed (default mode; `--legacy` keeps the v0.2.0 behaviour)
- Horizontal kernel typo in `core.getH`: one condition-2 term (two layers above, two bins
  left) was divided by 8 instead of 64.
- One bin too many trimmed on each side: the kernel needs 5 flank bins, v0.2.0 dropped 6.
- Scaling maximum no longer rounded up to an integer (left layers empty for signals < ~1).
- bedGraph rows covering several bins (deepTools merges equal consecutive bins) are
  expanded instead of being read as 0.

### Unchanged
- `python -m signalvelocity.cli A.bdg B.bdg --binSize ... --regionsBedFile ... --outfilePrefix ...`
  still runs the v0.2.0 code (`core.py`, untouched).

## 0.2.0
- Archived release used in Brandon et al., Nat Cell Biol 2026 (Zenodo 10.5281/zenodo.17596297).
