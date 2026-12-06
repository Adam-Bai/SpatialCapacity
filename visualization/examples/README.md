# Figure examples

[Overview](../README.md) · [Figure catalog](../FIGURE_INDEX.md)

## Rendered Python figures

![Synthetic ARI comparison, capacity response and spatial domains](preview.webp)

These panels are actual outputs of [plot_python.py](../scripts/plot_python.py), resized for display. They use synthetic Demo20 inputs (three benchmark slices, first slice for spatial plots). The basic script produced 26 panels in the local demonstration.

| Panel | Output |
|---|---|
| ARI comparison | benchmark_ARI |
| Capacity response | capacity_curve_Demo20 |
| Reference domains | reference_Demo20__Demo20_1 |

These examples are not observed biological data or valid benchmark comparisons.

## Color palettes

![Shared model and categorical colors](palette.svg)

See [palette.json](../config/palette.json) to customize the colors.

## Generate a gallery

From the visualization directory:

~~~bash
bash run_v3.sh --demo pdf,svg
~~~

Open the generated index.html. Full advanced Python and R runtime validation remains pending.
