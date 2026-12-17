# Plotting: `pycycle.pl`

matplotlib counterparts of tricycle's ggplot2 figures. They convey the same
information as the R originals but are not pixel-identical. Each function
returns the `Axes` it drew on and accepts an existing `ax`, so the plots
compose with ordinary matplotlib layouts.

Cell cycle position is circular, so it must be displayed with a colour scale
that wraps around. `cyclic_colors` reproduces the palette of the R package
exactly.

::: pycycle.pl.plot_emb_circle_scale
::: pycycle.pl.circle_scale_legend
::: pycycle.pl.plot_ccposition_den
::: pycycle.pl.cyclic_cmap
::: pycycle.pl.cyclic_colors
