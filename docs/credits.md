# Credits and citation

## The method and the original software

pycycle is a port. **All scientific credit belongs to the authors of
tricycle:**

> Shijie C. Zheng, Genevieve Stein-O'Brien, Jonathan J. Augustin, Jared
> Slosberg, Giovanni A. Carosso, Briana Winer, Gloria Shin, Hans T. Bjornsson,
> Loyal A. Goff, Kasper D. Hansen. *Universal prediction of cell cycle
> position using transfer learning.* Genome Biology **23**, 41 (2022).
> [doi:10.1186/s13059-021-02581-y](https://doi.org/10.1186/s13059-021-02581-y)

The R/Bioconductor package was written and is maintained by Shijie C. Zheng in
the laboratory of Kasper D. Hansen.

* GitHub: <https://github.com/hansenlab/tricycle>
* Bioconductor: <https://bioconductor.org/packages/tricycle>

Everything pycycle computes was designed by these authors: the idea of
projecting new data into a transferable cell cycle embedding, the neurosphere
reference itself, the definition of cell cycle position as the angle in that
embedding, the periodic loess, the total-UMI diagnostic, the visualisations
with a cyclic colour scale, and the procedure for learning a new reference.
The example dataset and the reference matrix shipped with pycycle are their
data. Much of the wording of this documentation follows the tricycle manual
and vignette.

## How to cite

If pycycle contributes to published work, **cite Zheng et al. (2022)**. There
is no separate publication for pycycle. If it is useful to say which
implementation was used, add the pycycle version and repository URL in the
methods.

```bibtex
@article{Zheng.2022,
  title   = {Universal prediction of cell cycle position using transfer learning},
  author  = {Zheng, Shijie C. and Stein-O'Brien, Genevieve and Augustin, Jonathan J. and
             Slosberg, Jared and Carosso, Giovanni A. and Winer, Briana and Shin, Gloria and
             Bjornsson, Hans T. and Goff, Loyal A. and Hansen, Kasper D.},
  journal = {Genome Biology},
  year    = {2022},
  volume  = {23},
  pages   = {41},
  doi     = {10.1186/s13059-021-02581-y}
}
```

## The discrete stage assignment is a different method

`estimate_schwabe_stage` ports tricycle's `estimate_Schwabe_stage`, which the
tricycle authors included "only for the purpose of convenience" and which
"is not part of tricycle method". It is a slightly modified re-implementation
of the assignment in the Revelio package. If you use it, cite:

> Schwabe D, Formichetti S, Junker JP, Falcke M, Rajewsky N. *The
> transcriptome dynamics of single cells during the cell cycle.* Molecular
> Systems Biology **16**, e9946 (2020).
> [doi:10.15252/msb.20209946](https://doi.org/10.15252/msb.20209946)

The marker genes come from Whitfield et al., *Molecular Biology of the Cell*
**13**, 1977-2000 (2002),
[doi:10.1091/mbc.02-02-0030](https://doi.org/10.1091/mbc.02-02-0030).

## Software reproduced or relied upon

* **scikit-misc**, wrapping the loess routines of W. S. Cleveland, E. Grosse
  and M.-J. Shyu, which also underlie `stats::loess`.
* The R packages whose behaviour is matched numerically: **circular**,
  **scater**, **BiocSingular**, **grDevices**.
* NumPy, SciPy, pandas, AnnData, matplotlib.

## License

tricycle is licensed under GPL-3. As a derivative work, pycycle is distributed
under the same license. The full notices are in
[`NOTICE.md`](https://github.com/gofflab/pycycle/blob/main/NOTICE.md).
