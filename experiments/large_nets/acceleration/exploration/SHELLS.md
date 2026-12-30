# A diagnostic for shell contact

[The layer check](shells.py) classifies each mass cell by the isotope with the highest mass fraction. It takes a contiguous ²⁸Si-dominated region directly below a contiguous ¹⁶O-dominated region. Where several pairs exist it takes the largest combined mass and records the number of pairs. This is an observable composition boundary. It need not coincide with a maximum in the separate oxygen and silicon burning rates.

For these two layers the calculation finds the outermost convectively mixed silicon cell and the innermost convectively mixed oxygen cell, using MESA mixing type 1. The gap is the mass between their facing edges. Zero means contiguous convection, and a blank indicates that at least one of the layers lacks a convective cell. Only a zero gap is counted as contact. Overshoot, semiconvection and other forms of transport can still move fuel across a nonzero gap. Where the profile includes MESA's mass-coordinate mixing coefficient σ, the table also gives the endpoint estimate σ(Xₒ,out − Xₒ,in) of the inward oxygen flux across the common face. Masses use M☉ and fluxes use M☉/s. A flux at a changing boundary is distinct from a change in the mass of oxygen inside it.

## Iron core to collapse

The [415 accepted profiles](results/continuous_shells.csv) come from the two existing 20 M☉ [continuous runs](../../PROGRESS.md) through the first 1,000 km/s crossing. There was one adjacent pair at every output. Its interface stayed near 2.2922 M☉.

| Network | Both sides convective | One or both absent | Minimum measurable gap | Contact |
|---|---:|---:|---:|---:|
| 128 | 108 | 97 | 0.5303 M☉ | 0 |
| 204 | 115 | 95 | 0.4850 M☉ | 0 |

No boundary crossing was resolved in this window. These runs began after iron-core formation and use a test-suite star. They do not establish the earlier mixing history or reproduce the two research tracks.

## Endpoint cross-check

[The archived 20 M☉ pair](results/archive_shells.csv) comes from the published data already used in the cost model. The total ²⁴Mg/²⁸Si mass ratios reproduce the plan's page 3 figures at the quoted precision. In the oxygen-dominated layer the single star contains about 14 times as much ⁴⁰Ca as the stripped donor. Both have a finite convective gap at their last output. The final composition can retain the effects of earlier mixing even after the regions have separated. These endpoints cannot time or classify an earlier merger.

| Star | Total ²⁴Mg/²⁸Si | ⁴⁰Ca in oxygen layer | ¹⁶O in silicon layer | Final gap |
|---|---:|---:|---:|---:|
| Single | 0.5644 | 0.02741 M☉ | 0.01647 M☉ | 0.2859 M☉ |
| Stripped | 1.5193 | 0.001946 M☉ | 0.005156 M☉ | 0.2087 M☉ |

Recreate the tables with the continuous restart directories and the profile arrays produced by [archive.py](../archive.py) for [Laplace et al. 2021](https://doi.org/10.5281/zenodo.5556959).

```bash
python3 "$X/test_shells.py"
python3 "$X/shells.py" continuous_shells.csv "$RUN128" "$RUN204"
python3 "$X/shells.py" archive_shells.csv "$SERIES"/{single,binary}-20-final.npz
```
