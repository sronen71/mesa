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

## Short changes to convection and boundary mixing

[The sensitivity pilot](results/boundary.csv) starts at the 20 M☉ early-iron checkpoints with 128 and 204 isotopes. Hold the mass grid fixed, keep the 1 GK split, and advance 64 s. Compare steady Cox and time-dependent convection with all overshooting switched off. Then enable the existing test-suite overshoot rules with Cox. Each test uses a 32 s time cap, a 16 s cap and a perturbation to 32.3125 s. The perturbation advances the first step by five representable age increments, about 1%. The second step ends at the original target. This perturbation measures sensitivity and is never used to select a faster initial step.

| Comparison | Final heating profile difference, 128 and 204 | Largest change in any mass fraction |
|---|---:|---:|
| Perturb first step within each prescription | 0.25–0.27% | 0.00031 |
| Halve step within each prescription | 22.6–35.2% | 0.0544 |
| TDC versus Cox, no overshoot, 16 s cap | 24.7% | 0.0105 |
| Enable overshoot with Cox, 16 s cap | 12.4% | 0.0371 |

Heating differences are mass-weighted profile L¹ relative to the first named CSV run. Here the fixed-mesh boundary between the dominant isotopes stayed put. The presence of convection within the silicon layer varied. No contact occurred. At the finer cap the differences between convection prescriptions are comparable to the effects of timestep refinement. The short interval does not allow the physics to adjust before a merger, and offers no basis for selecting a physics prescription or claiming a change to the projected speed.

For each network, run the following from a fresh folder in the same hybrid environment. The [boundary driver](boundary_run.py) overrides the four test-suite overshoot rules. The comparison checks the effective input assignments before measuring the differences.

```bash
for case in Cox-off TDC-off Cox-normal; do
  driver=boundary_run
  if [[ $case == Cox-normal ]]; then driver=profile_run; fi
  for h in 32 16 32.3125; do
    python3 "$X/$driver.py" hot "boundary-$N-$case-$h" "$BIN" --net "$N" --same-network \
       --model "$MODEL" --mode combined --split 1e9 --mesh fixed --mlt "${case%-*}" \
       --dt "$h" --steps 12 --duration 64
  done
done
python3 "$X/boundary_check.py" boundary.csv  # after both networks
```
