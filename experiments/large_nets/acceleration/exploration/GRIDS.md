# Can a cheaper grid resolve the same profiles?

The [resolution experiment](results/grids.csv) covers the same 384 seconds in each of four late restarts. Each group starts from a common model, keeps the active network unchanged and uses the hybrid split solver. The 25 M☉ model is burning silicon. The 20 M☉ model already has an iron core. We use their existing inlist physics, including their different convection prescriptions.

## Outcome

The spatial rule increased the zone count in every case. Adding the time rule never changed the next step. Compared with the same capped controls, the combined algorithm would **lose 20.7% and 31.2%** in the whole-run estimates if the respective silicon costs scaled this way. There is no speedup to adopt.

| Phase | Network | Standard wall s | Spatial rule | Time rule | Both |
|---|---:|---:|---:|---:|---:|
| Silicon | 128 | 9.47 | 13.69 | 9.63 | 13.41 |
| Silicon | 204 | 2.96 | 4.78 | 3.10 | 4.78 |
| Early iron | 128 | 2.27 | 4.50 | 2.30 | 4.53 |
| Early iron | 204 | 4.10 | 8.71 | 4.03 | 8.77 |

The isolated 128 silicon control with a 64 s cap took only 5.84 s. It avoided the rejection sequence at the longer cap. In 204 silicon the same change took 5.53 s instead of 2.96 s. Neither cap is a proposed default. In all four cases mesh refinement still changed the local mass fraction of at least one species by more than 0.1. The largest final mass-sum error was below 10⁻¹² and the maximum reported relative step energy error was below 1.6 × 10⁻⁹. Satisfying those budgets alone cannot establish profile accuracy. The spatial rule reduced the worst abundance discrepancy but exceeded the luminosity range in all four tests. Tiny roundoff differences can also register in the raw, strict range count even when step lengths match exactly.

The [pointwise trace](results/curvature.csv) first limited the next step from 75.6 s to 2.53 s because of density in a surface cell of 5.49 × 10⁻⁹ M☉. Later the largest slope change moved to a composition boundary at 6.73 M☉. Components 1 and 2 represent ln T and ln ρ, followed by species in network order. The test reached the 25-model cap after advancing 175.0 of 384 s. It is excluded from timing comparisons.

In the fixed-grid check one 128 s trial was rejected. The other seven full steps differed from two half steps by 0.0062–0.101 in the ²⁸Si mass fraction. In 204 silicon the largest change occurred near 1.35026 M☉ for both initial step sizes. The two extra half steps cost 1.54–2.37 times the original step on their own. Applying this check on every step has little prospect of a speed gain in these samples.

## Controls

Halve the spatial spacing parameter, halve the time cap, then do both. Compare each final profile with the jointly refined endpoint on a common enclosed-mass coordinate. MESA can reject or shorten steps. A cap of 128 s does not guarantee three accepted steps. The comparison includes failed work and any changes in Newton convergence. The CSV also records the peak departure of the mass fraction sum from one at the endpoint, the smallest abundance, and MESA's single-step and accumulated energy errors. These are whole-step diagnostics, so they do not isolate errors introduced during remapping.

Each of 17 diagnostics has its own screening range, defined as the largest difference from joint refinement among the other three controls. The column `outside` counts diagnostics that exceed it. A candidate inside this range still needs convergence and event checks. In particular, changing resolution can move an interface, producing a large pointwise error over a small mass. The isotope mass L¹ column integrates the absolute difference for each species over overlapping cells and reports the largest integral in solar masses. A heating difference is the mass integral of the absolute difference divided by that of the absolute reference heating. The comparison uses the last profile. It is distinct from a total energy release.

![Cost of changing resolution versus heating profile discrepancies](results/grids.svg)

## Trial algorithms

[The private controller](adaptive.inc) uses the same dimensionless scale as the inlists' `varcontrol_target` of 0.001. Treating this scale as a local error target is an experimental choice. No physical timestep limit is lifted.

* **Space** estimates the discrepancy from leaving out a cell center and interpolating its two neighbors in mass. It uses every mass fraction, electron fraction, logarithmic temperature, density and pressure, and heating and loss over the step relative to specific internal energy. The requested spacing scales as the square root of tolerance over discrepancy, bounded by one doubling or halving. Protect composition jumps, transitions between mixing regions, sonic cells, the smoothing stencil and the predicted path of the strongest burning front. MESA still decides how to remesh.
* **Time** saves the pre-burn state on the current mesh, then estimates curvature from successive accepted changes in temperature, density and composition. It interpolates the preceding slopes to the new mass coordinates. A first-order local defect estimate limits the next step. The pointwise and mass-integrated rules use the maximum over all variables in a cell. Only the latter averages over mass. The first version used a general MESA callback which prevents the split precheck from running. The [timed version](adaptive.py) copies the arrays privately and leaves the precheck enabled.
* **Both** applies the same time and space rules simultaneously. The first accepted step supplies spatial history. The time limiter needs two accepted steps.
* **Independent step doubling** uses identical fixed meshes at 128, 64 and 32 s caps. [The paired check](results/doubling.csv) compares the first step with two half steps starting from the same state, then records differences between the independently evolved 384 s endpoints. The offline next-step estimate uses the largest normalized change in abundance, ln T, Yₑ or peak position. Position uses the smaller half-maximum width as its scale. The proposed ceiling is bounded by the next actual coarse step. No decision is fed back to MESA in this test. The integrated controller above avoids the cost of two extra solves.

## Reproduction

Use the benchmark environment, reaction descriptions, GPU build variables and prepared restarts from [the guide](../REPRODUCE.md). X is this directory. Stage in a new folder. Build one binary set per network and run one case at a time.

```bash
python3 "$X/adaptive.py" src-grid
GPU_PLAN="$DESC" GPU_TRACE=1 bash src-grid/build.sh "control-$N" "$subs"
export MESA_GPU_MODE=hybrid
common=(--net "$N" --model "$MODEL" --mode combined --same-network --split 1e9 --steps 25 --duration 384)
for h in 128 64; do
    for pair in meshbase:default meshfine:fine; do
        python3 "$X/profile_run.py" "$PHASE" "${pair%:*}-$PHASE-$N-$h" "$BIN" \
            "${common[@]}" --dt "$h" --mesh "${pair#*:}"
    done
done
for tag in space time both; do
    GRID_STRATEGY="$tag" python3 "$X/profile_run.py" "$PHASE" "c-$tag-$PHASE-$N-128" \
        "control-$N" "${common[@]}" --dt 128 --mesh padded
done
for h in 128 64 32; do
    python3 "$X/profile_run.py" "$PHASE" "reg-$PHASE-$N-$h" "$BIN" "${common[@]}" --dt "$h" --mesh fixed
done
```

Use `PHASE=silicon` and `PHASE=hot` for each network. Repeat the controller loop with `tag=max` on 128-isotope silicon to reproduce the failed pointwise pilot. Reaching the step cap returns a nonzero status, the attempt log is still available. Collect the results with the following commands.

```bash
python3 "$X/grid_check.py" grids.csv
python3 "$X/plot_grid.py" grids.csv
python3 "$X/doubling.py" doubling.csv
python3 "$X/curvature.py" c-max-silicon-128-128 curvature.csv
```
