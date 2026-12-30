# Skipping inactive reactions below the split threshold

**Decision** — reject all three shortcuts. Even very small sources can affect mesh placement. The same temperature, composition, mass and heat guards worked much better on a fixed grid than with normal remeshing. None of these rules is active in MESA.

## How the test works

The [isolated build](cool.py) adds a [per-cell record](cool.inc) to the CPU network calculation in a single-star hybrid run. Keep the complete isotope vector and every mixing equation. The GPU split burns above 1 GK are unchanged. Below that temperature, store a reference composition, state and mass cell after a full rate evaluation. Require two bounds at that state for the proposed duration Δt, using the existing split tolerance ε and molar abundance scale s, both 10⁻⁵.

* Four times the sum of absolute screened reaction counts times Δt, divided by Avogadro's constant, must be at most εs. Four bounds the multiplicity of a single species in this test.
* The absolute contributions from heating and nuclear neutrino loss, summed over reactions and multiplied by Δt, must be at most εs times |CᵥT|.

Reuse requires the same cell mass and width, changes in ln T and ln ρ no greater than ε, a change in degeneracy parameter no greater than ε max(1, |η|), and changes in each mass fraction no greater than ε(|X| + s). This is a heuristic about the future rate based on a previous evaluation. It does not bound changes in rates induced by the intervening evolution.

* `trial` returns zero sources and derivatives on eligible calls within a model. It requires a step no longer than the original one and refreshes during the structure solve after the initial iteration.
* `carry` keeps a budget across steps, including verification. Charge a full Δt at the original rates on each reuse, even on repeated evaluations and failed attempts. Refresh on drift, exhaustion or remapping. Return zeros on a skip.
* `hold` uses the carry rule but retains the last source values, composition derivatives with respect to time, heating by reaction category and total nuclear neutrino loss. Jacobian entries and individual rate outputs are still zero on skips. Individual rate diagnostics in this prototype are therefore incomplete.

The separate `audit` and `check` runs test the step-local and persistent decisions respectively while computing all rates. They found no missed activity on the control trajectories. They cannot check the perturbed trajectories once a decision changes the actual solution. The live persistent variants use the approximated sources even in the final residual check. Counts include calls during startup. Times sum step clocks, including retries.

## Matched 25 and 20 M☉ restarts

[Fixed mesh](results/cool.csv) covers 600 s in silicon and about 400 s in early iron. The step-local rule changed estimated whole-run speed by +0.52% and −1.03% for 128 and 204 silicon. The persistent zero rule skipped 13,412 of 34,238 and 5,870 of 14,850 calls. The corresponding changes were +2.75% and +2.38%. On early iron the persistent changes were −0.05% and −0.01%. Over all eight pairs the largest absolute abundance difference was 7.62 × 10⁻⁷.

[Normal remeshing](results/cool_mesh.csv) uses the same silicon interval, including three accepted steps. Each pair ran in both orders. Compute the ratio of the sums of elapsed step times, then substitute the silicon cost alone in the [whole-run estimates](../../PROGRESS.md). The largest positive projection uses the single 19 M☉ workload weights applied to a 25 M☉ timing sample. It is not a timing of a 19 M☉ model.

| Rule | Isotopes | Pairs | Mean control → trial wall s | Conditional grid speed change | Max absolute ΔX |
|---|---:|---:|---:|---:|---:|
| Zero | 128 | 2 | 2.032 → 1.937 | +3.04% | 0.02768 |
| Zero | 204 | 4 | 4.019 → 3.824 | +3.71% | 0.02768 |
| Hold | 128 | 2 | 2.055 → 1.994 | +1.91% | 0.0000193 |
| Hold | 204 | 2 | 3.981 → 7.022 | −36.01% | 0.00278 |

For 204 isotopes the first two zero pairs suggested a 5.25% gain in the most silicon-intensive workload. Including the two additional pairs reduced that to 4.63%. The best corresponding 128 gain was 4.29%. More importantly, setting sources to zero reduced the final mesh from 2,014 to 1,702 zones and from 2,007 to 1,712 respectively. The largest change was in helium at 8.869 M☉. The [mesh controls](../../../../star/private/adjust_mesh_support.f90) use logarithmic gradients of category heating. Small absolute reaction flux is insufficient to guarantee unchanged refinement.

Holding the sources reduced this effect but did not restore the control trajectory. For 204 isotopes the second accepted step took 12 Newton iterations instead of 7 in both orders, with the same retry count. The worst mass-weighted heating profile discrepancy over the three matched outputs was 15.25%. The wall times include all iterations. A change of mesh or convergence history is part of this result.

## Reproduce

Use the [hybrid benchmark environment](../REPRODUCE.md), one star per process. X is this directory, DESC the matching reaction descriptor, MODEL the same-network checkpoint and N the network size. Stage once in a clean directory and compile for each N. The final driver observes the sources after MESA finishes any scaling. The earlier zero experiments observed them directly after saving the rates, before the scaling block. The zero decisions use only the individual rates and thermodynamic state.

```bash
python3 "$X/cool.py" src-cool
GPU_PLAN="$DESC" GPU_TRACE=1 bash src-cool/build.sh "cool-$N" "$subs"
export MESA_GPU_MODE=hybrid
common=(--net "$N" --same-network --mode combined --split 1e9 --steps 18 --budget 210)
for mode in control check carry hold; do
    COOL_MODE="$mode" python3 "$X/profile_run.py" silicon "$mode-$N" "cool-$N" \
        --model "$MODEL" "${common[@]}" --mesh default --duration 600
done
python3 "$X/cool_report.py" "cool-$N.csv" \
    --pair carry "control-$N" "carry-$N" "check-$N" \
    --pair hold "control-$N" "hold-$N" "check-$N"
```

For repeated timings use fresh directories, reverse the order and repeat the pair option. For the fixed tests select `--mesh fixed`, replace `hold` with `audit trial`, and compare the trial with `audit` as its fourth argument. Also repeat on the corresponding early-iron model with case `hot` and a requested duration of 400 s. Only fixed-grid pairs include a time-integrated heating profile column.
