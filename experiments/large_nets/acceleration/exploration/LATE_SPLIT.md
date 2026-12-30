# When to switch to operator splitting

**Decision.** Keep the current benchmark threshold of 1 GK. It was fastest in all eight comparisons. The whole-run projections already assume splitting at 1 GK on both sides. The differences below show why the choice of splitting still needs its own accuracy checks. No new default is set for coupled MESA users.

## Thresholds on mature networks

All [32 restarts](results/late_split.csv) share the corrected rates and the current accelerated build. They start with the same network they finish with. The first checkpoint for each case was prepared with split burning. Compare 64 stellar seconds using two or four steps on fixed mass grids. The thresholds 0, 1, 2 and 4 denote coupled burning and splitting above 1, 2 and 4 GK. The last option selected no zones in the silicon tests. It selected only 25–26 zones in early iron burning.

| Four steps of 16 s | Coupled wall s | 1 GK | 2 GK | 4 GK | Heating profile at 1 GK | Nuclear neutrino profile at 1 GK |
|---|---:|---:|---:|---:|---:|---:|
| Silicon, 128 | 6.83 | 2.21 | 3.15 | 6.66 | 3.26% | 0.41% |
| Silicon, 204 | 13.15 | 3.16 | 5.88 | 12.80 | 1.78% | 0.20% |
| Early iron, 128 | 6.90 | 3.97 | 5.09 | 7.24 | 31.62% | 0.62% |
| Early iron, 204 | 14.89 | 6.74 | 9.89 | 14.47 | 31.60% | 0.62% |

The profile columns integrate each cell's contribution over all steps and take the sum of the absolute differences divided by that of the absolute reference contributions. The reference is the coupled run with four steps. The CSV also gives the signed difference in the total, divided by the absolute reference total. It separately reports final instantaneous profiles and energy diagnostics. Conditional speed estimates substitute each wall time relative to the corresponding 1 GK case at the same cap, leaving other phases unchanged.

The signed heating differences at 1 GK in the fine tests range from −2.03% to +0.32%. The total can hide redistribution between layers. In early iron burning, raising the threshold to 4 GK lowered the profile discrepancy to 0.49% in both networks, at roughly the cost of full coupling. Halving the coupled step from 32 s to 16 s changed the same profile by about 66%. There is no converged coupled solution in this test.

## Switching from coupled burning

After four coupled steps, [16 further restarts](results/warm_split.csv) either continue coupled or start splitting above 1 GK. Each pair uses the same newly saved model, network and timestep cap. The clock covers the next 64 seconds. These short restarts isolate the direction of the switch. They cannot supply the history of a fully coupled evolution from oxygen depletion.

With the 16 s cap the silicon heating profiles differ by 2.69% and 1.52%. In early iron burning the signed total differs by −0.90% in each network while the distribution differs by 61.4–61.5%. Halving the coupled step itself changes the profile by 97.7%. Thus a change in the timing or location of local heating is resolved in the comparison, but its cause and long-term consequences are uncertain.

The [shell measurements](results/late_shells.csv) and [coupled-start repeat](results/warm_shells.csv) use the [same layer definition](SHELLS.md). No contact was recorded in 144 profiles. At least one layer lacked a convective cell in 49 of these profiles. No gain is credited for a different mixing history.

## Cross-check using abundances

The [source diagnostic](source_check.py) subtracts the mass-weighted change of each isotope between the two endpoints. The initial state cancels. For each step it reconstructs the implicit diffusive flux across every face, weighted by MESA's isotope energy coefficients. It subtracts the resulting net transport and the difference in integrated nuclear neutrino losses. This supplies a second estimate of the nuclear heating contrast. The mixing contribution telescopes to zero globally. All contrasts in this diagnostic are normalized by the sum of absolute reference contributions.

In the [first interval](results/source.csv) the 128-isotope iron profile contrast is 31.57% from abundances and 31.62% from reported heating. In the [coupled-start interval](results/warm_source.csv) the corresponding values are 61.44% and 61.45%. This supports the presence of the discrepancy. The two estimates are less consistent for silicon. For example the warm 204 case gives 0.56% and 1.52% at 16 s, with a 1.05% absolute residual between the two contrasts. Reaction Q conventions, implicit residuals and endpoint versus averaged sources all require care. This diagnostic does not establish the cause or demonstrate a stock MESA bug.

## Reproduction

Use the fixed-network models and hybrid executables from [the benchmark guide](../REPRODUCE.md). Run the following for each PHASE (silicon and hot) and N (128 and 204). Select the matching model and binary each time. One comparison at a time, 20 CPU threads. The commands below group by threshold for clarity. Run order varied across cases.

```bash
export MESA_GPU_MODE=hybrid
common=(--net "$N" --same-network --mode combined --mesh fixed --steps 12 --duration 64)
for h in 32 16; do
  for t in 0 1 2 4; do
    python3 "$X/profile_run.py" "$PHASE" "late-$PHASE-$N-$h-$t" "$BIN" \
        --model "$MODEL" "${common[@]}" --dt "$h" --split "${t}e9" --save
  done
done
for h in 32 16; do
  for t in 0 1; do
    python3 "$X/profile_run.py" "$PHASE" "warm-$PHASE-$N-$h-$t" "$BIN" \
        --model "late-$PHASE-$N-16-0/final.mod" "${common[@]}" --dt "$h" --split "${t}e9"
  done
done
```

The mass coefficients are read from the same initial-state descriptors used by the GPU build.

```bash
data=(--data 128 "$DESC128" --data 204 "$DESC204")
python3 "$X/late_split.py" late_split.csv
python3 "$X/late_split.py" warm_split.csv --prefix warm --temperatures 0 1
python3 "$X/source_check.py" source.csv "${data[@]}"
python3 "$X/source_check.py" warm_source.csv "${data[@]}" --prefix warm --temperatures 0 1
python3 "$X/shells.py" late_shells.csv late-{silicon,hot}-{128,204}-{32,16}-{0,1,2,4}
python3 "$X/shells.py" warm_shells.csv warm-{silicon,hot}-{128,204}-{32,16}-{0,1}
```
