# Different steps in adjacent stellar regions

**Decision.** End this direction at the conservative transport test. In the silicon phase of a 25 M☉ star, the most favorable estimates after charging for rejected work were **1.74%** and **2.19%** of whole-run speed for the two networks. The contribution of the early iron phase in the 20 M☉ test was below 0.04% of whole-run speed. These are estimates from a replay. No new stellar step was accepted with a multirate solver.

## Method

[Native profiles](profile_run.py) carry the diffusion coefficient in mass coordinates, surface luminosity, pressure, cell energy, change in internal energy during the structure solve, and divergence of pressure work. All comparisons use real accepted fixed-mesh MESA states, ordered from center to surface. Step lengths vary with the accepted history. The profile at the end of the third step supplies the first synchronization state. Each block starts on the reference trajectory, so the test omits error accumulation across blocks.

[The replay](regional.py) estimates local changes from two consecutive backward slopes. It keeps hot zones, supersonic zones, changes of mixing type, large curvature and a one-cell stencil on short steps. It tries two and four short steps per long step. Three alternatives to this basic rule keep each connected mixing region together, also bound changes in luminosity and work, or restrict the slow set to cells with no recent mixing. The target scale is the common inlist `varcontrol_target` of 0.001. Applying it as a local error budget here is an experimental choice.

For each isotope, the outward mass flux through a face is σ times the difference of the inner and outer abundances, as in [set_dxdt_mix](../../../../star/private/mix_info.f90). The fast region solves implicit diffusion with extrapolated slow-side abundances, shortening the extrapolation at zero abundance. It stores each transfer once and applies its opposite to the slow region. The slow region solves implicit diffusion internally at the end of the long step. The calculation is in differences from the measured small-step solution, with the same integrated nuclear production on both sides. This keeps the source term from being dominated by roundoff in stiff mixing.

Pressure and luminosity are extrapolated from the last two accepted profiles. Pressure work uses the recorded effective area times speed. The energy budget includes time-centered thermal neutrino losses and the change in gas energy during a split burn, reconstructed from `energy − dE` and the previous profile. Isotope and energy transfers enter with opposite signs across each interface. The final long-step heating and internal energy transfers use the measured endpoint fields. This gives the method information a predictive solver would have to compute.

The screens cover positivity, mass, integrated energy, electron fraction, abundances, interface pressure, gas energy error, newly hot or supersonic cells and contact between previously disjoint convective regions touching a slow cell. The latter is a conservative profile test, including brief contacts. It does not identify a specific oxygen–silicon shell merger. [Short-interval tests](results/regional.csv) also bound errors by the endpoint difference in runs capped at 32 and 64 seconds. The global structure solve and feedback from perturbed abundances are still absent. A passing window would require those tests before use.

## Whole-run sensitivity

[Adaptive-step replay](results/regional_cost.csv) covers the same four workloads with a requested interval of 2,400 seconds. The 128 and 204 silicon samples took 98 and 22 accepted steps with 18 and 4 retries. The two iron samples took 17 steps each. These restarts use different networks and checkpoints. The step counts cannot be used as a speed ratio between networks.

For each block, [the cost estimate](region_cost.py) keeps all burning costs and the final global synchronization step. Other work is assumed proportional to zone count. Screening, interpolation and transfer bookkeeping are free. The strict screen rejects any newly opened or closed diffusive interface. A second screen allows weak changes whose time-integrated absolute isotope flux fits the local budget of the smaller neighbor. Both screens reject detected convective contacts. On 128-isotope silicon the two-step basic rule passed 20 of 47 blocks under the second screen. Granting cost-free rejection suggests a 5.74% gain. Repeating just the fast nonburn work in the failed blocks reduces this estimate to 1.74%. Even this assumes all earlier burns can be reused. The 204 calculation did best with the flux guard and two short steps. These gains are conditional on the sample and work model and are excluded from the main projections.

## Reproduction

Use the regular hybrid builds and same-network restarts in [the benchmark guide](../REPRODUCE.md). In the examples, X is the absolute directory containing this file, and DESC contains the matching initial abundances and reaction descriptor. Use a new output path for every run.

```bash
export MESA_GPU_MODE=hybrid
common=(--model "$MODEL" --net "$N" --same-network --mode combined --mesh fixed --split 1e9)
for h in 128 64 32; do
    python3 "$X/profile_run.py" "$PHASE" "fine-$h" "$BIN" "${common[@]}" --dt "$h" --steps 25 --duration 384
done
python3 "$X/regional.py" regional.csv --sample "$DESC" fine-32 fine-64
python3 "$X/profile_run.py" "$PHASE" adaptive "$BIN" "${common[@]}" --steps 100 --duration 2400
python3 "$X/region_cost.py" regional_cost.csv --sample "$DESC" adaptive
```

Repeat the sample option for each network and each phase (silicon and hot). The short-interval CSV iterates backwards from the common endpoint to include it. The adaptive cost calculation instead starts at the first available three-step history and charges any unused steps in full. The additional 128-second cap is available for timestep convergence comparisons.
