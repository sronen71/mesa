# Progress toward 10× for full stellar sequences

Both targets compare against **stock MESA with split burning**. The estimates keep the same early evolution with a small network and use either 128 or 204 isotopes after oxygen depletion. A timing sample covers the same amount of stellar time on both sides and includes all failed attempts. Elapsed seconds exclude launching MESA and loading the restart. No full sequence has been timed.

## Whole-run estimates

| Workload | 128 late | 204 late |
|---|---:|---:|
| 22-star grid, using the observed early-iron-to-collapse step counts | **5.67×** | **10.65×** |
| Same grid, at most 200 post-iron steps per star | 5.70× | 10.69× |
| Same grid, at most 1,000 post-iron steps per star | 6.09× | 10.86× |
| Historical workload over all 22 archived histories | 10.29× | 12.95× |

**The workload changes the answer.** In the historic archive, 1,800,311 of 2,312,174 accepted models have central temperatures above 7 GK. In the uninterrupted checks to 1,000 km/s, 33 of 205 steps with 128 isotopes and 37 of 210 steps with 204 reach that range. Weighting the hottest phase as heavily as the historical runs do makes the 128-isotope estimate especially optimistic.

The first row uses the measured counts below and above 7 GK for both codes, preserving average archived work per model in each phase. This is a sensitivity calculation. The checkpoints already contain an iron core, and one 20 M☉ example per network cannot establish how many steps every star needs. Each speedup divides summed stock time by summed candidate time. The same phase timings underlie all four rows.

| Using the observed counts | 128 late | 204 late |
|---|---:|---:|
| All stars, weighted by zone count | 5.67× | 10.65× |
| All stars, also accounting for iterations outside burning | 5.75× | 9.89× |
| All stars, weighted by model count alone | 6.64× | 12.02× |
| Single 20 M☉ star, weighted by zone count | 6.37× | 11.54× |
| Stripped 20 M☉ star, weighted by zone count | 4.55× | 8.76× |

The fixed caps instead preserve the historical fraction of hot steps after iron-core formation. With either the measured counts or the 200-step cap, the silicon phase accounts for about 63% and 74% of optimized wall time, respectively. Early evolution accounts for 29% and 17%. The 128-isotope run would need 43% less total time to reach 10×. The 204 grid estimate clears the target under zone weighting, but the weighting sensitivity and the stripped-star result preclude a general claim of a tenfold gain.

The five large-network samples for each network use the hybrid CPU/GPU solver with the convection correction, luminosity predictor and first-iteration mixing solve. The early timing averages [two runs](acceleration/results/early_repeats.csv) of 18 steps and 92 Newton iterations with the small network. They took 1.205 and 0.892 s against a fixed 2.403 s stock reference. All paired initial timesteps match. The 204 oxygen and early iron stock references still lack isolated repeats. These short timings and the extrapolation across stellar masses limit the precision of the estimates.

### Follow-up experiments

[All 11 directions on page 4](acceleration/exploration/README.md) have an exploratory result, along with the page 8 Gear and neural tests. We moved on after 15 minutes without a 5% whole-run gain for at least one workload, or sooner when a method failed a cost or accuracy check. Standard checks were separate. None of the new trials qualified, so the retained estimates above are unchanged.

* The strongest apparent gain from [skipping weak sources](acceleration/exploration/COOL.md) fell from 5.25% to 4.63% in the most favorable 204 workload on repetition. It also changed the mesh and shifted a local helium fraction by 0.028. Keeping the last sources made the 204 test slower.
* [GPU timing](acceleration/exploration/README.md#cpu-and-gpu-work-in-the-calibration) shows why faster local burns alone have limited scope. For 128 isotopes, eliminating all split burn time in the silicon phase would bring the grid estimate to 7.59×. This hypothetical limit holds the other costs fixed.
* The [late split comparison](acceleration/exploration/LATE_SPLIT.md) found a 31.6% difference in the distribution of heating during a 64 s early-iron test, with about a 2% difference in total heating. The coupled reference also changed substantially when the step was halved. These comparisons leave the physical accuracy of the heating profile unresolved.

### Tracking progress

The [before and after table](acceleration/results/speed_history.csv) holds the phase weights and the stock reference fixed. Refreshing the 128 oxygen and two terminal timings increased the estimated grid speed by 0.43% with the 200-step cap and by 1.94% with historical counts. The 204 estimates were unchanged. One oxygen timing improved from 4.043 to 3.823 s, a 5.74% increase in speed. Short samples can vary between launches.

With fixed 200-step weights, the integrated mixing solver moved the grid estimates from 5.23× and 9.45× to 5.78× and 10.77×. After refreshing the early-phase measurements the estimates are 5.70× and 10.69×, gains of **9.0% and 13.1%**. The gain includes other branch changes since the previous calibration and timing variability. The [fixed mesh comparison](acceleration/results/mixing_step.csv) isolates the choice of predictor.

The earlier stopping rule required at least a 5% improvement in estimated **whole-run** speed for either network in 15 minutes of optimization work. Standard checks are excluded. Neither of the [final two trials](acceleration/results/discarded_trials.csv) qualified for any of the 22 stars. At the 200-step cap, refreshing only the network during final verification together with vectorizing chemistry reduced projected speed by 3.30% and 1.85%. Parallelizing the structural solve over CPU tasks reduced it by 3.35% and 2.41%. Both trials were discarded. These comparisons use the same early timing of 1.003 s for both sides of each trial, before the early-phase repeat. Reweighting the phases or repeating a timing does not count as an algorithmic gain.

The trial with a looser first chemical solve failed a 204-isotope iron check. Its heating profile changed by 98.7% in relative mass-weighted L1 and the maximum change in a mass fraction was 0.0070. It was rejected. The retained direction must satisfy both of MESA’s linearized chemical residual tolerances before use. Across all four 128 and 204 fixed-mesh silicon and iron cases the largest absolute change in X against the previous solver was 7.4×10⁻⁷. The largest relative heating difference was 1.65×10⁻⁵. These comparisons use the corrected physics on both sides.

## How much work follows 100 km/s?

The 20 M☉ suite stops at 100 km/s. [Laplace et al.](https://arxiv.org/pdf/2102.05036#page=4) used 1,000 km/s. The original [adaptive runs](acceleration/results/retry_series.csv) reached the suite stop in 174 and 173 accepted steps, including accepted steps taken to refine the stop. To measure the extra work, each new run targeted 1,000 km/s directly. The counts start with the first accepted crossing of 100 km/s on that same run. An independent scan of every saved profile checks the recorded speeds.

### Continuous runs from early iron burning

Model 1943 already contains an iron core of about 0.604 M☉. The 204-isotope starting model was projected from the 128-isotope checkpoint. The two missing trace species had maximum mass fractions of 1.17 × 10⁻¹⁵ for oxygen-14 and 8.39 × 10⁻²⁰ for neon-18. The maximum change in electron fraction from projection was 2.12 × 10⁻¹⁸. This does not test prior evolution with a 204-isotope network.

The continuous checks use the strict first correction, mesh restoration on retry, thermal feedback above 7 GK and an optional bracketed refinement of the infall stop. The target and the acceptance tolerance are unchanged. These simultaneous changes do not isolate the effect of any one of them. The temperature threshold is a diagnostic choice and requires further physics validation. Only counts from completed tracks enter the workload sensitivity calculation. Neither their wall times nor a reduction relative to historical step counts is credited as an acceleration.

| Isotopes | Step past 100 km/s | Step past 1,000 km/s | Extra steps | Extra stellar time | Extra wall time | Total step wall time |
|---|---:|---:|---:|---:|---:|---:|
| 128 | 176 | 205 | **29** | 1.2602 s | 93.78 s | 275.28 s |
| 204 | 173 | 210 | **37** | 1.5034 s | 210.28 s | 515.32 s |

Both runs terminated normally at 1,000.034 and 1,000.457 km/s. The reported velocity and independent profile scans using the composition boundary and enclosed core mass all gave the same crossing steps. The interval between crossings took 34% and 41% of the measured time **from the early-iron restart**, including profile output. Those percentages apply only to this short segment.

The 128 run needed 1,746 Newton iterations, one retry for a large residual after 25 iterations and one endpoint redo. The 204 run needed 1,760 iterations, four retries for temperature or density bounds before reaching 100 km/s and one endpoint redo. Neither triggered the residual-jump safeguard. The maximum reported relative energy errors were 8.94 × 10⁻⁹ and 1.99 × 10⁻⁸. The two models reached the endpoint with central electron fractions of 0.44740 and 0.44417. Their different networks and initial compositions preclude treating this difference as a solver error estimate.

[All accepted steps](acceleration/results/infall_steps.csv) · [Retry totals](acceleration/results/infall_rejections.csv) · [Individual retries and endpoint redos](acceleration/results/infall_attempts.csv) · [Reproduction](acceleration/REPRODUCE.md#continuous-checks-from-early-iron-burning-to-1000-kms)

### Earlier fixed-temperature checks

For these checks only the infall velocity threshold was changed from the earlier suite runs. The two tracks spent 204 and 347 seconds reaching 100 km/s. GPU work sharing and adaptive steps can differ between launches.

| Network | First crossing of 100 | Last accepted step | Last speed (km/s) | More steps accepted | Extra wall time including failure |
|---|---:|---:|---:|---:|---:|
| 128 | 183 | 211 | 597.08 | 28 | 242.4 s |
| 204 | 172 | 209 | 998.76 | 37 | 597.8 s |

**Neither run reached the requested stop.** Both hit the same 10⁻¹² s timestep floor. In the 128-species calculation, the central temperature oscillated with growing amplitude before a single step took 181.8 s to advance just 1.30×10⁻¹² s. With 204 species a converged trial at 1,013.21 km/s exceeded the endpoint tolerance. MESA refined the endpoint and accepted 998.76 km/s. The following step failed 76 times, costing 482.9 s, with the largest residuals in the outer envelope. These failures are not evidence of physical oscillations or a speed ratio. The timing includes all attempts and profile output.

A further 204 run with MESA’s mesh restoration on retry first passed 100 km/s after 173 accepted steps (97.70 to 109.55). Another 37 accepted steps and two endpoint redos reached 999.689 km/s in 1.49035 s of stellar time and 119.88 s of step wall time. Trial speeds of 1008.03 and 1009.13 exceeded the endpoint tolerance. The next step failed seven times before the run was manually stopped during the eighth attempt. Mesh restoration did not resolve this failure. This partial track is excluded from the speed estimates and completed track diagnostics.

A separate diagnostic restarted the 128-isotope calculation at 100.061 km/s (model 2116). Self-heating above 7 GK, mesh restoration on retry and a bracket-based infall step reached 1,000.544 km/s in 36 accepted steps. The run advanced 1.5744 stellar seconds in 102.09 seconds of step wall time with one endpoint redo and zero retries. This does not isolate which change enabled completion. The 7 GK choice is a diagnostic for the hot phase and is excluded from timing projections.

[First crossings](acceleration/results/infall_crossings.csv) · [Track outcomes including failed attempts](acceleration/results/infall_ends.csv)

## Retry study

In 200 accepted steps of the 25 M☉ silicon test, the 128- and 204-species runs had 59 and 61 retries. Only two per run came from a residual jump. A shock was already present in the outer envelope of the starting model. The last 100 models advanced only 0.35 and 0.33 stellar seconds. The retry distribution is specific to this test and does not establish a speedup relative to a stock control.

## Individual timing samples

These numbers describe different phases of the star. They should be compared across versions **within the same row**. They cannot be multiplied.

| Sample | 128 late | 204 late |
|---|---:|---:|
| 20 M☉ oxygen depletion, 397.49 s | 7.94× | 15.77× |
| 25 M☉ silicon burning, 600 s | 6.86× | 12.09× |
| 20 M☉ early iron, 400 s | 8.35× | 10.86× |
| 20 M☉ single star, 10.82 μs at collapse | 11.10× | 13.85× |
| 20 M☉ stripped star, 12.11 μs at collapse | 10.40× | 11.95× |

The terminal profiles were reconstructed from the [Laplace et al. archive](https://zenodo.org/records/5556959). They are stress tests beyond a normal infall stop, with the age reset. The stripped star also uses fixed surface pressure and temperature. The 204 samples from those profiles are projected restarts. They cannot establish the structure of a star evolved with 204 isotopes. The 204 single-star sample now has three accepted steps and no retries. Its maximum mass fraction difference from stock is 0.0207 in titanium-50. The same corrected physics with a full Newton matrix differs from the accelerated solver by only 1.42e−6. Splitting and timestep sensitivity still limit physical conclusions.

## Why the third step failed

The [attempt log](acceleration/results/collapse_attempts.csv) covers the same 10.8191 μs interval in the single star. Stock MESA took 10 + 10 + 10 iterations. In one accelerated run MESA took 10 + 10 + 3 failed + 13 + 10. The entire 16-iteration difference came from the final interval.

In both networks the ordinary solver reproduced the failure after changing only the reverse temperature power of the ¹⁸O(p,α) reaction. In 204, the temperature-gradient equation at zone 3655 exceeded the residual-jump cutoff by 32% at iteration three. A Newton step linearized on the convective side of the transition overshot into radiative transport. The [luminosity predictor](../../star/private/solver_mlt.f90) inverts the local mixing-length relation for the trial correction. It leaves the residual tests and the time integration unchanged. Both network sizes took 7 + 6 + 5 iterations with the predictor, with either the full or reduced matrix. That particular rejection was avoidable. The frequency elsewhere must be measured on longer adaptive tracks.

## Experiment decisions

| Question | Result | Decision |
|---|---|---|
| Can a hot core warn us about a doomed silicon step? | A tridiagonal diffusion solve predicted a central silicon drop of 0.0372, above the 0.030 hard limit. The ordinary solver subsequently found the same violation. On two runs the accelerated 204 interval fell from 5.18 s to 4.70 and 4.77 s. | Keep the optional precheck. It can only reject a step. Original endpoint tests remain active. |
| Can timestep growth be faster after oxygen depletion? | 5 versus 18 steps on two single stars. For the stripped 20 M☉ model the maximum helium difference against smaller steps rose from 0.026 to 0.094. | Exclude from the estimates. |
| Does convection lose precision? | A 75-digit solve gave a gradient of 8.378181 for a state where the stock expression gave 8.895808. The algebraic rewrite agreed with the high-precision value to about 10⁻¹⁴. | Keep the precision fix. Four-core 128 diagnostic fell from 43 to 34 Newton iterations. Both required one retry. Hybrid wall time fell 13% and 19% for the single and stripped 128 models, 12% and 17% with 204. Neither single-star retry went away. |
| Can the trial luminosity account for crossing the convection boundary? | 18 iterations and zero retries in both single-star networks. The largest mass-fraction changes compared with a full Newton matrix at the same corrected physics were 4.59e−7 and 1.42e−6. | Continue checking the opt-in predictor. Subdividing the last stellar step still changes local iron-58 by about 0.04. |
| Does a frozen pressure scale improve the 25 M☉ test? | On 12 identical timesteps it saved 7 of 77 Newton iterations but just 1.4% of wall time. Without the common step schedule the final silicon abundance differed by 0.028. | Rejected. |
| Does the optional artificial viscosity relieve the 25 M☉ shock? | 16 retries over 28 accepted steps covering 1,017 s, versus 14 covering 1,596 s. | Rejected. |
| Is variable-temperature burning ready? | A trial adding thermal feedback avoided one retry but took 11.04 s in the single star and 12.29 s in the stripped star. Several stiff cases had difficulty converging. | Keep it off. |

[128 timings](acceleration/results/calibration_128.csv) · [128 projections](acceleration/results/projection_128.csv) · [204 timings](acceleration/results/calibration_204.csv) · [204 projections](acceleration/results/projection_204.csv) · [Phase counts](acceleration/results/phase_counts.csv) · [Stock MESA bug log](BUGS.md)
