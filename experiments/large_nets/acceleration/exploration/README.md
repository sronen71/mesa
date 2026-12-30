# Which acceleration ideas have been tried?

**All 11 directions on [page 4 of the plan](../../../../docs/massive_star_acceleration.pdf#page=4) have an exploratory result.** The additional page 8 tests of Gear BDF and neural prediction are included below. Several stopped at a feasibility test. No change in this follow-up round demonstrated a repeatable 5% whole-run speed gain in even one workload at acceptable accuracy. The experimental code stays in the benchmark directory.

The [whole-run estimates](../../PROGRESS.md) remain **5.67× for 128 isotopes** and **10.65× for 204** against stock MESA with split burning. These are ratios of summed wall times projected over 22 stellar histories, using zone counts and observed early-iron-to-collapse step counts. With iteration weights outside burning, the estimates are 5.75× and 9.89×. No birth-to-collapse timing has been measured. The tested code includes [physics corrections](../../BUGS.md). Comparisons of new shortcuts hold those corrections fixed.

## Coverage and decisions

| Direction and plan pages | Evidence | Decision |
|---|---|---|
| Quasi-equilibrium, 4, 7, 8, 14 | [Heavy-group reconstruction and reduced burns](REPLAYS.md#heavy-nuclei-in-quasi-equilibrium) after the earlier single-pair pilot. The replay covered 99,057 substeps. On average about four variables per silicon substep could be eliminated. | No step saving in the paired BDF integrations. No live stellar reduction. |
| Coupled timesteps, 4, 13 | [Variable-step BDF2](../METHODS.md#variable-step-bdf2) with [refinement, adaptive time and fallback tests](../results/time.csv). [Rosenbrock trials](ROS2.md) reused the coupled factors. | Guarded BDF2 fell back to first order throughout both guarded silicon tests. All 14 silicon trials of the two-stage method exceeded abundance limits. |
| Late split burning, 4, 8, 12 | [48 whole-star intervals](LATE_SPLIT.md) with coupled and split starts, paired timesteps and two networks. | The existing benchmark split at 1 GK was fastest. Significant differences in heating remain unresolved. |
| Adaptive grids, 4, 15 | [Space, time and joint changes](GRIDS.md), [cost versus error](results/grids.svg), [step doubling](results/doubling.csv) and [earlier front tracking](../README.md#other-tests-and-decisions). | Joint changes made both silicon cases slower. A favorable timestep cap in one case was unfavorable in the other. |
| Regional timesteps, 4, 14 | [Conservative transport replay](REGIONAL.md) with pressure work, luminosity, species and interface checks on adaptive MESA histories. | At best +1.74% and +2.19% on grid estimates after charging for failed trials. The replay uses recorded states and omits a predictive global structure solve. |
| Local networks, 4, 8 | [Flux-selected GPU plans](REPLAYS.md#local-reaction-networks) and [CPU reaction suppression](COOL.md) with all species mixed. | Repeats erased the apparent 5% gain. Zeroing low-activity sources changed the mesh and local helium fraction. |
| Repeated solves, 4, 11 | [Factor reuse, prediction and damping](../README.md#other-tests-and-decisions), [inexact first correction](../METHODS.md#first-correction-after-split-burning) and [luminosity prediction](../../PROGRESS.md#why-the-third-step-failed). | Generic reuse passed the original residual in only two of 31 systems. The guarded mixing and luminosity predictors were already in the calibration. |
| Linear algebra, 4, 11, 14 | [BCYCLIC, Thomas, Schur, KLU and UMFPACK](../results/scaling.csv) on 22–204 species, [scaling plot](../results/scaling.svg), [CPU and GPU mixed precision](REPLAYS.md#mixed-precision-and-iterative-refinement). | Keep FP64. Refinement and fallback cost more than the smaller factors saved. |
| Split burns, 4, 7, 12 | [Initial substep, LU, shared derivative and rate reuse](../METHODS.md), [483-zone tests](../results/burns.csv), [combined stellar trials](../results/split.csv). | Existing gains are already counted. [Gear BDF](gear/README.md) was slower even after resolving internal continuation failures. |
| GPU batches, 4 | [Concurrent CPU/GPU jobs](#cpu-and-gpu-work-in-the-calibration) and [three device orderings](REPLAYS.md#neural-prediction-and-scheduling). | Keep the current hybrid queue. Predicting duration added little over temperature order. |
| Grid throughput, 4, 6 | [Four-core allocation and wait policy](../README.md#other-tests-and-decisions). Four one-thread jobs completed in 10.51 s versus 21.20 s for four sequential four-thread jobs. | This earlier CPU throughput test concerns multiple stars. No speed credit for a single 20-core simulation. |
| Neural prediction, 8 | [Held-out predictions](REPLAYS.md#neural-prediction-and-scheduling) with a mass constraint, energy and neutrino checks. | None of 12,305 predictions met the componentwise abundance tolerance. All went to fallback. |

The [Rosenbrock results](results/ros.csv) include nine post-carbon trials with excessive residuals. Only two of nine hydrogen trials passed the initial screen, both at the smallest step. Their abundance differences from four first-order steps were comparable to those of two half steps, with larger temperature errors. No trial was accepted into a stellar history. This is insufficient evidence of second-order convergence.

## CPU and GPU work in the calibration

The [existing dispatcher](../gpu/dispatch.inc) gives both CPU and GPU a representative range of temperatures and updates their shares from measured throughput. While one worker submits a batch, the other workers integrate disjoint zones. The submitting worker can rejoin them when the device finishes. Host checks can send a zone back to the CPU. The [per-batch log](results/sharing.csv) includes failed stellar attempts.

| Restart | Zones assigned GPU / CPU | CPU reruns | Payload MB | Kernel s / concurrent s | Kernel share of stellar step time |
|---|---:|---:|---:|---:|---:|
| Silicon 128 | 1,189 / 297 | 0 | 26.56 | 0.470 / 0.473 | 22.6% |
| Silicon 204 | 1,448 / 538 | 0 | 60.69 | 1.313 / 1.355 | 32.1% |
| Early iron 128 | 1,092 / 281 | 1 | 24.39 | 0.458 / 0.470 | 19.6% |
| Early iron 204 | 1,003 / 370 | 1 | 42.04 | 1.039 / 1.053 | 24.5% |

The kernel occupied 97–99% of the concurrent interval in the silicon samples. This measures elapsed overlap with the CPU queue. It cannot tell how busy each GPU execution unit was. Kernel time excludes copies and amounts to 0.00091 GPU-hours over the four samples. Payload counts input and output arrays in decimal MB, excluding the one-time plan, constants and driver overhead. CPU worker-seconds overlap device time and must not be added to wall time.

The first silicon batch includes 0.295 and 0.222 s of setup respectively. Later batches each take less than 0.001 s to set up. The calibration retains this first-use cost. Scaling short samples to long phases can overstate recurring costs. No optimization credit is given for removing setup from the calculation.

**Why accelerating only silicon burns cannot reach 10× for the 128 grid estimate.** Silicon accounts for 62.6% of the optimized cost. The split burn accounts for 0.841 of its 2.081 wall seconds. Even eliminating that whole burn for free would bring 5.67× to **7.59×** with all other costs fixed. Achieving 10× from the silicon phase alone requires reducing that phase's total time by 69.2%. This would have to include work outside the local reaction integrations or a reduction in accepted steps and retries at comparable accuracy.

## How the decision was made

Pages 1–2 and 5–7 motivate the [cost breakdown](../results/phase_work.csv), [shared checkpoints](REPLAYS.md#checkpoints) and matched intervals. The current target is elapsed time for the full sequence against stock split MESA. The original plan also compared CPU time against fully coupled evolution. Those earlier ratios remain separate. One active direction gets up to 15 minutes without at least 5% improvement for one whole-run workload. Standard checks are separate. A clear accuracy failure or an unfavorable cost estimate ends a direction early.

For a candidate-to-control wall ratio r in a phase with optimized cost share w, the conditional whole-run speed is the current speed divided by 1 + w(r − 1). For a kernel-only sensitivity, multiply w by the calibrated burn fraction before applying this formula. All other phases stay fixed. The estimates for separate changes cannot be multiplied. An unusually fast sample, a different weighting, an unverified physics change or a rejected trajectory cannot advance the retained speed.

The [network transfer tests](../results/lossless.csv), [shell and convection checks](SHELLS.md) and [continuous runs through 1,000 km/s](../../PROGRESS.md#continuous-runs-from-early-iron-burning) address parts of pages 3 and 7–10. A shared final state does not reconstruct earlier mixing. The two continuous runs began with an iron core. They cannot validate the occurrence or time of an earlier shell merger. Native single and binary histories from birth, the wider mass grid, pulsating red supergiants, winds and explosion yields remain separate science-validation projects. Page 16 lists the sources.

## Verification

Run from this directory. The first command uses only the Python standard library. It resums the 22 workloads, checks the conditional speeds against the stored timings and prints the main replay counts. The second runs the shell diagnostic tests with NumPy.

```bash
python3 -B verify.py
python3 -B test_shells.py
```

To regenerate the sharing table, collect one `--sample RUN DESC` pair per hybrid run with the matching descriptor, using `python3 sharing.py sharing.csv --sample RUN DESC`. These are the normal-mesh 600 s silicon and 400 s early-iron runs in the [128](../results/calibration_128.csv) and [204](../results/calibration_204.csv) tables. Use `--mesh default` and the standard GPU build in the [replay instructions](REPLAYS.md#hybrid-comparisons-and-untimed-captures). Each method note links to its measurements and reproduction instructions.
