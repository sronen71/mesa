# Accelerating massive-star evolution

[Stock MESA bugs and measured effects](../BUGS.md) records the findings separately from the timing experiments.

[Follow-up experiments and coverage by idea](exploration/README.md) summarize all eleven directions and their limitations.

These experiments on `perf/nets` implement and test parts of the [research plan](../../../docs/massive_star_acceleration.pdf). [Methods](METHODS.md) describes the algorithms and accuracy checks. [Reproduction instructions](REPRODUCE.md) include the inlists, build procedure, and experiments.

## Whole-run estimates

[Current results and decisions](../PROGRESS.md) compare the hybrid CPU/GPU implementation with **stock MESA using split burning**. With the observed early-iron-to-collapse step counts, the 22-star estimate is 5.67× for 128 isotopes and 10.65× for 204. The [128](results/projection_128.csv) and [204](results/projection_204.csv) tables give the variation across stars and workload assumptions. These are projections from timed intervals. Complete birth-to-collapse runs have yet to be measured.

## Earlier fully coupled benchmarks

The coupled 128-isotope tests took **57–63% less CPU time per matched interval**, or **1.44–1.98× faster by the clock**. Each pair took the same steps and Newton iterations. The improvement comes from doing less work within the solves. No species, nonzero inter-zone couplings or nonlinear tests were dropped. The gain has yet to be measured for a complete oxygen-depletion-to-collapse track. The current whole-run comparison above also includes early evolution and uses a split reference.

| 20 M☉, fully coupled | Zones | Stellar seconds | Steps / iterations | CPU s, original → optimized | CPU ratio | Elapsed s, original → optimized | Elapsed ratio |
|---|---:|---:|---:|---:|---:|---:|---:|
| Near hydrogen ignition, 128 species since pre-MS | 957 | 2 × 10¹¹ | 4 / 12 | 42.49 → 16.68 | 2.55× | 6.08 → 4.23 | 1.44× |
| After carbon burning, expanded from 22 species | 969 | 2 × 10⁶ | 4 / 23 | 76.84 → 32.97 | 2.33× | 10.87 → 7.01 | 1.55× |
| Hot, staged restart | 1,919 | 0.2 | 2 / 17 | 139.87 → 51.83 | 2.70× | 16.63 → 8.41 | 1.98× |

[Whole-star measurements](results/stellar.csv) use MESA revision `891b4cd38b7b`, including the timer correction on both sides. The optimized runs use `block_schur`, the common network improvements, and optional Newton damping. These are means of two passes in opposite orders on one Intel Core Ultra 7 270K Plus, pinned to 20 cores with passive OpenMP waits and one BLAS thread. CPU counts user and system time. Elapsed time includes process startup and all profile writes. The `total`, `matrix`, `net_time`, `burn` and `solve` columns are internal elapsed timers. The interval excludes checkpoint creation. Comparisons used a fixed mesh, identical starting bytes, native mixing coefficients with no floor, and no winds. These are short measurements with two observations per case, so small differences are inconclusive.

* No retries, redos or solver fallbacks occurred in the table. Over **all matched accepted profiles** the largest absolute isotope mass-fraction difference was 9.98 × 10⁻¹¹ and the largest electron fraction difference was 2.93 × 10⁻¹² or less. Each CSV pair records the final profile comparison on the candidate row. Agreement with MESA at a given resolution does not establish physical convergence.
* On the same network implementation, the new solver alone achieved a [1.81–1.89× CPU speedup over the earlier BLAS version of BCYCLIC](results/blas.csv) in these cases. [Captured matrices](results/matrix.csv) had 208, 356 and 1,011 mixed interfaces. Extended-precision checks on the original linear systems gave maximum scaled residuals below 4.1 × 10⁻¹⁴ for the new solver. The separate single-thread Thomas runs use different thread counts and are diagnostic only.
* The carbon test with 204 species took 125.96 → 40.47 CPU seconds for two steps. The gain largely disappeared with 22 species on the hot test. On a 25 M☉, 80-species adaptive-mesh restart the original and optimized split methods took 181.94 → 78.14 CPU seconds over the same 2,594 stellar seconds. Different remeshing decisions left a maximum abundance difference of 0.00386. The separate fixed-mesh, two-half-step test differed by 5.9 × 10⁻⁸.
* With the 25 M☉ restart advanced to a 1% decrease in central ²⁸Si, the two algorithms reached the same event in 360.45 → 132.85 CPU seconds, including eight redos. Tightening the stopping tolerance tenfold gave 421.29 → 150.70 seconds, including eleven redos. **The event time remains sensitive to temporal resolution.** For both algorithms the elapsed stellar time at the tighter tolerance went from 556.85 to 467.83, 454.97 and 442.97 s as the timestep cap was successively halved. Convergence to the stopping threshold is distinct from convergence of the physical history.

## Which physics is being tested

[Laplace et al. §2.3](https://www.aanda.org/articles/aa/pdf/2021/12/aa40506-21.pdf#page=3) changed from 21 to 128 species once, after oxygen depletion. [Appendix A](https://arxiv.org/pdf/2102.05036#page=22) examined two models evolved with the large network throughout. That is limited evidence for the switch. These experiments leave the network schedule under the user's control.

The 22 → 128 test-suite expansion at model 1935 is a numerical stress test. [Before taking a timestep](results/mapping.csv), central Yₑ already changed by −1.02 × 10⁻⁵, the largest local shift was 3.35 × 10⁻⁵, and central mass excess changed by −8.64 × 10¹³ erg g⁻¹. These are mapping differences at unchanged temperature and density. The hot coupled checkpoint was prepared by evolving the expanded model for 60 s with splitting and then 0.2 s coupled. Its accuracy as an evolutionary history is unknown. The hydrogen checkpoint was independently evolved with 128 species from the pre-main sequence. These early tests included neither a stripped companion nor a measured shell merger. [Later shell diagnostics](exploration/SHELLS.md) include the archived single and stripped endpoints.

## Splitting and time resolution

[Burn measurements](results/burns.csv) use the 483 zones at ≥1 GK in model 1935, each at its own density, temperature and composition for the original proposed 401.5724388 s. These are fixed-state stress tests. Each row includes all 483 cells. The two reference masks duplicate timings and use different error baselines.

| Network | Legacy integration CPU s | Accelerated with conservation checks, CPU s | CPU ratio | Max ΔX | Max ΔYₑ | Max baryonic drift | Heating L¹ relative |
|---|---:|---:|---:|---:|---:|---:|---:|
| 128 | 96.46 | 35.61 | 2.71× | 1.76 × 10⁻⁶ | 2.82 × 10⁻¹⁰ | 1.72 × 10⁻¹⁰ | 2.89 × 10⁻⁶ |
| 204 | 164.53 | 69.46 | 2.37× | 1.86 × 10⁻⁶ | 2.04 × 10⁻¹⁰ | 2.96 × 10⁻¹⁰ | 3.02 × 10⁻⁶ |

Both timings use the candidate's common network code and ε = odescal = 10⁻⁵. Errors are for the accelerated integration relative to itself at 10⁻⁷. The independent check against legacy integration at 10⁻⁷ shows larger heating and nuclear-neutrino discrepancies. An additional 10⁻⁶ run reduced abundance and heating errors. The initial substep trials started at 10⁻¹³ to 7.33 × 10⁻⁴ s depending on the zone. The integration tests retained nonnegative final fractions. Across both audit grids, 88,488 factorizations were checked along with shared rate, EOS and flux calculations. Maximum accepted work was 42 substeps per cell at 10⁻⁵.

The 20 M☉ hot **whole-star split** pair above 2 GK took 166.64 → 55.50 CPU seconds. Above 1 GK it took 177.03 → 56.22 seconds. The optimized coupled method used 51.83 seconds. So this is a saving for users already splitting. It gives no reason to activate splitting in a coupled calculation. In particular, [integrated heating](results/integral.csv) in the 2 GK case differed from coupled burning by 1.74% in the total and 76.8% in the sum of absolute per-cell discrepancies divided by the absolute reference profile integral. At four and eight steps these pairs of numbers were 1.02% / 57.2% and 1.10% / 65.7%. The coupled run itself changed substantially with refinement. Split zones report a step average and coupled zones an endpoint value. These sums of Δt Δm ε are diagnostics, not exact energy releases. No automatic temperature threshold was enabled.

## Other tests and decisions

The [sensitivity measurements](results/sensitivity.csv) include earlier prototype builds. Compare rows within each named test. They show changes from the algorithm or resolution under test, not precise timings of the final binary.

* **Repeated Newton solves.** Trying the preceding step's increment as an initial guess, scaled by the timestep ratio and projected to nonnegative normalized abundances, [cost at least as much CPU](results/predictor.csv) in all four eight-step tests. Reusing a factorization passed the original residual only once in each of two earlier samples (16 and 15 systems). The extra checks and refactors increased cost. Neither prototype is enabled. Damping did help a strongly oscillating silicon test, reducing 174 iterations to 22 and avoiding four retries. It changed the trajectory and saved little after timestep refinement.
* **Moving shells.** Refining just ahead of the source peak missed important off-peak layers. Adding source, gradient, sonic and stencil coverage reduced CPU cost by about 20% at 25 M☉ versus globally halving the mesh spacing parameter. The relative heating error was 0.15% at eight steps. At 20 M☉, the same rule reduced CPU cost by 31% and matched the main heating peak. Yet at 7.21 M☉ a different mixing history left a helium discrepancy of 0.108. It persisted after halving the timestep. The method stays in the test driver only. Sonic and supersonic zones also rule out treating this entire envelope as static.
* **Local networks and quasi-equilibrium.** The common code skips exact zeros. A pilot with one reversible constraint required both flux balance and slow motion away from the constraint. The only useful candidate in the sampled silicon-rich zone was n + p ⇌ d. Substituting it left the same 13 substeps and no CPU benefit. An initial CVODE trial exhausted 2,000 substeps on a hot cell. The follow-up experiments examined [heavier groups](exploration/REPLAYS.md#heavy-nuclei-in-quasi-equilibrium), [conservative regional subcycling](exploration/REGIONAL.md) and [CVODE on whole batches](exploration/gear/README.md). None qualified for the stellar solver.
* **Core allocation.** On four pinned cores, four short hydrogen runs completed in 10.51 s with four one-thread jobs, 13.83 s with two two-thread jobs, and 21.20 s with one four-thread job at a time. CPU totals were 41.58–42.40 s. These measurements include startup. They are throughput results for a short grid. [Eight-core comparisons](results/policies.csv) also show the CPU cost of spinning while waiting. A separate four-core diagnostic overlapped part of the eight-core passive carbon run on different cores. This earlier throughput comparison used CPU cores alone. The [hybrid measurements](exploration/README.md#cpu-and-gpu-work-in-the-calibration) cover the subsequent GPU work.

