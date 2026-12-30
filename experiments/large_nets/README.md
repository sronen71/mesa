# Resolving massive-star evolution with fewer CPU-hours

[Current whole-run estimates and validation](PROGRESS.md) · [Plan coverage and follow-up experiments](acceleration/exploration/README.md) · [Stock MESA bug log](BUGS.md) · [Build and reproduction instructions](acceleration/REPRODUCE.md)

## Proposed order of work

1. **Laplace et al. 2021, single and binary-stripped stars.** Start with
   the two stars of initial mass 20 solar masses in
   [Table 1](https://arxiv.org/pdf/2102.05036#page=9). The evolution after
   core oxygen depletion combines thin burning shells with a fully coupled
   128-isotope network. It lets us test both adaptive resolution and linear
   algebra in the same problem. The authors report about 200,000 steps
   between oxygen depletion and collapse. That count motivates profiling
   but does not tell us which routines use the most CPU time.
2. **Laplace et al. 2024, advanced burning across a mass grid.** Once a
   method saves CPU-hours at matched accuracy in both pilot stars, test how
   well it transfers to a 22-species calculation. Begin at 21–23 solar
   masses, then widen the sample if the savings persist and the burning
   sequence and compactness trend survive independent refinement.
3. **Sengupta et al. 2025, pulsating red supergiants.** Add envelope
   hydrodynamics, time-dependent convection and mass loss. Start with an
   18 solar mass model over a fixed stellar duration covering several
   pulses. Require converged periods, amplitudes, shock timing and mass loss
   before extending toward collapse. Core agreement alone is insufficient.

### Starting models for all three studies

Use the papers to define the physical scenarios. Generate our own stellar
histories and checkpoints with one pinned MESA revision containing the
reverse-rate correction. Exclude the authors' released models, profiles,
inlists and logs from initialization, calibration and validation. Record
our controls, network changes, rate tables and source revision alongside
each checkpoint. Compare each candidate with the baseline from the same
checkpoint. Report the one-time cost of producing it separately from the
CPU-hours for the interval. See the [solver and version review](numerical_methods.md).

### First pilot

Preserve the [2021 network history](https://arxiv.org/pdf/2102.05036#page=3)
in each star, with 21 species through core oxygen depletion and 128 coupled
thereafter. Evolve the stripped donor through stable case B mass transfer
so its composition reflects its own binary history. The 20 solar mass
test-suite timings below use different starting models and network histories.

* Begin with the single star. Choose a checkpoint during net central silicon
  consumption. A proposed short endpoint is the first 1% relative decrease
  in the central silicon-28 mass fraction from that checkpoint. Verify that
  the change exceeds remapping and solver noise and that the interval spans
  sustained burning. Freeze the endpoint before comparing algorithms.
* Profile the coupled reference, then compare the BLAS change, mesh changes
  and timestep changes separately before combining them. Repeat with the
  stripped star using its own checkpoint and the same endpoint rule.
* Extend to a window containing shell motion or ignition. Require repeatable
  CPU-hour savings beyond run-to-run scatter in each star, with the stellar
  duration, electron fraction, entropy and front locations within predeclared
  refinement bounds. Check that the differences between the two stars also
  survive. Report any unresolved event or failed run.

Longer validation would cover oxygen to silicon depletion and eventually
the paper's collapse criterion, an infall speed of 1,000 km/s anywhere in
the iron-rich core. A full track is unnecessary for the pilot. Keep the
204-isotope checks and GPU experiments for cases where convergence tests
or CPU profiles justify them.

### Fixed CPU configuration

Run **one stellar model at a time on 20 physical cores** for all three
priorities. Use the same 8 performance cores and 12 efficiency cores
(CPUs 0–19 on this workstation) for the baseline and each candidate.
Pin one OpenMP worker to each core and use one BLAS thread per worker.
Leave CPUs 20–23 free. Compare algorithms at this fixed allocation.

The eight-core `run.sh` below reproduces the historical measurements only.
Use a new 20-core baseline for each physical interval.

## How to compare solvers

**Resolve the relevant spatial structure and its evolution in time at the
lowest CPU cost.** Compare runs from the same starting model to the same
physical endpoint. Allow each method to choose its own mesh and timesteps.
An accepted timestep advances the star's age by an adaptive amount. A retry
uses CPU time without advancing the star. Two runs can reach the same model
number at different ages or reach the same physical state in different
numbers of steps.

### Physical stellar evolution time

Record the stellar age at the start and end of every run. The difference
is the physical time experienced by the star. For very short late burning
intervals, sum the accepted timestep durations at full precision to avoid
subtracting two nearly equal rounded ages. Exclude retries and do not add
internal burn substeps to the global stellar age.

Report both CPU-hours and the stellar duration in appropriate units, such
as seconds near collapse or years for envelope pulsations. For example, if
two solvers use 6 and 4 CPU-hours to evolve the same two stellar years,
their costs are 3 and 2 CPU-hours per simulated year. This is an illustrative
example. Compare these rates within the same physical phase.

| Application | Proposed comparison | Additional checks |
|---|---|---|
| Single and stripped stars | From core oxygen depletion to core silicon depletion, separately for each star | Duration of the phase, shell locations and abundance profiles |
| Black-hole progenitor grid | From a late burning checkpoint to the first crossing of a specified core infall speed | Phase duration, iron-core mass and compactness across the grid |
| Pulsating red supergiants | From the same pulsation phase through a fixed duration in stellar time spanning several reference periods | Period, growth, shock times and mass lost |

For a short pilot, use a nearby threshold in central abundance or density.
Set the threshold, crossing direction and endpoint tolerance before comparing
methods. Limit the last timestep if needed to resolve the crossing. Compare
profiles on a common mass grid and check the elapsed stellar time to each
event. For fixed-duration tests also report CPU-hours per unit of simulated
time. A change in the predicted lifetime is a scientific result to check.

### CPU accounting

Sum user and system CPU seconds across all threads and processes, then divide
by 3,600. For the single MESA process in `run.sh`, GNU `/usr/bin/time -v`
already sums the threads in its user and system fields. Count those fields
once. Multiplying elapsed time by the requested core count estimates allocated
core-hours and can overstate CPU consumption. Report GPU-hours separately
for accelerated runs.

Include initialization, retries and restarts. Report the median and spread
of repeated paired runs and the ratio of baseline to candidate CPU-hours.
For a grid, divide all CPU-hours, including failed attempts, by the number of
tracks that reached the endpoint and passed the accuracy checks. Report the
completion fraction and compare individual costs on the same successful
cases. A failed run has no speedup to that endpoint.

Use independent mesh and timestep refinement to set accuracy bounds before
ranking methods. Record accepted steps, Newton iterations, burn substeps
and retries to explain cost differences. A solver can win with more steps
if the total CPU cost falls and the accuracy checks pass.

## How much resolution does each prediction need?

### Spatial and temporal resolution through advanced burning

The [Laplace et al. 2024 grid](https://arxiv.org/pdf/2409.02058#page=3)
is an independent performance target. Its main 17–50 solar mass grid used
22 species, typically 5,000–6,000 zones, and tight timestep controls.
The authors report a maximum timestep of 0.0001 years with additional
composition limits. These values describe the reference calculation. The
number of zones within one star and the number of stellar masses sampled
across a population are separate choices. Hold the sample of masses fixed
while optimizing the calculation for each star.

### Proposed experiment with adaptive meshes and timesteps

1. **Measure spatial and temporal errors separately.** At fixed network
   and physics, refine the mass mesh with tight timestep limits, then refine
   time on the fine mesh. Refine both together to check for interactions.
   Compare front positions and widths in enclosed mass, abundance jumps,
   ignition and merger times, pulse phases and peak amplitudes. Check
   intermediate profiles as well as the final state. If a merger appears
   or disappears under refinement, flag the case as unresolved.
2. **Place zones where they improve the solution.** Start with MESA's
   [existing mesh controls](../../star/defaults/controls.defaults#L6257)
   for composition and nuclear heating gradients. Test a local
   `other_mesh_delta_coeff_factor` rule that also anticipates motion of a
   burning front. Retain fine zones just ahead of the front. Merge zones
   only after gradients stay small, with separate thresholds for splitting
   and merging to avoid repeated regridding. Check isotope mass conservation
   during remapping, the energy balance and artificial broadening of interfaces.
3. **Choose timesteps by the changes to resolve.** Compare MESA's standard
   controls with a limit on how far a front can move relative to its width
   in one step. Shorten steps near ignition, shell contact and shocks.
   Test longer steps in quiet phases and compare one full step with two
   half steps on selected intervals to estimate local time error.
4. **Compare cost at the required resolution.** Run the baseline, mesh
   adaptation alone, timestep changes alone and both changes together.
   Plot CPU-hours against error for the same physical interval. Use the
   least costly method that meets all prespecified tolerances, including
   conservation and event timing. Report local zone widths and timesteps,
   peak zone count, total zone updates, remapping cost and retries as
   diagnostics. A method can use more zones around a thin shell and still
   cost less overall.

For priority 2, use short carbon, neon and oxygen burning intervals near the first
compactness peak at 21–23 solar masses. Hold the network fixed. Vary mesh
spacing and timestep controls independently and measure CPU-hours for the
same stellar interval at each resolution. Profile mesh adjustment, mixing,
equation of state, matrix solves and retries. Track phase durations, burning
fronts and shell mergers. For a wider grid, compare total CPU-hours, cost
per validated track and the location and height of the compactness peak.
The three pilot masses alone cannot establish convergence across the grid.

### Progenitors for core-collapse supernova predictions

Small networks can reproduce energy generation while simplifying weak
reactions that determine the electron fraction, Ye. Electron pressure
supports the core, and the effective Chandrasekhar mass scales approximately
as Ye squared at fixed entropy. Compare the Ye and density profiles entering
collapse as well as the surface evolution.

* [Renzo et al.](https://arxiv.org/abs/2406.02590) compared two rotating
  40 solar mass models. Compactness at 2.5 solar masses was 0.376 with
  22 isotopes and 0.262 with 128. The smaller network gave a 44% higher
  value in that pair. The difference alone does not predict an explosion.
* [Farmer et al.](https://arxiv.org/abs/1611.01207) found that about 127
  isotopes were needed for roughly 10% convergence in central Ye and the
  mass coordinates of the main burning shells in their models.
  [Sukhbold et al.](https://arxiv.org/abs/1710.03243) found that mesh
  changes or small initial mass differences could produce comparable
  variations in core structure in some cases.
* [Navó et al.](https://arxiv.org/abs/2210.11848) found that the treatment
  of nuclear reactions during the explosion can change neutrino heating,
  shock expansion and ejecta composition. This later stage requires its own
  validation beyond the MESA progenitor calculations.

Use 128 isotopes as the main target for collapse initial conditions and
204 for selected network convergence checks. Retain 22 for the grid
above and for inexpensive regression tests. Compare solvers within each
network. Report changes from switching networks separately, preserving
the intended burning history for each model.

## What to optimize

In parallel with the resolution study, reduce the cost of individual
updates. The 20 solar mass post-carbon checkpoint points to the coupled
Newton matrix. At higher temperature with operator splitting, the zone burns
also deserve a separate implementation. These are short measurements of
MESA 4b42b0c0 and two experimental patches. The default build stays unchanged.

### Why both cases matter

* [Laplace et al.](https://arxiv.org/pdf/2409.02058#page=3) used MESA r10398,
  17–50 solar masses, and typically 5,000–6,000 zones. They ran the main grid
  with approx21_cr60_plus_co56 and checked 21, 22 and 23 solar masses with
  128 isotopes. Their earlier [single versus stripped comparison](https://arxiv.org/pdf/2102.05036#page=3)
  switched to a coupled 128-isotope network after core oxygen burning. Preserve
  the network, switch time, rates and mixing within each comparison. A smaller
  network may reproduce a trend while shifting the electron fraction and yields.
* [Sengupta et al., sections IV and VI.4.1](https://arxiv.org/html/2508.04497)
  describe 12–20 solar mass red supergiants and the cost of extending their
  calculation to collapse. They use hydrodynamics after core helium
  exhaustion, time-dependent convection and a 128-isotope network after
  core carbon depletion. Their main calculations reach core oxygen
  exhaustion. Treat the burning algorithm as a separate experimental choice.
* MESA documents a [reverse-rate bug](https://github.com/MESAHub/mesa/issues/974)
  in r24.08.1 (the version in Sengupta et al.) and r25.12.1, especially relevant
  above 2 GK. The [fix](https://github.com/MESAHub/mesa/pull/975) is in this
  checkout. Its effect on the published results is unknown. Use the same
  corrected physics for both sides of each comparison.

## Existing measurements at fixed step counts

The two short runs below isolate the effect of replacing linear algebra
inside the same integration scheme. Their timings are elapsed seconds.
The 2.18× and 1.47× ratios describe those fixed-step windows only. The
recorded tables give neither the change in stellar age nor CPU-hour savings
to a physical milestone.

The test-suite driver and checkpoints come from
[20M_pre_ms_to_core_collapse](../../star/test_suite/20M_pre_ms_to_core_collapse).
Both start from 22-species models and use the standard network remapping,
default rates without the two special rate overrides, velocities enabled
and plotting disabled. Both 128-isotope cases have 133 unknowns per zone.
The post-carbon run lists 1,203 reactions. This is a timing experiment.
It omits the papers' specific evolutionary histories, wind prescriptions
and production resolution. The abrupt late switch in the hot case is
particularly unsuitable for predicting yields.

Stock BCYCLIC uses its own routines in mtx/public/mtx_solve_routines.inc.
Changing the linked BLAS alone would miss the important calls. The prototype
keeps the OpenMP cyclic reduction and replaces the generic diagonal LU with
DGETRF, the column loop with one DGETRS per block of right-hand sides, and
block products with DGEMM. It uses one BLAS thread per OpenMP worker.
The reaction calculations, FP64 matrix precision and timestep controls are
unchanged. BLAS can reorder arithmetic. This patch explicitly calls SciPy's
LP64 OpenBLAS symbols for this demo. A production option should support
standard BLAS names, a size threshold, the existing small-block kernels and
an easy fallback.

### Post-carbon burning

The checkpoint is model 1457 with 969 zones. MESA starts timing after
accepting 1458. Times below are seconds for models 1459–1468, with one
run per executable. Each reports 78 solver iterations and two retries
over the run. The retries occurred on the untimed first model.

| Measurement | Original | Prototype |
|---|---:|---:|
| MESA timed interval | 34.844 | 16.005 |
| Matrix | 27.090 | 8.173 |
| Direct network | 4.070 | 4.101 |
| Whole process including initialization | 73.99 | 48.04 |

A shorter window ending at 1463 gave 18.759 s original, 15.751 s for
LU and multi-RHS changes alone, and 8.400 s with DGEMM too. Whole-process
times were 41.36, 52.84 and 40.27 s with different cache and output conditions.
The 22-species control took 0.788 s internally with 0.117 s in the matrix
and 31 iterations. This is a different physical problem with different
adaptive steps. The short and long windows overlap.

### Split burning

The second checkpoint starts at model 1935 with 1919 zones. We deliberately
stop at 1939, well before collapse. The test-suite end check prints
`Bad fe_core_mass` because it expects an iron core above one solar mass at
collapse. The test uses the suite's relaxed energy tolerances. Neither
calculation passes as a validated pre-supernova model.

I found a measurement problem in [do_struct_burn_mix](../../star/private/struct_burn_mix.f90#L69).
The timer saves its starting sum in `total`. Lines 100–114 reuse it for the
change in energy before the timer consumes it at line 206. In both unpatched
hot runs the solve and evolve_step fields printed asterisks and run1_star
appeared to consume 100% of elapsed time. The independent timing.diff patch
preserves the starting sum in its own scalar. It leaves the energy calculation
intact. Apply it to both executables. No exact match surfaced in the
[known bugs](https://docs.mesastar.org/en/latest/known_bugs.html) or GitHub
issue and PR searches. [PR 1093](https://github.com/MESAHub/mesa/pull/1093)
instruments this path with an additional profiler. [Issue 488](https://github.com/MESAHub/mesa/issues/488)
concerns neutrino losses, a separate diagnostic worth validating.

Times in seconds for models 1937–1939 with the 1 GK split threshold
and the timer fix. Each run reported 32 solver iterations and zero retries.

| Measurement | Original solver | Prototype |
|---|---:|---:|
| MESA timed interval | 42.772 | 29.074 |
| Matrix | 19.685 | 5.850 |
| Separate burns | 17.903 | 17.933 |
| Direct network | 2.484 | 2.511 |
| Whole process including initialization | 91.16 | 72.24 |

The same runs before the timer fix took 42.774 and 28.870 s internally.
All diagnostics checked by compare.py matched exactly before and after the
timing fix within each solver. Comparing solvers over the four hot history
rows, the maximum absolute differences were 4.48e-10 in central electron
fraction, 1.34e-8 in log10 central temperature, and 3.56e-7 in log10 nuclear
luminosity. For the eleven carbon rows these were 5.00e-16, 2.31e-11 and
7.32e-10. Zone counts matched. The calculations cover too few steps for a
convergence study or a statistical estimate of speedup.

At 61.7% of the optimized hot interval, a hypothetical fivefold acceleration
of the separate burns alone would give a further 1.97x with all other costs
fixed, including zero extra transfer overhead. No GPU run was performed.

## Decisions for a production experiment

1. Follow the [proposed order of work](#proposed-order-of-work). Measure
   CPU-hours per physical milestone and peak memory using the
   [comparison protocol](#how-to-compare-solvers). Repeat at least three
   pairs in alternating order with identical input physics on the same
   20 cores. For supplementary checks, use the 25 solar mass silicon-burning
   case (`split_burn_big_net`, 80 species), a 12 solar mass stripped model
   (`make_pre_ccsn_13bvn`) and an 18 solar mass pulsating red supergiant.
   Retain a longer 22-species control and include the existing banded
   option. The ten-step post-carbon result is strong evidence for
   testing optimized CPU BLAS first. It cannot predict an entire track.
2. Test GPU burns in [do_burn](../../star/private/struct_burn_mix.f90#L891),
   where MESA already parallelizes hot zones with OpenMP. Batch zones by
   stiffness and substep count. Keep rate tables, work arrays and Jacobians
   on device. Include transfers, failed integrations and CPU fallback in
   timings. Retain accurate accumulation for cancelling fluxes and weak
   reactions. MESA uses real(qp) in parts of the network. See
   [Paxton et al., section 5](https://arxiv.org/pdf/1506.03146).
3. In the coupled path, removing all direct network time would give only
   1.13x at the measured post-carbon fraction. To go beyond the CPU prototype
   on a GPU, batch the independent blocks within each cyclic reduction level
   and measure transfers. Six FP64 block arrays alone take 4.25 GB at 5,000
   zones and 133 variables, before extra storage, rates and EOS. Sparse
   network derivatives do not guarantee sparse blocks after elimination.
4. [Grichener et al.](https://arxiv.org/html/2503.00115v2) predict finite-step
   abundance and energy updates, with separate networks for different
   timesteps. Start by scoring predictions against actual hot-zone burns
   in shadow mode. Require positivity, baryon conservation, consistency of
   electron fraction with weak reactions, heating and neutrino losses, and
   a fallback outside the training range. A coupled implicit solve also needs
   consistent derivatives. Use exact tracks to check grid refinement near
   shell mergers and transitions in explodability.
5. Keep single-star and stripped-star benchmarks. Compare profiles on a
   common mass grid at fuel depletion and fixed infall velocity, including
   electron fraction, entropy, Si/O interfaces, iron-core mass, compactness
   at 2.5 solar masses and isotope yields. For red supergiants also test
   pulsation period and growth, shock timing, ejected mass and the resulting
   circumstellar density. Check differences against timestep and mesh
   refinement and retain the outliers. This matters for the sensitivity to
   network size and resolution seen by [Farmer et al.](https://arxiv.org/abs/1611.01207).

## Reproducing the measurements at fixed step counts

`run.sh` stops at a model number and `compare.py` pairs rows by model
number. Use them for implementation checks. Comparing adaptive algorithms
requires physical stopping conditions and matching histories by stellar
time or event, even when both runs happen to take the same number of steps.

Linux, gfortran 15.2 release build, no CRLIBM, PGSTAR, ADIPLS or GYRE.
Eight performance cores (0–7) on a Core Ultra 7 270K Plus. Start with an
already built tree and extracted data, its environment including MESA_DIR,
and a fresh scratch directory outside Git. Allow space for the EOS caches.
Set SCIPY_BLAS to a SciPy OpenBLAS library exporting LP64 scipy_dgetrf_,
scipy_dgetrs_ and scipy_dgemm_. The unmodified build linked system BLAS and
LAPACK. The Makefile override below is for a star-only build. Omit the
override for a full build. The patches apply only to temporary source copies.
The paired binaries both include the timer fix. It is inert in the carbon
case, which was originally timed before that fix.

```bash
tools="$MESA_DIR/experiments/large_nets"
export SCIPY_BLAS=$(python3 -c 'import pathlib, scipy; print(next((pathlib.Path(scipy.__file__).parent.parent/"scipy.libs").glob("libscipy_openblas*.so")))')
bash "$tools/build.sh" bins "SUBDIRS=const utils math mtx auto_diff num interp_1d interp_2d chem eos forum colors rates neu net kap ionization atm turb star_data star"
for exe in baseline prototype; do
    EXE="$PWD/bins/$exe" bash "$tools/run.sh" "$exe-carbon" carbon 10
    EXE="$PWD/bins/$exe" bash "$tools/run.sh" "$exe-hot" hot 3
done
python3 "$tools/compare.py" baseline-carbon prototype-carbon
python3 "$tools/compare.py" baseline-hot prototype-hot
```
