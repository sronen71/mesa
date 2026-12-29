# Accelerating massive stars with large networks

## What to optimize

For the 20 solar mass post-carbon checkpoint, the first target is the coupled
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
  calculation to collapse. Their [archived inputs](https://zenodo.org/records/17605468)
  set time-dependent convection, switch to mesa_128 after carbon depletion
  and enable split burning above 4 GK, lowering the threshold to 1 GK in
  inlist_to_cc. Their archived 18 solar mass, alpha 2.82 log ends at a scheduler
  time limit during model 15444. The last printed model 15440 has 1578 zones,
  a cumulative 1916 retries and a timestep around 0.89 s. Neither a completed
  collapse nor a breakdown of the whole grid can be inferred from that log.
* MESA documents a [reverse-rate bug](https://github.com/MESAHub/mesa/issues/974)
  in r24.08.1 (the version in Sengupta et al.) and r25.12.1, especially relevant
  above 2 GK. The [fix](https://github.com/MESAHub/mesa/pull/975) is in this
  checkout. Its effect on the published results is unknown. Separate historical
  reproduction from comparisons on identical corrected physics.

## Experiment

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

1. Measure time per physical milestone, solver iterations, retries, failed
   tracks and peak memory. Repeat in both orders on identical input physics,
   include the existing banded option, and compare thread counts and simultaneous
   stars per node. The ten-step post-carbon result is strong evidence for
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

## Reproduction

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
