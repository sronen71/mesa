# Reproducing the short MESA comparisons

Use a Linux release build with gfortran, Python 3 with NumPy, GNU time, GNU timeout, taskset, patch, and a **thread-safe LP64** BLAS/LAPACK. The measurements used gfortran 15.2 at `-O2 -ffp-contract=off` and pthread OpenBLAS 0.3.32 with one BLAS thread per OpenMP worker. A single-threaded BLAS library without thread-safe concurrent calls is unsuitable. Match compilers and runtime libraries and confirm them with `ldd`. Each build needs its own data and fresh rate caches because the candidate changes reaction definitions and rate formulas.

## Build

Use a separate, clean MESA tree at revision `891b4cd38b7b` for the reference. Retain the script path from the candidate tree. The following commands assume a configured MESA build environment. If your OpenBLAS isn't the default system BLAS, set `BLAS_LIBS` for the standalone checks and ensure the MESA builds link the same BLAS.

```bash
export MESA_DIR=$PWD                         # candidate MESA repository
candidate=$MESA_DIR
a=$candidate/experiments/large_nets/acceleration
runs=$candidate/build/perf-local
mkdir -p "$runs"
export WITH_PGSTAR=no WITH_GYRE=no WITH_ADIPLS=no WITH_CRLIBM=no PROFILE=release
export OPENBLAS_NUM_THREADS=1 OMP_WAIT_POLICY=PASSIVE
subs="SUBDIRS=const utils math mtx auto_diff num interp_1d interp_2d chem eos forum colors rates neu net kap ionization atm turb star_data star"

build_stellar_comparison() (
    export MESA_DIR=${1:?Supply the path of the MESA tree}
    cd "$MESA_DIR" || exit 1
    make data/version_number "$subs" &&
    make -j8 all-extract-data all-build "$subs" &&
    make -j8 -C star/test_suite/20M_pre_ms_to_core_collapse "$subs" &&
    make -j8 -C star/test_suite/split_burn_big_net "$subs" &&
    bash "$a/build.sh" "$2" "$subs"
)
build_stellar_comparison "$reference" "$runs/stock-bin"  # reference is an absolute path
COMPARE_BLAS_CYCLIC=1 build_stellar_comparison "$candidate" "$runs/candidate"
mkdir -p "$runs/original" "$runs/stock-cache" "$runs/corrected-cache"
for name in star20 star25; do
    printf '#!/bin/bash\nexport MESA_DIR=%q MESA_CACHES_DIR=%q\nexec %q "$@"\n' \
        "$reference" "$runs/stock-cache" "$runs/stock-bin/$name" > "$runs/original/$name"
    chmod +x "$runs/original/$name"
done
export MESA_CACHES_DIR="$runs/corrected-cache"
cd "$runs"
bench=(python3 -B "$a/bench.py")
```

The build creates temporary copies of the monitored routines in the chosen output directory. The reference gets the same timer repair. The optional `blas-cyclic` binary applies the earlier branch prototype with the local BLAS symbols. Candidate builds exercise the solver on manufactured systems at 1, 4 and 20 threads with bounds and floating-point traps, repeat with forced refinement, and check the burner against an analytic conserved exchange under changes of timescale.

The build also checks the retry policy on 550 simulated sequences. For the time-method experiments add `TIME_METHODS=1` to the candidate build command. For the sparse solver comparison add `COMPARE_SPARSE=1` with the SuiteSparse development headers and pkg-config modules `KLU` and `UMFPACK` installed. Only the replay executable links SuiteSparse.

## Primary comparison against stock split MESA

Use the same absolute age target, temperature threshold and burn tolerances on both sides. MESA chooses the intermediate timesteps. The following short examples include any initial network transfer. Use a shared model and `--same-network` as in the next section to isolate the solver from changes to the transfer. Eight steps is a safety limit and the driver requires a successful age stop. The output directories must be new.

```bash
split=(--net 128 --split 1e9 --duration 1200 --steps 8 --mode combined)
"${bench[@]}" hot stock-first candidate --ref original --mesh fixed "${split[@]}"
"${bench[@]}" hot stock-last candidate --ref original --mesh fixed "${split[@]}" --reverse
python3 -B "$a/compare.py" stock-first/reference stock-first/candidate --energy
"${bench[@]}" hot remesh candidate --ref original --mesh default "${split[@]}"
"${bench[@]}" hot tighter candidate --ref original --mesh fixed "${split[@]}" --eps 1e-6 --reverse
"${bench[@]}" hot tightest candidate --ref original --mesh fixed "${split[@]}" --eps 1e-7
```

Each command is a separate short experiment. Repeat the integrated-source check on any fixed-mesh pair. For the cumulative controls replace `--ref original` with `--ref candidate --base-mode stock` or `--ref candidate --base-mode damped`. These controls still use MESA's ordinary split integrator. The candidate's `stock` mode includes its common network changes and cannot serve as the stock reference. The [split table](results/split.csv) names the two binaries or configurations in every row. The [incremental tests](results/midpoint.csv) compare successive development builds, both in combined mode.

## Continuous checks from early iron burning to 1,000 km/s

The hybrid executable needs a CUDA toolkit with `nvcc`, an NVIDIA GPU and `CUDA_HOME` set to the toolkit root. The projection script also needs SciPy. The GPU plan uses the reaction graph exported by the CPU build. It contains no fitted stellar temperatures or abundances. Generate one plan per network and regenerate it after changing reaction definitions.

The shared 128-isotope checkpoint comes from eight stock steps starting at test-suite model 1935. This benchmark inherits the legacy transfer at the beginning of that preparation. The fixed-size 204-isotope checkpoint projects the two absent trace isotopes with charge and binding constraints. Production expansion can instead retain missing isotopes. The continuous checks restore the mesh on retry, include thermal feedback above 7 GK, and refine the infall endpoint. The thermal threshold is a diagnostic choice. These runs constrain the number of steps, with no credit for a speedup from changing the physics.

```bash
"${bench[@]}" hot seed128 original --net 128 --mode stock --split 1e9 --steps 8 --save --budget 1800
python3 -B "$a/project_checkpoint.py" seed128/final.mod seed204/final.mod --net 204
for n in 128 204; do
    options=(--model "seed$n/final.mod" --net "$n" --same-network --mode combined --split 1e9)
    "${bench[@]}" hot "desc$n" candidate "${options[@]}" --initial
    GPU_PLAN="$runs/desc$n" GPU_TRACE=1 build_stellar_comparison "$candidate" "$runs/gpu$n"
    MESA_GPU_MODE=hybrid "${bench[@]}" hot "continuous$n" "gpu$n" "${options[@]}" \
        --mesh retry --variable-t 7e9 --steps 520 --threads 20 --cpu 0 \
        --retry-validation --save --infall-kms 1000 --refine-infall --budget 14000
done
tracks=(--track strict_continuous continuous128 --track strict_continuous continuous204)
python3 -B "$a/infall.py" crossings "${tracks[@]}"
python3 -B "$a/retry_statistics.py" rejection_check "${tracks[@]}"
```

The first accepted crossing of each threshold is read on the same track. A stop at the timestep floor is recorded separately and cannot supply a 1,000 km/s count. To reproduce the published sensitivity calculation from the saved measurements, use the following commands.

```bash
r=$a/results
for n in 128 204; do
    python3 -B "$a/cost.py" "$r/phase_work.csv" "$r/calibration_$n.csv" \
        "projection_$n.csv" --trajectory "$r"
done
```

For new runs, use `--trajectory crossings` with matching early-iron calibration hashes. The script keeps the same reference timings for each workload scenario. It changes the number of cooler and hotter post-iron models on both sides, preserving the archived average work per model in each phase.

## Checkpoints

Each command needs a fresh output directory. Benchmark percentages exclude checkpoint construction. Output includes the inlists, the starting model hash, history, profiles, attempt log and a machine-readable result. The elapsed-time budget covers all runs and checks in one invocation. For development include incremental builds, preparations and repeats in an outer timeout of at most 300 s per experiment. Reduce the sample if it cannot finish. Run only one timing experiment at a time.

```bash
"${bench[@]}" pms hydrogen candidate --steps 10000 --mode schur --save --budget 239
"${bench[@]}" hot prepared candidate --mesh fixed --mode fast --dt 30 --steps 2 --split 2e9 --save
"${bench[@]}" hot coupled candidate --mesh fixed --mode schur --dt 0.1 --steps 2 --split 0 --model prepared/final.mod --save
"${bench[@]}" silicon warm original --mode stock --steps 4 --save
```

The first command creates a small development checkpoint with 128 species throughout, stopping near hydrogen burning at the MESA luminosity-ratio limit 0.9. The two hot commands create a **staged** restart for a solver test. They advance the expanded test-suite model by 60 s with splitting above 2 GK and then 0.2 s coupled. This construction bypasses a stiff artificial initialization transient and is unsuitable for comparing physical histories. Generate each checkpoint once and copy its identical bytes to both sides. A freshly generated model may differ slightly between builds.

For the initial mapping diagnostic, run the following on the same model with no timestep. The comparison validates the source hash and zone masses, aligns isotopes by name, and reports the signed difference in mass excess using the sign convention of `chem_lib:get_Q`. Repeat for `carbon` or with 204 isotopes as needed.

```bash
"${bench[@]}" hot init22 candidate --net 22 --initial
"${bench[@]}" hot init128 candidate --net 128 --initial
python3 -B "$a/network.py" init22 init128
"${bench[@]}" hot retained candidate --net 128 --initial --mapping retain
python3 -B "$a/network.py" init22 retained --check-retained
```

The diagnostic `--mapping` choices are `default`, `unseeded` (stock without adding trace abundances), `protons` (merge protons into ¹H), `zero` (merge without seeding) and `retain` (also retain missing nuclides). Only candidate benchmark binaries support the overrides. The last option uses the saved isotope list and a simple `add_isos_and_reactions` network file. It reports the actual expanded size.

## Whole stars

```bash
"${bench[@]}" hydrogen pair-h candidate --ref original --model hydrogen/final.mod --mode damped --mesh fixed --split 0 --dt 5e10 --steps 4
"${bench[@]}" carbon pair-c candidate --ref original --mode damped --mesh fixed --split 0 --dt 5e5 --steps 4
"${bench[@]}" hot pair-l candidate --ref original --model coupled/final.mod --mode damped --mesh fixed --split 0 --dt .1 --steps 2
"${bench[@]}" silicon pair-b candidate --ref original --mode combined --steps 4
"${bench[@]}" silicon event candidate --ref original --model warm/final.mod --mode combined --steps 16 --si-end 0.61186992099626514 --rtol 1e-4
```

The silicon goal is 0.99 times the starting central ²⁸Si mass fraction of 0.6180504252487526. Recompute it if the warm restart changes. Repeat in a fresh directory with `--reverse` to change timing order and `--rtol 1e-5` to check endpoint accuracy. To test refinement separately, use the same model with `--duration 534.4088764417537 --steps 24` and `--dt` equal to the duration divided by 1, 2, 4, 8 or 16. Use `--mesh fixed` for time refinement, then compare `default`, `fine` and `padded` separately at a common step cap. To isolate damping use `--ref candidate --base-mode schur --mode damped --split 0`. To isolate the linear solver use `--ref candidate/blas-cyclic --mode schur`. The driver defaults to CPUs 0–19 with passive waiting. Adjust `--threads` and `--cpu` for the physical cores available. Use `--threads 8 --wait ACTIVE` and `PASSIVE` for the waiting-policy check.

```bash
python3 -B "$a/compare.py" pair-c/reference pair-c/candidate
python3 -B "$a/compare.py" event/reference event/candidate --event
python3 -B "$a/throughput.py" four-stars candidate hydrogen/final.mod
```

## Separate, fully coupled experiments

Use the ordinary candidate driver for the retry search. Both runs use the same transfer, block solver and damping. Only the second uses probes. Repeat with `--mapping protons` and `default` to test the dependence on initialization.

```bash
"${bench[@]}" hot retry-pair candidate --ref candidate --base-mode damped --mode damped --split 0 --mesh fixed --net 128 --mapping retain --steps 2 --retry-search
```

For BDF2, use the same time-methods build for both sides. Select steady convection in the warm-up and all comparisons. The first command below uses the hydrogen checkpoint generated earlier.

```bash
fixed=(--mode damped --mlt Cox --mesh fixed --split 0)
"${bench[@]}" hydrogen steady candidate --model hydrogen/final.mod "${fixed[@]}" --dt 5e10 --steps 8 --save
clock=(--model steady/final.mod "${fixed[@]}" --ref candidate/time --base-mode damped --bdf2)
"${bench[@]}" hydrogen adapt candidate/time "${clock[@]}" --duration 2e11 --steps 512 --time-tol 1e-4
"${bench[@]}" hydrogen uniform candidate/time "${clock[@]}" --dt 1.25e10 --steps 16
"${bench[@]}" hydrogen full candidate/time --model steady/final.mod "${fixed[@]}" --bdf2 --dt 2.5e10 --steps 4
"${bench[@]}" hydrogen halves candidate/time --model steady/final.mod "${fixed[@]}" --bdf2 --dt 2.5e10 --steps 5 --bisect-after 3
python3 -B "$a/compare.py" full halves --energy
```

For the uniform series use 4 to 128 steps by powers of two, with a cap of 2 × 10¹¹ s divided by the count. Verify the actual sum after retries. Compare the endpoints with both 128-step runs. Repeat the adaptive comparison at `--time-tol 1e-5` and over 8 × 10¹¹ s. For the 15 M☉ case generate a new pre-main-sequence checkpoint with `--mass 15`, use the same mass for the hydrogen runs and omit the warm-up timestep cap. For the hot last-step check start from the staged coupled model, warm up eight steps at 0.025 s with Cox convection, and use 0.025 s for the full and halved runs.

## Matrix and burner replays

Keep the matrix dump out of the timed comparisons. A single captured matrix can use nearly a gigabyte. The replay records model number, block width, zone count, structure width, mixed interfaces, local zones, independent groups and zones with reduced blocks. It checks both the saved correction and replay in extended precision and reports maximum absolute residual and scaled backward error. Repetition zero warms up the solver.

```bash
"${bench[@]}" carbon capture candidate --mode stock --dt 5e5 --steps 1 --mesh fixed --split 0 --capture
OMP_NUM_THREADS=1 taskset -c 0 candidate/matrix capture/matrix.bin thomas 3
OMP_NUM_THREADS=20 OMP_PLACES='{0}:20:1' OMP_PROC_BIND=close taskset -c 0-19 candidate/matrix capture/matrix.bin schur 3

"${bench[@]}" hot grid128 candidate --mode conservative --split 1e9 --net 128 --zones "$a/grid.in"
python3 -B "$a/zones.py" grid128 --reference-mode 95 --reference-eps 1e-7
python3 -B "$a/zones.py" grid128 --reference-mode 0 --reference-eps 1e-7
"${bench[@]}" hot audit128 candidate --mode conservative --split 1e9 --net 128 --audit --zones "$a/audit.in"
```

To reproduce the scaling series with sparse support, capture a fresh matrix at each network size. Each replay has its own 250 s ceiling. The plotting script requires Matplotlib and reads the combined CSV in this experiment's `results` directory.

```bash
for n in 22 80 128 204; do
    "${bench[@]}" carbon "capture-$n" candidate --mode stock --net "$n" --dt 5e5 --steps 1 --mesh fixed --split 0 --capture
    python3 -B "$a/scaling.py" candidate/matrix "replay-$n" "capture-$n"
done
{ head -1 replay-22/scaling.csv
  for n in 22 80 128 204; do tail -n +2 "replay-$n/scaling.csv"; done
} > scaling.csv
python3 -B "$a/plot_scaling.py" scaling.csv
```

Repeat the grid and audit independently with `--net 204`. A zone-input row gives the original zone (0 for all above the split temperature), interval in seconds, tolerance, abundance scale, option mask and repetitions. Use the single row `0 401.5724388 1d-5 1d-5 95 1` for the complete all-zone audit. The masks add 1 for conservative integration, 2 for LAPACK, 4 for the combined RHS/Jacobian, 8 for the electron-only EOS option, 16 for raw-rate reuse, 32 to force the original initial substep and 64 for compensated paired fluxes. Mode 0 retains the original integrator on the candidate tree, 94 enables fast evaluation, 95 also enables conservative integration and 127 retains its checks with the original initial substep. Each trial restores the complete cell state. The audit checks the LU solve and pivots, compares the shared evaluation to a fresh call and checks compensated fluxes against the original precision. Its extra work is excluded from timing comparisons.
