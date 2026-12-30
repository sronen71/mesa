# What the captured stellar burns show

The CPU tests use MESA matrices. GPU batches contain actual zone compositions, rates, temperatures, densities and proposed stellar durations, including subsequent retries. The network size is fixed during each test. No artificial mixing floor was used. The timings below distinguish complete stellar steps, kernel replays and estimates of work. Only the hybrid mixed-precision comparison in this file times a live change to the stellar solver.

## Mixed precision and iterative refinement

[Eight CPU batches](results/mixed.csv) each sample 384 systems spread across the capture. Local chemistry systems contain the five structure columns and a right-hand side. Their zones have no incoming chemical coupling in the neighboring blocks. The burn solves use one right-hand side of the shifted Jacobian. [The comparison](mixed.py) times LP64 LAPACK DGESV and DSGESV on the same inputs, with one BLAS thread. It independently evaluates scaled residuals. Mixed precision achieved **0.12–0.85×** the FP64 speed. In the 128-isotope silicon burn 97 of 384 mixed solutions exceeded the residual target. One 128-isotope iron result was nonfinite.

[The hybrid experiment](results/mixed_hybrid.csv) changes the sparse CUDA factors to FP32. Triangular accumulation, rates, evolution and residual checks stay FP64. Try up to three corrections while the residual improves, retaining the original acceptance bound and CPU fallback. The 25 M☉ silicon cases covered the same 600 s on the same fixed mesh with identical iteration and retry counts in each pair.

| Network | Step wall, FP64 → mixed | Device failures / submitted | Max absolute ΔX | Conditional grid speed change |
|---|---:|---:|---:|---:|
| 128 | 4.38 → 5.31 s | 371 / 2,106 | 8.10 × 10⁻¹¹ | −11.76% |
| 204 | 3.74 → 5.42 s | 324 / 1,267 | 1.47 × 10⁻¹⁰ | −24.83% |

The fallback preserved close profile agreement but erased any saving from the smaller factors. The CPU and GPU trials test different factorizations.

## Local reaction networks

[The reduced plans](local.py) keep all species, all weak reactions and both directions of any selected reversible reaction. The first silicon batch determines two nested lists. Estimate integrated absolute mass transfer for each reaction at entry. Mark a reaction active if it exceeds ε times the molar scale divided by the reaction count. Form one union over zones with at most the median number of active reactions and another over the whole batch.

For each subsequent zone use the smallest plan whose omitted absolute transfer fits the total budget. Test again at the endpoint, check positivity and conservation, and rerun failures on the full plan. The full solution is available independently for error measurement. It never selects the mask.

[The held-out silicon batches](results/local.csv) required 859 of 2,505 and 168 of 1,485 full repeats for 128 and 204 species. Splitting a batch among smaller launches was slower even before repeats. After repeats the GPU speed ratios were **0.48× and 0.69×**. The iron ratios were 0.45× and 0.62×. One 128-isotope iron result missed the scaled abundance budget despite passing the mask checks. Selection costs are omitted. The separate [cool-layer experiment](COOL.md) tests removing the whole reaction source locally while preserving mixing.

## Heavy nuclei in quasi-equilibrium

[The trace](substeps.py) follows 99,057 accepted substeps across the first batches of silicon, iron and the two terminal profiles at each network size. Durations sum to the proposed step, and the last substep reproduces the endpoint. [Pair detection](qse.py) tests reversible strong exchanges between nuclei of mass number at least 12. A candidate must conserve charge and have appreciable traffic in both directions, relative flux imbalance at most ε, and estimated relaxation by a factor ε within the substep.

[The group calculation](equilibrium.py) selects a spanning forest in decreasing order of bidirectional traffic. The slowest linearized equilibrium mode must also meet the relaxation test. It uses the full solution's slow totals, reconstructs positive abundances by reaction extents, and rechecks balance with updated screening. A failed group or abundance test earns zero savings. The following means weight by derivative evaluations. They include unsuccessful reductions.

| Silicon | Eligible pairs | Jointly fast | Variables removed after checks | Estimated dense LU work saved | Grid speed if all silicon burning saved this fraction |
|---|---:|---:|---:|---:|---:|
| [128](results/equilibrium_128.csv) | 9.83 | 7.93 | 4.12 | 8.80% | +2.28% |
| [204](results/equilibrium_204.csv) | 9.81 | 7.93 | 3.93 | 5.48% | +1.74% |

This estimate takes the mean of 1 − (1 − k/N)³ for k eliminated variables. It grants free regrouping, exact slow evolution and no rejection cost. The actual GPU solver uses sparse factors. The estimate does not bound a different grouping rule or a change in the number of stellar steps.

[Independent short integrations](reduced_burn.py) test whether removing stiffness helps the step count. Select 12 zones by temperature rank per case, favoring substeps with several available links. Integrate both the full species and the reduced conserved variables with SciPy BDF. Compare each to the recorded MESA substep with the same componentwise abundance budget. At the nominal tolerance only **22 of 96** pairs completed with both endpoints in budget. Those pairs needed 182 full and 183 reduced steps in total. With tenfold tighter integration **48 of 96** passed, taking 643 full and 687 reduced steps. Some full controls failed as well. The comparison cannot support a speed claim from the successful subset. No coupled stellar QSE solver was installed.

[Nominal 128](results/reduced_burn_128.csv) · [Nominal 204](results/reduced_burn_204.csv) · [Tighter 128](results/reduced_tight_128.csv) · [Tighter 204](results/reduced_tight_204.csv)

## Neural prediction and scheduling

[Tighter replays](refined.py) change the integration tolerance from 10⁻⁵ to 10⁻⁶ and 10⁻⁷ while keeping the scaling and weak interpolation grid fixed. Of 12,771 captured zone integrations, 12,305 completed with the two tightened abundance solutions agreeing within the nominal componentwise scale. The nominal solver itself passed this abundance comparison on 12,150. This test checks the integration at fixed rate interpolation. It does not demonstrate independent physical convergence.

[The neural trial](neural.py) trains three networks on log abundance changes and nuclear neutrino cooling. It restores nonnegativity and total mass, computes heating from binding and cooling, and tests agreement of the ensemble. Hold out a complete workload, reserve blocks of training zones for early stopping and repeat by workload. **Zero of 12,305** predictions met the abundance budget. The ensemble rejected them all. Allowing training on the first silicon batch and the other workloads still gave zero of 3,972 on subsequent silicon batches. These are overlapping samples. This result applies to this pilot and its available data.

[The scheduler](scheduling.py) predicts derivative counts instead of composition. All output values from the unmodified kernel stayed identical after undoing the permutation. The replay rotates three launch orders after warm-up and uses the median of three timings per batch. On silicon, learned ordering versus descending temperature would add **0.30% and 0.12%** to grid speed if all burn time scaled with device time. Sorting by independently recorded duration gave +0.50% and +0.19%. Training, prediction, sorting and CPU coordination costs are omitted. The duration ordering is a diagnostic, with no knowledge of future durations available in production.

| Network | Burn refinement | Prediction | Scheduling |
|---|---|---|---|
| 128 | [Reference](results/refined_128.csv) | [Accuracy](results/neural_128.csv) | [Timings](results/scheduling_128.csv) |
| 204 | [Reference](results/refined_204.csv) | [Accuracy](results/neural_204.csv) | [Timings](results/scheduling_204.csv) |

## Reproducing the tests

Start from the [benchmark environment and hybrid builds](../REPRODUCE.md#build). Use the corrected cache for the candidate, one BLAS thread, 20 stellar workers, one stellar simulation at a time and fresh output directories. The commands assume Bash, NumPy, SciPy, and CPU PyTorch for the learned models. The CUDA tests also require the toolkit, a compatible GPU, and the same compiler settings used for the hybrid build. Set X to the absolute path of this directory, a to its parent and work in the benchmark scratch directory.

### Checkpoints

Use `seed128` and its projected `seed204` from the [continuous run preparation](../REPRODUCE.md#continuous-checks-from-early-iron-burning-to-1000-kms) for early iron, including the descriptors `desc128` and `desc204`. The silicon checkpoints stop after the original split preparation, before the timed interval. They start from the 25 M☉ test-suite model. These are deliberately fixed test restarts, including their legacy initialization.

```bash
python3 "$a/bench.py" silicon si128 original --mode stock --net 128 --split 1e9 --steps 8 --save --budget 1800
python3 "$a/bench.py" silicon si204 original --mode stock --net 204 --split 1e9 --steps 6 --save --budget 1800
python3 "$a/snapshots.py" end128 --final "$SERIES"/{single,binary}-20
for star in single binary; do
    python3 "$a/project_checkpoint.py" "end128/$star-20-final.mod" "end204/$star-20-final.mod" --net 204
done
```

SERIES holds the existing [archived profile arrays](../archive.py). Terminal models test the last available profile of the 20 M☉ single and stripped stars. Their stellar ages are reset. Use only the first trial batches in those two cases. They have no weight as a complete evolution. The calibration tables give checkpoint hashes, and regenerating a model on another build can change its trajectory.

### CPU matrices

Use the [post-carbon captures](../REPRODUCE.md#matrix-and-burner-replays) for 128 and 204. Keep the shifted-matrix recorder separate from the unmodified timing builds. Each full shift capture can occupy several GB. Use a single cell index in place of 0 for a small build check.

```bash
python3 "$X/gpu_variant.py" src-shifts shifts
bash src-shifts/build.sh shifts "$subs"
args=()
for tag in silicon-128 silicon-204 hot-128; do
    n=${tag#*-}
    phase=${tag%-*}
    case $phase in silicon) seed=si$n ;; hot) seed=seed$n ;; esac
    flags=(--model "$seed/final.mod" --net "$n" --same-network --split 1e9)
    python3 "$a/bench.py" "$phase" "mat-$tag" original "${flags[@]}" --mode stock --steps 1 --capture
    awk '$1=="ATTEMPT" {h=$6} END {print "0", h, "1d-5 1d-5 95 1"}' "$seed/log" > "$tag.in"
    python3 "$a/bench.py" "$phase" "shift-$tag" shifts "${flags[@]}" --mode combined --zones "$tag.in"
    args+=(--sample "$tag" "mat-$tag/matrix.bin" "shift-$tag/shifts.bin")
done
for n in 128 204; do args+=(--sample "carbon-$n" "capture-$n/matrix.bin" -); done
taskset -c 0 python3 "$X/mixed.py" mixed.csv "${args[@]}"
```

The CPU samples use the older stored Newton matrices and burn shifts. Regenerating shifts on the current branch can change both their values and their order under OpenMP. The recorder was checked with cell 1900 of the 128 silicon checkpoint.

### Hybrid comparisons and untimed captures

Build each variant in an isolated copy. GPU_TRACE is required for per-zone duration comparisons. It reuses two output slots for timestamps. The host reevaluates the endpoint loss. The separate replay builds omit those timestamps and report the actual loss.

```bash
for variant in mixed capture; do
    python3 "$X/gpu_variant.py" "src-$variant" "$variant"
    for n in 128 204; do
        GPU_PLAN="desc$n" GPU_TRACE=1 bash "src-$variant/build.sh" "$variant-$n" "$subs"
    done
done
pairs=()
for n in 128 204; do
    opts=(--net "$n" --mode combined --same-network --mesh fixed --split 1e9)
    for build in "gpu$n" "mixed-$n"; do
        MESA_GPU_MODE=hybrid python3 "$a/bench.py" silicon "timed-$build" "$build" "${opts[@]}" \
            --model "si$n/final.mod" --steps 18 --duration 600
    done
    pairs+=(--pair mixed "$n" silicon "timed-gpu$n" "timed-mixed-$n")
    MESA_GPU_MODE=device python3 "$a/bench.py" silicon "silicon-$n" "capture-$n" "${opts[@]}" \
        --model "si$n/final.mod" --steps 18 --duration 600
    MESA_GPU_MODE=device python3 "$a/bench.py" hot "hot-$n" "capture-$n" "${opts[@]}" \
        --model "seed$n/final.mod" --steps 18 --duration 400
    for star in single binary; do
        mode=terminal
        mlt=Cox
        if [[ $star == binary ]]; then mode=fixed-surface; mlt=Henyey; fi
        m=end$n/$star-20-final.mod
        MESA_GPU_MODE=device python3 "$a/bench.py" hot "$star-$n" "capture-$n" "${opts[@]}" \
            --model "$m" --snapshot "$mode" --mlt "$mlt" --steps 1 --initial-dt "$(awk 'NR==1 {print $2}' "${m%.mod}.in")"
    done
done
python3 "$X/report.py" mixed_hybrid.csv "${pairs[@]}"
```

The recorded mixed comparison ran the 204 pair in the opposite order. Never use a capture build for timing. The next commands read the resulting `device.packets` files. If the host needs the header compatibility option in [the CUDA build](../gpu/build.sh), pass `--compat /path/to/objects.XXXX/compat` to the three Python commands that use `--build`.

```bash
sets=()
for n in 128 204; do sets+=(--dataset "desc$n" "silicon-$n" "hot-$n"); done
python3 "$X/local.py" local.csv "${sets[@]}" --build
python3 "$X/local.py" local.csv "${sets[@]}"
for n in 128 204; do
    dirs=("silicon-$n" "hot-$n" "single-$n" "binary-$n")
    python3 "$X/substeps.py" "desc$n" --build
    python3 "$X/substeps.py" "desc$n" "${dirs[@]}"
    samples=()
    for dir in "${dirs[@]}"; do
        samples+=(--sample "${dir%-*}" "$dir")
        python3 "$X/qse.py" "$dir" "desc$n"
    done
    python3 "$X/equilibrium.py" "equilibrium_$n.csv" "desc$n" "${samples[@]}"
    python3 "$X/reduced_burn.py" "reduced_burn_$n.csv" "desc$n" "${samples[@]}"
    python3 "$X/reduced_burn.py" "reduced_tight_$n.csv" "desc$n" "${samples[@]}" --tighten 10
    python3 "$X/refined.py" "desc$n" "refined_$n.csv" --build
    python3 "$X/refined.py" "desc$n" "refined_$n.csv" "${samples[@]}"
    python3 "$X/neural.py" "desc$n" "neural_$n.csv" "${samples[@]}"
    python3 "$X/scheduling.py" "desc$n" "scheduling_$n.csv" "${samples[@]}" --predict
    python3 "$X/scheduling.py" "desc$n" "scheduling_$n.csv" "${samples[@]}"
done
```
