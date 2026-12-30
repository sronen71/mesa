# Checking solver_benchmark.f90 against MESA

The supplied file (SHA-256
`74fb4b562fa7356717de2b68667819c0fd4634a57f81183bcab5b2330e86aefc`)
implements two cyclic reduction variants and two block Thomas variants.
These measurements use the [same machine and MESA revision](README.md).
The attached file stays outside this repository.

## Synthetic run

I used the file's gfortran flags, MESA's mtx_solve_routines.inc and SciPy LP64
OpenBLAS with the three Fortran symbol names mapped at link time. I ran
128 isotopes, five structure variables and 127 zones, one CPU thread.
The synthetic test takes the best of two calls and excludes input copies.
The 127-zone mixing test also completed with gfortran runtime checks enabled.

| Milliseconds per zone | All mixing | No mixing |
|---|---:|---:|
| Supplied cyclic driver with MESA kernels | 2.8877 | 0.3432 |
| Supplied cyclic driver with OpenBLAS | 0.5833 | 0.5797 |
| Dense block Thomas | 0.2570 | 0.2550 |
| Structured block Thomas | 0.2061 | 0.2048 |

The maximum absolute solution difference divided by the maximum absolute
reference component was at most 4.5e-15. The generated diagonal has an
added 20 and the inputs have a narrow scale range. The benchmark does not
check backward error or factorization status. Its cyclic driver eliminates odd
indices first. MESA eliminates even indices first and uses a fused paired
product for interior blocks. MESA also preserves the input blocks.
The structured method uses the diagonal chemical submatrix in the lower
coupling, but still solves all 133 upper-block columns. The synthetic mixing
speedup from that structure alone is about 1.25x relative to dense Thomas.

## Stellar inputs

I recorded the scaled lower, diagonal and upper blocks, right-hand side and
Newton correction immediately after the first successful BCYCLIC solve of
models 1459 and 1937 (first iteration of each). These are the first timed
steps at the two checkpoints in the [evolution experiment](README.md).
The full MESA BCYCLIC routines and the OpenBLAS prototype were replayed
on each input. I used the supplied Thomas routine with checks on LAPACK
status. Timings include copying the diagonal, upper block and right-hand
side for Thomas, since those are overwritten. Only one input per stage
was tested, using the median of three calls after one warm-up.

The inputs were 948 and 1,795 zones respectively. For both, **every**
interior interface had 128 nonzero diagonal chemical entries in both
directions, with no other entries in the chemical-to-chemical part of
either off-diagonal block. See [hydro_chem_eqns.f90](../../star/private/hydro_chem_eqns.f90#L175).
The test case sets a mixing floor of 0.01 cm²/s. MESA labels 610 and 916
zones respectively as minimum mixing. Counting only convective zones would
misrepresent the sparsity. Other inlists may give different patterns.

| Seconds per matrix, including workspace copies | Post-carbon | Hot split burning |
|---|---:|---:|
| MESA 1 thread | 2.454839 | 4.620529 |
| MESA 8 threads | 0.446413 | 0.818289 |
| OpenBLAS BCYCLIC 1 thread | 0.680135 | 1.307093 |
| OpenBLAS BCYCLIC 8 threads | 0.125523 | 0.243363 |
| Dense Thomas 1 thread | 0.272024 | 0.528426 |
| Structured Thomas 1 thread | 0.223997 | 0.438793 |

The table uses explicit copy loops for Thomas. Whole-array assignments
through Fortran pointers incurred substantial overhead here, giving 0.315
and 0.620 seconds respectively for structured Thomas. Both copies produced
identical output. Timings exclude disk I/O and startup. BCYCLIC timings
include its own internal copying, factorization and solve.

Relative infinity-norm differences from MESA were 5.89e-12 and 1.86e-12
for structured Thomas. Recomputing Ax minus b in extended precision gave
maximum absolute residuals of 2.03e-13 and 4.15e-11, versus 2.11e-13 and
4.57e-11 for MESA. Some individual equations had order-unity relative
residuals in both solvers. All such rows with relative error at least
0.99 had scales (|A||x|+|b|) below 4e-21. Trace abundances need an
absolute error criterion. No long-run equivalence has been established.

On one core, structured Thomas reduced elapsed time per matrix by factors
of 10.96 and 10.53 relative to MESA. Eight-thread OpenBLAS BCYCLIC
finished each solve about 1.8 times faster than serial Thomas. These
timings do not rank the methods by CPU-hours. Compare
[CPU-hours to the same physical endpoint](README.md#how-to-compare-solvers)
at matched spatial and temporal accuracy. The captured matrices hold the
mesh fixed to isolate the linear solve. In evolution runs, let the zone
count and timesteps vary and check that the methods recover the same
burning fronts and event times under [independent refinement](README.md#proposed-experiment-with-adaptive-meshes-and-timesteps).
Include remapping, iterations and retries in the cost. Run one star at a time
on the [same 20 cores](README.md#fixed-cpu-configuration) for each solver.
Try independent contiguous groups of zones with a reduced interface
solve. Check pivot failures, solve residuals and retries before adopting
any new elimination order.

For an unchanged workload with elapsed-time matrix fraction f and matrix
speedup R, the elapsed-time speedup is 1/(1-f+f/R). Taking R=9 and the earlier eight-thread
fractions, the estimates are 3.24x and 1.69x. These are hypothetical.
The measured one-thread factors cannot be used with eight-thread fractions.

## Interpreting the published numbers

* [Jermyn et al., section 10.2](https://arxiv.org/pdf/2208.03651#page=39)
  found similar step counts up to iron-core formation in a solar-metallicity
  30 solar mass model. From there the split calculation used about 200
  further steps while the coupled calculation failed after about 140,000.
  These are different endpoints. Splitting costs additional substeps and
  changes the treatment of nuclear derivatives.
* [Laplace et al. 2021](https://arxiv.org/pdf/2102.05036#page=4)
  report about 40,000 steps to core oxygen depletion and 200,000 more to
  collapse. [Laplace et al. 2024](https://arxiv.org/pdf/2409.02058#page=6)
  found about 5% lower final central entropy for their three 128-isotope
  comparisons. That measures sensitivity to the network choice. Solver accuracy needs independent tests.
* [Sengupta et al.](https://arxiv.org/pdf/2508.04497#page=4) describe
  hydrodynamics and time-dependent convection. Their paper alone does
  not establish the precise burning solver settings. For a splitting
  experiment, use our own checkpoint, identical networks and a common
  physical endpoint that includes several pulsations.
  Match spatial and temporal accuracy while allowing different mesh sizes
  and step counts. Compare CPU-hours, elapsed stellar time, energy conservation
  and pre-collapse profiles at that endpoint. Report failures and retries.
