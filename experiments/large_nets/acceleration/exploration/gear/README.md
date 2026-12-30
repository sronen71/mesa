# Gear BDF versus Bader–Deuflhard

[The direct trial](../results/gear.csv) used CVODE 7.1.1 in BDF mode. The MESA right-hand side clips trial abundances for reaction evaluation. At negative arguments its effective slope can then differ from the analytical Jacobian. With that extension, the 128-isotope silicon run finished only 222 of 501 burns at the nominal tolerance. Some of the completed burns had unacceptable negative abundances.

[The second trial](../results/gear_extended.csv) linearly continues the rate vector from the nonnegative boundary using the MESA Jacobian **only for negative internal states**. This keeps the physical right-hand side unchanged on the nonnegative domain. All 1,901 zones finished, with and without CVODE nonnegativity constraints. However, the unconstrained variant still left negative endpoints. The constrained version can change the sum of mass fractions. [A tenfold tighter integration tolerance](../results/gear_tight.csv) improved agreement and increased cost. None of the tested BDF variants qualifies for evolution. The nonlinear continuation belongs to the experimental adapter. The comparison does not establish a bug in either MESA or CVODE.

Both integrators use the same thermodynamic state, corrected rates, analytical derivatives, LP64 LAPACK, 500 accepted-step budget from the inlists, and calculation of endpoint heating and loss. CVODE uses weighted RMS error control, whereas the MESA burn checks componentwise errors. The same nominal tolerance does not imply matching accuracy. The reference uses Bader–Deuflhard at 10⁻⁷ with the molar scale fixed at 10⁻⁵. The comparison checks every abundance against the nominal error budget, mass, positivity, heating, neutrino loss and electron fraction. Timings include failed calls. Error summaries only use completed cells. The optimistic selection estimate grants free advance knowledge of successful, accurate, faster cells and applies their worker-time reduction to the calibrated burn fraction. It omits selection costs and parallel load imbalance.

## Reproduce

With the benchmark environment set, run `bash gear/build.sh OUT` from the exploration directory. Supply the usual make variable overrides after OUT. Set SUN_CFLAGS for the SUNDIALS 7 and MPI headers, SUN_LIBS for CVODE and the serial vector, dense matrix, dense linear solver and core libraries, and BLAS_LIBS for LP64 LAPACK and BLAS if needed. The build runs a linear callback check before linking the isolated stellar drivers. No production library is replaced.

Run the regular [one-zone driver](../../REPRODUCE.md) with the mature silicon and hot fixed-network models, each network size, `--mode schur --same-network --mesh fixed --split 1e9 --zones FILE`, and the OUT binaries. For each table use four rows in FILE, in the order below. Each row is `0 DT EPS 1d-5 MODE 1`. DT is the first proposed stellar duration in the corresponding results table. All cells above the split threshold participate.

| File | First | Second | Third | Fourth |
|---|---|---|---|---|
| gear | 95 at 1d-5 | 223 at 1d-5 | 95 at 1d-7 | 223 at 1d-6 |
| gear_extended | 95 at 1d-5 | 479 at 1d-5 | 95 at 1d-7 | 991 at 1d-5 |
| gear_tight | 95 at 1d-5 | 479 at 1d-6 | 95 at 1d-7 | 991 at 1d-6 |

Collect each set using `python3 gear/compare_burns.py TABLE.csv FOLDER...`. The mode bits select the benchmark options of mode 95, CVODE (128), linear continuation (256) and nonnegativity constraints (512).
