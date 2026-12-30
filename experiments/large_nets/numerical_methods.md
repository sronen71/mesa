# Which parts of MESA should we accelerate?

Start with **fully coupled burning, mixing and structure** for the first
20 solar mass single star. Profile the Newton solve and record which
conditions limit the stellar timestep. A faster standalone network integrator
helps only when the calculation actually calls it.

## Evidence from the papers

| Study and MESA version | Published physics | First comparison |
| --- | --- | --- |
| [Laplace et al. 2021, §2](https://arxiv.org/pdf/2102.05036#page=3), r10398 | Solar-metallicity single stars and donors stripped by stable case B transfer. The coupled calculation uses approx21 through core oxygen depletion, then 128 species. | Resolve silicon consumption and moving shells in each history. For a later collapse comparison use the paper's 1,000 km/s infall criterion in the iron-rich core. |
| [Laplace et al. 2024, §2](https://arxiv.org/pdf/2409.02058#page=3), r10398 | The main 17–50 solar mass grid uses approx21_cr60_plus_co56.net and typically 5,000–6,000 zones. Three additional stars use 128 species. | Preserve carbon and oxygen shell evolution and the compactness trend near 21–23 solar masses. The main criterion is 900 km/s. Two large-network calculations stopped early. Keep those endpoints distinct. |
| [Sengupta et al. 2025, §4](https://arxiv.org/pdf/2508.04497#page=4), r24.08.1 | Hydrostatic through helium burning, then hydrodynamic to oxygen exhaustion, with time-dependent convection and winds. The network changes from 22 to 128 species after carbon depletion. | Resolve several pulses over a common stellar duration. Track period, amplitude, shock arrival and ejected mass. Extending to collapse is a later goal. |

The papers establish the scientific targets. The linear solvers below are
inferences from the respective MESA distributions. Exact run-time overrides
are unknown. In particular, the Sengupta paper alone does not establish a
split-burning threshold.

* In the [r10398 software release](https://zenodo.org/records/2630891),
  `star/defaults/controls.defaults` sets `small_mtx_decsol = 'bcyclic_dble'`
  and `hydro_decsol_switch = 99999999`. The default path in
  `star/private/solve_hydro.f90` and `star_newton.f90` therefore points to
  damped Newton iterations with double-precision block cyclic reduction
  even for 128 isotopes. The presence of a KLU option does not imply its use.
* The [r24.08.1 stellar solver](https://github.com/MESAHub/mesa/blob/24.08.1/star/private/star_solver.f90#L1060-L1074)
  calls BCYCLIC. The stellar matrix solver and the choice to integrate
  nuclear reactions separately are independent decisions.

## Version controls

Generate all histories locally as specified in the [plan](README.md#starting-models-for-all-three-studies).
Pin the baseline to MESA `4b42b0c0` and document any changes on top.
Compare algorithms within that revision. Record the energy equation,
screening, rates, weak reactions, mixing and network history explicitly.
For example, r10398 defaults to the gravitational-heating formulation and
the [current defaults](../../star/defaults/controls.defaults#L7970) select
`dedt`. A new track can differ physically from an old publication.

[MESA's known issues](../../docs/source/known_bugs.rst#L225) identify a
reverse-rate mass exponent error in r24.08.1 and r25.12.1. It matters most
above 2 GK for reactions such as two-to-two exchanges and three-to-one
reactions. The [fix](https://github.com/MESAHub/mesa/pull/975) is present
[here](../../rates/private/reaclib_support.f90#L217). The impact on
Sengupta's observables is unknown. The r10398 software already uses
`tmp*sqrt(tmp)` for this factor. Its phase-space factor and temperature
exponent also use the reactant minus product count in
`rates/private/reaclib_support.f90` and `reaclib_eval.f90`. Do not infer
exposure to the separate [phase-space issue](https://github.com/MESAHub/mesa/issues/575)
from release age alone. These checks address specific expressions, not the
accuracy of entire historical tracks.

## Algorithms in this checkout

* **Space and time.** [MESA's finite-volume formulation](https://arxiv.org/abs/1009.1622)
  uses Lagrangian mass zones. The [mesh planner](../../star/private/mesh_plan.f90)
  splits and merges zones. [Timestep control](../../star/private/timestep.f90#L2297)
  uses a mean change indicator for selected structure variables, an optional
  H211b filter, physical limits and retries. A mean change can hide a large
  error in a thin shell. It does not directly measure local truncation error.
* **Coupled evolution.** The [abundance equations](../../star/private/hydro_chem_eqns.f90#L111)
  balance a backward difference in composition against nuclear sources and
  diffusive mixing. The [stellar solver](../../star/private/star_solver.f90#L1043)
  factors a block-tridiagonal Jacobian for Newton corrections. Each zone
  couples many species locally. Neighboring chemical blocks can be diagonal
  for ordinary diffusion. [OpenMP block cyclic reduction](../../star/private/star_bcyclic.f90#L274)
  uses dense block operations. A [banded LAPACK alternative](../../star/defaults/controls_dev.defaults#L30)
  is available for comparison.
* **Optional split burning.** [Hot zones](../../star/private/struct_burn_mix.f90#L891)
  undergo independent burns before the stellar solve. The [network integrator](../../net/private/net_burn_support.f90#L188)
  uses adaptive semi-implicit midpoint extrapolation with dense Jacobians.
  Mixing still enters the stellar solve. Splitting changes nuclear feedback
  during a step. [Jermyn et al. §10.2](https://arxiv.org/pdf/2208.03651#page=39)
  show a late-stage convergence benefit in one star. The coupled run failed,
  so its step count cannot establish a speedup to collapse.

## Experiments in order of priority

1. **Identify the cost per physical interval.** On the same 20 cores,
   count CPU-hours spent in assembly, factorization, solves, network work,
   remapping and retries without double counting nested calls. Record the
   active timestep limit. Use tuned BLAS with the same equations as a control.
2. **If factorizations dominate**, try modified Newton iterations that reuse
   a factorization within a single timestep. Recompute the full residual
   every iteration. Refresh on slow convergence or a failed correction and
   invalidate on remeshing. [SUNDIALS IDA](https://sundials.readthedocs.io/en/latest/ida/Mathematics_link.html)
   describes related reuse strategies. Separately, partition contiguous
   zones among workers, eliminate interiors in parallel and solve the
   reduced interface system as in [SPIKE](https://arxiv.org/abs/2504.11167).
   Keep full interface blocks initially. Check fill, pivots and scaled
   residuals and retain BCYCLIC as fallback.
3. **If spatial or temporal resolution dominates**, predict front motion
   and refine ahead of steep gradients. Check remapped isotope masses.
   Compare one step with two half steps on selected windows to calibrate
   temporal error separately. Try variable-step BDF2 in smooth phases
   only after establishing a conservative history transfer. Restart at
   first order after ignition or disruptive mesh changes.
4. **If separate burns dominate**, compare the existing integrator with
   Gear's backward differentiation method. [Longland et al.](https://arxiv.org/abs/1401.5762)
   found trajectory-dependent gains in network integrations. Check the
   coupled reference for errors in heating, neutrino losses, electron
   fraction and pulse timing before drawing conclusions about stellar evolution.

Accept a change only if it saves CPU-hours at the same physical endpoint
and passes the [independent mesh and time refinements](README.md#how-to-compare-solvers).
Report the simulated stellar duration and any failures. The proposed
experiments have no measured speedup on these three scenarios yet.
