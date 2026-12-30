# Coupled two-stage screen

These are **unaccepted trial steps** of the coupled stellar solver. No split burns or artificial inter-zone couplings enter this comparison. The two MESA drivers use fixed mass and grid, Cox convection, the total energy form, all isotopes, the usual equation scales and BCYCLIC. The probe forces a fresh evaluation at zero increment, keeps the step length fixed, and uses the time derivative terms in [the BDF experiment](../time/equations.diff). The original stellar matrix and its factors survive the second evaluation. Every trial runs in its own process and stops before evolution can commit it.

Write the residual as R(a,y) = F(y) − a [U(y) − U₀]/h, where algebraic equations have no storage term. The matrix A is the derivative of R(1/γ,y) at the initial state. Solve A k = −R(1/γ,y₀)/γ and evaluate at y₀ + k. Solve A d = b with the same factors and form y₀ + k + d.

| Variant | γ | Second right-hand side b |
|---|---:|---|
| standard | 1 − 1/√2 | −[R(2,y₀+k) + R(1/γ,y₀)] / (2γ) |
| stiff | 1 − 1/√2 | −R(1,y₀+k) |
| damped | 1 + 1/√2 | −R(1,y₀+k) |

For constant storage derivatives and autonomous linear dynamics all three give the L-stable second-order stability function [1 + (1 − 2γ)z]/(1 − γz)². The second and third variants apply a full frozen-Jacobian correction to the endpoint algebraic defect. These are exploratory extensions to the nonlinear MESA energy and work terms. Second-order convergence on the stellar equations has not been established.

Use MESA's current abundance floor and sum tolerance before each evaluation. Check the weighted density and luminosity residuals against the initial maximum-residual tolerance (10⁻⁹). The clipping column shows any difference between the raw abundance and the state used by MESA. Passing this screen still leaves the other constraints, global energy balance, local error and a multi-step convergence test. Rejecting an initial step here does not imply the usual Newton solver would reject it after further iterations.

## Reproduction

Set the build and cache environment as in [the benchmark guide](../REPRODUCE.md). From a fresh scratch directory with X set to the absolute path of this directory, run

```bash
bash "$X/build_ros.sh" ros
ROS_VARIANT=stiff python3 "$X/rosenbrock.py" hydrogen trial ros \
    --model "$H" --net 128 --same-network --mode stock --mesh fixed \
    --mlt Cox --split 0 --dt 1.25e10 --steps 1
```

Pass the same optional make overrides as the regular build after the output directory. Repeat with each formula. The H and C models are the 20 M☉ steady-convection restarts in [time.csv](../results/time.csv). Use 5×10¹⁰ and 5×10⁵ seconds respectively and successive halvings down to a quarter. The 25 M☉ silicon models are the fixed-network restarts for the hybrid benchmark. Test 600 seconds on both networks, then 150 and 37.5 seconds for the endpoint-correction formulas. These are trials at specified step lengths, including some larger than MESA would normally propose.

For H at 1.25×10¹⁰ seconds use the regular driver, the same options and 1, 2, 4 equal steps at that common final time. Collect with `python3 "$X/ros_check.py" results.csv trial... --controls coarse half quarter`. The last control at each matching time and starting model supplies the reference. Compare native cell values on the identical mesh. The timing of these incomplete trials has no standing as a speed measurement.
