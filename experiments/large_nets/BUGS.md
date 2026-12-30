# Stock MESA bugs found during the large-network work

This log covers the source tested on `perf/nets`, based on [MESA 4b42b0c0](https://github.com/MESAHub/mesa/tree/4b42b0c0). The two following local commits through `891b4cd3` added benchmarks. “Fixed” means corrected locally on this branch. No upstream release status is implied. The last section distinguishes numerical choices and unresolved consequences from confirmed defects.

## What changed in the star

I compared the original split burner with the same solver and corrected reaction physics. Both runs started from the same restart with the same network and screening. Each entry is the largest difference over the matched profiles. ΔX is the largest absolute change of any mass fraction. Heating is the mass-weighted L1 difference divided by the original mass-weighted absolute heating.

| Initial mass | Isotopes | Elapsed stellar time | max abs ΔX | max abs ΔYₑ | Relative heating difference | max abs Δlog₁₀ T | max abs Δlog₁₀ ρ |
|---|---:|---:|---:|---:|---:|---:|---:|
| 20 M☉ | 128 | 400 s | 1.53e−5 | 3.04e−8 | 3.13e−5 | 1.07e−7 | 3.63e−7 |
| 25 M☉ | 128 | 600 s | 1.20e−7 | 7.78e−10 | 6.58e−7 | 4.38e−8 | 1.25e−7 |
| 25 M☉ | 204 | 600 s | 1.21e−7 | 3.15e−10 | 2.22e−7 | 1.91e−8 | 1.30e−7 |

No mixing classification changed in these comparisons. Large errors in individual reaction fluxes had small effects in these short windows. The tests do not bound cumulative errors through collapse, effects on rare yields, or effects in other burning regimes. Timings of the optimized solver use a separate comparison so that changing the physics cannot count as a speedup.

### A large effect near collapse

At higher temperatures the conclusion changes. I restarted modern MESA from the last 128-species **single 19.98 M☉** profile in the [Laplace et al. archive](https://zenodo.org/records/5556959). Over one further 3.60638 μs step on the same mesh, stock and the ordinary solver with the corrections differed by up to **0.0185 in X(⁵⁸Fe)**, 1.83e−9 in Yₑ and 0.00430 in log₁₀ T. The mass-weighted absolute difference in local heating was 13.3% of the corresponding absolute stock heating. That statistic measures the spatial change in sources. It cannot be read as a 13.3% change in the net luminosity.

The [two-zone rate isolation test](acceleration/results/near_collapse_rates.csv) starts each burn afresh from the saved profile. At zone 3665, T₉ = 7.658 and ρ = 1.651e9 g cm⁻³, X(⁵⁸Fe) began at 0.217492. Using the original integrator with a separate rate cache for each variant gave the following outcomes.

| Change relative to stock | Final X(⁵⁸Fe) |
|---|---:|
| None | 0.197298 |
| Only the ¹⁸O(p,α) reverse temperature power | 0.212287 |
| All five temperature powers | 0.215791 |
| All reaction corrections | 0.215812 |

The oxygen rate alone also changed X(⁵⁸Fe) by 0.01446 at zone 3647. These effects are nonlinear. Adding the individual shifts would give an incorrect estimate. The CSV includes a repeat with both burn tolerances tightened from 1e−5 to 1e−7. This isolates a substantial local sensitivity in the tested network. The profile is already at the infall stopping criterion and lacks the original solver history. The extra step neither measures the error in a published sequence nor validates the physical accuracy of a 128-species network at these temperatures.

### Effect on Newton convergence

The [three-step replay](acceleration/results/collapse_attempts.csv) isolates the reverse ¹⁸O(p,α) temperature power in ordinary MESA. Changing that single exponent was sufficient for both the 128 and 204 networks to retry the third step. In the 204 case the maximum scaled residual in equation 4 at zone 3655 reached 3.19939 × 10⁹ on iteration three. The best prior value was 0.00242219. MESA's factor of 10¹² set the cutoff at 2.42219 × 10⁹. Corrected rates changed the state at the convection boundary enough to expose a poor Newton prediction.

The same timestep converged when the trial luminosity accounted for the change between convective and radiative transport. The rejection threshold was unchanged. The solver's rejection test worked as specified. The [progress report](PROGRESS.md) treats this as a convergence issue and separates it from the rate defect.

## Confirmed reaction defects

### 1. A real three-body reaction lost the alpha abundance — fixed

[Stock get1_derivs](https://github.com/MESAHub/mesa/blob/4b42b0c0/net/private/net_derivs.f90#L1299-L1340) treated the third distinct incoming nucleus as a spectator. This works for some effective reactions. For `r_neut_h1_he4_to_li6`, n + p + ⁴He → ⁶Li + γ, the forward flux must be k Yₙ Yₚ Yα, where k already includes ρ². Stock used k Yₙ Yₚ and returned zero for its derivative with respect to Yα. [The correction](../../net/private/net_derivs.f90) includes all three abundance derivatives for true three-body captures and retains effective two-body conventions such as `r34_pp2` and `rc12_to_n14`.

In zone 2017 of the 25 M☉, 204-isotope silicon case, T₉ = 3.39077, ρ = 6.21653e7 g cm⁻³ and Yα = 3.19637e−8. Stock and the independent [pynucastro](https://pynucastro.github.io/pynucastro/data_sources.html) 3.2.0 REACLIB evaluation agreed on k to 4.5e−13 relative. The original flux was 2.69512e−14 versus 8.61458e−22 mol g⁻¹ s⁻¹, a **31.3 million-fold overestimate**. Correcting only this term changed X by at most 5.60e−9 and Yₑ by 4.15e−11 in 600 stellar seconds. The relative heating difference was 4.35e−9.

### 2. Two identical alpha particles were counted twice — fixed

[Stock r_he4_ap_li7](https://github.com/MESAHub/mesa/blob/4b42b0c0/data/rates_data/reactions.list#L358) represented ⁴He + ⁴He → ⁷Li + p as two distinct entries. Its path used k Yα² in all 16,524 positive samples examined. [The reaction list](../../data/rates_data/reactions.list) now specifies two copies of one species, giving k Yα²/2 and its matching derivative. The reciprocity factor in [NACRE equation 40](https://faculty.cst.temple.edu/~tuf43817/PHYS4000Astro/ReactionRateCompilation.pdf#page=16) converts rate coefficients. Pair counting still applies to the flux. The independent pynucastro reaction `He4_He4_to_p_Li7_reaclib` also has prefactor 0.5. Its rate fit differs.

Together with item 3 the original flux was too high by 2 T₉^(3/2), about 12.49 at 3.391 GK. Correcting just those two lithium-7 terms changed X by at most 4.03e−7 in the 20 M☉ case and 1.43e−9 in the 25 M☉, 204-isotope case.

### 3. Five NACRE reverse rates used the wrong temperature power — fixed

[Stock rnacre_rev](https://github.com/MESAHub/mesa/blob/4b42b0c0/rates/private/ratelib.f90) always used T₉^(3/2). [The helper and its callers](../../rates/private/ratelib.f90) now use 3(Nᵢₙ − Nₒᵤₜ)/2 as the exponent, counting nuclei in the forward reaction and excluding photons. The [rate cache version](../../rates/private/rates_support.f90) went from 4 to 5 to invalidate old tables.

| Forward reaction | Required reverse exponent | Printed page in [Angulo et al. (1999)](https://faculty.cst.temple.edu/~tuf43817/PHYS4000Astro/ReactionRateCompilation.pdf) |
|---|---:|---:|
| ³He + ³He → ⁴He + 2p | −3/2 | 147 |
| 3α → ¹²C + γ | +3 | 148 |
| ⁷Li + p → 2α | 0 | 149 |
| ¹⁸O + p → ¹⁵N + α | 0 | 158 |
| ¹⁹F + p → ¹⁶O + α | 0 | 160 |

At 3.391 GK the original/temperature-corrected reverse coefficient ratios were 38.98476 for ³He + ³He and 6.24378 for the three exchange reactions. The default triple-alpha implementation bypassed this NACRE helper, giving 1. Forward rates were unchanged. These ratios isolate the temperature term before correcting density or pair counting. Ordinary radiative captures retain +3/2. This is separate from the historical [REACLIB mass-factor issue](https://github.com/MESAHub/mesa/issues/974).

### 4. The reverse of ³He + ³He missed a power of density — fixed

[Stock r_h1_h1_he4_to_he3_he3](https://github.com/MESAHub/mesa/blob/4b42b0c0/data/rates_data/reactions.list#L157) specified two incoming particles despite p + p + ⁴He → 2 ³He. Changing the count to three in [reactions.list](../../data/rates_data/reactions.list) gives flux proportional to ρ² Yₚ² Yα/2. This is independent of the temperature exponent in item 3.

At 3 GK, doubling ρ from 10⁶ to 2 × 10⁶ g cm⁻³ doubled the raw coefficient in stock. With both corrections it rose from 6.93287e−14 to 2.77315e−13, a factor of four. The logarithmic density derivative is 2. The pynucastro reaction `He4_p_p_to_He3_He3_reaclib` gives the same scaling and pair factor. In 1,448 matched zones the coefficient ratio relative to the temperature-only fix agreed with ρ in cgs to within 4e−15 relative. The largest additional single-burn change in X was 3.44e−9. Screening conventions were held fixed.

## Other stock defects

### 5. Disabling screening could zero hot rates — fixed

[Screening setup](../../rates/private/screen.f90) returned before setting the temperature used by [screen_pair](../../rates/public/rates_lib.f90) for its cutoff. Some early returns also left the output status undefined. In a 3 GK, 10⁶ g cm⁻³ test, a raw n + p + α coefficient of 1000.50846 became zero with screening disabled. Two other active rates also vanished. Setup now defines the state before returning. Above the cutoff the unscreened factor is one, and successful early exits set the status. The stellar benchmarks use Chugunov screening.

### 6. Nuclear energy accumulator had undefined input — fixed

[net_derivs](../../net/private/net_derivs.f90) and [net_derivs_support](../../net/private/net_derivs_support.f90) passed the running `eps_nuc_MeV` total to internal routines as Fortran `intent(out)`, then added to its prior value. That value is undefined on entry. The driver initializes the sum and the accumulating routines now use `intent(inout)`. No isolated numerical error has been established for the tested compiler.

### 7. Split-burn energy accounting overwrote the timer — corrected in comparisons

[struct_burn_mix](../../star/private/struct_burn_mix.f90) reused the timer’s starting total to accumulate the internal-energy change during a split burn. Separate storage now preserves the outer measurement. Reference and candidate receive the same timing instrumentation. This affects diagnostics. Independent wall times remain the speed metric.

## Network changes and split burning

### 8. A network change could transfer free protons into a heavy isotope — fixed

The [stock transfer](https://github.com/MESAHub/mesa/blob/4b42b0c0/star/private/adjust_xyz.f90#L546) could assign residual mass to the last listed isotope. At model 1935, switching 22 → 128 with central X(prot) = 1.153e−5 deposited protons in ⁶⁴Zn. Central Yₑ changed by −6.12e−6 and mass excess by −9.26e13 erg g⁻¹ **at zero elapsed time**. See the [original transfer measurements](acceleration/results/transfer.csv).

[Network transfer](../../star/private/network_transfer.f90) copies shared species, merges `prot` into `h1` if needed and omits artificial seeds. Expanding a general network retains missing nuclei. In these models the missing chromium isotope was ⁶⁰Cr. The 128-species destination also needs ⁵⁸Cr and ⁵⁹Cr to connect it to the neutron-capture chain. It becomes a 131-species network. The 204-species destination becomes 206. The effective network is saved with the model.

The published 19.98 M☉ oxygen profile uses a different initial network with ⁵⁶Cr. Its 21 → 128 transfer needs no additional chromium. All [seven transfer tests](acceleration/results/lossless.csv) preserved each physical species exactly after combining the two proton labels. The largest inferred charge change was 5.77e−27.

If species must be removed, a [nonnegative projection](../../star/private/composition_projection.f90) minimizes squared additions at fixed missing mass, charge and binding energy. It tries new species first and never subtracts from shared abundances. An infeasible zone rejects the transfer before the live abundances change. This preserves three bulk quantities, without guaranteeing identical kinetics in a smaller network.

### 9. Neutrino loss evaluated at an intermediate state — fixed

The [fixed-temperature](../../net/private/net_burn.f90) and [evolving-temperature](../../net/private/net_burn_const_density.f90) burners used the last midpoint evaluation when subtracting neutrino losses from heating. They now evaluate rates at the accepted extrapolated composition and its temperature. This restores endpoint consistency. A time-integrated neutrino loss would require a separate quadrature and accuracy study.

### 10. In-place clipping of intermediate abundances — numerical defect corrected

Changing the signed state inside the modified midpoint recurrence can introduce mass. [The integrator](../../net/private/net_burn_support.f90) now evaluates the rates on an admissible copy and uses the frozen Jacobian to extend the derivatives to the signed state. For closed burns it checks the mass change relative to the initial composition and negative mass before accepting a step.

In [earlier combined tests](acceleration/results/burns.csv) the maximum mass-fraction sum error fell from 6.67e−6 to 1.71e−10 for 128 species and from 1.10e−5 to 2.95e−10 for 204. Those comparisons changed several algorithms together. They cannot identify the effect of clipping alone.

### 11. Accepted steps after a reduction went uncounted — fixed

The stock integrator separated steps accepted on the first try from those accepted after reducing the step. [The stellar driver](../../star/private/struct_burn_mix.f90) used only the first counter to measure burn work. [The integrator](../../net/private/net_burn_support.f90) now counts every accepted step once, counts every rejected trial including repeated reductions, and reports their sum as total completed trials. This can affect stellar timestep limits even when the final composition is unchanged.

### 12. The evolving-temperature burn passed oversized arrays — fixed

The optional [constant-density burn](../../net/private/net_burn_const_density.f90) advances one more variable than the number of nuclides. With bounds checking enabled, the initial network evaluation failed on a 128-isotope collapse model with a 129 versus 128 shape mismatch in `d_eps_nuc_dx`. It now passes exactly the species slice and the associated square composition block. The default split burn holds temperature fixed and does not use this path.

### 13. The evolving-temperature Jacobian used inconsistent variables — fixed

The old solver set the temperature derivative of every abundance equation to zero. It also used derivatives of heating with respect to mass fractions in an equation for molar abundances. The [thermal Jacobian](../../net/private/net_burn_support.f90) now uses the chain rule for \(Y_i=X_i/A_i\) and \(\theta=\ln T\). It multiplies each temperature column entry by \(T/A_i\) and each abundance derivative of heating by \(A_i/(C_V T)\). The EOS callback supplies the temperature derivative of heat capacity. Its composition dependence is still frozen within this linearization. [Finite-difference tests](acceleration/test_burn.f90) check both directions. These fixes alone did not make the optional solver reliable in very stiff collapse cells. It remains disabled by default.

### 14. The mixing-length temperature gradient lost significant digits — numerical defect corrected

In [the stock calculation](https://github.com/MESAHub/mesa/blob/4b42b0c0/turb/private/mlt.f90), the convective fraction \(\zeta\) can approach one so closely that subtracting it from one loses significant digits. The product with the radiative gradient then amplifies the error. For one evaluation of the archived single 19.98 M☉ core, \(T=7.4523\) GK, \(\rho=1.7299\times10^9\) g cm⁻³ and \(\nabla_{\rm rad}=4.32529\times10^{13}\). Stock arithmetic gave **8.895808** for the gradient. A 75-digit independent solve gave **8.378181**. The 6.18% error describes one evaluation within the nonlinear solve. It is not a 6% error in the stellar temperature.

The [implementation](../../turb/private/mlt.f90) uses the same Cox and Giuli cubic, \(g+g^2+a_0g^3=A^2(\nabla_{\rm rad}-\nabla_L)\), to compute the small fraction directly.

\[
1-\zeta=\frac{1+g}{1+g+a_0g^2}.
\]

The former closed-form root also loses precision as convection becomes weak. The new solver brackets the positive root from above and iterates on the monotone cubic. Its derivative follows by implicit differentiation. The [regression tests](../../turb/test/src/test_turb.f90) check the high-efficiency gradient and derivative, the small positive root and the radiative branch. The arithmetic rewrite reduced Newton iterations on both terminal profiles. It did not remove the single-star retry. No timestep safeguard was loosened.

### 15. Mixing-length outputs could remain undefined — fixed

The stock routine declared `ierr` and `mixing_type` as output arguments but did not set the former on success or the latter for radiative flow. A caller's previous initialization is not guaranteed to survive an `intent(out)` call. The routine now explicitly initializes both. No specific stellar discrepancy has been attributed to this defect.

### 16. Evolving-temperature burns omitted nuclear heating from paired reactions — fixed

The optional [constant-density burner](https://github.com/MESAHub/mesa/blob/4b42b0c0/net/private/net_burn_const_density.f90#L421-L461) used the abundance-only evaluation for its temperature equation. Several [paired reaction paths](https://github.com/MESAHub/mesa/blob/4b42b0c0/net/private/net_derivs.f90#L286) returned after updating the abundances and before accumulating the heat. The Jacobian and the right-hand side then used different thermal sources. The [fix](../../net/private/net_burn_const_density.f90) requests nuclear heating even at intermediate substeps. This defect does not apply to the default fixed-temperature split step, which obtains net heating from abundance changes and neutrino losses.

The [regression](../../net/test/src/test_net_support.f90) enables only ¹²C(α,γ)¹⁶O, with constant heat capacity. The oxygen yield independently predicts the thermal energy gain. In builds differing only in the evaluation request, the old calculation produced 4.2761×10¹⁵ erg/g in oxygen yield but just 2.74×10³ erg/g in the temperature change. After correction both gave 4.36434×10¹⁵ erg/g, differing by 2.85×10⁻¹² in relative terms. The yield itself changes because the reaction rate responds to the temperature.

In a 128-species zone at 4.197 GK the initial heating rate changed from −3.6865×10¹² to −1.6275×10²² erg/g/s. This is an instantaneous transient. The integrated effect in an evolving star requires a separate comparison.

The short tests above do not establish how much any of these issues affected published stellar sequences.

## Regression checks

[Prescribed-temperature helium burn](acceleration/results/helium_convergence.csv) compares the original and corrected integrators on the same small-network test. At the default tolerance, the final ¹²C fraction differs from the tightened result by 1.01 × 10⁻⁷ for stock and 3.89 × 10⁻⁹ after the change. At a tolerance of 10⁻¹³ the two calculations agree to 2.87 × 10⁻¹¹. The separate constant-pressure test agrees with its original expected output using reference BLAS and LAPACK. Both stock and modified OpenBLAS runs differ by up to 1.29 × 10⁻¹⁴ in that test.

The [rate tests](../../rates/test/src/test_rates.f90) exercise the NACRE exponents, including an unchanged capture. The [network tests](../../net/test/src/mod_test_net.f90) and [test support](../../net/test/src/test_net_support.f90) exercise fluxes, abundance derivatives, density scaling and a control for effective reactions. For timing comparisons use the [benchmark instructions](acceleration/REPRODUCE.md). The [upstream known-bug list](../../docs/source/known_bugs.rst) covers other historical issues.
