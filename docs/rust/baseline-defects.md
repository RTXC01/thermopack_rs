# Baseline discrepancies

Exact baseline: d68c794. These are observed differences, not hypothetical
limitations. Compatibility and mathematical consistency are tested separately.

## Alpha initialization and constructor overrides

The alpha initializer reads TWU records for both TWU and MC requests. Several
explicit correlation names leave their fitted coefficient zero. Non-water UMR
and explicitly set GERG/UMR terminate on evaluation because the source lacks
those evaluator branches. Native alpha selection preserves the effective
method/parameters and returns explicit errors for unimplemented evaluation.

Separately, the public cubic constructor overrides alpha to TWU and enables
translation for tcPR references. QuantumCubic also changes beta and critical
data. Full tcPR construction is now qualified separately from the isolated
alpha kernel; QuantumCubic construction/properties are qualified separately
while its cryogenic flash grid remains pending. See [beta.md](beta.md), [alpha.md](alpha.md) and
[volume-translation.md](volume-translation.md) for scope and source probes.

The Python `init_peneloux_volume_translation(reference)` wrapper drops its
reference argument before calling Fortran, selecting DEFAULT parameters.
The public cubic constructor does pass its reference. Native APIs preserve
both behaviors through distinct entry points, with explicit documentation.

## Cryogenic TP returns are not always stable equilibrium states

The exact fork returns a PR H2/NE split at 3 K, 1 kPa, z=0.6/0.4 with
`Gsplit/(RT)=-22.8596711116`, while the homogeneous liquid feed has
`Gfeed/(RT)=-26.0314067678`. Chemical-potential residuals are zero, but the
split has higher Gibbs energy by 3.1717356562 RT. For z=0/0.5/0.5 in HE/H2/NE,
the corresponding increase is 0.5135988542 RT. The SS path in
`tp_solver::twoPhaseTPflash` can return immediately on convergence before its
later Gibbs comparison is reached.

At 80 K, 0.1 MPa, z=0.5/0.3/0.2 in C1/CO2/N2 under QuantumCubic construction,
the source also returns TwoPhase with a vapor fraction below 1e-12 and a
vanishing-phase composition that does not close chemical potentials. The PR
case has a maximum dimensionless residual of 14.5247. SRK/RK exhibit the same
kind of return. This is a raw phase-output convention/defect, not a valid VLE
state merely because total H/S or material balance closes.

All five observations are independently recalculated by
`tools/rust_port/audit_quantum_flash.py` and stored with the exact source
fingerprints in [quantum_flash_audit.json](../../tests/fixtures/quantum_flash_audit.json).
The raw cases remain in the reference data and native failure counts.
Complete source-convention compatibility for these returns remains pending;
the validated QuantumCubic property kernel does not qualify its entire flash
surface. Nonmonotonic cryogenic H/S curves also admit multiple closing
temperatures, so equality to the state used to generate H/S is insufficient
to establish equality to the source solver's returned branch.

## Compiled fluid constants differ from JSON

`src/compdatadb.f90` rounds molecular masses when it is generated. For example,
R1234yf is 114.0416 g/mol in the compiled fork and 114.041593 in JSON. This
affects its mass-based ideal caloric correlation and exceeds the chosen parity
tolerances. DME and four hydrogen isomers also have rounded compiled masses.
The Rust generator reads numerical fluid constants and default Cp records from
the compiled database, retaining JSON names/aliases. It records hashes of both
sources. The selected default Cp record still follows last-default-wins order.

The public cubic constructor passes a length-100 reference to the Cp database's
length-40 labels. Its case-sensitive `INDEX(label, reference)` cannot match,
so `getCpDBindex` always uses the last `Default` record. Empty/slash references
are qualified for CO2/NC16, which also have unlabelled alternate Cp records;
the constructor cannot select those records. Native construction preserves
this default fallback rather than interpreting the reference as Cp selection.

## Hydrogen ideal H/S and Cp use different scaling

For correlation 10, `src/idealh2.f90` multiplies its H and S primitives by 1000
but not Cp. Consequently numerical dH/dT is 1000 times the reported ideal Cp.
The routine uses its own fitting gas constant, 8.3144772 J/(mol K). N-H2 and
E-H2 select this correlation by default; P-H2 and O-H2 select correlation 12.
The source also omits its last two oscillator terms at T <= 30 K.

`Component::ideal` preserves source H, S and Cp, including reference states.
Its `enthalpy_dt` field explicitly reports the derivative of those H values.
Native `heat_capacities` and caloric solves use that derivative;
`baseline_enthalpy_derivative_tp` preserves the source Cp convention. This
maintains the distinction between reference parity and value consistency.
The default ideal-property grid qualifies 2592 cases for 108 fluids. BUTANAL's
default correlation is 100, which terminates the reference and returns an
explicit unsupported-correlation error in Rust; all 24 attempts are recorded.

## Ideal reference getters and setter order

`set_ideal_cp_correlation` changes coefficients without recalculating the H/S
integration constants. The reference-energy setters do recalculate them,
except when both declared references are zero or a sentinel exceeds 1e15.
Therefore setter order affects returned values. The native owned `IdealGas`
preserves these rules and caches the integration constants. The API rejects
oversized arrays rather than applying the Python wrapper's silent truncation.

`get_standard_entropy` subtracts `R*ln(1.01325)` when the declared reference
pressure is 1ATM. Converting actual entropy to 1bar would add this term.
`IdealGas::standard_entropy` preserves the source getter; use
`properties(298.15, 1e5).entropy` for the actual value at 1bar. All correlations
and six setter sequences are qualified in 720 source comparisons, including
nonzero raw API44 enthalpy constants and the DIPPR entropy integration constant.

## Duplicate interaction defaults

For PR CO2/H2O, both JSON and compiled `src/mixdatadb.f90` contain duplicate
default kij entries, 0.074 and -0.065. `exact_substring_match` deliberately
skips DEFAULT, so `get_binary_db_idx` selects the **last** default, -0.065.
Selecting the first matching JSON record instead gives 0.074.
Rust interaction constants therefore come from the compiled Fortran database,
in its selection order, with last-default-wins lookup. Updating JSON without regenerating Fortran changes
what a source-based port would otherwise select. Neither source is modified.

## van der Waals enthalpy temperature derivative

`src/cubic.f90`, `cbCalcDerivatives_svol`, vdW branch assigns
`fftt = -2*DD/n1**2`; differentiating its own `fft = DD/(T*n1)` instead gives
`-2*DD/(T**2*n1)`, since attraction is temperature independent.

At methane, T=200 K and P=1 MPa, the fork's `enthalpy(..., dhdt=True)`
returns approximately 37754.1077 J/(mol K). Differentiating the enthalpy
values at fixed pressure gives approximately 35.0868 J/(mol K).

`PreparedState::baseline_enthalpy_derivative_tp` preserves the fork's result.
`PreparedState::heat_capacities` returns physical Cp/Cv and is tested against
enthalpy/internal-energy finite differences. The compatibility correction is
`2*a*T/(1000*v**2) - 2*a/(T*v)` in SI molar units. The factor 1000 comes from
the source's conversion of cubic volume to L/mol. Native sound speed uses
physical heat capacities. Additional upstream derivative interfaces involving
the erroneous F_TT remain pending in the coverage ledger.

## TP flash reference aborts and phase ordering

At T=200 K, P=1 MPa, z(CO2,H2O)=(0.9,0.1), PR, SRK and SRK with RK
alpha terminate the calling process: the modified Newton solution has higher
Gibbs energy than the feed. The complete outputs are in
`tests/fixtures/tp_flash.metadata.json`. These calls are attempted and recorded,
but cannot provide numerical expected values. Rust returns a result or an
explicit error without terminating its caller.

At SRK, T=300 K, P=5 MPa and the same composition, the baseline reports
betaV approximately 0.0990607025 and x(CO2) approximately 0.998871541;
Rust reports betaV approximately 0.900939298 and x(CO2) approximately
0.000781095. Swapping phases gives the same fractions and compositions.
Both phase compositions have a unique volume root, so root selection cannot
enforce the labels. Qualification records this permutation explicitly.
Exact raw phase-order compatibility is still pending.

## PH/PS failures and non-closing successful returns

The 912-case caloric grid records 14 reference process terminations, 106
wrapper calculation failures and 95 results that return successfully but do
not close the specified H or S. Of the latter, 82 are vdW and 13 are PR/SRK/RK.
All failed requests, source output where available, and non-closing residuals
are retained in `tests/fixtures/caloric_flash.metadata.json`.

The vdW derivative defect above also affects caloric solvers; it is not the
explanation for every failure in this grid. The oracle computes the requested
property independently at the returned state and requires residuals below
1e-8 in H/(RT) or S/R before accepting a numerical result. It recognizes only
the wrapper's known calculation exceptions/warning; unexpected Python errors
fail validation. PS's permitted status -1 is also subject to closure checks.

The 697 closing results qualify raw output parity for those cases only.
Native caloric solvers use physical Cp and require closure. Reproducing the
fork's non-closing outputs remains an explicit compatibility gap, rather
than silently treating them as a correct physical solution.

## MBWR integrated-term cancellation

The original MBWR Helmholtz expansion subtracts large density-independent
polynomial/exponential terms. At extreme dilute extrapolations from 0.5 to
10 K, rounding in that subtraction differs from a stable analytic integral
in 318 of the 6760 qualified kernel states. The stable path independently
satisfies derivative and pressure identities there. The differences and both
sets of values are retained in the MBWR comparison report.

Native `baseline_residual_density`, `baseline_residual_helmholtz` and
`baseline_pressure_tv` preserve the original integrated coefficients and
summation order. All 6760 source-order states match without loosening the
stable-path tolerances. See [MBWR formulation and qualification](mbwr.md) for
the exact coefficient checks, zero-density extension and remaining interfaces.

## MBWR entropy pressure-response signs

`MBWR_Sres` computes `P_V=-R*(T*F_VV-n*T/V^2)` and
`P_n=-R*(T*F_Vn+T/V)`. These differ from the physical pressure derivatives
used in `MBWR_Hres`, `MBWR_zfac` and `MBWR_lnphi`. In the ideal-coefficient
limit, its residual entropy value is zero but its T/P responses become
`-2*n*R/T` and `2*V/T`, instead of zero.

`Mbwr::baseline_residual_tp` preserves those source expressions.
`residual_tp` uses physical pressure response and verifies S_T=H_T/T against
independent finite differences. See [MBWR state functions](mbwr-properties.md)
for scope, derivative singularities and source snapshot execution context.

## MBWR default initialization bounds

`readDbParameters` uses `compdb(getCompDBindex(id))` without checking for a
zero lookup result. Seventeen legacy MBWR identifiers lack that general data;
their default initialization accesses out of bounds. The reference probe
diagnoses this before execution. Rust returns an error while retaining the
coefficient-only kernels and explicit-metadata density solver.

The coarse critical search can also reach its result without assigning a lower
bound. Native code reports that undefined path explicitly. The qualified matrix
contains 32 finite default initializations, 16 source terminations and 17
undefined lookups, plus 27 direct critical-grid comparisons. See
[MBWR initialization](mbwr-initialization.md) for the original loop rules,
model-local cache and the distinction from analytic critical refinement.

## Ice Ih heat-capacity mass conversion

`sh2o_d2gdT2` multiplies its mass-specific result by the H2O molar mass.
`sh2o_heat_capacity` then calculates `-T*sh2o_d2gdT2` and multiplies by the
molar mass again. Its value is therefore 0.01801528 times physical molar Cp.
Native `SolidWater::baseline_heat_capacity` preserves that source value;
`heat_capacity` uses -T*G_TT and matches finite differences of enthalpy.
All other public source values and reference shifts are compared directly.
See [ice Ih qualification](solid-water.md).

## FMT hyperdual reciprocal derivatives

`PowerHyperDualReal` uses the actual value in x**(-1), but replaces |x|<1e-15
by a signed floor when calculating the derivative powers. The resulting
derivatives differ from mathematical differentiation of the FMT expression
near tiny coefficient denominators. The native `baseline_energy_density`
preserves the floor and source operation order; `energy_density` computes
analytic derivatives without the reciprocal floor. Both retain the source
max(1-n3,1e-12) branch and raw, cancellation-sensitive White Bear formulas.
See [FMT qualification](fmt.md) for singular states and numerical scope.

## Hyperdual arc tangent third derivative

`atanHyperDual` writes `deriv**3**v1%f1` for the last term of its third
order derivative, which is a double power: the exponent of the derivative is
three raised to the first derivative of the argument. The native
`hyperdual::HyperDual::atan` preserves that expression, and the
[hyperdual qualification](hyperdual.md) confirms that all eight components of
all twelve elementary functions agree with the exact-source library.

## Lennard-Jones meos sound mass units

`constructor_LJ` copies `compdb%mw` in g/mol into `meos%molarMass`, a field
documented and used as kg/mol by the direct `speed_of_sound` method. Its
sound is smaller by sqrt(1000). The Rust `baseline_speed_of_sound` preserves
that source value; normal sound and mass access use SI units. The source
matrix checks the baseline and an independent thermodynamic identity checks
physical sound. See [pure multiparameter qualification](multiparameter.md).

## MBWR ideal references and Python TV packing

`init_multiparameter` copies component data with zero H/S integration constants
and does not call `set_reference_energies`. Its MBWR calorics therefore use raw
Cp integrals rather than the formation/standard references applied by other
constructors. Reference setters normalize both constants; Cp setters preserve
them. The [total MBWR layer](mbwr-caloric.md) qualifies this ordering explicitly.

The Python `internal_energy_tv` wrapper appends `np.array(dedv_c)` when the
mole derivative is requested, instead of returning the `dedn_c` array. On the
qualified NumPy runtime this raises a pointer-buffer-format error. The original
Fortran routine supplies all three correct TVn derivatives; the caloric audit
calls that routine directly and retains the complete derivative block.

## Multiparameter ideal mixture is unreachable and inconsistent

`src/multiparameter_idealmix.f90` mixes the multiparameter equations of state
with an ideal mixing rule, but the fork cannot construct that model. The
`NIST_MEOS_MIX` label reaches `single_eos_allocate_and_init`, which accepts
that label for a multicomponent model, and that routine then calls
`single_eos_alloc` with the same label. `single_eos_alloc` only handles
`NIST_MEOS`, `LJ_MEOS` and `LJTS_MEOS` and stops with "Wrong input for
multiparameter EoS." for `NIST_MEOS_MIX`. The label therefore always
terminates the caller, and the mixture model is unreachable through the
public API.

The internal `..._Gres` routine assigns weighted residual Gibbs energy to
its pressure derivative. The public non-residual `TP_CalcGibbs` mixture path
also uses an uninitialized `sumne` while adding ideal contributions.
`..._fugacity` returns coefficients `phi`, although its caller names the
output `lnfug`. These conventions require explicit treatment in a port.

A later class-safe probe of the unchanged routines does **not** reproduce
the earlier reported shifted-array observations. Nor are H/S pressure
derivatives undefined in that probe: the local derivatives are passed
unconditionally to the pure component routines, which assign them before
they are used. The previous observations are not treated as a source-kernel
contract. The new 734-case audit retains complete vectors, root checks and
the failed public construction call.

The [native residual mixture kernel](meos-ideal-mixture.md) is qualified
against those internal routines with a probe that constructs the correct
dynamic type using supported pure labels. This bypasses the allocation
defect only in the validation helper; it does not modify the original
library or establish public mixture-wrapper parity. Total properties and
mixture phase solvers remain pending.
## Iso-line grid of a single point is not a number

src/isolines.f90:linspace divides by the number of intervals of the grid,
so a grid of one point holds a not-a-number value instead of the limit of
the grid. The pure fluid branch of isotherm and isobar splits the grid at
the saturation state, and the number of points of the two branches follows
the original formula

    n_vap = ceiling(n (P_sat - P_min) / (P_max - P_min))

reduced by one when it exceeds half of the grid. That count can be one, and
the original then reports a not-a-number pressure with not-a-number volume,
entropy and enthalpy for that point. The isotherm of methane at 150 K from
1e5 Pa to 1e7 Pa with ten points is such a case, because the saturation
pressure of methane at 150 K is 1047350.03 Pa and the vapor branch holds a
single point.

The native model reproduces the not-a-number value, because the parity of the
grid depends on it, and the qualification compares the not-a-number values of
both models.
See [iso-line qualification](isolines.md).

## The pressure of a molar volume of the cubic equation of state

src/cubic.f90:cbCalcPressure takes the molar volume as the argument  and
computes the pressure with p = cbPress(cbeos,T,V), where V is neither a
local variable of the routine nor an argument of it. The module does not
switch off the implicit typing of the routine, so V is an uninitialized
implicit real. The pressure of the routine therefore does not follow from the
supplied volume, and the derivatives dpdv, dpdt and d2pdv2 follow the
mixture parameters of the recalculated state, not the state of the argument.

The state of a mixture with the Wong-Sandler mixing rule is therefore not
evaluated with cbCalcPressure in the reference probe. The probe uses the
generic routine eostv::pressure, which evaluates the pressure of the state
from the volume and the mole numbers, as the fugacity and the caloric
properties of the same state do. The native library evaluates the pressure
from the volume of the prepared state and is qualified against the generic
route.
See [Wong-Sandler notes](wong-sandler.md).

## Mixture spinodal pressure walk and curve endpoint pressures

`src/spinodal.f90::nestedLoopVT` selects the volume-step sign from the pressure
error alone, even on the vapor branch where pressure has the opposite slope.
All 54 vapor requests in the mixture spinodal grid return the liquid-side
boundary. `baseline_mixture_spinodal_point` follows this source seed/walk
selection; the physical API starts from the requested mechanical branch.
Both roots satisfy local stability and pressure equations, so closure alone
cannot establish branch-selection parity.

`map_stability_limit` replaces T/V at a temperature-limited last point but
retains the pressure evaluated before refinement, and assigns the input P0
to the first point even with an explicit starting temperature. All 22 complete
qualified mixture curves contain a stale endpoint pressure. Raw source P and
evaluated EOS P are both retained in the fixtures. The compatibility curve
preserves reporting; the physical curve evaluates the final pressure. See
[mixture spinodal qualification](mixture-spinodal.md) for scope and limits.

## Spinodal property intersection returned volume

`propertyFunctionWrapperSpinodal` predicts T from the scalar trial volume,
corrects its local V at fixed T to evaluate the property, and stores only T
back into the parameter vector. `bracketSolveForPropertySpinodal` returns the
uncorrected trial as Vs. Thus a successful source result can fail both the
spinodal and property conditions at its reported coordinates. The new pure
compatibility search preserves this convention; all successful raw coordinates
are retained and compared. In the qualified grid 145 returns have a minimum
Helmholtz eigenvalue exceeding 1e-6 in magnitude. Physical searches refine
temperature at fixed volume and close both constraints. See
[spinodal property notes](spinodal-properties.md) for near-grid ties and the
separate critical multiple-root rounding allowance.

## Excess Gibbs fallback interaction initialization

`cbselect::SelectBinary` requests mixing label `Classic` for the attraction
interactions used by HV1/HV2/NRTL fallback pairs. This fork's `kijdb` stores
those classical records with label `vdW`, so the request returns zero even
when the normal vdW constructor finds a nonzero interaction. The GE path
also leaves covolume interactions at zero. For PR methane/water, for example,
the vdW constructor selects kij=0.5, while HV1 selects zero.

The Rust GE constructor preserves these defaults. Explicit `set_kij` updates
both the public parameter and fallback evaluation. The fallback uses the
geometric mean of the already temperature-dependent attractions; the previous
Rust formula counted those attractions twice. Four exact-source pressure and
entropy states and independent classic/HV fallback identity checks now cover
this previously unqualified path, including temperature derivatives.

## Metastable-isentrope first and terminal coordinates

`map_meta_isentrope` starts with an equilibrium PS flash, then evaluates the
majority phase's volume root at the feed composition. In a two-phase mixture
this reported homogeneous state need not have the target entropy. Its assigned
spinodal endpoint also inherits the uncorrected property-search volume above.
In the current 97 complete qualified maps, 25 first/last coordinates have
pressure or entropy errors above the documented closure threshold. Fixtures
retain those errors. The compatibility mapper preserves coordinates while
recording actual residuals; physical continuation corrects its explicit seed
and every endpoint. See [metastable notes](metastable.md).

## Pure spinodal extrema selection and pressure coordinates

`locate_spinodal_prop_min_max_pure_fluid` keeps the last branch turning
segment, or its first point when the branch is monotone. It compares only
these two branch candidates, rather than including every endpoint. Its final
`Ps_min = pressure(Ts_max,vs_min,z)` mixes maximum temperature and minimum
volume. All 462 finite returns in the current grid exhibit a minimum-pressure
coordinate mismatch. The compatibility API preserves this formula.

For pressure, both candidates are intended to be at P0. Strict ordering by
their residuals makes the labels depend on iteration roundoff. Of 83 such
source returns, 50 have reversed native primary labels. The native result
marks this ambiguity; qualification checks both complete assignments while
retaining the original ordering and derived alternative pressures. This is
candidate/reporting parity, not full raw ordered-result parity. See
[pure extrema notes](spinodal-extrema.md).

## Envelope pressure-cap stagnation and formulation labels

`envelope_plot_epc` clamps log(P) to log(Pmax), but checks the exponentiated
pressure against Pmax using a strict comparison. With Pmax=2 MPa on this host,
rounding leaves the pressure just below the cap. Both PR and SRK methane/ethane
cases fill the 1000-point buffer with repeated terminal states. Baseline
envelope tracing preserves the arrays; the physical API recognizes the
logarithmic bound and reports `MaximumPressure`.

The source can switch its bubble/dew formulation once both compositions have
one EOS volume root, before their density order changes. Baseline phase labels
and volumes retain this convention. Physical tracing orders reported phases
by molar volume and changes the fixed-phase label consistently. This reporting
choice is separate from global stability. See [envelope notes](envelope.md).

## MBWR classical total TP ideal derivatives

`single_component.f90` adds ideal H/S values and temperature derivatives, but
assigns the P/n derivative additions to local `_id` buffers instead of outputs.
Total S_P lacks the ideal -nR/P term; H_n and S_n omit their ideal contributions.
The [total TP layer](mbwr-total-tp.md) preserves this classical convention
separately from TVP/physical derivatives. Its evidence also retains 93
unclosed near-zero-slope returns whose H/Z/lnphi derivatives depend strongly
on floating-point context. Those derivative blocks remain unqualified; all
original vectors and actual numeric mismatches remain in the evidence.

## MBWR saturation metadata and branch selection

The full initialization chain refines component and fallback-cubic critical
metadata through `init_fallback_and_redefine_criticals` and
`redefine_critical_parameters` (`eoslibinit.f90`). It recalculates the acentric
factor using original saturation. Thus successful public MBWR initialization
does not leave general-database critical constants unchanged. Internal source
coexistence qualification uses those unmodified routines with independent
critical seeds where available; failed public construction remains recorded.

Eight original saturation results in the bounded qualification domain have a
separate stable density root with lower original-kernel Gibbs energy. Fourteen
other source returns collapse or swap phases, sometimes with successful status
and finite T/P. These outcomes remain visible and are not solver parity matches.
See [coexistence evidence](mbwr-coexistence.md) for counts and domain limits.

`MBWR_stableDensity` appears unreferenced by the generic saturation call chain.
It uses density in mol/L and passes `V=1/rho` to `MBWR_Gres`, whose actual
Helmholtz/density conversion and SI pressure term require SI volume despite an
inconsistent volume-unit comment. This apparent factor-1000 caller discrepancy
is a source audit finding, not a change to the reference or a qualified native
compatibility implementation. Generic saturation uses LIQ/VAP thermodynamic
dispatch instead.

## Extended CSP upstream initialization, backend, and wrapper defects

Six upstream defects affect `src/extcsp.f90` and `addon/pycThermopack/thermopack/extended_csp.py`:

1. `src/extcsp.f90:127-131` (`csp_init`): when `refEos` is `"SRK"` or `"PR"`,
   `eos%refEosType = c_u_b_i_c` is never assigned, so `extcsp_eos_allocate_and_init`
   terminates with `"Wrong input to extcsp_eos_allocate_and_init"`.
2. `src/extcsp.f90:764-769` (`calcRefEqDiff`) and `src/extcsp.f90:806`
   (`solveRefEqZfac`): the `m_b_w_r` branch in `calcRefEqDiff` computes
   `sdiff%M..Mv0v0` from `mbwrRefEos` and then immediately overwrites all six
   values with uninitialized `alpr*` locals. In addition, `calcRefEqDiff`
   receives `v0` in `L/mol` while the MBWR reduced residual Helmholtz kernel
   expects SI molar density `rho_SI = 1000 / v0` (`mol/m^3`), with
   `d(rho_SI)/dv0 = -1000 / v0^2` and `d^2(rho_SI)/dv0^2 = 2000 / v0^3`;
   converting the second volume derivative requires both terms of the
   second-order chain rule,
   `(d^2 F / d(rho_SI)^2) * (-1000 / v0^2)^2 + (d F / d(rho_SI)) * (2000 / v0^3)`.
   Separately, in `solveRefEqZfac`, `mbwr_volume(..., nMoles=1)` returns
   `m^3/mol`, so the SI gas constant in the executable compressibility
   expression is correct and the litre comment at `src/extcsp.f90:806` is stale.
3. `src/extcsp.f90:1302` (`extcsp_eos_allocate_and_init`): tests
   `str_eq(eos_label, 'MBWR19')` against the combined `"MBWR19:C3"` string instead
   of the parsed prefix `eos_l`, silently selecting MBWR-32 for MBWR-19 requests.
4. `src/extcsp.f90:244-256`, `291`, `442-464` (`temperatureShapeFactorF`,
   `F_function_TWU`, `a0_diff`): for `cbAlphaTwuIdx`, `temperatureShapeFactorF`
   uses an uninitialized local `F` to compute `t0` and as the `newton_1d` seed
   `x0 = F`, `F_function_TWU` substitutes the Twu exponent `N` instead of `sumn`
   in `B = -L*(N*T/tc0)**C`, and `a0_diff` hardcodes classic-alpha derivatives
   rather than evaluating the active Twu alpha derivatives.
5. `src/extcsp.f90:420` (`mixture`) and combined Helmholtz derivative assembly:
   assigns `sdiff%BT = 0.0` (commenting out `cbeos%bt`), zeroes/omits `BTT` and
   `BiT`, and omits the corresponding `v0_T`, `v0_TT`, and `v0_Ti` chain-rule
   terms, dropping temperature derivatives of the covolume for
   temperature-dependent mixing rules such as Wong-Sandler.
6. `addon/pycThermopack/thermopack/extended_csp.py:118-121`: passes `sh_alpha_c`
   and `sh_mixing_c` in reverse order relative to Fortran
   `eoslibinit::init_extcsp(comps, sh_eos, sh_mixing, sh_alpha, ...)`. Passing
   `sh_alpha="Classic", sh_mixing="vdW"` silently runs with `sh_mixing="Classic"`
   and `sh_alpha="vdW"`, while activity mixing rules such as `"HV1"` terminate
   in `nameToIdx::unknown alpha corr name`.

The native `thermopack_rs::extcsp::ExtCsp` fixes all six issues in pure SI.
Exact-source qualification (`tools/rust_port/validate_extcsp.py`) passes the
intended `sh_mixing` and `sh_alpha` in Fortran argument order to test the
exact-source NIST MEOS `C3` kernel across `SRK`/`PR` and `VdW`/`HV1`/`HV2`/`NRTL`/`UNIFAC`,
while `tests/extcsp.rs` independently verifies all three reference backends
(`Multiparameter`, `Cubic`, `Mbwr` 19/32), Twu alpha, and Wong-Sandler via
central finite differences, thermodynamic identities, and pure-reference-fluid
identities.

## PC-SAFT association upstream pair-RDF and zero-mole defects

Two upstream defects affect `src/saft_association.f90` for associating PC-SAFT
and PCP-SAFT mixtures:

1. `src/saft_association.f90:136,147` (`calc_Delta`): the per-pair RDF dispatch
   condition checks only `eosSAFT_VR_MIE` and `eosOPC_SAFT`, omitting
   `eosPCP_SAFT` even though `PCP-SAFT` uses the pair-dependent BMCSL contact
   RDF `g_pc_saft_TVn(ic, jc)`. Consequently, Fortran `PCP-SAFT` evaluates
   `g_pc_saft_TVn(1, 1)` once outside the site loop and reuses it for every
   `(ic, jc)` pair, breaking component-order symmetry whenever associating
   mixtures have unequal segment diameters. For example, at `T = 290 K`,
   `V = 5.744117894993951e-5 m^3`, `n = [0.5, 0.5]`, Fortran `PCP-SAFT`
   returns `P = 4,000,000.00 Pa` for `"CO2,H2S"` versus `3,993,327.81 Pa` for
   `"H2S,CO2"` (`6.67 kPa` difference), and at `T = 320 K`, `V = 2.5e-5 m^3`,
   `"NH3,H2O"` vs `"H2O,NH3"` shifts Fortran pressure by `11.59 MPa`.
2. `src/saft_association.f90:407-410` (`solve_for_X_k`): sets `X_k(k) = 1.0`
   whenever `m_mich_k(k) == 0.0` instead of evaluating the physical
   infinite-dilution limit `X_k = 1 / (1 + sum_l (n_l / V) Delta_{kl} X_l)`.
   For cross-associating trace species, this makes the analytical chemical
   potential derivative `F_n` inconsistent with `F`. At `PC-SAFT` `"H2O,MEOH"`,
   `T = 340 K`, `V = 1.87166793e-5 m^3`, `n = [1.0, 0.0]`, Fortran returns
   `X_MEOH = [1.0, 1.0]` and analytic `F_n(MEOH) = +0.88228336`, whereas its
   own forward finite difference `(F(1, 1e-7) - F(1, 0)) / 1e-7 = -8.14932442`
   (a `9.03`-unit discrepancy; at `n_MEOH = 1e-7`, `X_MEOH = [0.007762, 0.015404]`).

The native `thermopack_rs::association` and `thermopack_rs::pc_saft::PcSaft`
fix both issues: `PcpSaft` evaluates `g_pc_saft_TVn(ic, jc)` per component pair
(preserving component-order symmetry), and `association::solve_for_x_k`
computes exact infinite-dilution site fractions so `F_n` matches finite
differences at `n_i = 0`. Exact-source qualification
(`tools/rust_port/validate_pcsaft.py`) verifies 35 states across all four
variants (placing `H2S` first for the `PCP-SAFT` `"H2S,CO2"` case so Fortran's
`g(1, 1)` equals the physical `g(H2S, H2S)`, alongside `"CO2,H2S"` and
`"NH3,H2O"` in `sPCP-SAFT`), while `tests/pc_saft_assoc_polar.rs` independently
verifies `PCP-SAFT` component-order symmetry, finite differences on associating
`PCP-SAFT` mixtures, and zero-mole infinite-dilution cross-association.

## SAFT-VR Mie upstream hard-sphere, FMT compatibility, and classical de Broglie defects

Five upstream defects affect `src/saftvrmie_hardsphere.f90`,
`src/saftvrmie_interface.f90`, `src/saftvrmie_options.f90`, and
`src/saft_interface.f90` for SAFT-VR Mie / SAFT-VRQ Mie:

1. `src/saftvrmie_hardsphere.f90:235` (`calc_hardsphere_extra_helmholtzenergy`):
   the second volume derivative `a_VV` adds an extraneous
   `+(2.0*pi/V**2)*n(i)*n(j)*term1*g*term3` term on top of the subsequent
   `-a_V/V + a/V**2`, corrupting `F_VV` for `Additive` (`hs=3`) and
   `AdditiveExact` (`hs=5`) mixtures (`nc > 1`) when `enable_hs_extra` is true.
2. `src/saftvrmie_interface.f90:880,898` (`calc_saftvrmie_hard_sphere`): line
   898 writes `F_TV = xs*Fhs_TV - Fhse_TV` (opposite sign on `Fhse_TV`; it
   should be `+`), corrupting `F_TV` for `Additive`/`AdditiveExact` mixtures
   with `enable_hs_extra`. In addition, line 880 unconditionally assigns
   `F = xs*Fhs + Fhse` without checking `present(F)` even though `calc_saft_hard_sphere`
   declares `a` optional, causing a segmentation fault if called without `a`.
3. `src/saftvrmie_options.f90:282-285` (`test_fmt_compatibility`): when
   `has_additive_hs_ref` is true and `na_enabled` (`enable_hs_extra`) is false,
   `is_fmt_consistent` is never assigned (leaving an `intent(out)` logical
   uninitialized).
4. `src/saft_interface.f90:859-862` (`de_Broglie_wavelength`): checks
   `if (mass < 0.0)` before falling back to `comp%mw / N_Avogadro`, whereas
   classical `saftvrmie_datadb` components initialize `mass = 0.0`, causing a
   divide-by-zero (`Infinity`) for classical SAFT-VR Mie components.
5. `src/saft_association.f90:407-410` (`solve_for_X_k`, shared with PC-SAFT
   above): sets `X_k = 1.0` at `n_i = 0`, breaking consistency between `F_n`
   and finite differences of `F` for trace cross-associating components.
   Separately, `src/saftvrmie_dispersion.f90:3209` (`KHS_EOS_SANTOS`) calls
   `stoperror("KHS_EOS_SANTOS not yet implemented")` upstream and is omitted.

Native `thermopack_rs::saft_vrmie::SaftVrMie` computes the mathematically exact
`F_VV` and `F_TV`, returns `(true, false)` for additive non-extra FMT
compatibility, falls back to molar mass when `mass <= 0.0`, and solves exact
infinite-dilution `X_k` at `n_i = 0`. In `tools/rust_port/validate_saftvrmie.py`
and `tests/saft_vrmie.rs`, the defective Fortran `F_VV` (and `F_TV` for
`calc_saft_hard_sphere`) entries on `Additive`/`AdditiveExact` mixtures are
qualified against central finite differences of Fortran's own `F_V` (passing
`a` explicitly to avoid the null-pointer crash), and `tests/saft_vrmie.rs`
independently verifies analytic derivatives, FMT compatibility combinations,
and zero-mole infinite dilution.

## Splined Lennard-Jones (`lj_splined`) and WCA cavity (`hardsphere_wca`) upstream defects

Six upstream defects affect `src/lj_splined.f90`, `src/hardsphere_wca.f90`,
and `src/assocschemeutils.f90`:

1. `src/lj_splined.f90:1992-1993` (`ljx_ux_eos_constructor`): reverses the
   arguments to Fortran `INDEX`:
   `p_eos%lj_potential = (INDEX("LJS", eos_label) <= 0)` and
   `p_eos%is_uf_theory = (INDEX("UF", eos_label) > 0)`. Because `eos_label`
   (`"LJS-UV"`, `"LJS-UF"`, `"LJ-UF"`) is longer than `"LJS"` and `"UF"`,
   both `INDEX` calls always return `0`, setting `lj_potential = .true.` and
   `is_uf_theory = .false.` for every label. Consequently `init_lj("UF")`
   silently evaluates `calcFresLJs_uv_theory` instead of
   `calcFresLJ_uf_theory`. Separately, `init_lj("UV")` (`"LJ-UV"`) has no
   entry in `src/eosdata.f90` and terminates with `stoperror("unknown eos")`.
2. `src/assocschemeutils.f90:96-111` (`assocIndices_bookkeeping`): omits
   `eosLJS_UF` from the non-associating SAFT model allow-list (which lists
   `eosLJS_BH`, `eosLJS_WCA`, `eosLJS_UV`, and `eosLJ_UF`), so
   `init_ljs("UF")` unconditionally aborts with
   `"At least one CPA-component must self-associate."`.
3. `src/lj_splined.f90:998-1013` (`ljs_bh_set_pure_params`): updates only
   `saftvrmie_param%sigma_ij(1,1)` and `eps_divk_ij(1,1)` without updating
   `saftvrmie_var%sigma_eff%d(1,1)` or `sigma_ij_cube(1,1)` (unlike the
   type-bound `ljs_bh_set_sigma_eps`), leaving `sigma_eff%d(1,1)` stale at
   `3.42e-10 m` and corrupting `calc_hardsphere_diameter` and `zeta_bar`
   whenever `sigma` is changed via `ljs_bh_set_pure_params`.
4. `src/hardsphere_wca.f90:294-348` (`calc_cavity_integral_LJ_Fres_test`):
   comments out the direct `Fn_e`/`Fn_ee`/`Fn_eT` return branch and leaves
   `eta_hs` derivatives zero (`V = 0`, `calcZetaX_vdW_no_segments` commented
   out), returning `0.0` for `F_e`, `F_ee`, and `F_Te` (whereas
   `calc_cavity_integral_LJ_Fres_test_TVN` evaluates all 10 TVN derivatives
   correctly).
5. `src/hardsphere_wca.f90:512-521` (`lj_boltzmann_factor`): for
   `r > 2^(1/6)` sets `u = 0` but leaves `u_r` and `u_rr` uninitialized
   (in `calc_cavity_integral_LJ_Fres` only `r <= 2^(1/6)` is evaluated).
6. `src/lj_splined.f90:3073-3076,3149-3152` (`calc_ljs_dispersion` and
   `calc_ljs_hard_sphere`): reads `F_T`, `F_V`, and `F_n` unconditionally
   when `F_Tn`, `F_Vn`, or `F_nn` are requested (safe only when all 10
   outputs are requested).

Defects 1–4 are verified live against `.reference/thermopack.dll` in
`tools/rust_port/validate_ljs_complete.py`. Native `LjsBh::set_parameters`,
`LjsWca`, `LjsUv`, `LjsUf(LennardJonesSplined | LennardJones)`,
`hardsphere_wca::cavity_integral_eta_t`, and `lj_boltzmann_factor` avoid all
six issues while matching `calcFresLJs_bh`, `calcFresLJs_WCA`,
`calcFresLJs_uv_theory`, `calcFresLJ_uf_theory`, `calc_ljs_dispersion`,
`calc_ljs_hard_sphere`, `calc_wca_soft_repulsion`, and
`calc_cavity_integral_LJ_Fres_test_TVN` across 72 live exact-source cases.
Note also that `calc_ahs_div_nRT_CSK` in `src/saftvrmie_hardsphere.f90` omits
the `-12.5/3` integration constant (giving `a_hs(0) = 12.5/3`); native
`pure_hard_sphere_eta(..., true)` preserves that exact source formula so
`kolafa_pure_reference = true` matches Fortran `PURE_HS_CSK`.

## CPA mixing/tuning, UMR/VTPR, apparent composition, and UNIFAC tuning upstream defects

Eight upstream defects affect `src/complexmodelinit.f90`, `src/cbmix.f90`,
`src/cbselect.f90`, `src/apparent_composition.f90`, `src/tuning.f90`,
`src/assocschemeutils.f90`, and `src/unifac.f90`:

1. `src/complexmodelinit.f90:40,83,89` (`init_VTPR` and `init_UMR`): both
   routines call `act_mod_ptr => get_active_thermo_model()` *before*
   `init_thermo` (which is what allocates the first model via `add_eos()`), so
   calling either routine in a fresh session aborts with
   `"get_active_thermo_model: No active eos found"`. Even after `add_eos()`,
   `init_UMR` passes `alpha = 'ALPHA_UMR'` instead of `'UMR'`, unconditionally
   aborting with `"nameToIdx::unknown alpha corr name"`; moreover `cbalpha.f90`
   omits a `case (cbAlphaUMRIdx)` evaluator branch for non-water components.
   Native `init_vtpr` / `init_umr` construct self-contained `Cubic` models;
   `init_umr` uses `MathiasCopeman` for `H2O` (when a matching MC record exists,
   falling back to `PengRobinson` on `"DEFAULT"` as in `cbalpha.f90`) and
   evaluates the UMR acentric polynomial with `AlphaCorrelation::ClassicFit`
   for other components while leaving explicit `AlphaCorrelation::Umr`
   evaluation unsupported to preserve existing `tests/alpha.rs` parity.
2. `src/cbmix.f90:316-343` vs `367-442` (`cbCalcLowcasebij` vs `cbCalcBmix`):
   `init_VTPR` sets `b_exponent = 4/3` and populates `lowcase_bij` (used by
   `calcBmixCubic`), but `cbCalcBmix` hardcodes
   `bij = (1 - lij)*(bii + bjj)/2.0` and ignores `lowcase_bij` and
   `b_exponent`. Native `Cubic` applies the exact power-mean
   `bij = (1 - lij) * ((bii^(1/s) + bjj^(1/s)) / 2)^s` consistently across
   `lowcase_bij`, `calc_bmix_cubic`, `prepare`, `residual_helmholtz_tv`, and
   `fugacity_derivatives_into` (verified by independent central finite
   differences at `s = 4/3` and `s = 2.0`, including quantum `beta(T)`).
3. `src/cbselect.f90:385-399` (`tpSelectInteractionParameters`): the
   `cbMixHVCPA` / `cbMixHVCPA2` branch calls `getCpaGEij` without ever setting
   `cbeos%mixGE%mGE`, so `init_cpa(..., mixing='HV1')` and `'HV2'` abort with
   `"Wrong GE mixing rule for CPA"` for `nc >= 2`. Native `Cpa::with_cpa_options`
   initializes `HuronVidal1` / `HuronVidal2` cleanly.
4. `src/apparent_composition.f90:227` (`TP_lnfug_apparent`): computes
   `v_stoich(i,j) * (log(xe(j)) + lnfug_real(j))` without guarding
   `v_stoich(i,j) > 0`. In a multi-salt mixture where one salt is absent
   (`xe(j) = 0`), `0.0 * (-inf) = NaN` corrupts the fugacity coefficients of
   *present* salts as well. Native `ApparentComposition::tp_lnfug_apparent`
   skips zero stoichiometry entries so present salts remain finite.
5. `src/tuning.f90:358-359,411-412` (`thermopack_setkijandji` /
   `thermopack_setlijandji`): a `type is (cpa_eos)` branch intercepts CPA before
   `class is (cb_eos)` and aborts with
   `"Not able to set binary kij/lij for CPA eos."`, whereas single-entry
   `thermopack_setkij` uses `class is (cb_eos)` and succeeds asymmetrically on
   CPA. Native `Cpa` provides `try_set_kij`, `set_kij_entry`, and `set_lij`.
6. `src/assocschemeutils.f90:67-86` (`assocIndices_bookkeeping`): omits
   `assoc_scheme_1ea` (used by `CO2` under CPA reference `"SINTEF"`),
   incrementing `numAssocComps` without incrementing `numAssocSites` or
   assigning `comp_vs_sites(ic, :)` (leaving uninitialized memory that can cause
   out-of-bounds access in `cpa_setAssocParams`). Native `AssociationParams`
   handles `AssocScheme::Scheme1ea` properly.
7. `src/unifac.f90:131` (`setUNIFACgroupInteraction`): declares
   `type(unifacdb), intent(out) :: UFdb` instead of `intent(inout)`, which in
   Fortran deallocates all allocatable components of `UFdb` on subroutine entry.
   Native `Unifac::set_group_interaction` / `Cubic::set_unifac_group_interaction`
   mutates the active interaction tables in place.
8. `src/saft_association.f90:407-410` (`solve_for_X_k`, shared with PC-SAFT and
   SAFT-VR Mie above): sets `X_k = 1.0` at `n_i = 0`; native `Cpa` reuses
   `rust/src/association.rs` and computes the exact infinite-dilution site
   fractions and `F_n` limit.

Defects 1–6 are verified live against `.reference/thermopack.dll` in
`tools/rust_port/validate_cpa_cubic_tuning.py` (with negative-case parser
self-tests under `python` and `python -O`), and defects 2, 4, 7, and 8 are
independently qualified in `tests/cpa_cubic_tuning.rs`. See
[cpa-cubic-tuning.md](cpa-cubic-tuning.md).

## Coupled solids, solid saturation, hydrates, and hydrate curves upstream defects

Twelve upstream defects affect `src/solideos.f90`, `src/solid_saturation.f90`,
`src/hydrate.f90`, `src/hydrate_curves.f90`, and `src/quadratures.f90`:

1. `src/solideos.f90` (`solid_enthalpy` for `H2O`): delegates `dhdt` to
   `sh2o_heat_capacity`, which multiplies molar `Cp` by the `H2O` molar mass
   (`0.01801528 kg/mol`) a second time (same underlying bug documented under
   *Ice Ih heat-capacity mass conversion* above). Native `SolidEos::solid_enthalpy`
   and `vls_enthalpy` return physical `Cp`, while `solid_enthalpy_baseline` and
   `vls_enthalpy_baseline` preserve the source value.
2. `src/solid_saturation.f90:88` (`satSolid`): divides `dZdbs(is)` by
   `(1.0 - betaSol)` but omits the `/(1.0 - betaSol)` scaling for all non-solid
   components `j /= is`. Native `SolidEos::sat_solid` returns exact
   `df_dbeta_sol` (verified by centered finite differences) and exposes
   `baseline_df_dbeta_sol`.
3. `src/solid_saturation.f90:1622` (`solidFluidEqSingleComp`): writes
   `X(1) = log(p)` instead of `XX(1) = log(p)` in the `specification == specT`
   branch, leaving the solver variable `XX(1)` uninitialized. Native
   `SolidEos::solid_fluid_eq_single_comp` solves both `FixedPressure` and
   `FixedTemperature` cleanly (verified by `P <-> T` round-trip closure).
4. `src/solid_saturation.f90:1972` (`isCriticalThreePhase`): inverts the error
   check (`if (ierr /= 0)`), overwriting `(t, p, betaSol)` on solver failure
   and returning `-1` on success. Native `SolidEos::is_critical_three_phase`
   updates the state on convergence.
5. `src/solid_saturation.f90:1485` (`solveForZeroBeta`): assigns uninitialized
   local `betaSol` instead of argument `betaSolFix` into `param(2*nc+3)`.
   Native `SolidEos::solve_for_zero_beta` passes `beta_sol_fix` directly.
6. `src/hydrate.f90:681` (`fugacity` / `fugacity_water_in_hydrate_TPx`):
   computes `exp(lnphi + log(P))` without multiplying by mole fraction `x(i)`,
   disagreeing with `fugacity_water_in_hydrate_TVn` on mixtures. Native
   `HydrateModel::fugacity_water_in_hydrate_tpx` uses physical `x_i * phi_i * P`
   (matching `fugacity_water_in_hydrate_tvn` on both `Cubic` and `Cpa`), while
   `baseline_fugacity_water_in_hydrate_tpx` preserves the source formula.
7. `src/hydrate.f90:399-400` (`set_kihara_potential_parameters`): calls
   `string_match_val("DEFAULT", ...)` without testing `if (ref_match)` before
   setting `ki = i`, so an unmatched `param_ref` falls back to the last entry
   (`AVALONITIS`) instead of `"DEFAULT"` (`KALORAZI`) — and for `CO2` even
   aborts in `calc_zero_kihara_integrand`. Native `lookup_kihara_params` falls
   back deterministically to `"DEFAULT"`.
8. `src/hydrate.f90:840` (`poynting_water_ice`): `exp_pdiff_T` omits the
   `vi_T` and `P_sat_T` terms in `d/dT[(P - P_sat) * v_i / (R * T)]`. Native
   `HydrateModel::poynting_water_ice` computes exact `df_dt` (verified by
   centered finite differences) and exposes `baseline_df_dt`.
9. `src/hydrate.f90:853` (`pure_water_melting_temperature`) and
   `src/hydrate.f90:946` (`fugacity_empty_hydrate`): `ierr` is `intent(out)`
   and never assigned in `pure_water_melting_temperature`, and
   `fugacity_empty_hydrate` writes optional `fug_wb_T`/`fug_wb_P` without
   `present(...)` guards while switching on `T < Ttriple` rather than `phase_w`.
10. `src/hydrate_curves.f90:2420` (`hyd_threeph_diff_newton_tv`): computes row
    `2*nc+2` column `2*nc+6` as `sum(dWdbetaW - dXdbetaW)` instead of
    `sum(dYdbetaW - dXdbetaW)`. Native `hyd_threeph_diff_newton_tv` uses
    `dY - dX` (verified by centered finite differences).
11. `src/hydrate_curves.f90:2703` (`limit_threeph_dx_line`) and
    `src/hydrate_curves.f90:187` (`map_hydrate_appearance_curve`):
    `limit_threeph_dx_line` omits the minus sign on `scaling = -xx(2*nc+7)/dxx(2*nc+7)`,
    and `map_hydrate_appearance_curve` reads optional `print_to_file` without
    `present(...)` while allocating ~6.4 MB of automatic arrays on the stack
    (requiring `-Wl,--stack,33554432` on Windows MinGW).
12. `src/quadratures.f90:852` (`integrate_with_differential`): computes
    `r_2_diff = 0.5*(a_diff - b_diff)` with a flipped sign; the discrepancy
    vanishes for Kihara because `f(r0) ≈ tiny(1.0)`. Native `hydrate.rs` uses
    the exact sign in its allocation-free 61-point Gauss–Kronrod integrator,
    while `rust/src/quadrature.rs` remains untouched to preserve existing
    quadrature parity.

Defects 1, 3, 6, 7, and 8 are verified live against `.reference/thermopack.dll`
in `tools/rust_port/validate_hydrates_solids_vls.py` (with negative-case parser
self-tests under `python` and `python -O`), and defects 1–11 are independently
qualified in `tests/hydrates_solids_vls.rs`. See
[hydrates-solids-vls.md](hydrates-solids-vls.md).

## Unified model engine, `eostv`, `single_component`, `state_functions`, `speed_of_sound`, and `eoslibinit` upstream defects

Audit and live exact-source qualification of the unified thermodynamic model
engine (`tools/rust_port/validate_thermo_model_engine.py`, `tests/thermo_model_engine.rs`)
identified the following upstream Fortran defects:

1. `src/speed_of_sound.f90:177` (`solidSpeedOfSound`): writes
   `dVdt = betaF*dvsdt + (1.0-betaF)*dvsdt`, substituting solid `dvsdt` for the
   fluid thermal expansion `dvdt`. Native `SolidEos::solid_speed_of_sound` uses
   the physical fluid `dvdt`, while `SolidEos::baseline_solid_speed_of_sound`
   preserves the source expression.
2. `src/eostv.f90:84` (`pressure`): adds `+ P/T` to `dPdT` only inside
   `if (ideal)`, so `contribution = PROP_RESIDUAL` returns `-R*T*F_TV` instead
   of `P_res/T - R*T*F_TV` (omitting `P_res/T`, confirmed against centered
   finite differences). Native `ThermoModel::pressure_tv` computes physical
   `dPdT`, while `ThermoModel::baseline_pressure_tv` preserves the source value.
3. `src/eostv.f90:1154` (`entropy_tvp`): assigns `sumne = sum(ne)` only inside
   `if (res)` (line 1128), leaving `sumne` uninitialized before computing `P` and
   `zFac` when `contribution = PROP_IDEAL`. Native `ThermoModel::entropy_tvp`
   always initializes `sumne = sum(ne)`.
4. `src/single_component.f90:102-103,161-162` (`enthalpy_single` and
   `entropy_single` for `MBWR19`/`MBWR32`): writes `dhdp_id = dhdp + dhdp_id`,
   `dhdz_id = dhdz + dhdz_id`, `dsdp_id = dsdp + dsdp_id`, and
   `dsdz_id = dsdz + dsdz_id` into the local `_id` temporaries instead of the
   output arguments `dhdp`/`dhdz`/`dsdp`/`dsdz`. As a result, `eos::enthalpy`
   returns `dhdz == H_res` instead of total `H`, and `eos::entropy` drops the
   ideal-gas terms from `dsdp` and `dsdz` (compounding the `MBWR_Sres`
   pressure-response sign bug above and corrupting `singlePhaseSpeedOfSound`
   relative to `speed_of_sound_TV`). Native `ThermoModel::enthalpy`,
   `ThermoModel::entropy`, and `ThermoModel::single_phase_speed_of_sound`
   preserve exact Euler/Maxwell identities and match `speed_of_sound_tv`.
5. `src/eoslibinit.f90:1211` (`init_multiparameter`): checks
   `if (str_eq(meos, "MEOS") .and. .not. str_eq(ref_state, "DEFAULT"))`, which
   is unreachable because `allocate_eos` only accepts `"NIST_MEOS"`, `"LJ_MEOS"`,
   `"LJTS_MEOS"`, `"MBWR19"`, `"MBWR32"`, and `"NIST_MEOS_MIX"`. Even if reached,
   `get_ref_state_spec_default`/`set_ref_state_default` in
   `src/multiparameter_base.f90:992-1009` are no-ops. Non-default reference
   states are therefore silently ignored in Fortran; roadmap PR 8 implements
   physical `IIR`, `NBP`, `ASHRAE`, `IDGAS`, and `TRIPLE_POINT` offsets on
   `Multiparameter`, `MultiparameterIdealMixture`, and
   `ThermoModel::init_multiparameter`.
6. `src/eoslibinit.f90:745-750` (`init_thermo`): calls `allocate_eos(ncomp, eos)`
   before stripping `"-PENELOUX"`, so `"SRK-PENELOUX"` and `"PR-PENELOUX"` abort
   with `unknown eos`. Native `ThermoModel::init_thermo` handles both labels.
7. `src/eostv.f90:660-664` (`virial_coefficients`): evaluates `C = V^4 * (F_VV + 2*F_V/V)`
   at `V = 1e7`, where `cbCalcFres` loses all digits to catastrophic floating-point
   cancellation (`|C| ~ 1e-2 m^6/mol^2` vs physical `~1e-9 m^6/mol^2`). Native
   `Cubic::residual_helmholtz_tv` avoids the cancellation, and
   `ThermoModel::binary_third_virial_coeff_matrix` also fixes the extra `(1 - x)`
   factor in `eostv.f90:750`.
8. `src/state_functions.f90:726-728` (`getUVDerivativesTwoPhase`): aborts with
   `stoperror` whenever `dvdp_u` or `dvdt_u` is requested. Native
   `ThermoModel::uv_derivatives_two_phase` computes all four derivatives
   analytically.
9. `src/state_functions.f90` (`dnvdX`): pins the matrix row for a component
   absent from the feed, then fills the right-hand side with its fugacity
   derivative. Native `ThermoModel::dnv_dx` also zeros the two right-hand sides
   for that component so its vapor inventory stays fixed.
10. `src/speed_of_sound.f90` (`singlePhaseSpeedOfSound`, `twoPhaseSpeedOfSound`,
    `speed_of_sound_TV`): divides by `moleWeight(z)` (mass per real mole) while
    forming `v`, `dv/dP`, `dv/dT`, and `dP/dV` on the apparent-feed mole basis.
    When `ApparentComposition` changes the total mole count (`sum(ne) != sum(z)`),
    the acoustic speed is mis-scaled by `sqrt(sum(ne)/sum(z))`. Native
    `ThermoModel::{single_phase_speed_of_sound,two_phase_speed_of_sound,speed_of_sound_tv}`
    uses consistent mass per apparent mole (`sum(ne_i * M_i) / sum(z_j)`) so
    apparent-mode sound equals the physical real-state sound speed, while
    `ThermoModel::mole_weight` retains `eos::moleWeight`'s mass-per-real-mole
    definition.

Defects 1, 2, 4, 5, and 7 are verified live and fail-closed against
`.reference/thermopack.dll` in `tools/rust_port/validate_thermo_model_engine.py`
(including an independent 3x3 legacy-vs-physical check and mutation-style
negative self-test for defect 1 under both `python` and `python -O`), and
defects 1–10 are verified in `tests/thermo_model_engine.rs`. See
[thermo-model-engine.md](thermo-model-engine.md).

## Residual-EOS family completion upstream defects (Roadmap PR 8)

Audit and live exact-source qualification of the residual-EOS family completion
milestone (`tools/rust_port/validate_residual_eos_completion.py`,
`tests/residual_eos_completion.rs`) verified the following eight upstream
Fortran `d68c794` defects and undefined boundaries directly against
`.reference/thermopack.dll` (with negative parser self-tests under both
`python` and `python -O`):

1. `src/eoslibinit.f90` / `src/eosdata.f90` (`init_lj(model='UV')`):
   `eosLJ_UV` is absent from `eosdata.f90` and no full-LJ UV polynomial table
   exists in `d68c794`; calling `init_lj(model='UV')` terminates with
   `"unknown eos"`. Native `ThermoModel::init_lj("UV")` preserves fail-closed
   `Error::Unsupported`.
2. `src/eoslibinit.f90:1211` and `src/multiparameter_base.f90:992-1009`
   (`init_multiparameter(..., "IIR")`): dead-code `str_eq(meos, "MEOS")` guard
   plus no-op `set_ref_state_default` leave `(h, s)` identical to `"DEFAULT"`.
   Native `Multiparameter::with_reference_state`,
   `MultiparameterIdealMixture::with_reference_state`, and
   `ThermoModel::init_multiparameter` implement physical `IIR`, `NBP`,
   `ASHRAE`, `IDGAS`, and `TRIPLE_POINT` offsets (verified against exact
   reference-state constraints and invariant `P`/`Cp`/`Cv`/speed of sound).
3. `src/mbwr_additional.f90:235-236` (`MBWR_stableDensity`): passes molar
   volume `V = 1.0 / rho` where `rho` is in `mol/L` (so `V` is in `L/mol`,
   1000x too large) into `MBWR_Gres` (which evaluates SI `m^3/mol`). At
   `C1, 150 K, 1.0 MPa` (below `P_sat ≈ 1.041 MPa`, physically vapor), the
   factor-1000 error shifts `G_res` by `~R*T*ln(1000)` and selects the liquid
   root (`~22.0 mol/L`). Native `Mbwr::stable_density` uses physical SI
   `V = 1 / rho_si` (selecting vapor), while `Mbwr::baseline_stable_density`
   reproduces Fortran's `MBWR_stableDensity` exactly.
4. `src/mbwr.f90:909-916` (`newton_density(..., meta_extrem=.true.)`) and
   `src/mbwr.f90:956-972` (`MBWR_density`): `newton_density` calls
   `find_extremum(..., rho_inout)` to locate the spinodal and immediately
   overwrites `rho_inout = rho_new` (`-1.0`); `MBWR_density` also fails to
   forward `meta_extrem` in its `redT < 1.005` branch and can leave `MBWR_dens`
   unassigned. Native `PreparedMbwrDensity::density_meta_extrem` returns the
   located spinodal (`MbwrDensityPath::MetaExtremum`) cleanly.
5. `src/mbwr.f90:1443` (`extremaSearchIsDiverging`): for `LIQPH`, tests
   `(prho - prho_old)/drho > dpdrho .and. drho < 0.0`, which holds identically
   on every convex liquid branch (`d^2P/drho^2 > 0`) by the Mean Value Theorem.
   Consequently `find_extremum(..., LIQPH)` halves `drho` until exit at
   `rho_init` (`18.0 mol/L` for `C1` at `185 K, 1.0 MPa`), falsely reporting
   `found_extrem = .true.` while `dP/drho > 1e6 Pa/(mol/L)`. Native
   `PreparedMbwrDensity::find_extremum` uses the corrected `<` inequality and
   converges to the true liquid spinodal (`dP/drho = 0`).
6. `src/cubic.f90:1094-1098` (`cbCalcPseudo` for `PT`): explicit `! for now`
   placeholder copies component 1's `(omegaA, omegaB, zcrit)` into the mixture
   pseudo-critical calculation, breaking component-order permutation invariance
   (`init_cubic("C1,CO2", "PT")` vs `init_cubic("CO2,C1", "PT")` differ in
   `Tpc`, `Ppc`, `Zpc`). Native `Cubic::pseudo_critical` solves the exact
   mixture `(m1, m2)` critical point for both `SW` and `PT` and is invariant
   under component permutation.
7. `src/single_phase.f90:706-707` (`TV_CalcFres` on `meos_idealmix`) and
   `src/single_phase.f90:1091-1098` (`TV_CalcFid`): `TV_CalcFres` aborts with
   `'Not possible to call Fres as a T-V function for meosNist_mix'`, and
   `TV_CalcFid` falls into `class default` (`Fideal_mix_SI`) instead of NIST
   `alpha0`. Native `ThermoModel::fideal_ne_tv` dispatches NIST `alpha0` for
   `MultiparameterIdealMixture`, while `fres_ne_tv` and `fres_vvv_tv` preserve
   fail-closed `Error::Unsupported`.
8. `src/single_phase.f90:727-729` (`TV_CalcFres` `F_VVV`): aborts with
   `'F_VVV only supported for pure cubical models'` for every non-cubic EOS.
   Native `ThermoModel::fres_vvv_tv` and `pressure_tv().d2p_dv2` provide
   analytic third volume derivatives across all 13 TV-capable EOS families
   (verified against centered finite differences across 27 model/variant
   configurations), while preserving `Error::Unsupported` for TP-only
   `LeeKesler` and `MultiparameterIdealMixture`.

See [residual-eos-completion.md](residual-eos-completion.md).
