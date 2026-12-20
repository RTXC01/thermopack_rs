//! Unified static-dispatch thermodynamic model engine (`ThermoEos` and `ThermoModel`).
//!
//! Ported from `src/eos.f90`, `src/eostv.f90`, `src/eos_container.f90`,
//! `src/eos_parameters.f90`, `src/eoslibinit.f90`, `src/single_phase.f90`,
//! `src/single_component.f90`, and `src/thermopack_var.f90`.
//!
//! Unlike the Fortran global active-model pointer (`p_active_model`), every
//! [`ThermoModel`] owns its parameters, component metadata, bounds, optional
//! apparent-composition mapping, and optional cubic fallback independently,
//! enabling concurrent evaluation across threads without global mutable state.
//!
//! Copyright thermotools and Contributors. Apache-2.0.

use crate::component::component;
use crate::cubic::{CUBIC_PARAMETER_REFERENCE_LEN, truncate_parameter_reference};
use std::borrow::Cow;

use crate::eosdata::{
    EosDescriptor, EosFamily, EosId, PhaseDiscriminationMethod, PhaseFlag, PropertyContribution,
    lookup_eos_descriptor,
};
use crate::error::positive;
use crate::helmholtz::HelmholtzDerivatives;
use crate::ideal_eos::{
    IdealEos, ideal_enthalpy_mix, ideal_entropy_tp_mix, ideal_helmholtz_tvn, normalize_composition,
    sideal_vn,
};
use crate::{
    AlphaCorrelation, ApparentComposition, Component, Cpa, CpaCubicKind, CpaOptions, Cubic,
    CubicKind, Error, ExtCsp, ExtCspOptions, ExtCspReferenceKind, FlashResult, IdealGas, LeeKesler,
    LennardJonesKind, LjUfPotential, LjsBh, LjsUf, LjsUv, LjsWca, MbwrFluid, MbwrKind, MixingRule,
    Multiparameter, MultiparameterIdealMixture, PcSaft, PcSaftKind, PcSaftOptions, Pets, Phase,
    PseudoCritical, R, Result, SaftVrMie,
};

/// Default lower temperature solver bound (K) (`thermopack_var::tpTmin`).
pub const DEFAULT_T_MIN: f64 = 80.0;
/// Default upper temperature solver bound (K) (`thermopack_var::tpTmax`).
pub const DEFAULT_T_MAX: f64 = 999.0;
/// Default lower pressure solver bound (Pa) (`thermopack_var::tpPmin`).
pub const DEFAULT_P_MIN: f64 = 10.0;
/// Default upper pressure solver bound (Pa) (`thermopack_var::tpPmax`).
pub const DEFAULT_P_MAX: f64 = 1.0e8;

/// Parse a comma- or whitespace-separated component string (`compdata::initCompList`).
pub fn parse_component_list(comp_string: &str) -> Result<Vec<&str>> {
    let list: Vec<&str> = comp_string
        .split(|c: char| c == ',' || c.is_whitespace())
        .map(str::trim)
        .filter(|s| !s.is_empty())
        .collect();
    if list.is_empty() {
        return Err(Error::InvalidInput("at least one component required"));
    }
    Ok(list)
}

/// Pure-component critical metadata returned by [`ThermoModel::critical_param`].
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct CriticalParam {
    /// Critical temperature (K).
    pub tc: f64,
    /// Critical pressure (Pa).
    pub pc: f64,
    /// Acentric factor (-).
    pub acf: f64,
    /// Critical molar volume `Zc * R * Tc / Pc` (m^3/mol).
    pub vc: f64,
    /// Normal boiling point (K).
    pub tnb: f64,
}

/// Extensive TV pressure and analytical `(T, V, n)` derivatives (`eostv::pressure`).
#[derive(Debug, Clone, PartialEq)]
pub struct TvPressure {
    /// Pressure (Pa).
    pub pressure: f64,
    /// `(dP / dT)_{V,n}` [Pa / K].
    pub dp_dt: f64,
    /// `(dP / dV)_{T,n}` [Pa / m^3].
    pub dp_dv: f64,
    /// `(dP / dn_i)_{T,V}` [Pa / mol].
    pub dp_dn: Vec<f64>,
    /// Optional `(d^2P / dV^2)_{T,n}` [Pa / m^6] (available for all TV-capable EOS families).
    pub d2p_dv2: Option<f64>,
}

/// Extensive TV scalar property (`U`, `A`, `S`, `H`) and its `(T, V, n)` derivatives.
#[derive(Debug, Clone, PartialEq)]
pub struct TvProperty {
    /// Extensive property value (`U, A, H` in J; `S` in J/K).
    pub value: f64,
    /// Temperature derivative at fixed `(V, n)`.
    pub dt: f64,
    /// Volume derivative at fixed `(T, n)`.
    pub dv: f64,
    /// Mole-number derivatives at fixed `(T, V)`.
    pub dn: Vec<f64>,
}

/// Chemical potential and `(T, V, n)` derivatives (`eostv::chemical_potential_tv`).
#[derive(Debug, Clone, PartialEq)]
pub struct TvChemicalPotential {
    /// Chemical potential `mu_i` [J/mol].
    pub mu: Vec<f64>,
    /// `(d mu_i / dT)_{V,n}` [J / (mol K)].
    pub dmu_dt: Vec<f64>,
    /// `(d mu_i / dV)_{T,n}` [J / (mol m^3)].
    pub dmu_dv: Vec<f64>,
    /// `(d mu_i / dn_j)_{T,V}` [J / mol^2], row-major `nc * nc`.
    pub dmu_dn: Vec<f64>,
}

/// Logarithm of component fugacity `ln(f_i)` and `(T, V, n)` derivatives (`eostv::thermo_tv`).
#[derive(Debug, Clone, PartialEq)]
pub struct TvFugacity {
    /// `ln(f_i)` matching `eostv::thermo_tv` (`F_res,n_i + ln(n_i R T / V)`).
    pub ln_f: Vec<f64>,
    /// `(d ln f_i / dT)_{V,n}` [1/K].
    pub dlnf_dt: Vec<f64>,
    /// `(d ln f_i / dV)_{T,n}` [1/m^3].
    pub dlnf_dv: Vec<f64>,
    /// `(d ln f_i / dn_j)_{T,V}` [1/mol], row-major `nc * nc`.
    pub dlnf_dn: Vec<f64>,
}

/// TP scalar property (`Z`, `v`, `rho`, `H`, `S`, `G`) and its `(T, P, n)` derivatives.
#[derive(Debug, Clone, PartialEq)]
pub struct TpScalar {
    /// Scalar value.
    pub value: f64,
    /// Temperature derivative at fixed `(P, n)`.
    pub dt: f64,
    /// Pressure derivative at fixed `(T, n)`.
    pub dp: f64,
    /// Mole-number derivatives at fixed `(T, P)` (empty when unavailable for an EOS/mode).
    pub dn: Vec<f64>,
}

/// Logarithmic fugacity coefficients and `(T, P, n)` derivatives (`eos::thermo`, `eostv::thermo_tvp`).
#[derive(Debug, Clone, PartialEq)]
pub struct TpFugacityResult {
    /// `ln(phi_i)` [-].
    pub ln_phi: Vec<f64>,
    /// `(d ln phi_i / dT)_{P,n}` [1/K].
    pub dlnphi_dt: Vec<f64>,
    /// `(d ln phi_i / dP)_{T,n}` [1/Pa].
    pub dlnphi_dp: Vec<f64>,
    /// `(d ln phi_i / dn_j)_{T,P}` [1/mol], row-major `nc * nc`.
    pub dlnphi_dn: Vec<f64>,
    /// Molar/total volume [m^3/mol] or [m^3] used to evaluate the state.
    pub volume: f64,
    /// Resolved phase flag (`LIQPH`, `VAPPH`, or `SINGLEPH` for `MINGIBBSPH`).
    pub phase_found: PhaseFlag,
}

/// Borrowed single- or two-phase state specification shared by `eos::twoPhase*`,
/// `state_functions`, and `speed_of_sound`.
#[derive(Debug, Clone, Copy)]
pub struct TwoPhaseState<'a> {
    /// Temperature (K).
    pub temperature: f64,
    /// Pressure (Pa).
    pub pressure: f64,
    /// Overall molar composition `z`.
    pub feed: &'a [f64],
    /// Vapor molar fraction `beta_V` [-].
    pub beta_v: f64,
    /// Liquid molar fraction `beta_L` [-].
    pub beta_l: f64,
    /// Liquid molar composition `x` (phase 1 in `state_functions`).
    pub x: &'a [f64],
    /// Vapor molar composition `y` (phase 2 in `state_functions`).
    pub y: &'a [f64],
    /// Overall phase flag (`TwoPhase`, `Liquid`, `Vapor`, `Single`).
    pub phase: PhaseFlag,
    /// Optional explicit phase flags `[phase_x, phase_y]` for two-phase evaluations
    /// (defaults to `[Phase::Liquid, Phase::Vapor]`).
    pub phase_overrides: Option<[Phase; 2]>,
}

impl<'a> TwoPhaseState<'a> {
    /// Construct from a converged [`FlashResult`].
    pub fn from_flash(flash: &'a FlashResult) -> Self {
        Self {
            temperature: flash.temperature,
            pressure: flash.pressure,
            feed: &flash.feed,
            beta_v: flash.vapor_fraction,
            beta_l: flash.liquid_fraction,
            x: &flash.liquid,
            y: &flash.vapor,
            phase: PhaseFlag::from(flash.phase),
            phase_overrides: None,
        }
    }

    /// Construct a single-phase state view.
    pub fn single_phase(
        temperature: f64,
        pressure: f64,
        feed: &'a [f64],
        phase: PhaseFlag,
    ) -> Self {
        let (beta_v, beta_l) = if phase == PhaseFlag::Vapor {
            (1.0, 0.0)
        } else {
            (0.0, 1.0)
        };
        Self {
            temperature,
            pressure,
            feed,
            beta_v,
            beta_l,
            x: feed,
            y: feed,
            phase,
            phase_overrides: None,
        }
    }

    /// Return the `[phase_x, phase_y]` root choices for two-phase calls.
    #[inline]
    pub fn two_phase_roots(&self) -> [Phase; 2] {
        self.phase_overrides
            .unwrap_or([Phase::Liquid, Phase::Vapor])
    }
}

/// Options for [`ThermoModel::init_cubic`].
#[derive(Debug, Clone, Copy)]
pub struct CubicInitOptions<'a> {
    /// Mixing rule string (`"vdW"`, `"Classic"`, `"HV1"`, `"HV2"`, `"NRTL"`, `"UNIFAC"`, `"UMR"`, `"VTPR"`, `"WS"`, `"HVWS"`).
    pub mixing: &'a str,
    /// Alpha correlation string (`"Classic"`, `"Twu"`, `"MC"`, `"Soave"`, `"PR"`, `"RK"`, `"VDW"`, ...).
    pub alpha: &'a str,
    /// Parameter reference string (`"DEFAULT"`, `"tcPR/DEFAULT"`, `"QuantumCubic/tcPR/DEFAULT"`, ...).
    pub parameter_reference: &'a str,
    /// Whether Peneloux volume translation is enabled.
    pub volume_shift: bool,
}

impl Default for CubicInitOptions<'_> {
    fn default() -> Self {
        Self {
            mixing: "vdW",
            alpha: "Classic",
            parameter_reference: "DEFAULT",
            volume_shift: false,
        }
    }
}

/// Options mirroring `eoslibinit::init_thermo`.
#[derive(Debug, Clone, Copy)]
pub struct ThermoInitOptions<'a> {
    /// EOS label (e.g. `"PR"`, `"SRK"`, `"VDW"`, `"CPA-SRK"`, `"PC-SAFT"`, `"SAFT-VR-MIE"`, `"LK"`, `"CSP-SRK"`, `"NIST_MEOS"`, `"MBWR32"`, `"PETS"`, `"LJS-BH"`, `"IDEAL"`).
    pub eos: &'a str,
    /// Mixing rule string (used by cubic, CPA, ExtCSP).
    pub mixing: &'a str,
    /// Alpha correlation string (used by cubic, CPA, ExtCSP).
    pub alpha: &'a str,
    /// Comma- or whitespace-separated component list.
    pub components: &'a str,
    /// Maximum number of phases (`nphases`).
    pub nphases: usize,
    /// Optional undefined single-phase liquid/vapor discrimination method.
    pub liq_vap_discr_method: Option<PhaseDiscriminationMethod>,
    /// Optional CSP reference EOS (`"NIST_MEOS"`, `"MBWR32"`, `"MBWR19"`, `"SRK"`, `"PR"`).
    pub csp_eos: Option<&'a str>,
    /// Optional CSP reference component (default `"C3"`).
    pub csp_ref_comp: Option<&'a str>,
    /// Optional interaction parameter reference.
    pub kij_ref: Option<&'a str>,
    /// Optional alpha parameter reference.
    pub alpha_ref: Option<&'a str>,
    /// Optional SAFT/CPA parameter reference.
    pub saft_ref: Option<&'a str>,
    /// Optional inverse covolume mixing exponent `s = b_exponent` (`s > 0`, e.g. `4/3`).
    pub b_exponent: Option<f64>,
    /// Optional ideal-gas heat capacity correlation override (`cptype`).
    pub cp_type: Option<u8>,
}

impl<'a> ThermoInitOptions<'a> {
    /// Create `init_thermo` options with standard ThermoPack defaults (`mixing="Classic"`, `alpha="Classic"`, `nphases=2`).
    pub fn new(eos: &'a str, components: &'a str) -> Self {
        Self {
            eos,
            mixing: "Classic",
            alpha: "Classic",
            components,
            nphases: 2,
            liq_vap_discr_method: None,
            csp_eos: None,
            csp_ref_comp: None,
            kij_ref: None,
            alpha_ref: None,
            saft_ref: None,
            b_exponent: None,
            cp_type: None,
        }
    }
}

/// Unified static-dispatch equation-of-state enum wrapping every native Rust EOS family.
///
/// All variants are boxed to keep stack size small and uniform while preserving
/// zero-vtable static `match` dispatch.
#[derive(Debug, Clone)]
#[non_exhaustive]
pub enum ThermoEos {
    /// Two-parameter cubic EOS (`PR`, `SRK`, `RK`, `VDW`, translated, quantum, GE/WS/UNIFAC/UMR/VTPR).
    Cubic(Box<Cubic>),
    /// Cubic-Plus-Association EOS (`CPA-SRK`, `CPA-PR`).
    Cpa(Box<Cpa>),
    /// Perturbed-Chain SAFT family (`PC-SAFT`, `sPC-SAFT`, `PCP-SAFT`, `sPCP-SAFT`).
    PcSaft(Box<PcSaft>),
    /// SAFT-VR Mie and quantum SAFT-VRQ Mie.
    SaftVrMie(Box<SaftVrMie>),
    /// Lee-Kesler corresponding states EOS (`LK`, TP-only).
    LeeKesler(Box<LeeKesler>),
    /// Extended Corresponding States Principle (`CSP-SRK`, `CSP-PR`).
    ExtCsp(Box<ExtCsp>),
    /// Pure-fluid multiparameter EOS (`NIST_MEOS`, `LJ_MEOS`, `LJTS_MEOS`, reduced LJTS).
    Multiparameter(Box<Multiparameter>),
    /// Residual TP ideal mixture of NIST multiparameter EOS (`NIST_MEOS_MIX`, TP-residual-only).
    MultiparameterIdealMixture(Box<MultiparameterIdealMixture>),
    /// Pure-fluid MBWR-19 / MBWR-32 caloric EOS (`MBWR19`, `MBWR32`).
    Mbwr(Box<MbwrFluid>),
    /// PeTS equation of state (`PETS`).
    Pets(Box<Pets>),
    /// Lennard-Jones splined Barker-Henderson perturbation EOS (`LJS-BH`).
    LjsBh(Box<LjsBh>),
    /// Lennard-Jones splined Weeks-Chandler-Andersen perturbation EOS (`LJS-WCA`).
    LjsWca(Box<LjsWca>),
    /// Lennard-Jones splined UV perturbation EOS (`LJS-UV`).
    LjsUv(Box<LjsUv>),
    /// Lennard-Jones / splined UF perturbation EOS (`LJS-UF`, `LJ-UF`).
    LjsUf(Box<LjsUf>),
    /// Ideal-gas mixture EOS (`IDEAL`).
    Ideal(Box<IdealEos>),
}

impl ThermoEos {
    /// Canonical [`EosId`] corresponding to this variant and its configuration.
    ///
    /// Note: Fortran's `src/eosdata.f90` defines no separate sub-index for Redlich–Kwong
    /// (`RK`), storing it as `cbSRK` (`EosId::Srk`) with the RK alpha correlation.
    /// Inspect `self.as_cubic().map(Cubic::kind)` to distinguish `CubicKind::RedlichKwong`
    /// from `CubicKind::SoaveRedlichKwong`.
    pub fn eos_id(&self) -> EosId {
        match self {
            Self::Cubic(m) => match m.kind() {
                CubicKind::PengRobinson => EosId::Pr,
                CubicKind::SoaveRedlichKwong | CubicKind::RedlichKwong => EosId::Srk,
                CubicKind::VanDerWaals => EosId::Vdw,
                CubicKind::SchmidtWenzel => EosId::Sw,
                CubicKind::PatelTeja => EosId::Pt,
            },
            Self::Cpa(m) => match m.cubic_kind() {
                CpaCubicKind::Srk => EosId::CpaSrk,
                CpaCubicKind::Pr => EosId::CpaPr,
            },
            Self::PcSaft(m) => match m.kind() {
                PcSaftKind::PcSaft => EosId::PcSaft,
                PcSaftKind::SPcSaft => EosId::SpcSaft,
                PcSaftKind::PcpSaft => EosId::PcpSaft,
                PcSaftKind::SPcpSaft => EosId::SpcpSaft,
            },
            Self::SaftVrMie(_) => EosId::SaftVrMie,
            Self::LeeKesler(_) => EosId::Lk,
            Self::ExtCsp(m) => match m.shape_eos().kind() {
                CubicKind::PengRobinson => EosId::CspPr,
                _ => EosId::CspSrk,
            },
            Self::Multiparameter(m) => match m.lennard_jones_parameters() {
                Some(lj) if lj.kind == LennardJonesKind::TruncatedShifted => EosId::LjtsMeos,
                Some(_) => EosId::LjMeos,
                None if m.gas_constant() == 1.0 => EosId::LjtsMeos,
                None => EosId::NistMeos,
            },
            Self::MultiparameterIdealMixture(_) => EosId::NistMeosMix,
            Self::Mbwr(m) => match m.mbwr().kind() {
                MbwrKind::Bender19 => EosId::Mbwr19,
                MbwrKind::Mbwr32 => EosId::Mbwr32,
            },
            Self::Pets(_) => EosId::Pets,
            Self::LjsBh(_) => EosId::LjsBh,
            Self::LjsWca(_) => EosId::LjsWca,
            Self::LjsUv(_) => EosId::LjsUv,
            Self::LjsUf(m) => match m.potential() {
                LjUfPotential::LennardJonesSplined => EosId::LjsUf,
                LjUfPotential::LennardJones => EosId::LjUf,
            },
            Self::Ideal(_) => EosId::Ideal,
        }
    }

    /// Top-level [`EosFamily`].
    #[inline]
    pub fn family(&self) -> EosFamily {
        self.eos_id().family()
    }

    /// Number of real EOS components (`nce`).
    pub fn num_real_components(&self) -> usize {
        match self {
            Self::Cubic(m) => m.components().len(),
            Self::Cpa(m) => m.num_components(),
            Self::PcSaft(m) => m.num_components(),
            Self::SaftVrMie(m) => m.num_components(),
            Self::LeeKesler(m) => m.components().len(),
            Self::ExtCsp(m) => m.components().len(),
            Self::Multiparameter(_)
            | Self::Mbwr(_)
            | Self::Pets(_)
            | Self::LjsBh(_)
            | Self::LjsWca(_)
            | Self::LjsUv(_)
            | Self::LjsUf(_) => 1,
            Self::MultiparameterIdealMixture(m) => m.component_count(),
            Self::Ideal(m) => m.num_components(),
        }
    }

    /// Whether the EOS supports extensive `(T, V, n)` reduced residual Helmholtz evaluation (`TV_CalcFres`).
    #[inline]
    pub fn supports_tv_helmholtz(&self) -> bool {
        !matches!(
            self,
            Self::LeeKesler(_) | Self::MultiparameterIdealMixture(_)
        )
    }

    /// Borrow underlying [`Cubic`] when active.
    pub fn as_cubic(&self) -> Option<&Cubic> {
        match self {
            Self::Cubic(m) => Some(m),
            _ => None,
        }
    }
    /// Mutably borrow underlying [`Cubic`] when active.
    pub fn as_cubic_mut(&mut self) -> Option<&mut Cubic> {
        match self {
            Self::Cubic(m) => Some(m),
            _ => None,
        }
    }
    /// Borrow underlying [`Cpa`] when active.
    pub fn as_cpa(&self) -> Option<&Cpa> {
        match self {
            Self::Cpa(m) => Some(m),
            _ => None,
        }
    }
    /// Borrow underlying [`PcSaft`] when active.
    pub fn as_pcsaft(&self) -> Option<&PcSaft> {
        match self {
            Self::PcSaft(m) => Some(m),
            _ => None,
        }
    }
    /// Borrow underlying [`SaftVrMie`] when active.
    pub fn as_saftvrmie(&self) -> Option<&SaftVrMie> {
        match self {
            Self::SaftVrMie(m) => Some(m),
            _ => None,
        }
    }
    /// Borrow underlying [`LeeKesler`] when active.
    pub fn as_lee_kesler(&self) -> Option<&LeeKesler> {
        match self {
            Self::LeeKesler(m) => Some(m),
            _ => None,
        }
    }
    /// Borrow underlying [`ExtCsp`] when active.
    pub fn as_extcsp(&self) -> Option<&ExtCsp> {
        match self {
            Self::ExtCsp(m) => Some(m),
            _ => None,
        }
    }
    /// Borrow underlying [`Multiparameter`] when active.
    pub fn as_multiparameter(&self) -> Option<&Multiparameter> {
        match self {
            Self::Multiparameter(m) => Some(m),
            _ => None,
        }
    }
    /// Borrow underlying [`MultiparameterIdealMixture`] when active.
    pub fn as_multiparameter_ideal_mixture(&self) -> Option<&MultiparameterIdealMixture> {
        match self {
            Self::MultiparameterIdealMixture(m) => Some(m),
            _ => None,
        }
    }
    /// Borrow underlying [`MbwrFluid`] when active.
    pub fn as_mbwr(&self) -> Option<&MbwrFluid> {
        match self {
            Self::Mbwr(m) => Some(m),
            _ => None,
        }
    }
    /// Borrow underlying [`Pets`] when active.
    pub fn as_pets(&self) -> Option<&Pets> {
        match self {
            Self::Pets(m) => Some(m),
            _ => None,
        }
    }
    /// Borrow underlying [`LjsBh`] when active.
    pub fn as_ljs_bh(&self) -> Option<&LjsBh> {
        match self {
            Self::LjsBh(m) => Some(m),
            _ => None,
        }
    }
    /// Borrow underlying [`LjsWca`] when active.
    pub fn as_ljs_wca(&self) -> Option<&LjsWca> {
        match self {
            Self::LjsWca(m) => Some(m),
            _ => None,
        }
    }
    /// Borrow underlying [`LjsUv`] when active.
    pub fn as_ljs_uv(&self) -> Option<&LjsUv> {
        match self {
            Self::LjsUv(m) => Some(m),
            _ => None,
        }
    }
    /// Borrow underlying [`LjsUf`] when active.
    pub fn as_ljs_uf(&self) -> Option<&LjsUf> {
        match self {
            Self::LjsUf(m) => Some(m),
            _ => None,
        }
    }
    /// Borrow underlying [`IdealEos`] when active.
    pub fn as_ideal(&self) -> Option<&IdealEos> {
        match self {
            Self::Ideal(m) => Some(m),
            _ => None,
        }
    }
}

impl From<Cubic> for ThermoEos {
    fn from(v: Cubic) -> Self {
        Self::Cubic(Box::new(v))
    }
}
impl From<Cpa> for ThermoEos {
    fn from(v: Cpa) -> Self {
        Self::Cpa(Box::new(v))
    }
}
impl From<PcSaft> for ThermoEos {
    fn from(v: PcSaft) -> Self {
        Self::PcSaft(Box::new(v))
    }
}
impl From<SaftVrMie> for ThermoEos {
    fn from(v: SaftVrMie) -> Self {
        Self::SaftVrMie(Box::new(v))
    }
}
impl From<LeeKesler> for ThermoEos {
    fn from(v: LeeKesler) -> Self {
        Self::LeeKesler(Box::new(v))
    }
}
impl From<ExtCsp> for ThermoEos {
    fn from(v: ExtCsp) -> Self {
        Self::ExtCsp(Box::new(v))
    }
}
impl From<Multiparameter> for ThermoEos {
    fn from(v: Multiparameter) -> Self {
        Self::Multiparameter(Box::new(v))
    }
}
impl From<MultiparameterIdealMixture> for ThermoEos {
    fn from(v: MultiparameterIdealMixture) -> Self {
        Self::MultiparameterIdealMixture(Box::new(v))
    }
}
impl From<MbwrFluid> for ThermoEos {
    fn from(v: MbwrFluid) -> Self {
        Self::Mbwr(Box::new(v))
    }
}
impl From<Pets> for ThermoEos {
    fn from(v: Pets) -> Self {
        Self::Pets(Box::new(v))
    }
}
impl From<LjsBh> for ThermoEos {
    fn from(v: LjsBh) -> Self {
        Self::LjsBh(Box::new(v))
    }
}
impl From<LjsWca> for ThermoEos {
    fn from(v: LjsWca) -> Self {
        Self::LjsWca(Box::new(v))
    }
}
impl From<LjsUv> for ThermoEos {
    fn from(v: LjsUv) -> Self {
        Self::LjsUv(Box::new(v))
    }
}
impl From<LjsUf> for ThermoEos {
    fn from(v: LjsUf) -> Self {
        Self::LjsUf(Box::new(v))
    }
}
impl From<IdealEos> for ThermoEos {
    fn from(v: IdealEos) -> Self {
        Self::Ideal(Box::new(v))
    }
}

/// Complete, self-contained ThermoPack thermodynamic model engine.
///
/// Replaces Fortran's global `thermo_model` / `p_active_model` with an owned,
/// thread-safe container dispatching statically over [`ThermoEos`].
#[derive(Debug, Clone)]
pub struct ThermoModel {
    eos: ThermoEos,
    eos_id: EosId,
    components: Vec<Component>,
    ljs_ideal: Option<IdealGas>,
    nph: usize,
    liq_vap_discr_method: PhaseDiscriminationMethod,
    robustness_level: i32,
    t_min: f64,
    t_max: f64,
    p_min: f64,
    p_max: f64,
    apparent: Option<ApparentComposition>,
    alternative_cubic: Option<Box<Cubic>>,
}

impl ThermoModel {
    /// Wrap an already constructed EOS into a [`ThermoModel`].
    pub fn from_eos(eos: impl Into<ThermoEos>) -> Result<Self> {
        let eos = eos.into();
        let eos_id = eos.eos_id();
        let components = extract_components(&eos)?;
        let ljs_ideal = match &eos {
            ThermoEos::LjsBh(_)
            | ThermoEos::LjsWca(_)
            | ThermoEos::LjsUv(_)
            | ThermoEos::LjsUf(_) => {
                // Matches lj_splined.f90:635-637 & 1105-1107: monatomic Cp/R = 2.5
                // set after set_reference_energies (without recomputing href/sref).
                let mut id = IdealGas::new(&components[0])?;
                id.set_heat_capacity(8, &[2.5])?;
                Some(id)
            }
            _ => None,
        };
        let nph = match &eos {
            ThermoEos::Ideal(_) => 1,
            ThermoEos::Pets(_)
            | ThermoEos::LjsBh(_)
            | ThermoEos::LjsWca(_)
            | ThermoEos::LjsUv(_)
            | ThermoEos::LjsUf(_) => 2,
            _ => 3,
        };
        let alternative_cubic = if eos_id.need_alternative_eos() {
            let names: Vec<&str> = components.iter().map(|c| c.ident).collect();
            Cubic::new(CubicKind::SoaveRedlichKwong, &names)
                .ok()
                .map(Box::new)
        } else {
            None
        };
        let (t_min, t_max) = match &eos {
            ThermoEos::Cubic(c) => c.temperature_bounds(),
            _ => (DEFAULT_T_MIN, DEFAULT_T_MAX),
        };
        Ok(Self {
            eos,
            eos_id,
            components,
            ljs_ideal,
            nph,
            liq_vap_discr_method: PhaseDiscriminationMethod::PseudoCritMolarVolume,
            robustness_level: 0,
            t_min,
            t_max,
            p_min: DEFAULT_P_MIN,
            p_max: DEFAULT_P_MAX,
            apparent: None,
            alternative_cubic,
        })
    }

    // -------------------------------------------------------------------------
    // eoslibinit constructors
    // -------------------------------------------------------------------------

    /// Generic ThermoPack initializer mirroring `eoslibinit::init_thermo`.
    pub fn init_thermo(options: ThermoInitOptions<'_>) -> Result<Self> {
        if options.nphases == 0 {
            return Err(Error::InvalidInput("nphases must be at least 1"));
        }
        let comps = parse_component_list(options.components)?;
        let eos_trim = options.eos.trim();
        let eos_upper = eos_trim.to_ascii_uppercase();

        let mut model = if eos_upper == "RK" {
            let alpha_corr = if options.alpha.trim().eq_ignore_ascii_case("CLASSIC") {
                AlphaCorrelation::RedlichKwong
            } else {
                AlphaCorrelation::from_name(options.alpha)?
            };
            let mixing_rule = parse_mixing_rule(options.mixing)?;
            let alpha_ref = options.alpha_ref.unwrap_or("DEFAULT");
            let kij_ref = options.kij_ref.unwrap_or("DEFAULT");
            let mut cubic = Cubic::with_thermo_references(
                CubicKind::RedlichKwong,
                &comps,
                mixing_rule,
                alpha_corr,
                alpha_ref,
                kij_ref,
                false,
            )?;
            if let Some(s) = options.b_exponent {
                cubic.set_b_exponent(s)?;
            }
            Self::from_eos(cubic)?
        } else if eos_upper == "SRK-PENELOUX" || eos_upper == "PR-PENELOUX" {
            let kind = if eos_upper.starts_with("PR") {
                CubicKind::PengRobinson
            } else {
                CubicKind::SoaveRedlichKwong
            };
            let mixing_rule = parse_mixing_rule(options.mixing)?;
            let alpha_corr = AlphaCorrelation::from_name(options.alpha)?;
            let alpha_ref = options.alpha_ref.unwrap_or("DEFAULT");
            let kij_ref = options.kij_ref.unwrap_or("DEFAULT");
            let mut cubic = Cubic::with_thermo_references(
                kind,
                &comps,
                mixing_rule,
                alpha_corr,
                alpha_ref,
                kij_ref,
                true,
            )?;
            if let Some(s) = options.b_exponent {
                cubic.set_b_exponent(s)?;
            }
            Self::from_eos(cubic)?
        } else {
            let desc = lookup_eos_descriptor(eos_trim).ok_or_else(|| {
                Error::UnsupportedDetail(format!("unknown equation of state: {eos_trim}"))
            })?;
            match desc.id {
                EosId::Srk | EosId::Pr | EosId::Vdw | EosId::Sw | EosId::Pt => {
                    let kind = match desc.id {
                        EosId::Pr => CubicKind::PengRobinson,
                        EosId::Srk => CubicKind::SoaveRedlichKwong,
                        EosId::Vdw => CubicKind::VanDerWaals,
                        EosId::Sw => CubicKind::SchmidtWenzel,
                        EosId::Pt => CubicKind::PatelTeja,
                        _ => unreachable!(),
                    };
                    let mixing_rule = parse_mixing_rule(options.mixing)?;
                    let alpha_corr = AlphaCorrelation::from_name(options.alpha)?;
                    let alpha_ref = options.alpha_ref.unwrap_or("DEFAULT");
                    let kij_ref = options.kij_ref.unwrap_or("DEFAULT");
                    let mut cubic = Cubic::with_thermo_references(
                        kind,
                        &comps,
                        mixing_rule,
                        alpha_corr,
                        alpha_ref,
                        kij_ref,
                        false,
                    )?;
                    if let Some(s) = options.b_exponent {
                        cubic.set_b_exponent(s)?;
                    }
                    Self::from_eos(cubic)?
                }
                EosId::Lk => Self::init_lee_kesler(options.components, options.kij_ref)?,
                EosId::CspSrk | EosId::CspPr => {
                    let sh_eos = if desc.id == EosId::CspPr { "PR" } else { "SRK" };
                    let ref_eos = options.csp_eos.unwrap_or("NIST_MEOS");
                    let ref_comp = options.csp_ref_comp.unwrap_or("C3");
                    Self::init_extcsp(
                        options.components,
                        sh_eos,
                        options.mixing,
                        options.alpha,
                        ref_eos,
                        ref_comp,
                        Some(options.alpha),
                        options.kij_ref,
                    )?
                }
                EosId::CpaSrk | EosId::CpaPr => {
                    let cb = if desc.id == EosId::CpaPr { "PR" } else { "SRK" };
                    Self::init_cpa(
                        options.components,
                        Some(cb),
                        Some(options.mixing),
                        Some(options.alpha),
                        options.saft_ref,
                    )?
                }
                EosId::PcSaft | EosId::SpcSaft | EosId::PcpSaft | EosId::SpcpSaft => {
                    let simplified = matches!(desc.id, EosId::SpcSaft | EosId::SpcpSaft);
                    let polar = matches!(desc.id, EosId::PcpSaft | EosId::SpcpSaft);
                    Self::init_pcsaft(options.components, options.saft_ref, simplified, polar)?
                }
                EosId::SaftVrMie => Self::init_saftvrmie(options.components, options.saft_ref)?,
                EosId::Mbwr19
                | EosId::Mbwr32
                | EosId::NistMeos
                | EosId::LjMeos
                | EosId::LjtsMeos
                | EosId::NistMeosMix => {
                    Self::init_multiparameter(options.components, desc.short_label, "DEFAULT")?
                }
                EosId::Pets => Self::init_pets(options.saft_ref)?,
                EosId::LjsBh => Self::init_ljs(Some("BH"), options.saft_ref)?,
                EosId::LjsWca => Self::init_ljs(Some("WCA"), options.saft_ref)?,
                EosId::LjsUv => Self::init_ljs(Some("UV"), options.saft_ref)?,
                EosId::LjsUf => Self::init_ljs(Some("UF"), options.saft_ref)?,
                EosId::LjUf => Self::init_lj(Some("UF"), options.saft_ref)?,
                EosId::Ideal => Self::init_ideal(options.components, options.kij_ref)?,
            }
        };

        model.nph = options.nphases;
        if let Some(method) = options.liq_vap_discr_method {
            model.liq_vap_discr_method = method;
        }
        if let Some(cp_type) = options.cp_type {
            let nce = model.num_real_components();
            for i in 0..nce {
                let ideal = model.ideal_gas_mut(i)?;
                let (_, coeffs) = ideal.heat_capacity_correlation();
                let coeffs = *coeffs;
                ideal.set_heat_capacity(cp_type, &coeffs)?;
            }
        }
        Ok(model)
    }

    /// Initialize a cubic EOS (`eoslibinit::init_cubic`).
    pub fn init_cubic(comps: &str, eos: &str, options: CubicInitOptions<'_>) -> Result<Self> {
        let names = parse_component_list(comps)?;
        let eos_upper = eos.trim().to_ascii_uppercase();
        let kind = match eos_upper.as_str() {
            "PR" => CubicKind::PengRobinson,
            "SRK" => CubicKind::SoaveRedlichKwong,
            "RK" => CubicKind::RedlichKwong,
            "VDW" => CubicKind::VanDerWaals,
            "SW" => CubicKind::SchmidtWenzel,
            "PT" => CubicKind::PatelTeja,
            _ => {
                return Err(Error::UnsupportedDetail(format!(
                    "unknown cubic EOS: {eos}"
                )));
            }
        };

        let mixing_rule = parse_mixing_rule(options.mixing)?;
        let parameter_reference = truncate_parameter_reference(
            options.parameter_reference,
            CUBIC_PARAMETER_REFERENCE_LEN,
        );
        let reference_upper = parameter_reference.to_ascii_uppercase();
        let is_quantum = reference_upper.contains("QUANTUMCUBIC");
        let is_tcpr = reference_upper.contains("TCPR");

        let alpha_corr = if is_quantum || is_tcpr {
            AlphaCorrelation::Twu
        } else if kind == CubicKind::RedlichKwong
            && options.alpha.trim().eq_ignore_ascii_case("CLASSIC")
        {
            AlphaCorrelation::RedlichKwong
        } else {
            AlphaCorrelation::from_name(options.alpha)?
        };
        let cubic = Cubic::with_init_cubic_references(
            kind,
            &names,
            mixing_rule,
            alpha_corr,
            parameter_reference,
            options.volume_shift,
        )?;
        Self::from_eos(cubic)
    }

    /// Initialize a cubic EOS with user-specified pseudo-components (`eoslibinit::init_cubic_pseudo`).
    #[allow(clippy::too_many_arguments)]
    pub fn init_cubic_pseudo(
        comps: &str,
        eos: &str,
        tc_list: &[f64],
        pc_list: &[f64],
        acf_list: &[f64],
        mw_list: Option<&[f64]>,
    ) -> Result<Self> {
        let names = parse_component_list(comps)?;
        let kind = match eos.trim().to_ascii_uppercase().as_str() {
            "PR" => CubicKind::PengRobinson,
            "SRK" => CubicKind::SoaveRedlichKwong,
            "RK" => CubicKind::RedlichKwong,
            "VDW" => CubicKind::VanDerWaals,
            "SW" => CubicKind::SchmidtWenzel,
            "PT" => CubicKind::PatelTeja,
            _ => {
                return Err(Error::UnsupportedDetail(format!(
                    "unknown cubic EOS: {eos}"
                )));
            }
        };
        let cubic = Cubic::new_pseudo(kind, &names, tc_list, pc_list, acf_list, mw_list)?;
        Self::from_eos(cubic)
    }

    /// Initialize translated-consistent Peng-Robinson (`eoslibinit::init_tcPR`).
    pub fn init_tc_pr(
        comps: &str,
        mixing: Option<&str>,
        parameter_ref: Option<&str>,
    ) -> Result<Self> {
        let combined = match parameter_ref {
            Some(r) if !r.trim().is_empty() => format!("{}/tcPR/DEFAULT", r.trim()),
            _ => "tcPR/DEFAULT".to_owned(),
        };
        Self::init_cubic(
            comps,
            "PR",
            CubicInitOptions {
                mixing: mixing.unwrap_or("vdW"),
                alpha: "TWU",
                parameter_reference: &combined,
                volume_shift: true,
            },
        )
    }

    /// Initialize Quantum Cubic Peng-Robinson (`eoslibinit::init_quantum_cubic`).
    pub fn init_quantum_cubic(comps: &str, mixing: Option<&str>) -> Result<Self> {
        let names = parse_component_list(comps)?;
        let mix = mixing.unwrap_or("vdW");
        if parse_mixing_rule(mix)? != MixingRule::VdW {
            return Err(Error::Unsupported(
                "QuantumCubic currently supports classic vdW mixing",
            ));
        }
        Self::from_eos(Cubic::quantum(&names)?)
    }

    /// Initialize VTPR group-contribution cubic EOS (`complexmodelinit::init_VTPR`).
    pub fn init_vtpr(comps: &str) -> Result<Self> {
        let names = parse_component_list(comps)?;
        Self::from_eos(crate::init_vtpr(&names)?)
    }

    /// Initialize UMR-PRU group-contribution cubic EOS (`complexmodelinit::init_UMR`).
    pub fn init_umr(comps: &str) -> Result<Self> {
        let names = parse_component_list(comps)?;
        Self::from_eos(crate::init_umr(&names)?)
    }

    /// Initialize Cubic-Plus-Association EOS (`eoslibinit::init_cpa`).
    pub fn init_cpa(
        comps: &str,
        eos: Option<&str>,
        mixing: Option<&str>,
        alpha: Option<&str>,
        parameter_reference: Option<&str>,
    ) -> Result<Self> {
        let names = parse_component_list(comps)?;
        let cubic_kind = match eos.unwrap_or("SRK").trim().to_ascii_uppercase().as_str() {
            "SRK" | "CPA-SRK" => CpaCubicKind::Srk,
            "PR" | "CPA-PR" => CpaCubicKind::Pr,
            other => {
                return Err(Error::UnsupportedDetail(format!(
                    "unsupported CPA cubic base EOS: {other}"
                )));
            }
        };
        let mixing_rule = parse_mixing_rule(mixing.unwrap_or("Classic"))?;
        let alpha_corr = match alpha {
            Some(a) => Some(AlphaCorrelation::from_name(a)?),
            None => None,
        };
        let cpa = Cpa::with_cpa_options(
            &names,
            CpaOptions {
                cubic_kind,
                mixing_rule,
                alpha: alpha_corr,
                parameter_reference,
                ..CpaOptions::default()
            },
        )?;
        Self::from_eos(cpa)
    }

    /// Initialize PC-SAFT / sPC-SAFT / PCP-SAFT / sPCP-SAFT (`eoslibinit::init_pcsaft`).
    pub fn init_pcsaft(
        comps: &str,
        parameter_reference: Option<&str>,
        simplified: bool,
        polar: bool,
    ) -> Result<Self> {
        let names = parse_component_list(comps)?;
        let kind = match (simplified, polar) {
            (false, false) => PcSaftKind::PcSaft,
            (true, false) => PcSaftKind::SPcSaft,
            (false, true) => PcSaftKind::PcpSaft,
            (true, true) => PcSaftKind::SPcpSaft,
        };
        let model = PcSaft::with_options(
            &names,
            PcSaftOptions {
                kind,
                parameter_reference: parameter_reference.unwrap_or("DEFAULT"),
                enable_association: true,
                enable_polar: Some(polar),
                ..PcSaftOptions::default()
            },
        )?;
        Self::from_eos(model)
    }

    /// Initialize SAFT-VR Mie (`eoslibinit::init_saftvrmie`).
    pub fn init_saftvrmie(comps: &str, parameter_reference: Option<&str>) -> Result<Self> {
        let names = parse_component_list(comps)?;
        let model = match parameter_reference {
            Some(r) if !r.trim().is_empty() => SaftVrMie::new_with_options(&names, r)?,
            _ => SaftVrMie::new(&names)?,
        };
        Self::from_eos(model)
    }

    /// Initialize quantum-corrected SAFT-VRQ Mie (`eoslibinit::init_quantum_saftvrmie`).
    pub fn init_quantum_saftvrmie(
        comps: &str,
        feynman_hibbs_order: Option<u8>,
        additive_hs_ref: Option<bool>,
        parameter_reference: Option<&str>,
    ) -> Result<Self> {
        let names = parse_component_list(comps)?;
        let fh = feynman_hibbs_order.unwrap_or(1).min(2);
        let pref = parameter_reference.filter(|r| !r.trim().eq_ignore_ascii_case("DEFAULT"));
        let model =
            SaftVrMie::new_quantum_with_hs_ref(&names, fh, additive_hs_ref.unwrap_or(false), pref)?;
        Self::from_eos(model)
    }

    /// Initialize Extended Corresponding States Principle (`eoslibinit::init_extcsp`).
    #[allow(clippy::too_many_arguments)]
    pub fn init_extcsp(
        comps: &str,
        sh_eos: &str,
        sh_mixing: &str,
        sh_alpha: &str,
        ref_eos: &str,
        ref_comp: &str,
        ref_alpha: Option<&str>,
        parameter_ref: Option<&str>,
    ) -> Result<Self> {
        let names = parse_component_list(comps)?;
        let shape_eos = match sh_eos.trim().to_ascii_uppercase().as_str() {
            "SRK" | "CSP-SRK" => CubicKind::SoaveRedlichKwong,
            "PR" | "CSP-PR" => CubicKind::PengRobinson,
            other => {
                return Err(Error::UnsupportedDetail(format!(
                    "unsupported ExtCSP shape EOS: {other}"
                )));
            }
        };
        let shape_mixing = parse_mixing_rule(sh_mixing)?;
        let shape_alpha = AlphaCorrelation::from_name(sh_alpha)?;
        let ref_alpha_corr = match ref_alpha {
            Some(a) => AlphaCorrelation::from_name(a)?,
            None => AlphaCorrelation::Classic,
        };
        let reference_eos = match ref_eos.trim().to_ascii_uppercase().as_str() {
            "NIST_MEOS" | "MEOS" => ExtCspReferenceKind::NistMeos,
            "SRK" => ExtCspReferenceKind::Cubic {
                kind: CubicKind::SoaveRedlichKwong,
                alpha: ref_alpha_corr,
            },
            "PR" => ExtCspReferenceKind::Cubic {
                kind: CubicKind::PengRobinson,
                alpha: ref_alpha_corr,
            },
            "MBWR19" => ExtCspReferenceKind::Mbwr(MbwrKind::Bender19),
            "MBWR32" => ExtCspReferenceKind::Mbwr(MbwrKind::Mbwr32),
            other => {
                return Err(Error::UnsupportedDetail(format!(
                    "unsupported ExtCSP reference EOS: {other}"
                )));
            }
        };
        let model = ExtCsp::with_options(
            &names,
            ExtCspOptions {
                shape_eos,
                shape_mixing,
                shape_alpha,
                reference_component: ref_comp.trim(),
                reference_eos,
                parameter_reference: parameter_ref.unwrap_or("DEFAULT"),
                wong_sandler: None,
            },
        )?;
        Self::from_eos(model)
    }

    /// Initialize Lee-Kesler EOS (`eoslibinit::init_lee_kesler`).
    pub fn init_lee_kesler(comps: &str, parameter_reference: Option<&str>) -> Result<Self> {
        let names = parse_component_list(comps)?;
        let model = match parameter_reference {
            Some(r) if !r.trim().is_empty() => LeeKesler::new_with_reference(&names, r)?,
            _ => LeeKesler::new(&names)?,
        };
        Self::from_eos(model)
    }

    /// Initialize a multiparameter EOS (`eoslibinit::init_multiparameter`).
    ///
    /// Supports `NIST_MEOS`, `LJ_MEOS`, `LJTS_MEOS`, `MBWR19`, `MBWR32`, and
    /// `NIST_MEOS_MIX`. Reference states `"DEFAULT"`, `"IIR"`, `"NBP"`,
    /// `"ASHRAE"`, `"IDGAS"`, and `"TRIPLE_POINT"` are supported for NIST/LJ
    /// multiparameter models and `NIST_MEOS_MIX`; `MBWR19`/`MBWR32` use ideal-gas
    /// database references (`"DEFAULT"` only).
    pub fn init_multiparameter(comps: &str, meos: &str, ref_state: &str) -> Result<Self> {
        let names = parse_component_list(comps)?;
        let parsed_ref = crate::multiparameter::MeosReferenceState::from_name(ref_state)?;
        let meos_upper = meos.trim().to_ascii_uppercase();
        match meos_upper.as_str() {
            "NIST_MEOS" => {
                if names.len() != 1 {
                    return Err(Error::InvalidInput(
                        "NIST_MEOS only supports a single pure component",
                    ));
                }
                Self::from_eos(Multiparameter::with_reference_state(names[0], parsed_ref)?)
            }
            "LJ_MEOS" => {
                if names.len() != 1 {
                    return Err(Error::InvalidInput(
                        "LJ_MEOS only supports a single pure component",
                    ));
                }
                let mut m = Multiparameter::lennard_jones(names[0], LennardJonesKind::Full)?;
                m.set_reference_state(parsed_ref)?;
                Self::from_eos(m)
            }
            "LJTS_MEOS" => {
                if names.len() != 1 {
                    return Err(Error::InvalidInput(
                        "LJTS_MEOS only supports a single pure component",
                    ));
                }
                let mut m =
                    Multiparameter::lennard_jones(names[0], LennardJonesKind::TruncatedShifted)?;
                m.set_reference_state(parsed_ref)?;
                Self::from_eos(m)
            }
            "MBWR19" => {
                if names.len() != 1 {
                    return Err(Error::InvalidInput(
                        "MBWR19 only supports a single pure component",
                    ));
                }
                if parsed_ref != crate::multiparameter::MeosReferenceState::Default {
                    return Err(Error::Unsupported(
                        "non-DEFAULT MEOS reference states are only defined for NIST/LJ multiparameter models, not MBWR",
                    ));
                }
                Self::from_eos(MbwrFluid::new(MbwrKind::Bender19, names[0])?)
            }
            "MBWR32" => {
                if names.len() != 1 {
                    return Err(Error::InvalidInput(
                        "MBWR32 only supports a single pure component",
                    ));
                }
                if parsed_ref != crate::multiparameter::MeosReferenceState::Default {
                    return Err(Error::Unsupported(
                        "non-DEFAULT MEOS reference states are only defined for NIST/LJ multiparameter models, not MBWR",
                    ));
                }
                Self::from_eos(MbwrFluid::new(MbwrKind::Mbwr32, names[0])?)
            }
            "NIST_MEOS_MIX" => Self::from_eos(MultiparameterIdealMixture::with_reference_state(
                &names, parsed_ref,
            )?),
            _ => Err(Error::UnsupportedDetail(format!(
                "unknown multiparameter EOS: {meos}"
            ))),
        }
    }

    /// Initialize PeTS EOS (`eoslibinit::init_pets`).
    pub fn init_pets(_parameter_reference: Option<&str>) -> Result<Self> {
        Self::from_eos(Pets::new()?)
    }

    /// Initialize Lennard-Jones splined perturbation EOS (`eoslibinit::init_ljs`).
    ///
    /// `model` defaults to `"UV"`; accepts `"UV"`, `"BH"`, `"WCA"`, `"UF"`.
    pub fn init_ljs(model: Option<&str>, _parameter_reference: Option<&str>) -> Result<Self> {
        match model.unwrap_or("UV").trim().to_ascii_uppercase().as_str() {
            "UV" => Self::from_eos(LjsUv::new()),
            "BH" => Self::from_eos(LjsBh::new()),
            "WCA" => Self::from_eos(LjsWca::new()),
            "UF" => Self::from_eos(LjsUf::new(LjUfPotential::LennardJonesSplined)),
            other => Err(Error::UnsupportedDetail(format!(
                "unsupported LJS perturbation model: {other}"
            ))),
        }
    }

    /// Initialize full Lennard-Jones perturbation EOS (`eoslibinit::init_lj`).
    ///
    /// Accepts `"UF"`. `"UV"` (`"LJ-UV"`) is absent from upstream `eosdata.f90`
    /// and returns [`Error::Unsupported`].
    pub fn init_lj(model: Option<&str>, _parameter_reference: Option<&str>) -> Result<Self> {
        match model.unwrap_or("UV").trim().to_ascii_uppercase().as_str() {
            "UF" => Self::from_eos(LjsUf::new(LjUfPotential::LennardJones)),
            "UV" => Err(Error::Unsupported(
                "LJ-UV is not defined in ThermoPack eosdata",
            )),
            other => Err(Error::UnsupportedDetail(format!(
                "unsupported LJ perturbation model: {other}"
            ))),
        }
    }

    /// Initialize ideal-gas mixture EOS (`eoslibinit::init_ideal_eos`).
    pub fn init_ideal(comps: &str, parameter_reference: Option<&str>) -> Result<Self> {
        let names = parse_component_list(comps)?;
        let eos = match parameter_reference {
            Some(r) => IdealEos::with_reference(&names, r)?,
            None => IdealEos::new(&names)?,
        };
        Self::from_eos(eos)
    }

    // -------------------------------------------------------------------------
    // Metadata, bounds, configuration & ideal-gas accessors
    // -------------------------------------------------------------------------

    /// Underlying static-dispatch EOS.
    #[inline]
    pub fn eos(&self) -> &ThermoEos {
        &self.eos
    }

    /// Atomically replace the active EOS while rebuilding all EOS-dependent metadata
    /// (`eos_id`, `components`, `ljs_ideal`, `nph`, `alternative_cubic`, temperature bounds)
    /// and validating any active [`ApparentComposition`].
    ///
    /// When an apparent composition map is active, its stoichiometry columns are positional, so
    /// both the real-species count (`nce`) and ordered real-component identities (including
    /// reduced-vs-SI unit basis and pseudo-component parameters) must match the replacement EOS.
    /// Otherwise this returns [`Error::InvalidInput`] without modifying `self`. Callers changing
    /// species identity or ordering should call [`ThermoModel::clear_apparent`] before replacing
    /// the EOS and then attach a matching map via [`ThermoModel::set_apparent`].
    pub fn replace_eos(&mut self, eos: impl Into<ThermoEos>) -> Result<()> {
        let replacement = Self::from_eos(eos)?;
        if let Some(app) = &self.apparent {
            if app.nce() != replacement.components.len() {
                return Err(Error::InvalidInput(
                    "apparent composition real species count does not match replacement EOS",
                ));
            }
            let same_unit_basis =
                (self.gas_constant() == 1.0) == (replacement.gas_constant() == 1.0);
            // Critical metadata can be redefined without changing the active EOS.
            let active_components = extract_components(&self.eos)?;
            let same_identities = same_unit_basis
                && active_components.len() == replacement.components.len()
                && active_components
                    .iter()
                    .zip(&replacement.components)
                    .all(|(old, new)| {
                        old.ident == new.ident
                            && (old.ident != "PSEUDO"
                                || (old.molar_mass == new.molar_mass
                                    && old.critical_temperature == new.critical_temperature
                                    && old.critical_pressure == new.critical_pressure
                                    && old.acentric_factor == new.acentric_factor))
                    });
            if !same_identities {
                return Err(Error::InvalidInput(
                    "apparent composition real species identities do not match replacement EOS",
                ));
            }
        }
        self.eos = replacement.eos;
        self.eos_id = replacement.eos_id;
        self.components = replacement.components;
        self.ljs_ideal = replacement.ljs_ideal;
        self.nph = replacement.nph;
        self.t_min = replacement.t_min;
        self.t_max = replacement.t_max;
        self.alternative_cubic = replacement.alternative_cubic;
        Ok(())
    }

    /// Consume the engine and return the underlying EOS.
    #[inline]
    pub fn into_eos(self) -> ThermoEos {
        self.eos
    }

    /// Canonical EOS sub-index (`eosdata::EosId`).
    #[inline]
    pub fn eos_id(&self) -> EosId {
        self.eos_id
    }

    /// Top-level EOS family (`eosdata::EosFamily`).
    #[inline]
    pub fn eos_family(&self) -> EosFamily {
        self.eos_id.family()
    }

    /// Static descriptor entry from `EOS_DESCRIPTORS`.
    #[inline]
    pub fn descriptor(&self) -> &'static EosDescriptor {
        self.eos_id.descriptor()
    }

    /// Number of apparent components `nc` (equals `nce` when apparent mode is inactive).
    #[inline]
    pub fn num_components(&self) -> usize {
        self.apparent
            .as_ref()
            .map_or(self.components.len(), ApparentComposition::nc)
    }

    /// Number of real EOS components `nce`.
    #[inline]
    pub fn num_real_components(&self) -> usize {
        self.components.len()
    }

    /// Configured maximum number of phases (`thermo_model%nph`).
    #[inline]
    pub fn num_phases(&self) -> usize {
        self.nph
    }

    /// Gas constant [J/(mol K)] used by this model (`1.0` for reduced LJTS, `R` for SI models).
    #[inline]
    pub fn gas_constant(&self) -> f64 {
        match &self.eos {
            ThermoEos::Multiparameter(m) => m.gas_constant(),
            _ => R,
        }
    }

    /// Real component metadata slice.
    #[inline]
    pub fn components(&self) -> &[Component] {
        &self.components
    }

    /// Optional SRK fallback cubic EOS used by `pseudo_safe` and phase discrimination.
    #[inline]
    pub fn alternative_cubic(&self) -> Option<&Cubic> {
        self.alternative_cubic.as_deref()
    }

    /// Solver temperature bounds `(t_min, t_max)` (K).
    #[inline]
    pub fn temperature_bounds(&self) -> (f64, f64) {
        (self.t_min, self.t_max)
    }

    /// Update solver temperature bounds (K) (`set_tmin` / `set_tmax`).
    pub fn set_temperature_bounds(&mut self, t_min: f64, t_max: f64) -> Result<()> {
        positive(t_min, "t_min")?;
        positive(t_max, "t_max")?;
        if t_min >= t_max {
            return Err(Error::InvalidInput("t_min must be smaller than t_max"));
        }
        self.t_min = t_min;
        self.t_max = t_max;
        if let ThermoEos::Cubic(cubic) = &mut self.eos {
            cubic.set_temperature_bounds(t_min, t_max)?;
        }
        Ok(())
    }

    /// Solver pressure bounds `(p_min, p_max)` (Pa).
    #[inline]
    pub fn pressure_bounds(&self) -> (f64, f64) {
        (self.p_min, self.p_max)
    }

    /// Update solver pressure bounds (Pa) (`set_pmin` / `set_pmax`).
    pub fn set_pressure_bounds(&mut self, p_min: f64, p_max: f64) -> Result<()> {
        positive(p_min, "p_min")?;
        positive(p_max, "p_max")?;
        if p_min >= p_max {
            return Err(Error::InvalidInput("p_min must be smaller than p_max"));
        }
        self.p_min = p_min;
        self.p_max = p_max;
        Ok(())
    }

    /// Active undefined single-phase liquid/vapor discrimination rule.
    #[inline]
    pub fn liq_vap_discr_method(&self) -> PhaseDiscriminationMethod {
        self.liq_vap_discr_method
    }

    /// Set undefined single-phase liquid/vapor discrimination rule (`set_liq_vap_discr_method`).
    #[inline]
    pub fn set_liq_vap_discr_method(&mut self, method: PhaseDiscriminationMethod) {
        self.liq_vap_discr_method = method;
    }

    /// Active numerical robustness level (`get_numerical_robustness_level`).
    #[inline]
    pub fn robustness_level(&self) -> i32 {
        self.robustness_level
    }

    /// Set numerical robustness level (`set_numerical_robustness_level`).
    #[inline]
    pub fn set_robustness_level(&mut self, level: i32) {
        self.robustness_level = level;
    }

    /// Active apparent-composition transform, if configured.
    #[inline]
    pub fn apparent(&self) -> Option<&ApparentComposition> {
        self.apparent.as_ref()
    }

    /// Attach an apparent-composition transformation whose `nce` matches this model.
    pub fn set_apparent(&mut self, apparent: ApparentComposition) -> Result<()> {
        if apparent.nce() != self.num_real_components() {
            return Err(Error::InvalidInput(
                "apparent composition nce must match model real component count",
            ));
        }
        self.apparent = Some(apparent);
        Ok(())
    }

    /// Clear any active apparent-composition transformation.
    #[inline]
    pub fn clear_apparent(&mut self) {
        self.apparent = None;
    }

    /// Ideal-gas heat capacity and reference state for real component `index`.
    pub fn ideal_gas(&self, index: usize) -> Result<&IdealGas> {
        match &self.eos {
            ThermoEos::Cubic(m) => m.ideal_gas(index),
            ThermoEos::Cpa(m) => m.ideal_gas(index),
            ThermoEos::PcSaft(m) => m.ideal_gas(index),
            ThermoEos::SaftVrMie(m) => m.ideal_gas(index),
            ThermoEos::LeeKesler(m) => m.ideal_gas(index),
            ThermoEos::ExtCsp(m) => m.ideal_gas(index),
            ThermoEos::Mbwr(m) => {
                if index == 0 {
                    Ok(m.ideal_gas())
                } else {
                    Err(Error::InvalidInput("component index out of bounds"))
                }
            }
            ThermoEos::Pets(m) => {
                if index == 0 {
                    Ok(m.ideal_gas())
                } else {
                    Err(Error::InvalidInput("component index out of bounds"))
                }
            }
            ThermoEos::LjsBh(_)
            | ThermoEos::LjsWca(_)
            | ThermoEos::LjsUv(_)
            | ThermoEos::LjsUf(_) => {
                if index == 0 {
                    self.ljs_ideal
                        .as_ref()
                        .ok_or(Error::InvalidInput("missing LJS ideal gas state"))
                } else {
                    Err(Error::InvalidInput("component index out of bounds"))
                }
            }
            ThermoEos::Ideal(m) => m.ideal_gas(index),
            ThermoEos::Multiparameter(_) | ThermoEos::MultiparameterIdealMixture(_) => {
                Err(Error::Unsupported(
                    "multiparameter EOS uses its built-in ideal Helmholtz correlation instead of IdealGas",
                ))
            }
        }
    }

    /// Mutable ideal-gas heat capacity and reference state for real component `index`.
    pub fn ideal_gas_mut(&mut self, index: usize) -> Result<&mut IdealGas> {
        match &mut self.eos {
            ThermoEos::Cubic(m) => m.ideal_gas_mut(index),
            ThermoEos::Cpa(m) => m.ideal_gas_mut(index),
            ThermoEos::PcSaft(m) => m.ideal_gas_mut(index),
            ThermoEos::SaftVrMie(m) => m.ideal_gas_mut(index),
            ThermoEos::LeeKesler(m) => m.ideal_gas_mut(index),
            ThermoEos::ExtCsp(m) => m.ideal_gas_mut(index),
            ThermoEos::Mbwr(m) => {
                if index == 0 {
                    Ok(m.ideal_gas_mut())
                } else {
                    Err(Error::InvalidInput("component index out of bounds"))
                }
            }
            ThermoEos::Pets(m) => {
                if index == 0 {
                    Ok(m.ideal_gas_mut())
                } else {
                    Err(Error::InvalidInput("component index out of bounds"))
                }
            }
            ThermoEos::LjsBh(_)
            | ThermoEos::LjsWca(_)
            | ThermoEos::LjsUv(_)
            | ThermoEos::LjsUf(_) => {
                if index == 0 {
                    self.ljs_ideal
                        .as_mut()
                        .ok_or(Error::InvalidInput("missing LJS ideal gas state"))
                } else {
                    Err(Error::InvalidInput("component index out of bounds"))
                }
            }
            ThermoEos::Ideal(m) => m.ideal_gas_mut(index),
            ThermoEos::Multiparameter(_) | ThermoEos::MultiparameterIdealMixture(_) => {
                Err(Error::Unsupported(
                    "multiparameter EOS uses its built-in ideal Helmholtz correlation instead of IdealGas",
                ))
            }
        }
    }

    /// Mixture molar mass [g/mol] matching `eos::moleWeight` / `single_phase::TP_CalcMw`.
    pub fn mole_weight(&self, z: &[f64]) -> Result<f64> {
        let ne = self.apparent_to_real_moles_cow(z)?;
        let n_moles: f64 = ne.iter().sum();
        if n_moles <= 0.0 || !n_moles.is_finite() {
            return Err(Error::InvalidInput("positive total mole number required"));
        }
        let mw: f64 = ne
            .iter()
            .zip(&self.components)
            .map(|(ni, c)| ni * c.molar_mass)
            .sum();
        Ok(mw / n_moles)
    }

    /// Pure-component molar mass [g/mol] matching `eos::compMoleWeight`.
    pub fn comp_mole_weight(&self, index: usize) -> Result<f64> {
        self.components
            .get(index)
            .map(|c| c.molar_mass)
            .ok_or(Error::InvalidInput("component index out of bounds"))
    }

    /// Mixture mass per apparent mole in kg/(apparent mol) for acoustic formulas
    /// (or reduced mass per apparent mole `m.molar_mass() * sum(ne) / sum(z)` for reduced LJTS).
    ///
    /// When apparent composition is inactive (`ne == z`), this equals `mole_weight(z) * 1e-3`
    /// (or `m.molar_mass()` for reduced LJTS).
    /// When apparent composition is active, `specific_volume`, `entropy`, and `two_phase_speed_of_sound`
    /// operate per apparent mole of feed `z`, so the consistent acoustic mass basis is
    /// `sum_i (ne_i * M_i) / sum_j z_j * 1e-3` (and `m.molar_mass() * sum(ne) / sum(z)` in
    /// reduced LJTS units).
    pub(crate) fn molar_mass_per_apparent_mol_kg(&self, z: &[f64]) -> Result<f64> {
        let ne = self.apparent_to_real_moles_cow(z)?;
        let n_app: f64 = z.iter().sum();
        if n_app <= 0.0 || !n_app.is_finite() {
            return Err(Error::InvalidInput("positive total mole number required"));
        }
        match &self.eos {
            ThermoEos::Multiparameter(m) if m.gas_constant() == 1.0 => {
                if self.apparent.is_none() {
                    return Ok(m.molar_mass());
                }
                let n_real: f64 = ne.iter().sum();
                if n_real <= 0.0 || !n_real.is_finite() {
                    return Err(Error::InvalidInput("positive total mole number required"));
                }
                Ok(m.molar_mass() * (n_real / n_app))
            }
            _ => {
                let mass_g: f64 = ne
                    .iter()
                    .zip(&self.components)
                    .map(|(ni, c)| ni * c.molar_mass)
                    .sum();
                Ok(mass_g / n_app * 1.0e-3)
            }
        }
    }

    /// Pure-component critical metadata matching `eos::getCriticalParam`.
    pub fn critical_param(&self, index: usize) -> Result<CriticalParam> {
        let comp = self
            .components
            .get(index)
            .ok_or(Error::InvalidInput("component index out of bounds"))?;
        let rgas = self.gas_constant();
        let vc = comp.critical_compressibility * rgas * comp.critical_temperature
            / comp.critical_pressure;
        Ok(CriticalParam {
            tc: comp.critical_temperature,
            pc: comp.critical_pressure,
            acf: comp.acentric_factor,
            vc,
            tnb: comp.normal_boiling_point,
        })
    }

    /// Update pure-component critical metadata (`tc`, `pc`, `vc`, `acf`) for component `index`
    /// (`eoslibinit::redefine_critical_parameters` hook for EOS-solved pure critical points).
    ///
    /// Automatic critical-point redefinition for SAFT/MBWR/PeTS/LJS models depends on the
    /// generic critical and pure-saturation solvers (`calcCriticalTV` / `acentricFactorEos`,
    /// roadmap PR 10). Callers with EOS-solved critical values can apply them here, which also
    /// updates `Zc = Pc * Vc / (Tc * R)` and refreshes any fallback cubic model.
    pub fn redefine_critical_parameters(
        &mut self,
        index: usize,
        tc: f64,
        pc: f64,
        vc: f64,
        acf: f64,
    ) -> Result<()> {
        if index >= self.components.len() {
            return Err(Error::InvalidInput("component index out of bounds"));
        }
        positive(tc, "critical temperature")?;
        positive(pc, "critical pressure")?;
        positive(vc, "critical molar volume")?;
        if !acf.is_finite() {
            return Err(Error::InvalidInput("finite acentric factor required"));
        }
        let rgas = self.gas_constant();
        let comp = &mut self.components[index];
        comp.critical_temperature = tc;
        comp.critical_pressure = pc;
        comp.critical_compressibility = pc * vc / (tc * rgas);
        comp.acentric_factor = acf;
        if self.alternative_cubic.is_some()
            && let Ok(alt) = Cubic::from_components(
                CubicKind::SoaveRedlichKwong,
                self.components.clone(),
                AlphaCorrelation::Classic,
                "DEFAULT",
                "DEFAULT",
                false,
            )
        {
            self.alternative_cubic = Some(Box::new(alt));
        }
        Ok(())
    }

    /// Estimated pure-component vapour pressure (Pa) matching `eos::PsatEstPure` / `ideal::EstPsat`.
    pub fn psat_est_pure(&self, index: usize, temperature: f64) -> Result<f64> {
        let comp = self
            .components
            .get(index)
            .ok_or(Error::InvalidInput("component index out of bounds"))?;
        comp.est_psat(temperature)
    }

    /// Single-component ideal enthalpy `(h [J/mol], dh/dT [J/(mol K)])` matching `eos::ideal_enthalpy_single`.
    pub fn ideal_enthalpy_single(&self, t: f64, index: usize) -> Result<(f64, f64)> {
        positive(t, "temperature")?;
        if let ThermoEos::Multiparameter(m) = &self.eos {
            if index != 0 {
                return Err(Error::InvalidInput("component index out of bounds"));
            }
            let prep = m.prepare(t)?;
            let rgas = m.gas_constant();
            let f_id = prep.ideal_helmholtz(1.0e-4, 1.0)?;
            let h = -rgas * t * t * f_id.dt + rgas * t;
            let dh_dt = -t * rgas * (2.0 * f_id.dt + t * f_id.dtt) + rgas;
            return Ok((h, dh_dt));
        }
        if let ThermoEos::MultiparameterIdealMixture(mix) = &self.eos {
            let comp = mix
                .components()
                .get(index)
                .ok_or(Error::InvalidInput("component index out of bounds"))?;
            let prep = comp.prepare(t)?;
            let rgas = comp.gas_constant();
            let f_id = prep.ideal_helmholtz(1.0e-4, 1.0)?;
            let h = -rgas * t * t * f_id.dt + rgas * t;
            let dh_dt = -t * rgas * (2.0 * f_id.dt + t * f_id.dtt) + rgas;
            return Ok((h, dh_dt));
        }
        if let Some(app) = &self.apparent {
            if index >= app.nc() {
                return Err(Error::InvalidInput("component index out of bounds"));
            }
            if index >= app.ncsym() {
                let mut h = 0.0;
                let mut cp = 0.0;
                for j in app.ncsym()..app.nce() {
                    let nu = app.v_stoich(index, j)?;
                    if nu > 0.0 {
                        let p = self.ideal_gas(j)?.properties(t, 1.0)?;
                        h += nu * p.enthalpy;
                        cp += nu * p.enthalpy_dt;
                    }
                }
                return Ok((h, cp));
            }
        }
        let props = self.ideal_gas(index)?.properties(t, 1.0)?;
        Ok((props.enthalpy, props.enthalpy_dt))
    }

    /// Single-component ideal entropy `(s [J/(mol K)], ds/dT [J/(mol K^2)], ds/dP [J/(mol K Pa)])`
    /// matching `eos::ideal_entropy_single`.
    pub fn ideal_entropy_single(&self, t: f64, p: f64, index: usize) -> Result<(f64, f64, f64)> {
        positive(t, "temperature")?;
        positive(p, "pressure")?;
        if let ThermoEos::Multiparameter(m) = &self.eos {
            if index != 0 {
                return Err(Error::InvalidInput("component index out of bounds"));
            }
            let prep = m.prepare(t)?;
            let rgas = m.gas_constant();
            let v = rgas * t / p;
            let f_id = prep.ideal_helmholtz(v, 1.0)?;
            let s = -rgas * (f_id.value + t * f_id.dt);
            let ds_dt = -rgas * (2.0 * f_id.dt + t * f_id.dtt) + rgas / t;
            let ds_dp = -rgas / p;
            return Ok((s, ds_dt, ds_dp));
        }
        if let ThermoEos::MultiparameterIdealMixture(mix) = &self.eos {
            let comp = mix
                .components()
                .get(index)
                .ok_or(Error::InvalidInput("component index out of bounds"))?;
            let prep = comp.prepare(t)?;
            let rgas = comp.gas_constant();
            let v = rgas * t / p;
            let f_id = prep.ideal_helmholtz(v, 1.0)?;
            let s = -rgas * (f_id.value + t * f_id.dt);
            let ds_dt = -rgas * (2.0 * f_id.dt + t * f_id.dtt) + rgas / t;
            let ds_dp = -rgas / p;
            return Ok((s, ds_dt, ds_dp));
        }
        if let Some(app) = &self.apparent {
            if index >= app.nc() {
                return Err(Error::InvalidInput("component index out of bounds"));
            }
            if index >= app.ncsym() {
                let mut s = 0.0;
                let mut ds_dt = 0.0;
                for j in app.ncsym()..app.nce() {
                    let nu = app.v_stoich(index, j)?;
                    if nu > 0.0 {
                        let props = self.ideal_gas(j)?.properties(t, 1.0)?;
                        s += nu * props.entropy;
                        ds_dt += nu * props.enthalpy_dt / t;
                    }
                }
                let vsum = app.v_sum()[index];
                s -= vsum * R * p.ln();
                let ds_dp = -vsum * R / p;
                return Ok((s, ds_dt, ds_dp));
            }
        }
        let props = self.ideal_gas(index)?.properties(t, p)?;
        Ok((props.entropy, props.enthalpy_dt / t, -R / p))
    }

    /// Single-component ideal Gibbs energy `(g [J/mol], dg/dT [J/(mol K)], dg/dP [J/(mol Pa)])`
    /// matching `eos::ideal_gibbs_single`.
    pub fn ideal_gibbs_single(&self, t: f64, p: f64, index: usize) -> Result<(f64, f64, f64)> {
        let (h, _) = self.ideal_enthalpy_single(t, index)?;
        let (s, _, ds_dp) = self.ideal_entropy_single(t, p, index)?;
        let g = h - t * s;
        let dg_dt = -s;
        let dg_dp = -t * ds_dp;
        Ok((g, dg_dt, dg_dp))
    }

    // -------------------------------------------------------------------------
    // Unified TV entry points (eostv.f90 + single_phase.f90)
    // -------------------------------------------------------------------------

    /// Extensive reduced residual Helmholtz energy `F^res = A^res / (R T)` `[mol]`
    /// for real (non-apparent) mole numbers `ne` (`eostv::Fres_ne` / `single_phase::TV_CalcFres`).
    pub fn fres_ne_tv(&self, t: f64, v: f64, ne: &[f64]) -> Result<HelmholtzDerivatives> {
        positive(t, "temperature")?;
        positive(v, "volume")?;
        let nce = self.num_real_components();
        if ne.len() != nce || ne.iter().any(|&ni| !ni.is_finite() || ni < 0.0) {
            return Err(Error::InvalidInput(
                "finite non-negative real mole numbers matching the model required",
            ));
        }
        positive(ne.iter().sum(), "total moles")?;

        match &self.eos {
            ThermoEos::Cubic(m) => {
                let h = m.residual_helmholtz_tv(t, v, ne)?;
                Ok(HelmholtzDerivatives {
                    f: h.f,
                    f_t: h.f_t,
                    f_v: h.f_v,
                    f_n: h.f_n,
                    f_tt: h.f_tt,
                    f_tv: h.f_tv,
                    f_tn: h.f_tn,
                    f_vv: h.f_vv,
                    f_vn: h.f_vn,
                    f_nn: h.f_nn,
                })
            }
            ThermoEos::Cpa(m) => {
                let h = m.residual_helmholtz_tv(t, v, ne)?;
                Ok(HelmholtzDerivatives {
                    f: h.f,
                    f_t: h.f_t,
                    f_v: h.f_v,
                    f_n: h.f_n,
                    f_tt: h.f_tt,
                    f_tv: h.f_tv,
                    f_tn: h.f_tn,
                    f_vv: h.f_vv,
                    f_vn: h.f_vn,
                    f_nn: h.f_nn,
                })
            }
            ThermoEos::PcSaft(m) => {
                let h = m.residual_helmholtz_tv(t, v, ne)?;
                Ok(HelmholtzDerivatives {
                    f: h.f,
                    f_t: h.f_t,
                    f_v: h.f_v,
                    f_n: h.f_n,
                    f_tt: h.f_tt,
                    f_tv: h.f_tv,
                    f_tn: h.f_tn,
                    f_vv: h.f_vv,
                    f_vn: h.f_vn,
                    f_nn: h.f_nn,
                })
            }
            ThermoEos::SaftVrMie(m) => {
                let h = m.residual_helmholtz_tvn(t, v, ne)?;
                Ok(HelmholtzDerivatives {
                    f: h.f,
                    f_t: h.f_t,
                    f_v: h.f_v,
                    f_n: h.f_n,
                    f_tt: h.f_tt,
                    f_tv: h.f_tv,
                    f_tn: h.f_tn,
                    f_vv: h.f_vv,
                    f_vn: h.f_vn,
                    f_nn: h.f_nn,
                })
            }
            ThermoEos::ExtCsp(m) => {
                let h = m.residual_helmholtz_tv(t, v, ne)?;
                Ok(HelmholtzDerivatives {
                    f: h.f,
                    f_t: h.f_t,
                    f_v: h.f_v,
                    f_n: h.f_n,
                    f_tt: h.f_tt,
                    f_tv: h.f_tv,
                    f_tn: h.f_tn,
                    f_vv: h.f_vv,
                    f_vn: h.f_vn,
                    f_nn: h.f_nn,
                })
            }
            ThermoEos::Multiparameter(m) => Ok(m.prepare(t)?.residual_helmholtz(v, ne[0])?.into()),
            ThermoEos::Mbwr(m) => Ok(m.mbwr().residual_helmholtz(t, v, ne[0])?.into()),
            ThermoEos::Pets(m) => Ok(m.residual_helmholtz(t, v, ne[0])?.into()),
            ThermoEos::LjsBh(m) => Ok(m.residual_helmholtz_tvn(t, v, ne[0])?.into()),
            ThermoEos::LjsWca(m) => Ok(m.residual_helmholtz_tvn(t, v, ne[0])?.into()),
            ThermoEos::LjsUv(m) => Ok(m.residual_helmholtz_tvn(t, v, ne[0])?.into()),
            ThermoEos::LjsUf(m) => Ok(m.residual_helmholtz_tvn(t, v, ne[0])?.into()),
            ThermoEos::Ideal(m) => m.residual_helmholtz_tv(t, v, ne),
            ThermoEos::LeeKesler(_) => Err(Error::Unsupported(
                "Lee-Kesler model does not support TV residual Helmholtz evaluation",
            )),
            ThermoEos::MultiparameterIdealMixture(_) => Err(Error::Unsupported(
                "NIST_MEOS_MIX does not support TV residual Helmholtz evaluation",
            )),
        }
    }

    /// Extensive reduced residual Helmholtz energy `F^res = A^res / (R T)` `[mol]`
    /// with apparent-composition transformation when active (`eostv::Fres`).
    pub fn fres_tv(&self, t: f64, v: f64, n: &[f64]) -> Result<HelmholtzDerivatives> {
        let ne = self.apparent_to_real_moles(n)?;
        let h_real = self.fres_ne_tv(t, v, &ne)?;
        self.map_helmholtz_to_apparent(h_real)
    }

    /// Third volume derivative `F_VVV = d^3F^res / dV^3` `[mol / m^9]` (`single_phase::TV_CalcFres`).
    ///
    /// Supported analytically for all TV-capable EOS families (`Cubic`, `Ideal`,
    /// `Cpa`, `PcSaft`, `SaftVrMie`, `ExtCsp`, `Multiparameter`, `Mbwr`, `Pets`,
    /// `LjsBh`, `LjsWca`, `LjsUv`, `LjsUf`); returns [`Error::Unsupported`] for
    /// TP-only models (`LeeKesler`, `MultiparameterIdealMixture`).
    pub fn fres_vvv_tv(&self, t: f64, v: f64, n: &[f64]) -> Result<f64> {
        positive(t, "temperature")?;
        positive(v, "volume")?;
        let ne = self.apparent_to_real_moles(n)?;
        let total: f64 = ne.iter().sum();
        positive(total, "total moles")?;
        match &self.eos {
            ThermoEos::Ideal(_) => Ok(0.0),
            ThermoEos::Cubic(cubic) => {
                let x: Vec<f64> = ne.iter().map(|&ni| ni / total).collect();
                let v_unit = v / total;
                let state = cubic.prepare(t, &x)?;
                let d2p_dv2_unit = state.pressure_second_derivative(v_unit)?;
                let d2p_dv2 = d2p_dv2_unit / (total * total);
                let ideal_d2p = 2.0 * total * R * t / (v * v * v);
                Ok((ideal_d2p - d2p_dv2) / (R * t))
            }
            ThermoEos::Cpa(cpa) => cpa.fres_vvv(t, v, &ne),
            ThermoEos::PcSaft(saft) => saft.fres_vvv(t, v, &ne),
            ThermoEos::SaftVrMie(mie) => mie.fres_vvv(t, v, &ne),
            ThermoEos::ExtCsp(csp) => csp.fres_vvv(t, v, &ne),
            ThermoEos::Multiparameter(meos) => meos.fres_vvv(t, v, total),
            ThermoEos::Mbwr(mbwr) => mbwr.fres_vvv(t, v, total),
            ThermoEos::Pets(pets) => pets.fres_vvv(t, v, total),
            ThermoEos::LjsBh(ljs) => ljs.fres_vvv(t, v, total),
            ThermoEos::LjsWca(ljs) => ljs.fres_vvv(t, v, total),
            ThermoEos::LjsUv(ljs) => ljs.fres_vvv(t, v, total),
            ThermoEos::LjsUf(ljs) => ljs.fres_vvv(t, v, total),
            ThermoEos::LeeKesler(_) => Err(Error::Unsupported(
                "Lee-Kesler does not implement TV residual Helmholtz F_VVV",
            )),
            ThermoEos::MultiparameterIdealMixture(_) => Err(Error::Unsupported(
                "NIST_MEOS_MIX does not implement TV residual Helmholtz F_VVV",
            )),
        }
    }

    /// Extensive reduced ideal Helmholtz energy `F^id = A^id / (R T)` `[mol]`
    /// for real mole numbers `ne` (`eostv::Fideal_ne` / `single_phase::TV_CalcFid`).
    pub fn fideal_ne_tv(&self, t: f64, v: f64, ne: &[f64]) -> Result<HelmholtzDerivatives> {
        self.fideal_ne_tv_impl(t, v, ne, false)
    }

    fn fideal_ne_tv_impl(
        &self,
        t: f64,
        v: f64,
        ne: &[f64],
        baseline_cp: bool,
    ) -> Result<HelmholtzDerivatives> {
        positive(t, "temperature")?;
        positive(v, "volume")?;
        let nce = self.num_real_components();
        if ne.len() != nce || ne.iter().any(|&ni| !ni.is_finite() || ni < 0.0) {
            return Err(Error::InvalidInput(
                "finite non-negative real mole numbers matching the model required",
            ));
        }
        positive(ne.iter().sum(), "total moles")?;

        if let ThermoEos::Multiparameter(m) = &self.eos {
            return Ok(m.prepare(t)?.ideal_helmholtz(v, ne[0])?.into());
        }
        if let ThermoEos::MultiparameterIdealMixture(mix) = &self.eos {
            return mix.ideal_helmholtz_tv(t, v, ne);
        }

        let ideals = self.collect_ideals()?;
        ideal_helmholtz_tvn(&ideals, t, v, ne, baseline_cp)
    }

    /// Extensive reduced ideal Helmholtz energy `F^id` with apparent transformation (`eostv::Fideal`).
    pub fn fideal_tv(&self, t: f64, v: f64, n: &[f64]) -> Result<HelmholtzDerivatives> {
        let ne = self.apparent_to_real_moles(n)?;
        let h_real = self.fideal_ne_tv(t, v, &ne)?;
        self.map_helmholtz_to_apparent(h_real)
    }

    /// Physical TV pressure and derivatives (`eostv::pressure`).
    ///
    /// Uses the exact thermodynamic temperature derivative for `PropertyContribution::Residual`:
    /// `dP_res / dT = -R (F_V + T F_TV) = P_res / T - R T F_TV`.
    /// See [`ThermoModel::baseline_pressure_tv`] for Fortran's `PROP_RESIDUAL` `dP/dT` quirk.
    pub fn pressure_tv(
        &self,
        t: f64,
        v: f64,
        n: &[f64],
        contribution: PropertyContribution,
    ) -> Result<TvPressure> {
        self.pressure_tv_impl(t, v, n, contribution, false, true)
    }

    pub(crate) fn pressure_tv_without_d2p_dv2(
        &self,
        t: f64,
        v: f64,
        n: &[f64],
        contribution: PropertyContribution,
    ) -> Result<TvPressure> {
        self.pressure_tv_impl(t, v, n, contribution, false, false)
    }

    /// Source-compatible TV pressure preserving `eostv.f90:84`, where `PROP_RESIDUAL`
    /// omits `+ P_res / T` from `dP/dT`.
    pub fn baseline_pressure_tv(
        &self,
        t: f64,
        v: f64,
        n: &[f64],
        contribution: PropertyContribution,
    ) -> Result<TvPressure> {
        self.pressure_tv_impl(t, v, n, contribution, true, true)
    }

    fn pressure_tv_impl(
        &self,
        t: f64,
        v: f64,
        n: &[f64],
        contribution: PropertyContribution,
        baseline_res_dt: bool,
        include_d2p_dv2: bool,
    ) -> Result<TvPressure> {
        positive(t, "temperature")?;
        positive(v, "volume")?;
        let ne = self.apparent_to_real_moles(n)?;
        let nce = ne.len();
        let sumne: f64 = ne.iter().sum();
        positive(sumne, "total moles")?;
        let rgas = self.gas_constant();

        let (mut p, mut dp_dv, mut dp_dt, mut dp_dne, mut d2p_dv2) =
            if contribution.includes_residual() {
                let h = self.fres_ne_tv(t, v, &ne)?;
                let p_res = -rgas * t * h.f_v;
                let dp_dv_res = -rgas * t * h.f_vv;
                let dp_dt_res = if baseline_res_dt && !contribution.includes_ideal() {
                    -rgas * t * h.f_tv
                } else {
                    -rgas * t * h.f_tv + p_res / t
                };
                let dp_dne_res: Vec<f64> = h.f_vn.iter().map(|&fvn| -rgas * t * fvn).collect();
                let d2p = if include_d2p_dv2 {
                    self.fres_vvv_tv(t, v, n).ok().map(|fvvv| -rgas * t * fvvv)
                } else {
                    None
                };
                (p_res, dp_dv_res, dp_dt_res, dp_dne_res, d2p)
            } else {
                (0.0, 0.0, 0.0, vec![0.0; nce], Some(0.0))
            };

        if contribution.includes_ideal() {
            let p_id = sumne * rgas * t / v;
            p += p_id;
            dp_dv -= p_id / v;
            dp_dt += p_id / t;
            let ideal_dn = rgas * t / v;
            for v_dn in &mut dp_dne {
                *v_dn += ideal_dn;
            }
            if let Some(d2) = &mut d2p_dv2 {
                *d2 += 2.0 * p_id / (v * v);
            }
        }

        let dp_dn = self.real_to_apparent_diff(&dp_dne)?;
        Ok(TvPressure {
            pressure: p,
            dp_dt,
            dp_dv,
            dp_dn,
            d2p_dv2,
        })
    }

    /// Extensive internal energy `U(T, V, n)` (J) and derivatives (`eostv::internal_energy_tv`).
    pub fn internal_energy_tv(
        &self,
        t: f64,
        v: f64,
        n: &[f64],
        contribution: PropertyContribution,
    ) -> Result<TvProperty> {
        positive(t, "temperature")?;
        positive(v, "volume")?;
        let ne = self.apparent_to_real_moles(n)?;
        let nce = ne.len();
        let rgas = self.gas_constant();

        let mut u = 0.0;
        let mut du_dt = 0.0;
        let mut du_dv = 0.0;
        let mut du_dne = vec![0.0; nce];

        if contribution.includes_residual() {
            let h = self.fres_ne_tv(t, v, &ne)?;
            u += -rgas * t * t * h.f_t;
            du_dv += -rgas * t * t * h.f_tv;
            du_dt += -rgas * t * (t * h.f_tt + 2.0 * h.f_t);
            for i in 0..nce {
                du_dne[i] += -rgas * t * t * h.f_tn[i];
            }
        }
        if contribution.includes_ideal() {
            let h = self.fideal_ne_tv(t, v, &ne)?;
            u += -rgas * t * t * h.f_t;
            du_dv += -rgas * t * t * h.f_tv;
            du_dt += -rgas * t * (t * h.f_tt + 2.0 * h.f_t);
            for i in 0..nce {
                du_dne[i] += -rgas * t * t * h.f_tn[i];
            }
        }
        let du_dn = self.real_to_apparent_diff(&du_dne)?;
        Ok(TvProperty {
            value: u,
            dt: du_dt,
            dv: du_dv,
            dn: du_dn,
        })
    }

    /// Extensive Helmholtz free energy `A(T, V, n)` (J) and derivatives (`eostv::free_energy_tv`).
    pub fn free_energy_tv(
        &self,
        t: f64,
        v: f64,
        n: &[f64],
        contribution: PropertyContribution,
    ) -> Result<TvProperty> {
        positive(t, "temperature")?;
        positive(v, "volume")?;
        let ne = self.apparent_to_real_moles(n)?;
        let nce = ne.len();
        let rgas = self.gas_constant();

        let mut a = 0.0;
        let mut da_dt = 0.0;
        let mut da_dv = 0.0;
        let mut da_dne = vec![0.0; nce];

        if contribution.includes_residual() {
            let h = self.fres_ne_tv(t, v, &ne)?;
            a += rgas * t * h.f;
            da_dt += rgas * (h.f + t * h.f_t);
            da_dv += rgas * t * h.f_v;
            for i in 0..nce {
                da_dne[i] += rgas * t * h.f_n[i];
            }
        }
        if contribution.includes_ideal() {
            let h = self.fideal_ne_tv(t, v, &ne)?;
            a += rgas * t * h.f;
            da_dt += rgas * (h.f + t * h.f_t);
            da_dv += rgas * t * h.f_v;
            for i in 0..nce {
                da_dne[i] += rgas * t * h.f_n[i];
            }
        }
        let da_dn = self.real_to_apparent_diff(&da_dne)?;
        Ok(TvProperty {
            value: a,
            dt: da_dt,
            dv: da_dv,
            dn: da_dn,
        })
    }

    /// Extensive entropy `S(T, V, n)` [J/K] and derivatives (`eostv::entropy_tv`).
    pub fn entropy_tv(
        &self,
        t: f64,
        v: f64,
        n: &[f64],
        contribution: PropertyContribution,
    ) -> Result<TvProperty> {
        positive(t, "temperature")?;
        positive(v, "volume")?;
        let ne = self.apparent_to_real_moles(n)?;
        let nce = ne.len();
        let rgas = self.gas_constant();

        let mut s = 0.0;
        let mut ds_dt = 0.0;
        let mut ds_dv = 0.0;
        let mut ds_dne = vec![0.0; nce];

        if contribution.includes_residual() {
            let h = self.fres_ne_tv(t, v, &ne)?;
            s += -rgas * (h.f + t * h.f_t);
            ds_dt += -rgas * (2.0 * h.f_t + t * h.f_tt);
            ds_dv += -rgas * (h.f_v + t * h.f_tv);
            for i in 0..nce {
                ds_dne[i] += -rgas * (h.f_n[i] + t * h.f_tn[i]);
            }
        }
        if contribution.includes_ideal() {
            let h = self.fideal_ne_tv(t, v, &ne)?;
            s += -rgas * (h.f + t * h.f_t);
            ds_dt += -rgas * (2.0 * h.f_t + t * h.f_tt);
            ds_dv += -rgas * (h.f_v + t * h.f_tv);
            for i in 0..nce {
                ds_dne[i] += -rgas * (h.f_n[i] + t * h.f_tn[i]);
            }
        }
        let ds_dn = self.real_to_apparent_diff(&ds_dne)?;
        Ok(TvProperty {
            value: s,
            dt: ds_dt,
            dv: ds_dv,
            dn: ds_dn,
        })
    }

    /// Extensive enthalpy `H(T, V, n)` (J) and constant-volume derivatives (`eostv::enthalpy_tv`).
    pub fn enthalpy_tv(
        &self,
        t: f64,
        v: f64,
        n: &[f64],
        contribution: PropertyContribution,
    ) -> Result<TvProperty> {
        positive(t, "temperature")?;
        positive(v, "volume")?;
        let ne = self.apparent_to_real_moles(n)?;
        let nce = ne.len();
        let rgas = self.gas_constant();

        let mut h_val = 0.0;
        let mut dh_dt = 0.0;
        let mut dh_dv = 0.0;
        let mut dh_dne = vec![0.0; nce];

        if contribution.includes_residual() {
            let h = self.fres_ne_tv(t, v, &ne)?;
            let h_t = -rgas * (t * h.f_t + v * h.f_v);
            h_val += h_t * t;
            dh_dt += h_t - rgas * t * (h.f_t + t * h.f_tt + v * h.f_tv);
            dh_dv += -rgas * t * (t * h.f_tv + h.f_v + v * h.f_vv);
            for i in 0..nce {
                dh_dne[i] += -rgas * t * (t * h.f_tn[i] + v * h.f_vn[i]);
            }
        }
        if contribution.includes_ideal() {
            let h = self.fideal_ne_tv(t, v, &ne)?;
            let h_t = -rgas * (t * h.f_t + v * h.f_v);
            h_val += h_t * t;
            dh_dt += h_t - rgas * t * (h.f_t + t * h.f_tt + v * h.f_tv);
            dh_dv += -rgas * t * (t * h.f_tv + h.f_v + v * h.f_vv);
            for i in 0..nce {
                dh_dne[i] += -rgas * t * (t * h.f_tn[i] + v * h.f_vn[i]);
            }
        }
        let dh_dn = self.real_to_apparent_diff(&dh_dne)?;
        Ok(TvProperty {
            value: h_val,
            dt: dh_dt,
            dv: dh_dv,
            dn: dh_dn,
        })
    }

    /// Chemical potential `mu_i(T, V, n)` [J/mol] and `(T, V, n)` derivatives
    /// (`eostv::chemical_potential_tv`).
    pub fn chemical_potential_tv(
        &self,
        t: f64,
        v: f64,
        n: &[f64],
        contribution: PropertyContribution,
    ) -> Result<TvChemicalPotential> {
        positive(t, "temperature")?;
        positive(v, "volume")?;
        let ne = self.apparent_to_real_moles(n)?;
        let nce = ne.len();
        let rgas = self.gas_constant();

        let mut mu_e = vec![0.0; nce];
        let mut dt_e = vec![0.0; nce];
        let mut dv_e = vec![0.0; nce];
        let mut dn_e = vec![0.0; nce * nce];

        if contribution.includes_residual() {
            let h = self.fres_ne_tv(t, v, &ne)?;
            for i in 0..nce {
                mu_e[i] += rgas * t * h.f_n[i];
                dt_e[i] += rgas * (h.f_n[i] + t * h.f_tn[i]);
                dv_e[i] += rgas * t * h.f_vn[i];
            }
            for k in 0..(nce * nce) {
                dn_e[k] += rgas * t * h.f_nn[k];
            }
        }
        if contribution.includes_ideal() {
            let h = self.fideal_ne_tv(t, v, &ne)?;
            for i in 0..nce {
                mu_e[i] += rgas * t * h.f_n[i];
                dt_e[i] += rgas * (h.f_n[i] + t * h.f_tn[i]);
                dv_e[i] += rgas * t * h.f_vn[i];
            }
            for k in 0..(nce * nce) {
                dn_e[k] += rgas * t * h.f_nn[k];
            }
        }

        if let Some(app) = &self.apparent {
            let mapped = app.real_to_apparent_differentials(
                Some(&mu_e),
                Some(&dt_e),
                Some(&dv_e),
                Some(&dn_e),
            )?;
            Ok(TvChemicalPotential {
                mu: mapped.f_n.unwrap_or_default(),
                dmu_dt: mapped.f_tn.unwrap_or_default(),
                dmu_dv: mapped.f_vn.unwrap_or_default(),
                dmu_dn: mapped.f_nn.unwrap_or_default(),
            })
        } else {
            Ok(TvChemicalPotential {
                mu: mu_e,
                dmu_dt: dt_e,
                dmu_dv: dv_e,
                dmu_dn: dn_e,
            })
        }
    }

    /// Logarithm of fugacity `ln(f_i)` and `(T, V, n)` derivatives (`eostv::thermo_tv` / `TV_CalcFugacity`).
    pub fn thermo_tv(&self, t: f64, v: f64, n: &[f64]) -> Result<TvFugacity> {
        positive(t, "temperature")?;
        positive(v, "volume")?;
        let ne = self.apparent_to_real_moles(n)?;
        let nce = ne.len();
        let rgas = self.gas_constant();

        let h = self.fres_ne_tv(t, v, &ne)?;
        let vn = sideal_vn(t, v, &ne, rgas)?;
        let inv_r = 1.0 / rgas;

        let mut f_n = h.f_n;
        let mut f_tn = h.f_tn;
        let mut f_vn = h.f_vn;
        let mut f_nn = h.f_nn;
        for i in 0..nce {
            f_n[i] += -vn.ds_dn[i] * inv_r - 1.0;
            f_tn[i] += -vn.d2s_dndt * inv_r;
            f_vn[i] += -vn.d2s_dndv * inv_r;
            f_nn[i * nce + i] += -vn.d2s_dn2[i] * inv_r;
        }

        if let Some(app) = &self.apparent {
            let mapped = app.real_to_apparent_differentials(
                Some(&f_n),
                Some(&f_tn),
                Some(&f_vn),
                Some(&f_nn),
            )?;
            Ok(TvFugacity {
                ln_f: mapped.f_n.unwrap_or_default(),
                dlnf_dt: mapped.f_tn.unwrap_or_default(),
                dlnf_dv: mapped.f_vn.unwrap_or_default(),
                dlnf_dn: mapped.f_nn.unwrap_or_default(),
            })
        } else {
            Ok(TvFugacity {
                ln_f: f_n,
                dlnf_dt: f_tn,
                dlnf_dv: f_vn,
                dlnf_dn: f_nn,
            })
        }
    }

    /// Logarithmic fugacity coefficients and constant-pressure `(T, P, n)` derivatives
    /// evaluated directly at `(T, V, n)` (`eostv::thermo_tvp`).
    pub fn thermo_tvp(&self, t: f64, v: f64, n: &[f64]) -> Result<TpFugacityResult> {
        positive(t, "temperature")?;
        positive(v, "volume")?;
        let ne = self.apparent_to_real_moles(n)?;
        let nce = ne.len();
        let sumne: f64 = ne.iter().sum();
        positive(sumne, "total moles")?;
        let rgas = self.gas_constant();

        let h = self.fres_ne_tv(t, v, &ne)?;
        let p = -rgas * t * h.f_v + sumne * rgas * t / v;
        positive(p, "pressure at (T, V, n)")?;
        let z_fac = v * p / (sumne * rgas * t);
        positive(z_fac, "compressibility factor")?;
        let ln_z = z_fac.ln();

        let dp_dv = -rgas * t * (h.f_vv + sumne / (v * v));
        if dp_dv == 0.0 || !dp_dv.is_finite() {
            return Err(Error::InvalidInput("singular dP/dV in thermo_tvp"));
        }
        let dp_dt = p / t - rgas * t * h.f_tv;
        let mut dp_dn = Vec::with_capacity(nce);
        let mut dv_dn = Vec::with_capacity(nce);
        let mut ln_phi_real = Vec::with_capacity(nce);
        let mut dt_real = Vec::with_capacity(nce);
        let mut dp_real = Vec::with_capacity(nce);
        for i in 0..nce {
            let dp_dni = rgas * t * (-h.f_vn[i] + 1.0 / v);
            let dv_dni = -dp_dni / dp_dv;
            dp_dn.push(dp_dni);
            dv_dn.push(dv_dni);
            ln_phi_real.push(h.f_n[i] - ln_z);
            dt_real.push(h.f_tn[i] + (1.0 - dv_dni * dp_dt / rgas) / t);
            dp_real.push(dv_dni / (rgas * t) - 1.0 / p);
        }
        let mut dn_real = vec![0.0; nce * nce];
        for i in 0..nce {
            for j in 0..nce {
                dn_real[i * nce + j] =
                    h.f_nn[i * nce + j] + 1.0 / sumne - dv_dn[j] * dp_dn[i] / (rgas * t);
            }
        }

        if let Some(app) = &self.apparent {
            let res = app.tp_lnfug_apparent(
                n,
                &ne,
                p,
                &ln_phi_real,
                Some(&dt_real),
                Some(&dp_real),
                Some(&dn_real),
            )?;
            Ok(TpFugacityResult {
                ln_phi: res.ln_fugacity,
                dlnphi_dt: res.dt.unwrap_or_default(),
                dlnphi_dp: res.dp.unwrap_or_default(),
                dlnphi_dn: res.dn.unwrap_or_default(),
                volume: v,
                phase_found: PhaseFlag::Single,
            })
        } else {
            Ok(TpFugacityResult {
                ln_phi: ln_phi_real,
                dlnphi_dt: dt_real,
                dlnphi_dp: dp_real,
                dlnphi_dn: dn_real,
                volume: v,
                phase_found: PhaseFlag::Single,
            })
        }
    }

    /// Extensive enthalpy `H` (J) and constant-pressure `(T, P, n)` derivatives
    /// evaluated directly at `(T, V, n)` (`eostv::enthalpy_tvp` / `single_phase::calc_enthalpy_from_f`).
    pub fn enthalpy_tvp(
        &self,
        t: f64,
        v: f64,
        n: &[f64],
        contribution: PropertyContribution,
    ) -> Result<TpScalar> {
        positive(t, "temperature")?;
        positive(v, "volume")?;
        let ne = self.apparent_to_real_moles(n)?;
        let nce = ne.len();
        let sumne: f64 = ne.iter().sum();
        positive(sumne, "total moles")?;
        let rgas = self.gas_constant();

        let mut h_val = 0.0;
        let mut dh_dt = 0.0;
        let mut dh_dp = 0.0;
        let mut dh_dne = vec![0.0; nce];

        if contribution.includes_residual() {
            let h = self.fres_ne_tv(t, v, &ne)?;
            let h_t = -rgas * (t * h.f_t + v * h.f_v);
            h_val += h_t * t;
            let p = -rgas * t * h.f_v + sumne * rgas * t / v;
            let dp_dv = -rgas * t * (h.f_vv + sumne / (v * v));
            if dp_dv == 0.0 || !dp_dv.is_finite() {
                return Err(Error::InvalidInput("singular dP/dV in enthalpy_tvp"));
            }
            let dp_dt = p / t - rgas * t * h.f_tv;
            let dv_dt = -dp_dt / dp_dv;
            dh_dt += t * (dv_dt * dp_dt - rgas * (2.0 * h.f_t + t * h.f_tt + sumne / t));
            dh_dp += v - t * dv_dt;
            for i in 0..nce {
                let dp_dni = rgas * t * (-h.f_vn[i] + 1.0 / v);
                let dv_dni = -dp_dni / dp_dv;
                dh_dne[i] += t * (dv_dni * dp_dt - rgas * (h.f_tn[i] * t + 1.0));
            }
        }
        if contribution.includes_ideal() {
            let h = self.fideal_ne_tv(t, v, &ne)?;
            h_val += rgas * t * (-t * h.f_t + sumne);
            dh_dt += -rgas * t * (2.0 * h.f_t + t * h.f_tt) + rgas * sumne;
            for i in 0..nce {
                dh_dne[i] += -rgas * t * t * h.f_tn[i] + rgas * t;
            }
        }

        let dh_dn = self.real_to_apparent_diff(&dh_dne)?;
        Ok(TpScalar {
            value: h_val,
            dt: dh_dt,
            dp: dh_dp,
            dn: dh_dn,
        })
    }

    /// Extensive entropy `S` [J/K] and constant-pressure `(T, P, n)` derivatives
    /// evaluated directly at `(T, V, n)` (`eostv::entropy_tvp` / `single_phase::calc_entropy_from_f`).
    ///
    /// Fixes the upstream `eostv.f90:1154` defect where `sumne` was left uninitialized
    /// when `contribution == PropertyContribution::Ideal`.
    pub fn entropy_tvp(
        &self,
        t: f64,
        v: f64,
        n: &[f64],
        contribution: PropertyContribution,
    ) -> Result<TpScalar> {
        positive(t, "temperature")?;
        positive(v, "volume")?;
        let ne = self.apparent_to_real_moles(n)?;
        let nce = ne.len();
        let sumne: f64 = ne.iter().sum();
        positive(sumne, "total moles")?;
        let rgas = self.gas_constant();

        let mut s_val = 0.0;
        let mut ds_dt = 0.0;
        let mut ds_dp = 0.0;
        let mut ds_dne = vec![0.0; nce];
        let mut p_eval = 0.0;
        let mut z_fac = 1.0;

        if contribution.includes_residual() {
            let h = self.fres_ne_tv(t, v, &ne)?;
            p_eval = -rgas * t * h.f_v + sumne * rgas * t / v;
            positive(p_eval, "pressure at (T, V, n)")?;
            z_fac = v * p_eval / (sumne * rgas * t);
            positive(z_fac, "compressibility factor")?;
            let ln_z = z_fac.ln();

            s_val += rgas * (-h.f - t * h.f_t + sumne * ln_z);
            let dp_dv = -rgas * t * (h.f_vv + sumne / (v * v));
            if dp_dv == 0.0 || !dp_dv.is_finite() {
                return Err(Error::InvalidInput("singular dP/dV in entropy_tvp"));
            }
            let dp_dt = p_eval / t - rgas * t * h.f_tv;
            let dv_dt = -dp_dt / dp_dv;
            ds_dt += dv_dt * dp_dt - rgas * (2.0 * h.f_t + t * h.f_tt + sumne / t);
            ds_dp += sumne * rgas / p_eval - dv_dt;
            for i in 0..nce {
                let dp_dni = rgas * t * (-h.f_vn[i] + 1.0 / v);
                let dv_dni = -dp_dni / dp_dv;
                ds_dne[i] += dv_dni * dp_dt - rgas * (h.f_n[i] + t * h.f_tn[i] + 1.0 - ln_z);
            }
        }
        if contribution.includes_ideal() {
            if !contribution.includes_residual() {
                let f_v = if self.eos.supports_tv_helmholtz() {
                    self.fres_ne_tv(t, v, &ne)?.f_v
                } else {
                    0.0
                };
                p_eval = -rgas * t * f_v + sumne * rgas * t / v;
                positive(p_eval, "pressure at (T, V, n)")?;
                z_fac = v * p_eval / (sumne * rgas * t);
                positive(z_fac, "compressibility factor")?;
            }
            let ln_z = z_fac.ln();
            let h = self.fideal_ne_tv(t, v, &ne)?;
            s_val += -rgas * (h.f + t * h.f_t + sumne * ln_z);
            ds_dt += -rgas * (2.0 * h.f_t + t * h.f_tt) + rgas * sumne / t;
            ds_dp += -rgas * sumne / p_eval;
            for i in 0..nce {
                ds_dne[i] += -rgas * (h.f_n[i] + t * h.f_tn[i] - 1.0 + ln_z);
            }
        }

        let ds_dn = self.real_to_apparent_diff(&ds_dne)?;
        Ok(TpScalar {
            value: s_val,
            dt: ds_dt,
            dp: ds_dp,
            dn: ds_dn,
        })
    }

    /// Composition-dependent virial coefficients `(B [m^3/mol], C [m^6/mol^2])`
    /// matching `eostv::virial_coefficients`.
    pub fn virial_coefficients(&self, t: f64, n: &[f64]) -> Result<(f64, f64)> {
        positive(t, "temperature")?;
        let z = normalize_composition(n, self.num_components())?;
        if matches!(self.eos, ThermoEos::Ideal(_)) {
            return Ok((0.0, 0.0));
        }
        let v = 1.0e7;
        let h = self.fres_tv(t, v, &z)?;
        let b = -v * v * h.f_v;
        let c = v.powi(4) * (h.f_vv + 2.0 * h.f_v / v);
        Ok((b, c))
    }

    /// Second virial coefficient matrix `B_ij` `[m^3/mol]` (row-major `nc * nc`)
    /// matching `eostv::secondVirialCoeffMatrix`.
    pub fn second_virial_coeff_matrix(&self, t: f64) -> Result<Vec<f64>> {
        positive(t, "temperature")?;
        let nc = self.num_components();
        let mut bmat = vec![0.0; nc * nc];
        if matches!(self.eos, ThermoEos::Ideal(_)) {
            return Ok(bmat);
        }
        let mut z = vec![0.0; nc];
        for i in 0..nc {
            z.fill(0.0);
            z[i] = 1.0;
            let (bii, _) = self.virial_coefficients(t, &z)?;
            bmat[i * nc + i] = bii;
        }
        let x = 0.5;
        for i in 0..nc {
            for j in (i + 1)..nc {
                z.fill(0.0);
                z[i] = x;
                z[j] = 1.0 - x;
                let (bij_mix, _) = self.virial_coefficients(t, &z)?;
                let bij =
                    (bij_mix - bmat[i * nc + i] * x * x - bmat[j * nc + j] * (1.0 - x).powi(2))
                        / (2.0 * x * (1.0 - x));
                bmat[i * nc + j] = bij;
                bmat[j * nc + i] = bij;
            }
        }
        Ok(bmat)
    }

    /// Binary third virial coefficient matrix `C_ij` `[m^6/mol^2]` (row-major `2 * 2`).
    ///
    /// Uses the exact symmetric 2x2 Vandermonde system for `C_112` and `C_122`
    /// (fixing the extra `(1 - x)` factor in `eostv.f90:750`).
    pub fn binary_third_virial_coeff_matrix(&self, t: f64) -> Result<Vec<f64>> {
        positive(t, "temperature")?;
        if self.num_components() != 2 {
            return Err(Error::InvalidInput(
                "binary_third_virial_coeff_matrix requires a 2-component system",
            ));
        }
        if matches!(self.eos, ThermoEos::Ideal(_)) {
            return Ok(vec![0.0; 4]);
        }
        let (_, c111) = self.virial_coefficients(t, &[1.0, 0.0])?;
        let (_, c222) = self.virial_coefficients(t, &[0.0, 1.0])?;
        let x = 0.75;
        let y = 1.0 - x;
        let (_, cmix1) = self.virial_coefficients(t, &[x, y])?;
        let (_, cmix2) = self.virial_coefficients(t, &[y, x])?;
        let rhs1 = cmix1 - c111 * x.powi(3) - c222 * y.powi(3);
        let rhs2 = cmix2 - c111 * y.powi(3) - c222 * x.powi(3);
        let a11 = 3.0 * x * x * y;
        let a12 = 3.0 * y * y * x;
        let a21 = 3.0 * y * y * x;
        let a22 = 3.0 * x * x * y;
        let det = a11 * a22 - a12 * a21;
        let c112 = (rhs1 * a22 - rhs2 * a12) / det;
        let c122 = (a11 * rhs2 - a21 * rhs1) / det;
        Ok(vec![c111, c112, c122, c222])
    }

    // -------------------------------------------------------------------------
    // Unified TP entry points (eos.f90 + single_phase.f90)
    // -------------------------------------------------------------------------

    /// Single-phase molar volume [m^3/mol] at `(T, P, z, phase)` (fast scalar path).
    pub fn volume_tp_value(&self, t: f64, p: f64, z: &[f64], phase: Phase) -> Result<f64> {
        positive(t, "temperature")?;
        positive(p, "pressure")?;
        let x = normalize_composition(z, self.num_components())?;
        if self.apparent.is_none() {
            return self.real_molar_volume_tp(t, p, &x, phase);
        }
        let ne = self.apparent_to_real_moles(&x)?;
        let sumne: f64 = ne.iter().sum();
        positive(sumne, "total moles")?;
        let ze: Vec<f64> = ne.iter().map(|&ni| ni / sumne).collect();
        let v_real = self.real_molar_volume_tp(t, p, &ze, phase)?;
        Ok(v_real * sumne)
    }

    fn real_molar_volume_tp(&self, t: f64, p: f64, ze: &[f64], phase: Phase) -> Result<f64> {
        match &self.eos {
            ThermoEos::Cubic(m) => m.prepare(t, ze)?.volume(p, phase),
            ThermoEos::Cpa(m) => m.volume_tp(t, p, ze, phase),
            ThermoEos::PcSaft(m) => m.volume_tp(t, p, ze, phase),
            ThermoEos::SaftVrMie(m) => m.volume_tp(t, p, ze, phase),
            ThermoEos::LeeKesler(m) => m.specific_volume(t, p, ze, phase),
            ThermoEos::ExtCsp(m) => m.specific_volume(t, p, ze, phase),
            ThermoEos::Multiparameter(m) => {
                let prep = m.prepare(t)?;
                if phase == Phase::MinimumGibbs {
                    let vl = prep.volume(p, Phase::Liquid);
                    let vv = prep.volume(p, Phase::Vapor);
                    match (vl, vv) {
                        (Ok(vl), Ok(vv)) => {
                            let gl = prep.ln_fugacity(vl)?;
                            let gv = prep.ln_fugacity(vv)?;
                            Ok(if gl <= gv { vl } else { vv })
                        }
                        (Ok(v), Err(_)) | (Err(_), Ok(v)) => Ok(v),
                        (Err(e), Err(_)) => Err(e),
                    }
                } else {
                    prep.volume(p, phase)
                }
            }
            ThermoEos::MultiparameterIdealMixture(m) => {
                let state = m.total_tp(t, p, ze, phase)?;
                Ok(state.volume)
            }
            ThermoEos::Mbwr(m) => {
                let params = m.mbwr().source_density_parameters()?;
                let prep = m.mbwr().prepare_baseline_density(t, params)?;
                if phase == Phase::MinimumGibbs {
                    let dl = prep.density(p, Phase::Liquid)?;
                    let dv = prep.density(p, Phase::Vapor)?;
                    let vl = 1.0 / dl.density;
                    let vv = 1.0 / dv.density;
                    let hl = m.mbwr().residual_helmholtz(t, vl, 1.0)?;
                    let hv = m.mbwr().residual_helmholtz(t, vv, 1.0)?;
                    let gl = hl.dn - (p * vl / (R * t)).ln();
                    let gv = hv.dn - (p * vv / (R * t)).ln();
                    Ok(if gl <= gv { vl } else { vv })
                } else {
                    let d = prep.density(p, phase)?;
                    if !d.density.is_finite() || d.density <= 0.0 {
                        return Err(Error::NoPhysicalRoot);
                    }
                    Ok(1.0 / d.density)
                }
            }
            ThermoEos::Pets(m) => m.volume(t, p, phase),
            ThermoEos::LjsBh(m) => m.volume(t, p, phase),
            ThermoEos::LjsWca(m) => m.volume(t, p, phase),
            ThermoEos::LjsUv(m) => m.volume(t, p, phase),
            ThermoEos::LjsUf(m) => m.volume(t, p, phase),
            ThermoEos::Ideal(m) => m.specific_volume(t, p, ze, phase),
        }
    }

    /// Single-phase fugacity coefficients and `(T, P, n)` derivatives (`eos::thermo`).
    ///
    /// Supports `Phase::Liquid`, `Phase::Vapor`, and `Phase::MinimumGibbs` (resolving
    /// the minimum-Gibbs root with ThermoPack's `100 * f64::EPSILON` single-phase tie
    /// test, reporting `phase_found` as `Liquid`, `Vapor`, or `Single`).
    pub fn thermo(&self, t: f64, p: f64, z: &[f64], phase: Phase) -> Result<TpFugacityResult> {
        positive(t, "temperature")?;
        positive(p, "pressure")?;
        let x = normalize_composition(z, self.num_components())?;

        if phase == Phase::MinimumGibbs {
            if matches!(self.eos, ThermoEos::Ideal(_)) {
                let mut res = self.thermo_single_branch(t, p, &x, Phase::Vapor)?;
                res.phase_found = PhaseFlag::Single;
                return Ok(res);
            }
            let liq = self.thermo_single_branch(t, p, &x, Phase::Liquid)?;
            let vap = self.thermo_single_branch(t, p, &x, Phase::Vapor)?;
            let g_liq: f64 = x.iter().zip(&liq.ln_phi).map(|(xi, f)| xi * f).sum();
            let g_vap: f64 = x.iter().zip(&vap.ln_phi).map(|(xi, f)| xi * f).sum();
            if (g_liq - g_vap).abs() <= 100.0 * f64::EPSILON * g_liq.abs() {
                let mut res = vap;
                res.phase_found = PhaseFlag::Single;
                Ok(res)
            } else if g_liq < g_vap {
                let mut res = liq;
                res.phase_found = PhaseFlag::Liquid;
                Ok(res)
            } else {
                let mut res = vap;
                res.phase_found = PhaseFlag::Vapor;
                Ok(res)
            }
        } else {
            let mut res = self.thermo_single_branch(t, p, &x, phase)?;
            res.phase_found = PhaseFlag::from(phase);
            Ok(res)
        }
    }

    fn thermo_single_branch(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        phase: Phase,
    ) -> Result<TpFugacityResult> {
        match &self.eos {
            ThermoEos::Ideal(m) if self.apparent.is_none() => {
                let nc = x.len();
                let v = m.specific_volume(t, p, x, phase)?;
                Ok(TpFugacityResult {
                    ln_phi: vec![0.0; nc],
                    dlnphi_dt: vec![0.0; nc],
                    dlnphi_dp: vec![0.0; nc],
                    dlnphi_dn: vec![0.0; nc * nc],
                    volume: v,
                    phase_found: PhaseFlag::from(phase),
                })
            }
            ThermoEos::LeeKesler(m) => {
                let ne = self.apparent_to_real_moles(x)?;
                let sumne: f64 = ne.iter().sum();
                let ze: Vec<f64> = ne.iter().map(|&ni| ni / sumne).collect();
                let prep = m.prepare(&ze)?;
                let v = prep.specific_volume(t, p, phase)?;
                let fug = prep.ln_fugacity_derivatives(t, p, phase)?;
                let nce = ze.len();
                let mut dn_flat = fug.dn;
                if let Some(app) = &self.apparent {
                    // The prepared Jacobian is for one real mole.
                    for derivative in &mut dn_flat {
                        *derivative /= sumne;
                    }
                    let res = app.tp_lnfug_apparent(
                        x,
                        &ne,
                        p,
                        &fug.ln_phi,
                        Some(&fug.dt),
                        Some(&fug.dp),
                        Some(&dn_flat),
                    )?;
                    Ok(TpFugacityResult {
                        ln_phi: res.ln_fugacity,
                        dlnphi_dt: res.dt.unwrap_or_default(),
                        dlnphi_dp: res.dp.unwrap_or_default(),
                        dlnphi_dn: res.dn.unwrap_or_default(),
                        volume: v * sumne,
                        phase_found: PhaseFlag::from(phase),
                    })
                } else {
                    debug_assert_eq!(dn_flat.len(), nce * nce);
                    Ok(TpFugacityResult {
                        ln_phi: fug.ln_phi,
                        dlnphi_dt: fug.dt,
                        dlnphi_dp: fug.dp,
                        dlnphi_dn: dn_flat,
                        volume: v,
                        phase_found: PhaseFlag::from(phase),
                    })
                }
            }
            ThermoEos::MultiparameterIdealMixture(m) => {
                if self.apparent.is_some() {
                    return Err(Error::Unsupported(
                        "apparent composition is not supported for NIST_MEOS_MIX",
                    ));
                }
                let st = m.total_tp(t, p, x, phase)?;
                Ok(TpFugacityResult {
                    ln_phi: st.ln_fugacity_coefficients,
                    dlnphi_dt: st.ln_fugacity_coefficients_dt,
                    dlnphi_dp: st.ln_fugacity_coefficients_dp,
                    dlnphi_dn: st.ln_fugacity_coefficients_dn,
                    volume: st.volume,
                    phase_found: PhaseFlag::from(st.phase_found),
                })
            }
            ThermoEos::Cubic(cubic) if self.apparent.is_none() => {
                // Fast direct prepared cubic path: single preparation, zero redundant work.
                let nc = x.len();
                let state = cubic.prepare(t, x)?;
                let v = state.volume(p, phase)?;
                let mut ln_phi = vec![0.0; nc];
                let mut dt = vec![0.0; nc];
                let mut dp = vec![0.0; nc];
                let mut dn = vec![0.0; nc * nc];
                state.ln_fugacity_tp_into(p, v, &mut ln_phi)?;
                state.fugacity_derivatives_into(v, &mut dt, &mut dp, &mut dn)?;
                Ok(TpFugacityResult {
                    ln_phi,
                    dlnphi_dt: dt,
                    dlnphi_dp: dp,
                    dlnphi_dn: dn,
                    volume: v,
                    phase_found: PhaseFlag::from(phase),
                })
            }
            _ => {
                let ne = self.apparent_to_real_moles(x)?;
                let sumne: f64 = ne.iter().sum();
                let ze: Vec<f64> = ne.iter().map(|&ni| ni / sumne).collect();
                let v_real = self.real_molar_volume_tp(t, p, &ze, phase)?;
                let v_total = v_real * sumne;
                let mut res = self.thermo_tvp(t, v_total, x)?;
                res.phase_found = PhaseFlag::from(phase);
                Ok(res)
            }
        }
    }

    /// Thermodynamic factor matrix `Gamma_{ij}` of dimension `(nc - 1) x (nc - 1)`
    /// (row-major), matching `eos::thermodynamic_factor`.
    ///
    /// `dependent_index` defaults to the last component (`nc - 1`).
    pub fn thermodynamic_factor(
        &self,
        t: f64,
        p: f64,
        z: &[f64],
        phase: Phase,
        dependent_index: Option<usize>,
    ) -> Result<Vec<f64>> {
        let nc = self.num_components();
        if nc < 2 {
            return Err(Error::InvalidInput(
                "thermodynamic_factor requires at least two components",
            ));
        }
        let k = dependent_index.unwrap_or(nc - 1);
        if k >= nc {
            return Err(Error::InvalidInput(
                "dependent component index out of bounds",
            ));
        }
        let fug = self.thermo(t, p, z, phase)?;
        let m = nc - 1;
        let mut gamma = vec![0.0; m * m];
        let mut gi = 0;
        for ci in 0..nc {
            if ci == k {
                continue;
            }
            let mut gj = 0;
            for cj in 0..nc {
                if cj == k {
                    continue;
                }
                let mut val = z[ci] * (fug.dlnphi_dn[ci * nc + cj] - fug.dlnphi_dn[ci * nc + k]);
                if ci == cj {
                    val += 1.0;
                }
                gamma[gi * m + gj] = val;
                gj += 1;
            }
            gi += 1;
        }
        Ok(gamma)
    }

    /// Compressibility factor `Z` and `(T, P, n)` derivatives (`eos::zfac` / `TP_CalcZfac`).
    pub fn zfac(&self, t: f64, p: f64, x: &[f64], phase: Phase) -> Result<TpScalar> {
        positive(t, "temperature")?;
        positive(p, "pressure")?;
        let xx = normalize_composition(x, self.num_components())?;
        let rgas = self.gas_constant();

        if let Some(app) = &self.apparent {
            let ne = app.apparent_to_real_mole_numbers(&xx)?;
            let sumne: f64 = ne.iter().sum();
            let ze: Vec<f64> = ne.iter().map(|&ni| ni / sumne).collect();
            let real_z = self.real_zfac(t, p, &ze, phase)?;
            return Ok(TpScalar {
                value: real_z.value * sumne,
                dt: real_z.dt * sumne,
                dp: real_z.dp * sumne,
                // Matches single_phase.f90:995-997 (dZdn not implemented in apparent mode).
                dn: Vec::new(),
            });
        }
        let res = self.real_zfac(t, p, &xx, phase)?;
        let _ = rgas;
        Ok(res)
    }

    fn real_zfac(&self, t: f64, p: f64, ze: &[f64], phase: Phase) -> Result<TpScalar> {
        let nce = ze.len();
        let rgas = self.gas_constant();
        match &self.eos {
            ThermoEos::Ideal(_) => Ok(TpScalar {
                value: 1.0,
                dt: 0.0,
                dp: 0.0,
                dn: vec![0.0; nce],
            }),
            ThermoEos::LeeKesler(m) => {
                let d = m.compressibility_factor_derivatives(t, p, ze, phase)?;
                Ok(TpScalar {
                    value: d.value,
                    dt: d.dt,
                    dp: d.dp,
                    dn: d.dn,
                })
            }
            ThermoEos::MultiparameterIdealMixture(m) => {
                let st = m.total_tp(t, p, ze, phase)?;
                Ok(TpScalar {
                    value: st.compressibility_factor,
                    dt: st.compressibility_factor_dt,
                    dp: st.compressibility_factor_dp,
                    dn: st.compressibility_factor_dn,
                })
            }
            ThermoEos::Cubic(cubic) => {
                let state = cubic.prepare(t, ze)?;
                let v = state.volume(p, phase)?;
                let h = state.residual_helmholtz_tv_unit(v)?;
                let z_fac = p * v / (rgas * t);
                let dp_dv = -rgas * t * (h.f_vv + 1.0 / (v * v));
                if dp_dv == 0.0 || !dp_dv.is_finite() {
                    return Err(Error::InvalidInput("singular dP/dV in zfac"));
                }
                let dp_dt = p / t - rgas * t * h.f_tv;
                let dv_dt = -dp_dt / dp_dv;
                let dz_dt = -z_fac * (1.0 / t - dv_dt / v);
                let dz_dp = z_fac * (1.0 / p + 1.0 / (dp_dv * v));
                let dz_dn: Vec<f64> = h
                    .f_vn
                    .iter()
                    .take(nce)
                    .map(|&f_vni| {
                        let dp_dni = rgas * t * (-f_vni + 1.0 / v);
                        let dv_dni = -dp_dni / dp_dv;
                        -z_fac * (1.0 - dv_dni / v)
                    })
                    .collect();
                Ok(TpScalar {
                    value: z_fac,
                    dt: dz_dt,
                    dp: dz_dp,
                    dn: dz_dn,
                })
            }
            _ => {
                let v = self.real_molar_volume_tp(t, p, ze, phase)?;
                let h = self.fres_ne_tv(t, v, ze)?;
                let z_fac = p * v / (rgas * t);
                let dp_dv = -rgas * t * (h.f_vv + 1.0 / (v * v));
                if dp_dv == 0.0 || !dp_dv.is_finite() {
                    return Err(Error::InvalidInput("singular dP/dV in zfac"));
                }
                let dp_dt = p / t - rgas * t * h.f_tv;
                let dv_dt = -dp_dt / dp_dv;
                let dz_dt = -z_fac * (1.0 / t - dv_dt / v);
                let dz_dp = z_fac * (1.0 / p + 1.0 / (dp_dv * v));
                let dz_dn: Vec<f64> = h
                    .f_vn
                    .iter()
                    .take(nce)
                    .map(|&f_vni| {
                        let dp_dni = rgas * t * (-f_vni + 1.0 / v);
                        let dv_dni = -dp_dni / dp_dv;
                        -z_fac * (1.0 - dv_dni / v)
                    })
                    .collect();
                Ok(TpScalar {
                    value: z_fac,
                    dt: dz_dt,
                    dp: dz_dp,
                    dn: dz_dn,
                })
            }
        }
    }

    /// Single-phase specific volume `v` [m^3/mol] and `(T, P, n)` derivatives (`eos::specificVolume`).
    pub fn specific_volume(&self, t: f64, p: f64, x: &[f64], phase: Phase) -> Result<TpScalar> {
        let z = self.zfac(t, p, x, phase)?;
        let rgas = self.gas_constant();
        let factor = rgas * t / p;
        let v = z.value * factor;
        let dv_dt = z.dt * factor + v / t;
        let dv_dp = z.dp * factor - v / p;
        let dv_dn: Vec<f64> = z.dn.iter().map(|&dz| dz * factor + v).collect();
        Ok(TpScalar {
            value: v,
            dt: dv_dt,
            dp: dv_dp,
            dn: dv_dn,
        })
    }

    /// Single-phase molar density `rho = 1 / v` [mol/m^3] and derivatives (`eos::molardensity`).
    pub fn molar_density(&self, t: f64, p: f64, x: &[f64], phase: Phase) -> Result<TpScalar> {
        let v = self.specific_volume(t, p, x, phase)?;
        positive(v.value, "specific volume")?;
        let inv_v = 1.0 / v.value;
        let inv_v2 = inv_v * inv_v;
        Ok(TpScalar {
            value: inv_v,
            dt: -inv_v2 * v.dt,
            dp: -inv_v2 * v.dp,
            dn: v.dn.iter().map(|&dv| -inv_v2 * dv).collect(),
        })
    }

    /// Single-phase molar enthalpy `h` [J/mol] and `(T, P, n)` derivatives (`eos::enthalpy`).
    pub fn enthalpy(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        phase: Phase,
        residual: bool,
    ) -> Result<TpScalar> {
        positive(t, "temperature")?;
        positive(p, "pressure")?;
        let xx = normalize_composition(x, self.num_components())?;

        match &self.eos {
            ThermoEos::LeeKesler(m) => {
                if self.apparent.is_some() {
                    return Err(Error::Unsupported(
                        "apparent composition is not supported for Lee-Kesler",
                    ));
                }
                let d = if residual {
                    m.residual_enthalpy_derivatives(t, p, &xx, phase)?
                } else {
                    m.enthalpy_derivatives(t, p, &xx, phase)?
                };
                Ok(TpScalar {
                    value: d.value,
                    dt: d.dt,
                    dp: d.dp,
                    dn: d.dn,
                })
            }
            ThermoEos::MultiparameterIdealMixture(m) => {
                if self.apparent.is_some() {
                    return Err(Error::Unsupported(
                        "apparent composition is not supported for NIST_MEOS_MIX",
                    ));
                }
                let st = m.total_tp(t, p, &xx, phase)?;
                if residual {
                    Ok(TpScalar {
                        value: st.residual_enthalpy,
                        dt: st.residual_enthalpy_dt,
                        dp: st.residual_enthalpy_dp,
                        dn: st.residual_enthalpy_dn,
                    })
                } else {
                    Ok(TpScalar {
                        value: st.enthalpy,
                        dt: st.enthalpy_dt,
                        dp: st.enthalpy_dp,
                        dn: st.enthalpy_dn,
                    })
                }
            }
            ThermoEos::Ideal(_) => {
                if residual {
                    return Ok(TpScalar {
                        value: 0.0,
                        dt: 0.0,
                        dp: 0.0,
                        dn: vec![0.0; xx.len()],
                    });
                }
                let ne = self.apparent_to_real_moles(&xx)?;
                let ideals = self.collect_ideals()?;
                let (h, dt, dp, dne) = ideal_enthalpy_mix(&ideals, t, &ne, false)?;
                let dn = self.real_to_apparent_diff(&dne)?;
                Ok(TpScalar {
                    value: h,
                    dt,
                    dp,
                    dn,
                })
            }
            ThermoEos::Cubic(cubic) if self.apparent.is_none() => {
                let nc = xx.len();
                let state = cubic.prepare(t, &xx)?;
                let v = state.volume(p, phase)?;
                let h = state.residual_helmholtz_tv_unit(v)?;
                let dp_dv = -R * t * (h.f_vv + 1.0 / (v * v));
                if dp_dv == 0.0 || !dp_dv.is_finite() {
                    return Err(Error::InvalidInput("singular dP/dV in enthalpy"));
                }
                let dp_dt = p / t - R * t * h.f_tv;
                let dv_dt = -dp_dt / dp_dv;
                let mut h_val = -R * t * t * h.f_t + p * v - R * t;
                let mut dh_dt = t * (dv_dt * dp_dt - R * (2.0 * h.f_t + t * h.f_tt + 1.0 / t));
                let dh_dp = v - t * dv_dt;
                let mut dh_dn = Vec::with_capacity(nc);
                for i in 0..nc {
                    let dp_dni = R * t * (-h.f_vn[i] + 1.0 / v);
                    let dv_dni = -dp_dni / dp_dv;
                    dh_dn.push(t * (dv_dni * dp_dt - R * (h.f_tn[i] * t + 1.0)));
                }
                if !residual {
                    for (i, dh_i) in dh_dn.iter_mut().enumerate() {
                        let id = cubic.ideal_gas(i)?.properties(t, 1.0)?;
                        h_val += xx[i] * id.enthalpy;
                        dh_dt += xx[i] * id.enthalpy_dt;
                        *dh_i += id.enthalpy;
                    }
                }
                Ok(TpScalar {
                    value: h_val,
                    dt: dh_dt,
                    dp: dh_dp,
                    dn: dh_dn,
                })
            }
            _ => {
                let ne = self.apparent_to_real_moles(&xx)?;
                let sumne: f64 = ne.iter().sum();
                let ze: Vec<f64> = ne.iter().map(|&ni| ni / sumne).collect();
                let v_real = self.real_molar_volume_tp(t, p, &ze, phase)?;
                let v_total = v_real * sumne;
                let contrib = if residual {
                    PropertyContribution::Residual
                } else {
                    PropertyContribution::Overall
                };
                self.enthalpy_tvp(t, v_total, &xx, contrib)
            }
        }
    }

    /// Single-phase molar entropy `s` [J/(mol K)] and `(T, P, n)` derivatives (`eos::entropy`).
    pub fn entropy(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        phase: Phase,
        residual: bool,
    ) -> Result<TpScalar> {
        positive(t, "temperature")?;
        positive(p, "pressure")?;
        let xx = normalize_composition(x, self.num_components())?;

        match &self.eos {
            ThermoEos::LeeKesler(m) => {
                if self.apparent.is_some() {
                    return Err(Error::Unsupported(
                        "apparent composition is not supported for Lee-Kesler",
                    ));
                }
                let d = if residual {
                    m.residual_entropy_derivatives(t, p, &xx, phase)?
                } else {
                    m.entropy_derivatives(t, p, &xx, phase)?
                };
                Ok(TpScalar {
                    value: d.value,
                    dt: d.dt,
                    dp: d.dp,
                    dn: d.dn,
                })
            }
            ThermoEos::MultiparameterIdealMixture(m) => {
                if self.apparent.is_some() {
                    return Err(Error::Unsupported(
                        "apparent composition is not supported for NIST_MEOS_MIX",
                    ));
                }
                let st = m.total_tp(t, p, &xx, phase)?;
                if residual {
                    Ok(TpScalar {
                        value: st.residual_entropy,
                        dt: st.residual_entropy_dt,
                        dp: st.residual_entropy_dp,
                        dn: st.residual_entropy_dn,
                    })
                } else {
                    Ok(TpScalar {
                        value: st.entropy,
                        dt: st.entropy_dt,
                        dp: st.entropy_dp,
                        dn: st.entropy_dn,
                    })
                }
            }
            ThermoEos::Ideal(_) => {
                if residual {
                    return Ok(TpScalar {
                        value: 0.0,
                        dt: 0.0,
                        dp: 0.0,
                        dn: vec![0.0; xx.len()],
                    });
                }
                let ne = self.apparent_to_real_moles(&xx)?;
                let ideals = self.collect_ideals()?;
                let (s, dt, dp, dne) = ideal_entropy_tp_mix(&ideals, t, p, &ne, false)?;
                let dn = self.real_to_apparent_diff(&dne)?;
                Ok(TpScalar {
                    value: s,
                    dt,
                    dp,
                    dn,
                })
            }
            ThermoEos::Cubic(cubic) if self.apparent.is_none() => {
                let nc = xx.len();
                let state = cubic.prepare(t, &xx)?;
                let v = state.volume(p, phase)?;
                let h = state.residual_helmholtz_tv_unit(v)?;
                let z_fac = p * v / (R * t);
                positive(z_fac, "compressibility factor")?;
                let ln_z = z_fac.ln();
                let dp_dv = -R * t * (h.f_vv + 1.0 / (v * v));
                if dp_dv == 0.0 || !dp_dv.is_finite() {
                    return Err(Error::InvalidInput("singular dP/dV in entropy"));
                }
                let dp_dt = p / t - R * t * h.f_tv;
                let dv_dt = -dp_dt / dp_dv;
                let mut s_val = R * (-h.f - t * h.f_t + ln_z);
                let mut ds_dt = dv_dt * dp_dt - R * (2.0 * h.f_t + t * h.f_tt + 1.0 / t);
                let mut ds_dp = R / p - dv_dt;
                let mut ds_dn = Vec::with_capacity(nc);
                for i in 0..nc {
                    let dp_dni = R * t * (-h.f_vn[i] + 1.0 / v);
                    let dv_dni = -dp_dni / dp_dv;
                    ds_dn.push(dv_dni * dp_dt - R * (h.f_n[i] + t * h.f_tn[i] + 1.0 - ln_z));
                }
                if !residual {
                    let log_p = p.ln();
                    s_val -= R * log_p;
                    ds_dp -= R / p;
                    for (i, ds_i) in ds_dn.iter_mut().enumerate() {
                        let log_zi = if xx[i].abs() < crate::ideal_eos::LOG_CUTOFF {
                            crate::ideal_eos::LOG_CUTOFF.ln()
                        } else {
                            xx[i].ln()
                        };
                        let id = cubic.ideal_gas(i)?.properties(t, 1.0)?;
                        s_val += xx[i] * (id.entropy - R * log_zi);
                        ds_dt += xx[i] * id.enthalpy_dt / t;
                        *ds_i += id.entropy - R * (log_zi + log_p);
                    }
                }
                Ok(TpScalar {
                    value: s_val,
                    dt: ds_dt,
                    dp: ds_dp,
                    dn: ds_dn,
                })
            }
            _ => {
                let ne = self.apparent_to_real_moles(&xx)?;
                let sumne: f64 = ne.iter().sum();
                let ze: Vec<f64> = ne.iter().map(|&ni| ni / sumne).collect();
                let v_real = self.real_molar_volume_tp(t, p, &ze, phase)?;
                let v_total = v_real * sumne;
                let contrib = if residual {
                    PropertyContribution::Residual
                } else {
                    PropertyContribution::Overall
                };
                self.entropy_tvp(t, v_total, &xx, contrib)
            }
        }
    }

    /// Single-phase residual Gibbs energy `G^res` [J/mol] and `(T, P, n)` derivatives
    /// (`eos::residualGibbs`).
    pub fn residual_gibbs(&self, t: f64, p: f64, z: &[f64], phase: Phase) -> Result<TpScalar> {
        self.gibbs(t, p, z, phase, true)
    }

    /// Single-phase molar Gibbs energy `G` [J/mol] (residual or total) and `(T, P, n)` derivatives
    /// (`single_phase::TP_CalcGibbs`).
    pub fn gibbs(
        &self,
        t: f64,
        p: f64,
        z: &[f64],
        phase: Phase,
        residual: bool,
    ) -> Result<TpScalar> {
        positive(t, "temperature")?;
        positive(p, "pressure")?;
        let xx = normalize_composition(z, self.num_components())?;
        let rgas = self.gas_constant();

        match &self.eos {
            ThermoEos::Ideal(_) => {
                if residual {
                    return Ok(TpScalar {
                        value: 0.0,
                        dt: 0.0,
                        dp: 0.0,
                        dn: vec![0.0; xx.len()],
                    });
                }
                let h = self.enthalpy(t, p, &xx, phase, false)?;
                let s = self.entropy(t, p, &xx, phase, false)?;
                let dn: Vec<f64> = h.dn.iter().zip(&s.dn).map(|(hi, si)| hi - t * si).collect();
                Ok(TpScalar {
                    value: h.value - t * s.value,
                    dt: -s.value,
                    dp: -t * s.dp,
                    dn,
                })
            }
            ThermoEos::LeeKesler(m) => {
                if self.apparent.is_some() {
                    return Err(Error::Unsupported(
                        "apparent composition is not supported for Lee-Kesler",
                    ));
                }
                let d = if residual {
                    m.residual_gibbs_derivatives(t, p, &xx, phase)?
                } else {
                    m.gibbs_derivatives(t, p, &xx, phase)?
                };
                Ok(TpScalar {
                    value: d.value,
                    dt: d.dt,
                    dp: d.dp,
                    dn: d.dn,
                })
            }
            ThermoEos::MultiparameterIdealMixture(m) => {
                if self.apparent.is_some() {
                    return Err(Error::Unsupported(
                        "apparent composition is not supported for NIST_MEOS_MIX",
                    ));
                }
                let st = m.total_tp(t, p, &xx, phase)?;
                if residual {
                    Ok(TpScalar {
                        value: st.residual_gibbs_energy,
                        dt: st.residual_gibbs_energy_dt,
                        dp: st.residual_gibbs_energy_dp,
                        dn: st.residual_gibbs_energy_dn,
                    })
                } else {
                    Ok(TpScalar {
                        value: st.gibbs_energy,
                        dt: st.gibbs_energy_dt,
                        dp: st.gibbs_energy_dp,
                        dn: st.chemical_potentials,
                    })
                }
            }
            _ => {
                let ne = self.apparent_to_real_moles(&xx)?;
                let nce = ne.len();
                let sumne: f64 = ne.iter().sum();
                let ze: Vec<f64> = ne.iter().map(|&ni| ni / sumne).collect();
                let v_real = self.real_molar_volume_tp(t, p, &ze, phase)?;
                let v = v_real * sumne;
                let z_fac = p * v_real / (rgas * t);
                positive(z_fac, "compressibility factor")?;
                let ln_z = z_fac.ln();

                let h_res = self.fres_ne_tv(t, v, &ne)?;
                let mut g = rgas * t * h_res.f + p * v - sumne * rgas * t * (1.0 + ln_z);
                let mut dg_dt = rgas * (h_res.f + t * h_res.f_t - sumne * ln_z);
                let mut dg_dp = v * (1.0 - 1.0 / z_fac);
                let mut dg_dne: Vec<f64> =
                    (0..nce).map(|i| rgas * t * (h_res.f_n[i] - ln_z)).collect();

                if !residual {
                    let v_id = sumne * rgas * t / p;
                    let h_id = self.fideal_ne_tv(t, v_id, &ne)?;
                    g += rgas * t * (h_id.f + sumne);
                    dg_dt += rgas * (h_id.f + t * h_id.f_t);
                    dg_dp += sumne * rgas * t / p;
                    for i in 0..nce {
                        dg_dne[i] += rgas * t * h_id.f_n[i];
                    }
                }
                let dg_dn = self.real_to_apparent_diff(&dg_dne)?;
                Ok(TpScalar {
                    value: g,
                    dt: dg_dt,
                    dp: dg_dp,
                    dn: dg_dn,
                })
            }
        }
    }

    /// Single-phase heat capacities `(Cp, Cv)` [J/(mol K)] at `(T, P, x, phase)`.
    pub fn single_phase_heat_capacities(
        &self,
        t: f64,
        p: f64,
        x: &[f64],
        phase: Phase,
    ) -> Result<(f64, f64)> {
        let h = self.enthalpy(t, p, x, phase, false)?;
        let cp = h.dt;
        let v = self.specific_volume(t, p, x, phase)?;
        if v.dp == 0.0 || !v.dp.is_finite() {
            return Err(Error::InvalidInput("singular dV/dP in heat capacities"));
        }
        let cv = cp + t * v.dt * v.dt / v.dp;
        Ok((cp, cv))
    }

    /// Cubic pseudo-critical point (`eos::pseudo`).
    ///
    /// Supported for cubic and CPA models (in Fortran `cpa_eos` extends `cb_eos`).
    /// Returns [`Error::Unsupported`] for other models; see [`ThermoModel::pseudo_safe`].
    pub fn pseudo(&self, z: &[f64]) -> Result<PseudoCritical> {
        let xx = normalize_composition(z, self.num_components())?;
        let ne = self.apparent_to_real_moles(&xx)?;
        match &self.eos {
            ThermoEos::Cubic(cubic) => cubic.pseudo_critical(&ne),
            ThermoEos::Cpa(cpa) => cpa.cubic().pseudo_critical(&ne),
            _ => Err(Error::Unsupported(
                "pseudo is only defined for cubic/CPA EOS; use pseudo_safe for non-cubic models",
            )),
        }
    }

    /// Pseudo-critical point with SRK fallback for non-cubic models (`eos::pseudo_safe`).
    pub fn pseudo_safe(&self, z: &[f64]) -> Result<PseudoCritical> {
        let xx = normalize_composition(z, self.num_components())?;
        let ne = self.apparent_to_real_moles(&xx)?;
        if let ThermoEos::Cubic(cubic) = &self.eos {
            cubic.pseudo_critical(&ne)
        } else if let Some(alt) = &self.alternative_cubic {
            alt.pseudo_critical(&ne)
        } else if let ThermoEos::Cpa(cpa) = &self.eos {
            cpa.cubic().pseudo_critical(&ne)
        } else {
            // Ideal EOS has no alternative cubic in eosdata; fall back to Kay's rule / SRK on components.
            let names: Vec<&str> = self.components.iter().map(|c| c.ident).collect();
            let alt = Cubic::new(CubicKind::SoaveRedlichKwong, &names)?;
            alt.pseudo_critical(&ne)
        }
    }

    /// Gas-liquid or single-phase specific volume [m^3/mol] (`eos::twoPhaseSpecificVolume`).
    pub fn two_phase_specific_volume(&self, state: &TwoPhaseState<'_>) -> Result<f64> {
        if state.phase == PhaseFlag::TwoPhase {
            let [ph_x, ph_y] = state.two_phase_roots();
            let vl = self.volume_tp_value(state.temperature, state.pressure, state.x, ph_x)?;
            let vg = self.volume_tp_value(state.temperature, state.pressure, state.y, ph_y)?;
            Ok(state.beta_v * vg + state.beta_l * vl)
        } else {
            let ph = state.phase.to_fluid_phase()?;
            self.volume_tp_value(state.temperature, state.pressure, state.feed, ph)
        }
    }

    /// Gas-liquid or single-phase molar enthalpy [J/mol] (`eos::twoPhaseEnthalpy`).
    pub fn two_phase_enthalpy(&self, state: &TwoPhaseState<'_>) -> Result<f64> {
        if state.phase == PhaseFlag::TwoPhase {
            let [ph_x, ph_y] = state.two_phase_roots();
            let hl = self
                .enthalpy(state.temperature, state.pressure, state.x, ph_x, false)?
                .value;
            let hg = self
                .enthalpy(state.temperature, state.pressure, state.y, ph_y, false)?
                .value;
            Ok(state.beta_v * hg + state.beta_l * hl)
        } else {
            let ph = if state.phase == PhaseFlag::Vapor {
                Phase::Vapor
            } else {
                Phase::Liquid
            };
            Ok(self
                .enthalpy(state.temperature, state.pressure, state.feed, ph, false)?
                .value)
        }
    }

    /// Gas-liquid or single-phase molar entropy [J/(mol K)] (`eos::twoPhaseEntropy`).
    pub fn two_phase_entropy(&self, state: &TwoPhaseState<'_>) -> Result<f64> {
        if state.phase == PhaseFlag::TwoPhase {
            let [ph_x, ph_y] = state.two_phase_roots();
            let sl = self
                .entropy(state.temperature, state.pressure, state.x, ph_x, false)?
                .value;
            let sg = self
                .entropy(state.temperature, state.pressure, state.y, ph_y, false)?
                .value;
            Ok(state.beta_v * sg + state.beta_l * sl)
        } else {
            let ph = if state.phase == PhaseFlag::Vapor {
                Phase::Vapor
            } else {
                Phase::Liquid
            };
            Ok(self
                .entropy(state.temperature, state.pressure, state.feed, ph, false)?
                .value)
        }
    }

    /// Gas-liquid or single-phase molar internal energy [J/mol] (`eos::twoPhaseInternalEnergy`).
    pub fn two_phase_internal_energy(&self, state: &TwoPhaseState<'_>) -> Result<f64> {
        if state.phase == PhaseFlag::TwoPhase {
            let [ph_x, ph_y] = state.two_phase_roots();
            let ul = self.single_phase_internal_energy_tp(
                state.temperature,
                state.pressure,
                state.x,
                ph_x,
            )?;
            let ug = self.single_phase_internal_energy_tp(
                state.temperature,
                state.pressure,
                state.y,
                ph_y,
            )?;
            Ok(state.beta_v * ug + state.beta_l * ul)
        } else {
            let ph = state.phase.to_fluid_phase()?;
            self.single_phase_internal_energy_tp(state.temperature, state.pressure, state.feed, ph)
        }
    }

    fn single_phase_internal_energy_tp(
        &self,
        t: f64,
        p: f64,
        z: &[f64],
        phase: Phase,
    ) -> Result<f64> {
        if self.eos.supports_tv_helmholtz() {
            let x = normalize_composition(z, self.num_components())?;
            let v = self.volume_tp_value(t, p, &x, phase)?;
            Ok(self
                .internal_energy_tv(t, v, &x, PropertyContribution::Overall)?
                .value)
        } else {
            let h = self.enthalpy(t, p, z, phase, false)?.value;
            let v = self.volume_tp_value(t, p, z, phase)?;
            Ok(h - p * v)
        }
    }

    // -------------------------------------------------------------------------
    // Internal helpers
    // -------------------------------------------------------------------------

    pub(crate) fn apparent_to_real_moles(&self, n: &[f64]) -> Result<Vec<f64>> {
        self.apparent_to_real_moles_cow(n).map(Cow::into_owned)
    }

    pub(crate) fn apparent_to_real_moles_cow<'a>(&self, n: &'a [f64]) -> Result<Cow<'a, [f64]>> {
        if let Some(app) = &self.apparent {
            app.apparent_to_real_mole_numbers(n).map(Cow::Owned)
        } else {
            let nc = self.components.len();
            if n.len() != nc || n.iter().any(|&ni| !ni.is_finite() || ni < 0.0) {
                return Err(Error::InvalidInput(
                    "finite non-negative mole numbers matching the model required",
                ));
            }
            Ok(Cow::Borrowed(n))
        }
    }

    pub(crate) fn real_to_apparent_diff(&self, real: &[f64]) -> Result<Vec<f64>> {
        if let Some(app) = &self.apparent {
            app.real_to_apparent_diff(real)
        } else {
            Ok(real.to_vec())
        }
    }

    fn map_helmholtz_to_apparent(&self, h: HelmholtzDerivatives) -> Result<HelmholtzDerivatives> {
        if let Some(app) = &self.apparent {
            let mapped = app.real_to_apparent_differentials(
                Some(&h.f_n),
                Some(&h.f_tn),
                Some(&h.f_vn),
                Some(&h.f_nn),
            )?;
            Ok(HelmholtzDerivatives {
                f: h.f,
                f_t: h.f_t,
                f_v: h.f_v,
                f_n: mapped.f_n.unwrap_or_default(),
                f_tt: h.f_tt,
                f_tv: h.f_tv,
                f_tn: mapped.f_tn.unwrap_or_default(),
                f_vv: h.f_vv,
                f_vn: mapped.f_vn.unwrap_or_default(),
                f_nn: mapped.f_nn.unwrap_or_default(),
            })
        } else {
            Ok(h)
        }
    }

    fn collect_ideals(&self) -> Result<Vec<IdealGas>> {
        let nce = self.num_real_components();
        let mut ideals = Vec::with_capacity(nce);
        for i in 0..nce {
            ideals.push(self.ideal_gas(i)?.clone());
        }
        Ok(ideals)
    }

    /// Compute linear covolume mixture `b = sum(z_i * b_i)` [m^3/mol] for
    /// `PhaseDiscriminationMethod::VolumeCovolumeRatio` (`cubic_eos::get_b_linear_mix`).
    pub(crate) fn linear_covolume_mix(&self, z: &[f64]) -> Result<f64> {
        let xx = normalize_composition(z, self.num_components())?;
        let ne = self.apparent_to_real_moles(&xx)?;
        let cubic = match &self.eos {
            ThermoEos::Cubic(c) => Some(c.as_ref()),
            ThermoEos::Cpa(c) => Some(c.cubic()),
            _ => self.alternative_cubic.as_deref(),
        };
        if let Some(c) = cubic {
            let state = c.prepare(298.15, &ne)?;
            Ok(state.eos_covolume())
        } else {
            let names: Vec<&str> = self.components.iter().map(|c| c.ident).collect();
            let alt = Cubic::new(CubicKind::SoaveRedlichKwong, &names)?;
            let state = alt.prepare(298.15, &ne)?;
            Ok(state.eos_covolume())
        }
    }
}

fn parse_mixing_rule(name: &str) -> Result<MixingRule> {
    match name.trim().to_ascii_uppercase().as_str() {
        "VDW" | "CLASSIC" | "" => Ok(MixingRule::VdW),
        "HV1" | "HURONVIDAL1" | "HURON-VIDAL1" => Ok(MixingRule::HuronVidal1),
        "HV2" | "HURONVIDAL2" | "HURON-VIDAL2" => Ok(MixingRule::HuronVidal2),
        "NRTL" => Ok(MixingRule::Nrtl),
        "UNIFAC" => Ok(MixingRule::Unifac),
        "UMR" => Ok(MixingRule::Umr),
        "VTPR" => Ok(MixingRule::Vtpr),
        "WS" | "WONGSANDLER" | "WONG-SANDLER" => Ok(MixingRule::WongSandler),
        "HVWS" | "HV-WS" | "HVWONGSANDLER" => Ok(MixingRule::HvWongSandler),
        other => Err(Error::UnsupportedDetail(format!(
            "unsupported mixing rule: {other}"
        ))),
    }
}

fn extract_components(eos: &ThermoEos) -> Result<Vec<Component>> {
    match eos {
        ThermoEos::Cubic(m) => Ok(m.components().to_vec()),
        ThermoEos::Cpa(m) => Ok(m.cubic().components().to_vec()),
        ThermoEos::PcSaft(m) => m
            .components()
            .iter()
            .map(|c| component(c.ident).copied())
            .collect(),
        ThermoEos::SaftVrMie(m) => m
            .components()
            .iter()
            .map(|c| component(c.ident).copied())
            .collect(),
        ThermoEos::LeeKesler(m) => Ok(m.components().to_vec()),
        ThermoEos::ExtCsp(m) => Ok(m.components().to_vec()),
        ThermoEos::Multiparameter(m) => {
            let mut comp = component(m.record().ident)
                .or_else(|_| component("AR"))
                .copied()?;
            // Matches eoslibinit.f90:191-197: updates Tc, Pc, Zc, acf from MEOS
            // while retaining compdatadb molar_mass for moleWeight / speed_of_sound.
            comp.critical_temperature = m.tc();
            comp.critical_pressure = m.pc();
            comp.critical_compressibility = m.pc() / (m.rc() * m.tc() * m.gas_constant());
            comp.acentric_factor = m.record().acf;
            Ok(vec![comp])
        }
        ThermoEos::MultiparameterIdealMixture(mix) => mix
            .components()
            .iter()
            .map(|m| {
                let mut comp = component(m.record().ident).copied()?;
                comp.critical_temperature = m.tc();
                comp.critical_pressure = m.pc();
                comp.critical_compressibility = m.pc() / (m.rc() * m.tc() * m.gas_constant());
                comp.acentric_factor = m.record().acf;
                Ok(comp)
            })
            .collect(),
        ThermoEos::Mbwr(m) => {
            let ident = m.mbwr().record().map(|r| r.identifier).unwrap_or("C1");
            let mut comp = component(ident).or_else(|_| component("C1")).copied()?;
            comp.molar_mass = m.molar_mass() * 1000.0;
            if let Ok(params) = m.mbwr().source_density_parameters() {
                comp.critical_temperature = params.critical_temperature;
                comp.critical_pressure = params.critical_pressure;
                comp.acentric_factor = params.acentric_factor;
                comp.critical_compressibility = params.critical_pressure
                    / (params.critical_density * params.critical_temperature * R);
            }
            Ok(vec![comp])
        }
        ThermoEos::Pets(_)
        | ThermoEos::LjsBh(_)
        | ThermoEos::LjsWca(_)
        | ThermoEos::LjsUv(_)
        | ThermoEos::LjsUf(_) => Ok(vec![*component("AR")?]),
        ThermoEos::Ideal(m) => Ok(m.components().to_vec()),
    }
}
