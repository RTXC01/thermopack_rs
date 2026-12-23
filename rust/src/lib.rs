//! Native thermodynamic models ported from the checked-in ThermoPack fork.
//!
//! Physical models use SI molar units; the explicit reduced LJTS model uses
//! reduced units. See `docs/rust/coverage.md` for the
//! explicit migration status; this crate is not yet a complete replacement.
//!
//! # The scope
//!
//! The crate holds the equations of state, the mixing rules, the phase
//! equilibrium and the property kernels of the fork:
//!
//! * the cubic equations of state with the van der Waals, the Huron-Vidal,
//!   the NRTL, the UNIFAC and the Wong-Sandler mixing rules, the pseudo
//!   components, the volume translation and the temperature dependent beta
//!   coefficient, together with the flash, the stability analysis, the
//!   saturation states, the isotherms, the isobars, the isentropes and the
//!   isenthalpies, the Joule-Thomson inversion and the spinodal,
//! * the cubic association model and the cubic plus association model,
//! * the PC-SAFT and the SAFT-VR Mie models with their parameter databases,
//!   the radial distribution function of the cubic association model, the
//!   hard-sphere model of Boublik with its packing fractions and its pair
//!   correlation function, and the quantum corrections of the hydrogen, the
//!   helium and the neon,
//! * the pure fluid equations of state of the Lee-Kesler tables, the
//!   multiparameter models, the Bender/MBWR-19 and MBWR-32 models, the PeTS model
//!   of argon and the solid phases of the carbon dioxide and of the
//!   water,
//! * the utilities of the original: the Gauss and the Gauss-Kronrod rules,
//!   the hyperdual numbers, the chain rule and the ideal gas properties.
//!
//! # The parity
//!
//! Every kernel is ported from the original and qualified against the exact
//! source library. The reference probe `tools/rust_port/reference_probe.f90`
//! calls the original routines and reports their results, the validators of
//! `tools/rust_port` compare them with the native model and store the
//! qualified values in `tests/fixtures`. The Rust tests read those fixtures,
//! so the test suite runs without the reference library. Regenerating the
//! fixtures requires an exact-source reference build. The migration
//! status of every kernel, with the number of qualified cases and the largest
//! observed difference, is in `docs/rust/coverage.md`.
//!
//! # The performance
//!
//! The models prepare their state once and evaluate the properties of the
//! prepared state without an allocation. The preparation of a state is
//! dominated by the alpha correlation of the components and by the mixing
//! rule. The documented cubic pressure workload measured about 20 ns per
//! prepared state on its recorded host; this is not a bound for other models.
//! The measured comparison with the source, the
//! implemented optimizations and the open targets are in
//! `docs/rust/performance.md`.
//!
//! ```
//! use thermopack_rs::{Cubic, CubicKind, Phase};
//! # fn main() -> Result<(), thermopack_rs::Error> {
//! let model = Cubic::new(CubicKind::PengRobinson, &["CO2", "C1"])?;
//! let state = model.prepare(300.0, &[0.8, 0.2])?;
//! let volume = state.volume(5e6, Phase::Vapor)?;
//! let mut ln_phi = [0.0; 2];
//! state.ln_fugacity_into(volume, &mut ln_phi)?;
//! assert!(volume > state.covolume());
//! # Ok(())
//! # }
//! ```
pub mod alpha;
pub mod apparent_composition;
pub mod association;
pub mod beta;
pub mod bmcsl;
pub mod caloric;
pub mod chain_rule;
pub mod complex_model;
pub mod component;
pub mod consistency;
pub mod cpa;
pub mod cpa_data;
pub mod critical;
pub mod cubic;
pub mod envelope;
pub mod eosdata;
mod error;
pub mod excess_gibbs;
pub mod excess_gibbs_data;
pub mod extcsp;
pub mod flash;
pub mod fmt;
pub mod hardsphere_wca;
pub mod helmholtz;
pub mod hydrate;
pub mod hydrate_curves;
mod hydrogen;
pub mod hyperdual;
pub mod ideal;
pub mod ideal_eos;
pub mod isolines;
pub mod joule_thompson;
pub mod lee_kesler;
pub mod ljs;
pub mod ljs_wca;
pub mod mbwr;
pub mod mbwr_caloric;
pub mod metastable;
pub mod mixture_critical;
pub mod mixture_saturation;
pub mod mixture_spinodal;
pub mod multiparameter;
pub mod multiparameter_data;
pub mod multiparameter_ideal_mixture;
pub mod multipol;
pub mod mut_flash;
pub mod numerics;
pub mod pc_saft;
pub mod pc_saft_data;
pub mod pets;
pub mod pure_saturation_curve;
pub mod quadrature;
pub mod quadrature_data;
pub mod quality;
pub mod rdf;
pub mod saft_vrmie;
pub mod saft_vrmie_data;
pub mod solid;
pub mod solid_co2;
pub mod solid_data;
pub mod solid_saturation;
pub mod solid_water;
pub mod solideos;
pub mod speed_of_sound;
pub mod spinodal;
pub mod spinodal_properties;
pub mod state_functions;
pub mod thermo_model;
pub mod thermo_utils;
pub mod translation;
pub mod tuning;
pub mod unifac;
pub mod unifac_data;
pub mod vls;
pub mod wong_sandler;

pub use alpha::{Alpha, AlphaCorrelation, AlphaValue};
pub use apparent_composition::{
    ApparentComposition, ApparentDifferentials, ApparentFugacityResult, MIN_MOL_NUM,
};
pub use association::{
    AssocCombRule, AssociationHelmholtz, AssociationParams, AssociationPressureJet,
    AssociationRdfProvider, DeltaCombRule,
};
pub use beta::{Beta, BetaCorrelation, BetaValue};
pub use caloric::{
    CaloricFlashOptions, EquilibriumProperties, EquilibriumResponse, VolumeFlashOptions,
};
pub use complex_model::{init_umr, init_umr_with_refs, init_vtpr, init_vtpr_with_refs};
pub use component::{Component, component, components};
pub use consistency::ConsistencyReport;
pub use cpa::{
    Cpa, CpaComponent, CpaCubicKind, CpaDerivatives, CpaFugacityDerivatives, CpaHelmholtz,
    CpaOptions, CpaPressureJet, CpaSaturation, CpaState, CpaTpState, PreparedCpa,
};
pub use cpa_data::{AssocScheme, CpaBinaryRecord, CpaPureRecord};
pub use cubic::{
    Cubic, CubicHelmholtz, CubicKind, CubicOptions, Phase, PreparedState, Pressure, PseudoCritical,
    Residual, Saturation, TvProperties,
};
pub use eosdata::{
    EOS_DESCRIPTORS, EosDescriptor, EosFamily, EosId, LiquidType, PhaseDiscriminationMethod,
    PhaseFlag, PropertyContribution, eos_descriptor_from_sub_id, is_pr_eos, is_saft_eos,
    is_srk_eos, lookup_eos_descriptor,
};
pub use error::{Error, Result};
pub use excess_gibbs::{ExcessGibbsMixture, MixingRule};
pub use excess_gibbs_data::{ExcessGibbsRecord, GeCorrelation};
pub use extcsp::{
    ExtCsp, ExtCspCaloricTv, ExtCspDerivatives, ExtCspFugacityDerivatives, ExtCspHelmholtz,
    ExtCspOptions, ExtCspPressure, ExtCspReferenceKind,
};
pub use flash::{
    FlashOptions, FlashPhase, FlashResult, RachfordRiceIteration, Stability, StabilityTrial,
};
pub use hardsphere_wca::{CavityDistribution, CavityEtaDerivatives};
pub use helmholtz::{DensityHelmholtz, HelmholtzDerivatives, PureHelmholtz, PurePressure};
pub use hydrate::{
    HydrateFugacityTvn, HydrateModel, KiharaCellParam, KiharaParams, KiharaRecord,
    WaterFugacityResult,
};
pub use hydrate_curves::{
    HydrateAppearanceCurve, HydrateCurvePoint, SinglePhaseHydratePoint, SinglePhaseHydrateSpec,
    ThreePhaseHydratePoint, ThreePhaseHydrateSpec, TwoPhaseHydratePoint, TwoPhaseHydrateSpec,
};
pub use ideal::{EntropyReference, IdealGas, IdealProperties};
pub use ideal_eos::{IdealEos, IdealTpState, LOG_CUTOFF};
pub use lee_kesler::{
    BwrCoeffs, BwrCoeffsDiff1, BwrCoeffsDiff2, LeeKesler, LeeKeslerDerivatives,
    LeeKeslerFugacityDerivatives, LeeKeslerState, PreparedLeeKesler,
};
pub use ljs::{
    ALPHA_LJS, LjUfPotential, LjsBh, LjsControl, LjsPropertyDerivatives, LjsState, LjsTpState,
    LjsTvState, LjsUf, LjsUfControl, LjsUv, LjsUvControl, LjsVolumeIteration, PreparedLjsBh,
    PreparedLjsUf, PreparedLjsUv,
};
pub use ljs_wca::{LjsWca, LjsWcaControl, PreparedLjsWca};
pub use mbwr::{
    Mbwr, MbwrDensityIteration, MbwrDensityParameters, MbwrDensityPath, MbwrEquilibrium,
    MbwrExtremumResult, MbwrHelmholtzTerm, MbwrInitialization, MbwrKind, MbwrMetadataStatus,
    MbwrPressure, MbwrRecord, PreparedMbwr, PreparedMbwrDensity, mbwr_records,
};
pub use mbwr::{MbwrResidualTp, MbwrTpDerivatives, MbwrTpQuantity};
pub use mbwr_caloric::{
    MbwrEquilibriumTv, MbwrFluid, MbwrSourceTpProperties, MbwrSourceTpState, MbwrTpProperties,
    MbwrTvProperties, MbwrTvQuantity, PreparedMbwrFluid, PreparedMbwrFluidTp, PreparedMbwrSourceTp,
};
pub use mixture_saturation::{MixtureSaturation, SaturationKind};
pub use multiparameter::{
    HelmholtzJet, LennardJonesKind, LennardJonesParameters, MeosReferenceState, Multiparameter,
    MultiparameterDensityIteration, MultiparameterEquilibrium, MultiparameterEquilibriumTv,
    MultiparameterPressureJet, MultiparameterSpinodalBracket, MultiparameterState,
    PreparedMultiparameter,
};
pub use multiparameter_data::{
    AncillarySatDensity, IdealGasHelmholtz, MultiparameterRecord, lookup_multiparameter_record,
};
pub use multiparameter_ideal_mixture::{
    MultiparameterIdealMixture, MultiparameterIdealMixtureState,
    MultiparameterIdealMixtureTotalState,
};
pub use multipol::{MultipolHelmholtz, MultipolParams, MultipolPressureJet};
pub use pc_saft::{
    PcSaft, PcSaftComponent, PcSaftDerivatives, PcSaftFugacityDerivatives, PcSaftHelmholtz,
    PcSaftKind, PcSaftOptions, PcSaftPressureJet, PcSaftSaturation, PcSaftState, PcSaftTpState,
    PreparedPcSaft,
};
pub use pc_saft_data::{PcSaftKijRecord, PcSaftRecord};
pub use pets::{
    PETS_ALPHA_VDW, Pets, PetsContributions, PetsDiameter, PetsEquilibrium, PetsEquilibriumTv,
    PetsTvProperties, PetsVolumeIteration, PreparedPets, PureCriticalPoint,
};
pub use saft_vrmie::{
    HardSphereReference, MieOptions, MieTerms, PackingRule, PreparedSaftVrMie, QuantumVariant,
    SaftVrMie, SaftVrMieComponent, SaftVrMieDerivatives, SaftVrMieFugacityDerivatives,
    SaftVrMieHelmholtz, SaftVrMieHelmholtzTerms, SaftVrMiePressureJet, SaftVrMieSaturation,
    SaftVrMieState, SaftVrMieTpState,
};
pub use saft_vrmie_data::{SaftVrMieKijRecord, SaftVrMieLijRecord, SaftVrMieRecord};
pub use solid::SolidLine;
pub use solid_co2::SolidCo2;
pub use solid_data::{
    SolidCorrelation, lookup_melting_correlation, lookup_sublimation_correlation,
};
pub use solid_saturation::{
    SingleCompSolidEnvelope, SolidEnvelope, SolidEnvelopePoint, SolidExtrapolation,
    SolidFluidResidual, SolidFluidSingleCompResult, SolidGibbs, SolidSaturation,
    SolidSaturationSpecification, ThreePhaseCriticalPoint, ThreePhaseLinePoint, ThreePhaseMode,
    ThreePhaseSpec, ThreePhaseState, TripleAreaEdge, TripleLineDifferentials,
};
pub use solid_water::{PreparedSolidWater, SolidWater, SolidWaterGibbs, SolidWaterState};
pub use solideos::{
    FluidSolidModel, SolidEos, SolidFugacity, SolidProperty, TpFugacity, TpProperty, TvnThermo,
    solid_water_with_fluid_reference,
};
pub use state_functions::{
    PhaseSplitDerivatives, StateFuncMatrix, StateSpec, SvDerivatives, UvDerivatives,
};
pub use thermo_model::{
    CriticalParam, CubicInitOptions, DEFAULT_P_MAX, DEFAULT_P_MIN, DEFAULT_T_MAX, DEFAULT_T_MIN,
    ThermoEos, ThermoInitOptions, ThermoModel, TpFugacityResult, TpScalar, TvChemicalPotential,
    TvFugacity, TvPressure, TvProperty, TwoPhaseState, parse_component_list,
};
pub use thermo_utils::{
    PhaseDecomposition, WilsonK, get_n_solids, is_single_comp, is_two_comp, max_comp,
    phase_is_fake, phase_to_phase_vec,
};
pub use translation::{TranslationKind, TranslationValue, VolumeTranslation};
pub use tuning::{HvPairParams, VolumeShiftParams, WsPairParams};
pub use unifac::{Unifac, UnifacExcessGibbs, UnifacVariant};
pub use unifac_data::{
    UnifacComponent, UnifacInteraction, UnifacSubGroup, lookup_unifac_component,
    lookup_unifac_interaction,
};
pub use vls::{
    PhaseComposition, VlsFlashResult, VlsPhase, VlsPropertyResult, VlsState, VlsThermoResult,
    VlwsPhaseInput,
};

/// Gas constant [J/(mol K)], using the exact expression from ThermoPack.
pub const R: f64 = 6.02214076e23 * 1.380649e-23;

/// The Avogadro constant in inverse mole.
pub const N_A: f64 = 6.02214076e23;
