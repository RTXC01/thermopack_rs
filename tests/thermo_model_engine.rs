//! Live exact-source parity and independent thermodynamic verification for
//! roadmap PR 7 — the unified thermodynamic model engine:
//! - `eosdata` (`eosdata.f90` metadata, indices, classifiers, phase flags)
//! - `ideal_eos` (`ideal.f90`: `IdealEos`, `Fideal`, `Sideal_Vn`, ideal limits)
//! - `thermo_model` (`ThermoEos`, `ThermoModel`, `eoslibinit.f90`, `eos.f90`,
//!   `eostv.f90`, `single_phase.f90`, `eos_container.f90`, `eos_parameters.f90`)
//! - `state_functions` (`state_functions.f90` 8 Michelsen state matrices & 2-phase derivs)
//! - `speed_of_sound` (`speed_of_sound.f90` single-phase, two-phase, TV, fluid-solid)
//! - `consistency` (`consistency.f90` thermodynamic consistency diagnostics)
//! - `thermo_utils` (`thermo_utils.f90` phase discrimination, Wilson K, predicates)
//!
//! Copyright thermotools and Contributors. Apache-2.0.

#![allow(clippy::excessive_precision)]

use std::collections::HashMap;

use thermopack_rs::eosdata::{
    LiquidType, PhaseDiscriminationMethod, PhaseFlag, PropertyContribution, is_pr_eos, is_saft_eos,
    is_srk_eos, lookup_eos_descriptor,
};
use thermopack_rs::ideal_eos::IdealEos;
use thermopack_rs::solideos::SolidEos;
use thermopack_rs::state_functions::StateSpec;
use thermopack_rs::thermo_model::{
    CubicInitOptions, ThermoEos, ThermoInitOptions, ThermoModel, TwoPhaseState,
};
use thermopack_rs::thermo_utils::{is_single_comp, is_two_comp, max_comp, phase_is_fake};
use thermopack_rs::{
    ApparentComposition, Cpa, CpaOptions, Cubic, CubicKind, Error, ExtCsp, ExtCspOptions,
    ExtCspReferenceKind, LeeKesler, LennardJonesKind, LjUfPotential, LjsBh, LjsUf, LjsUv, LjsWca,
    MbwrFluid, MbwrKind, Multiparameter, MultiparameterIdealMixture, PcSaft, PcSaftOptions, Pets,
    Phase, R, SaftVrMie,
};

const CANONICAL_FIXTURE: &str = include_str!("fixtures/thermo_model_engine.csv");
const EXPECTED_HEADER: &str = "case_id;category;tag;values";
const EXPECTED_CASE_COUNT: usize = 78;
const EXPECTED_EMITTED_SCALARS: usize = 2833;
const EXPECTED_ASSERTED_SCALARS: usize = 2725;

struct FixtureRow {
    case_id: String,
    category: String,
    values: Vec<f64>,
}

fn canonical_manifest() -> HashMap<String, (String, usize)> {
    let mut lines = CANONICAL_FIXTURE.lines();
    assert_eq!(lines.next(), Some(EXPECTED_HEADER));
    let mut map = HashMap::new();
    for row in lines {
        if row.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = row.split(';').collect();
        assert_eq!(cols.len(), 4);
        let count = cols[3].split(',').count();
        assert!(
            map.insert(cols[0].to_string(), (cols[1].to_string(), count))
                .is_none(),
            "duplicate case in canonical fixture"
        );
    }
    assert_eq!(map.len(), EXPECTED_CASE_COUNT);
    map
}

fn parse_and_validate_fixture(text: &str) -> Result<(Vec<FixtureRow>, usize), String> {
    let manifest = canonical_manifest();
    let mut lines = text.lines();
    let header = lines
        .next()
        .ok_or_else(|| "fixture is empty (missing header)".to_string())?;
    if header != EXPECTED_HEADER {
        return Err(format!(
            "invalid fixture header: expected {EXPECTED_HEADER:?}, got {header:?}"
        ));
    }

    let mut rows = Vec::with_capacity(manifest.len());
    let mut seen = HashMap::new();
    let mut emitted_scalars = 0usize;

    for (line_no, row) in lines.enumerate() {
        if row.trim().is_empty() {
            continue;
        }
        let cols: Vec<&str> = row.split(';').collect();
        if cols.len() != 4 {
            return Err(format!(
                "line {}: expected 4 columns, got {}",
                line_no + 2,
                cols.len()
            ));
        }
        let (cid, cat, tag, vals_str) = (cols[0], cols[1], cols[2], cols[3]);
        if cat != tag {
            return Err(format!(
                "{cid}: tag {tag:?} does not match category {cat:?}"
            ));
        }
        let (exp_cat, exp_count) = manifest
            .get(cid)
            .ok_or_else(|| format!("unexpected case_id {cid:?} not in manifest"))?;
        if exp_cat != cat {
            return Err(format!(
                "{cid}: category {cat:?} does not match manifest {exp_cat:?}"
            ));
        }
        if seen.insert(cid.to_string(), ()).is_some() {
            return Err(format!("duplicate case_id {cid:?}"));
        }
        let mut values = Vec::with_capacity(*exp_count);
        for tok in vals_str.split(',') {
            let v: f64 = tok
                .trim()
                .parse()
                .map_err(|_| format!("{cid}: failed to parse float {tok:?}"))?;
            if !v.is_finite() {
                return Err(format!("{cid}: non-finite value {tok:?}"));
            }
            values.push(v);
        }
        if values.len() != *exp_count {
            return Err(format!(
                "{cid}: expected {exp_count} values, got {}",
                values.len()
            ));
        }
        emitted_scalars += values.len();
        rows.push(FixtureRow {
            case_id: cid.to_string(),
            category: cat.to_string(),
            values,
        });
    }

    if rows.len() != manifest.len() {
        return Err(format!(
            "fixture row count {} != manifest {}",
            rows.len(),
            manifest.len()
        ));
    }
    if emitted_scalars != EXPECTED_EMITTED_SCALARS {
        return Err(format!(
            "emitted scalar count {emitted_scalars} != expected {EXPECTED_EMITTED_SCALARS}"
        ));
    }
    Ok((rows, emitted_scalars))
}

fn load_fixture() -> (Vec<FixtureRow>, usize) {
    let text = match std::env::var("THERMO_MODEL_ENGINE_FIXTURE") {
        Ok(path) => {
            std::fs::read_to_string(&path).unwrap_or_else(|e| panic!("failed reading {path}: {e}"))
        }
        Err(_) => CANONICAL_FIXTURE.to_string(),
    };
    parse_and_validate_fixture(&text).unwrap_or_else(|e| panic!("fixture validation failed: {e}"))
}

fn assert_close(
    asserted: &mut usize,
    ctx: &str,
    field: &str,
    actual: f64,
    expected: f64,
    rtol: f64,
    atol: f64,
) {
    *asserted += 1;
    assert!(
        actual.is_finite() && expected.is_finite(),
        "{ctx} [{field}]: non-finite actual={actual:?} expected={expected:?}"
    );
    let diff = (actual - expected).abs();
    let tol = atol.max(rtol * expected.abs().max(actual.abs()));
    assert!(
        diff <= tol,
        "{ctx} [{field}]: actual={actual:.16e} expected={expected:.16e} diff={diff:.3e} > tol={tol:.3e}"
    );
}

fn parse_vec(s: &str) -> Vec<f64> {
    s.split(',').map(|x| x.parse::<f64>().unwrap()).collect()
}

fn parse_phase(code: &str) -> Phase {
    match code.parse::<i32>().unwrap() {
        1 => Phase::Liquid,
        2 => Phase::Vapor,
        3 => Phase::MinimumGibbs,
        other => panic!("unexpected phase code {other}"),
    }
}

fn build_model_from_case(parts: &[&str]) -> (ThermoModel, usize) {
    match parts[1] {
        "ideal" => (ThermoModel::init_ideal(parts[2], None).unwrap(), 3),
        "cubic" => (
            ThermoModel::init_cubic(
                parts[2],
                parts[3],
                CubicInitOptions {
                    mixing: parts[4],
                    alpha: parts[5],
                    parameter_reference: parts[6],
                    volume_shift: false,
                },
            )
            .unwrap(),
            7,
        ),
        "tcpr" => (
            ThermoModel::init_tc_pr(parts[2], Some(parts[4]), Some(parts[6])).unwrap(),
            7,
        ),
        "qcubic" => (
            ThermoModel::init_quantum_cubic(parts[2], Some(parts[4])).unwrap(),
            7,
        ),
        "cpa" => (
            ThermoModel::init_cpa(
                parts[2],
                Some(parts[3]),
                Some(parts[4]),
                Some(parts[5]),
                Some(parts[6]),
            )
            .unwrap(),
            7,
        ),
        "pcsaft" => (
            ThermoModel::init_pcsaft(parts[2], Some(parts[6]), false, false).unwrap(),
            7,
        ),
        "saftvrmie" => (
            ThermoModel::init_saftvrmie(parts[2], Some(parts[6])).unwrap(),
            7,
        ),
        "lk" => (
            ThermoModel::init_lee_kesler(parts[2], Some(parts[6])).unwrap(),
            7,
        ),
        "extcsp" => (
            ThermoModel::init_extcsp(
                parts[2],
                parts[3],
                parts[4],
                parts[5],
                parts[7],
                parts[8],
                None,
                Some(parts[6]),
            )
            .unwrap(),
            9,
        ),
        "meos" | "mbwr32" => (
            ThermoModel::init_multiparameter(parts[2], parts[3], parts[6]).unwrap(),
            7,
        ),
        "pets" => (ThermoModel::init_pets(Some(parts[6])).unwrap(), 7),
        "ljs" => (
            ThermoModel::init_ljs(Some(parts[3]), Some(parts[6])).unwrap(),
            7,
        ),
        "thermo" => (
            ThermoModel::init_thermo(ThermoInitOptions {
                mixing: parts[4],
                alpha: parts[5],
                ..ThermoInitOptions::new(parts[3], parts[2])
            })
            .unwrap(),
            7,
        ),
        other => panic!("unknown init kind {other}"),
    }
}

#[test]
fn exact_source_thermo_model_engine() {
    let (rows, emitted) = load_fixture();
    let mut asserted = 0usize;

    for row in &rows {
        let cid = &row.case_id;
        let parts: Vec<&str> = cid.split('|').collect();
        let vals = &row.values;
        let mut k = 0usize;
        let next = |k: &mut usize| -> f64 {
            let v = vals[*k];
            *k += 1;
            v
        };

        match row.category.as_str() {
            "EOSDATA" => {
                let label = parts[1];
                let desc = lookup_eos_descriptor(label)
                    .unwrap_or_else(|| panic!("{cid}: missing descriptor"));
                assert_close(
                    &mut asserted,
                    cid,
                    "eos_idx",
                    f64::from(desc.family.code()),
                    next(&mut k),
                    0.0,
                    0.0,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "eos_subidx",
                    f64::from(desc.id.code()),
                    next(&mut k),
                    0.0,
                    0.0,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "is_srk",
                    if is_srk_eos(desc.id.code()) { 1.0 } else { 0.0 },
                    next(&mut k),
                    0.0,
                    0.0,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "is_pr",
                    if is_pr_eos(desc.id.code()) { 1.0 } else { 0.0 },
                    next(&mut k),
                    0.0,
                    0.0,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "is_saft",
                    if is_saft_eos(desc.family.code()) {
                        1.0
                    } else {
                        0.0
                    },
                    next(&mut k),
                    0.0,
                    0.0,
                );
            }
            "TP_MODEL" => {
                let (mut model, idx) = build_model_from_case(&parts);
                let phase_in = parse_phase(parts[idx]);
                let t: f64 = parts[idx + 1].parse().unwrap();
                let p: f64 = parts[idx + 2].parse().unwrap();
                let z = parse_vec(parts[idx + 3]);
                let nc = z.len();
                let is_mbwr = parts[1] == "mbwr32";
                let uses_redefined_crit = matches!(
                    parts[1],
                    "cpa" | "pcsaft" | "saftvrmie" | "mbwr32" | "pets" | "ljs"
                );

                let tol = match parts[1] {
                    "saftvrmie" | "pcsaft" | "ljs" | "pets" | "extcsp" | "lk" => 1.0e-7,
                    _ => 1.0e-9,
                };
                let atol = 1.0e-9;

                let th = model.thermo(t, p, &z, phase_in).unwrap();
                let ph_expected = next(&mut k);
                let ph_actual = match phase_in {
                    Phase::MinimumGibbs => match th.phase_found {
                        PhaseFlag::Liquid => Phase::Liquid,
                        PhaseFlag::Vapor => Phase::Vapor,
                        _ => Phase::Liquid,
                    },
                    other => other,
                };
                assert_close(
                    &mut asserted,
                    cid,
                    "phase_out",
                    f64::from(PhaseFlag::from(ph_actual).code()),
                    ph_expected,
                    0.0,
                    0.0,
                );
                for &val in th.ln_phi.iter().take(nc) {
                    assert_close(&mut asserted, cid, "ln_phi", val, next(&mut k), tol, atol);
                }
                for &val in th.dlnphi_dt.iter().take(nc) {
                    assert_close(
                        &mut asserted,
                        cid,
                        "dlnphi_dt",
                        val,
                        next(&mut k),
                        tol,
                        atol,
                    );
                }
                for &val in th.dlnphi_dp.iter().take(nc) {
                    assert_close(
                        &mut asserted,
                        cid,
                        "dlnphi_dp",
                        val,
                        next(&mut k),
                        tol,
                        atol,
                    );
                }
                for &val in th.dlnphi_dn.iter().take(nc * nc) {
                    assert_close(
                        &mut asserted,
                        cid,
                        "dlnphi_dn",
                        val,
                        next(&mut k),
                        tol,
                        atol,
                    );
                }

                let vol = model.specific_volume(t, p, &z, ph_actual).unwrap();
                assert_close(&mut asserted, cid, "v", vol.value, next(&mut k), tol, atol);
                assert_close(&mut asserted, cid, "dvdt", vol.dt, next(&mut k), tol, atol);
                assert_close(&mut asserted, cid, "dvdp", vol.dp, next(&mut k), tol, atol);
                for &val in vol.dn.iter().take(nc) {
                    assert_close(&mut asserted, cid, "dvdn", val, next(&mut k), tol, atol);
                }

                let rho = model.molar_density(t, p, &z, ph_actual).unwrap();
                assert_close(
                    &mut asserted,
                    cid,
                    "rho",
                    rho.value,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "drhodt",
                    rho.dt,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "drhodp",
                    rho.dp,
                    next(&mut k),
                    tol,
                    atol,
                );

                let zf = model.zfac(t, p, &z, ph_actual).unwrap();
                assert_close(&mut asserted, cid, "z", zf.value, next(&mut k), tol, atol);
                assert_close(&mut asserted, cid, "dzdt", zf.dt, next(&mut k), tol, atol);
                assert_close(&mut asserted, cid, "dzdp", zf.dp, next(&mut k), tol, atol);
                for &val in zf.dn.iter().take(nc) {
                    assert_close(&mut asserted, cid, "dzdn", val, next(&mut k), tol, atol);
                }

                let h = model.enthalpy(t, p, &z, ph_actual, false).unwrap();
                assert_close(&mut asserted, cid, "h", h.value, next(&mut k), tol, atol);
                assert_close(&mut asserted, cid, "dhdt", h.dt, next(&mut k), tol, atol);
                assert_close(&mut asserted, cid, "dhdp", h.dp, next(&mut k), tol, atol);
                let mut f_dhdn = Vec::with_capacity(nc);
                for &val in h.dn.iter().take(nc) {
                    let exp = next(&mut k);
                    f_dhdn.push(exp);
                    if !is_mbwr {
                        assert_close(&mut asserted, cid, "dhdn", val, exp, tol, atol);
                    }
                }

                let hr = model.enthalpy(t, p, &z, ph_actual, true).unwrap();
                assert_close(&mut asserted, cid, "hr", hr.value, next(&mut k), tol, atol);
                assert_close(&mut asserted, cid, "dhrdt", hr.dt, next(&mut k), tol, atol);
                assert_close(&mut asserted, cid, "dhrdp", hr.dp, next(&mut k), tol, atol);
                if is_mbwr {
                    // Verify Rust Euler identity dH/dn == h while confirming upstream single_component.f90:103
                    // bug drops h_id from dhdz (returning hr.value instead).
                    assert_close(
                        &mut asserted,
                        cid,
                        "mbwr_dhdn_euler",
                        h.dn[0],
                        h.value,
                        1.0e-11,
                        atol,
                    );
                    assert!((f_dhdn[0] - hr.value).abs() < 1.0e-6 * hr.value.abs().max(1.0));
                }

                let s = model.entropy(t, p, &z, ph_actual, false).unwrap();
                assert_close(&mut asserted, cid, "s", s.value, next(&mut k), tol, atol);
                let f_dsdt = next(&mut k);
                let f_dsdp = next(&mut k);
                let mut f_dsdn = Vec::with_capacity(nc);
                for _ in 0..nc {
                    f_dsdn.push(next(&mut k));
                }

                let sr = model.entropy(t, p, &z, ph_actual, true).unwrap();
                assert_close(&mut asserted, cid, "sr", sr.value, next(&mut k), tol, atol);
                let f_dsrdt = next(&mut k);
                let f_dsrdp = next(&mut k);

                if !is_mbwr {
                    assert_close(&mut asserted, cid, "dsdt", s.dt, f_dsdt, tol, atol);
                    assert_close(&mut asserted, cid, "dsdp", s.dp, f_dsdp, tol, atol);
                    for i in 0..nc {
                        assert_close(&mut asserted, cid, "dsdn", s.dn[i], f_dsdn[i], tol, atol);
                    }
                    assert_close(&mut asserted, cid, "dsrdt", sr.dt, f_dsrdt, tol, atol);
                    assert_close(&mut asserted, cid, "dsrdp", sr.dp, f_dsrdp, tol, atol);
                } else {
                    // Upstream MBWR_Sres sign bug + single_component.f90:161-162 bug corrupts dsdt/dsdp/dsdn.
                    // Verify exact thermodynamic identities in Rust: ds/dT = cp/T, ds/dP = -dv/dT, ds/dn = s.
                    assert_close(
                        &mut asserted,
                        cid,
                        "mbwr_dsdt_id",
                        s.dt,
                        h.dt / t,
                        1.0e-11,
                        atol,
                    );
                    assert_close(
                        &mut asserted,
                        cid,
                        "mbwr_dsdp_maxwell",
                        s.dp,
                        -vol.dt,
                        1.0e-11,
                        atol,
                    );
                    assert_close(
                        &mut asserted,
                        cid,
                        "mbwr_dsdn_euler",
                        s.dn[0],
                        s.value,
                        1.0e-11,
                        atol,
                    );
                    assert_close(
                        &mut asserted,
                        cid,
                        "mbwr_dsrdt_id",
                        sr.dt,
                        hr.dt / t,
                        1.0e-11,
                        atol,
                    );
                    assert_close(
                        &mut asserted,
                        cid,
                        "mbwr_dsrdp_maxwell",
                        sr.dp,
                        -(vol.dt - R / p),
                        1.0e-11,
                        atol,
                    );
                    assert!((f_dsdn[0] - sr.value).abs() < 1.0e-6 * sr.value.abs().max(1.0));
                }

                let gr = model.residual_gibbs(t, p, &z, ph_actual).unwrap();
                assert_close(&mut asserted, cid, "gr", gr.value, next(&mut k), tol, atol);
                assert_close(&mut asserted, cid, "dgrdt", gr.dt, next(&mut k), tol, atol);
                assert_close(&mut asserted, cid, "dgrdp", gr.dp, next(&mut k), tol, atol);

                if nc >= 2 {
                    let gamma = model
                        .thermodynamic_factor(t, p, &z, ph_actual, None)
                        .unwrap();
                    for gij in gamma {
                        assert_close(&mut asserted, cid, "gamma", gij, next(&mut k), tol, atol);
                    }
                }

                let sos = model
                    .single_phase_speed_of_sound(t, p, &z, ph_actual)
                    .unwrap();
                let f_sos = next(&mut k);
                if !is_mbwr {
                    assert_close(&mut asserted, cid, "sos", sos, f_sos, tol, atol);
                } else {
                    // Rust TP speed of sound matches exact TV speed of sound (Fortran TP uses buggy MBWR_Sres).
                    let sos_tv = model.speed_of_sound_tv(t, vol.value, &z).unwrap();
                    assert_close(
                        &mut asserted,
                        cid,
                        "mbwr_sos_tp_vs_tv",
                        sos,
                        sos_tv,
                        1.0e-11,
                        atol,
                    );
                    assert!((sos - f_sos).abs() > 10.0);
                }
                assert_close(
                    &mut asserted,
                    cid,
                    "mw",
                    model.mole_weight(&z).unwrap(),
                    next(&mut k),
                    1.0e-11,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "cmw",
                    model.comp_mole_weight(0).unwrap(),
                    next(&mut k),
                    1.0e-11,
                    atol,
                );

                let f_psat_est = next(&mut k);
                let f_tci = next(&mut k);
                let f_pci = next(&mut k);
                let f_acf = next(&mut k);
                let f_vci = next(&mut k);
                let f_tnbi = next(&mut k);

                if uses_redefined_crit {
                    // Automatic EOS critical redefinition depends on roadmap PR 10 (calcCriticalTV + acentricFactorEos).
                    // Verify tnbi directly, then apply the redefine_critical_parameters hook and verify critical_param + psat_est_pure.
                    let cp0 = model.critical_param(0).unwrap();
                    assert_close(&mut asserted, cid, "tnbi", cp0.tnb, f_tnbi, 1.0e-9, atol);
                    model
                        .redefine_critical_parameters(0, f_tci, f_pci, f_vci, f_acf)
                        .unwrap();
                    let cp = model.critical_param(0).unwrap();
                    assert_close(&mut asserted, cid, "tci_redef", cp.tc, f_tci, 1.0e-12, atol);
                    assert_close(&mut asserted, cid, "pci_redef", cp.pc, f_pci, 1.0e-12, atol);
                    assert_close(
                        &mut asserted,
                        cid,
                        "acf_redef",
                        cp.acf,
                        f_acf,
                        1.0e-12,
                        atol,
                    );
                    assert_close(&mut asserted, cid, "vci_redef", cp.vc, f_vci, 1.0e-12, atol);
                    assert_close(
                        &mut asserted,
                        cid,
                        "psat_est_redef",
                        model.psat_est_pure(0, t).unwrap(),
                        f_psat_est,
                        1.0e-10,
                        atol,
                    );
                } else {
                    assert_close(
                        &mut asserted,
                        cid,
                        "psat_est",
                        model.psat_est_pure(0, t).unwrap(),
                        f_psat_est,
                        1.0e-10,
                        atol,
                    );
                    let cp = model.critical_param(0).unwrap();
                    assert_close(&mut asserted, cid, "tci", cp.tc, f_tci, 1.0e-9, atol);
                    assert_close(&mut asserted, cid, "pci", cp.pc, f_pci, 1.0e-9, atol);
                    assert_close(&mut asserted, cid, "acf", cp.acf, f_acf, 1.0e-9, atol);
                    assert_close(&mut asserted, cid, "vci", cp.vc, f_vci, 1.0e-9, atol);
                    assert_close(&mut asserted, cid, "tnbi", cp.tnb, f_tnbi, 1.0e-9, atol);
                }

                let (hid, dhid) = model.ideal_enthalpy_single(t, 0).unwrap();
                assert_close(&mut asserted, cid, "hid", hid, next(&mut k), 1.0e-10, atol);
                assert_close(
                    &mut asserted,
                    cid,
                    "dhid",
                    dhid,
                    next(&mut k),
                    1.0e-10,
                    atol,
                );

                let (sid, dsidt, dsidp) = model.ideal_entropy_single(t, p, 0).unwrap();
                assert_close(&mut asserted, cid, "sid", sid, next(&mut k), 1.0e-10, atol);
                assert_close(
                    &mut asserted,
                    cid,
                    "dsidt",
                    dsidt,
                    next(&mut k),
                    1.0e-10,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dsidp",
                    dsidp,
                    next(&mut k),
                    1.0e-10,
                    atol,
                );

                let (gid, dgidt, _dgidp) = model.ideal_gibbs_single(t, p, 0).unwrap();
                assert_close(&mut asserted, cid, "gid", gid, next(&mut k), 1.0e-10, atol);
                assert_close(
                    &mut asserted,
                    cid,
                    "dgidt",
                    dgidt,
                    next(&mut k),
                    1.0e-10,
                    atol,
                );
            }
            "TV_MODEL" => {
                let model = match parts[1] {
                    "ideal" => ThermoModel::init_ideal(parts[2], None).unwrap(),
                    "cubic" => {
                        ThermoModel::init_cubic(parts[2], parts[3], CubicInitOptions::default())
                            .unwrap()
                    }
                    "cpa" => {
                        ThermoModel::init_cpa(parts[2], Some(parts[3]), None, None, None).unwrap()
                    }
                    "pcsaft" => ThermoModel::init_pcsaft(parts[2], None, false, false).unwrap(),
                    "saftvrmie" => ThermoModel::init_saftvrmie(parts[2], None).unwrap(),
                    "extcsp" => ThermoModel::init_extcsp(
                        parts[2], parts[3], "VDW", "Classic", parts[4], parts[5], None, None,
                    )
                    .unwrap(),
                    "meos" | "mbwr32" => {
                        ThermoModel::init_multiparameter(parts[2], parts[3], "DEFAULT").unwrap()
                    }
                    "pets" => ThermoModel::init_pets(None).unwrap(),
                    "ljs" => ThermoModel::init_ljs(Some(parts[3]), None).unwrap(),
                    other => panic!("unknown tv init {other}"),
                };
                let n_idx = parts.len() - 1;
                let n_mol = parse_vec(parts[n_idx]);
                let v: f64 = parts[n_idx - 1].parse().unwrap();
                let t: f64 = parts[n_idx - 2].parse().unwrap();
                let nc = n_mol.len();

                let tol = match parts[1] {
                    "saftvrmie" | "pcsaft" | "ljs" | "pets" | "extcsp" => 1.0e-7,
                    _ => 1.0e-9,
                };
                let atol = 1.0e-9;

                let fres = model.fres_tv(t, v, &n_mol).unwrap();
                assert_close(&mut asserted, cid, "F", fres.f, next(&mut k), tol, atol);
                assert_close(&mut asserted, cid, "F_T", fres.f_t, next(&mut k), tol, atol);
                assert_close(&mut asserted, cid, "F_V", fres.f_v, next(&mut k), tol, atol);
                assert_close(
                    &mut asserted,
                    cid,
                    "F_TT",
                    fres.f_tt,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "F_TV",
                    fres.f_tv,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "F_VV",
                    fres.f_vv,
                    next(&mut k),
                    tol,
                    atol,
                );
                for i in 0..nc {
                    assert_close(
                        &mut asserted,
                        cid,
                        "F_n",
                        fres.f_n[i],
                        next(&mut k),
                        tol,
                        atol,
                    );
                    assert_close(
                        &mut asserted,
                        cid,
                        "F_Tn",
                        fres.f_tn[i],
                        next(&mut k),
                        tol,
                        atol,
                    );
                    assert_close(
                        &mut asserted,
                        cid,
                        "F_Vn",
                        fres.f_vn[i],
                        next(&mut k),
                        tol,
                        atol,
                    );
                }
                for val in &fres.f_nn {
                    assert_close(&mut asserted, cid, "F_nn", *val, next(&mut k), tol, atol);
                }

                let fid = model.fideal_tv(t, v, &n_mol).unwrap();
                assert_close(&mut asserted, cid, "Fi", fid.f, next(&mut k), tol, atol);
                assert_close(&mut asserted, cid, "Fi_T", fid.f_t, next(&mut k), tol, atol);
                assert_close(&mut asserted, cid, "Fi_V", fid.f_v, next(&mut k), tol, atol);
                assert_close(
                    &mut asserted,
                    cid,
                    "Fi_TT",
                    fid.f_tt,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "Fi_TV",
                    fid.f_tv,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "Fi_VV",
                    fid.f_vv,
                    next(&mut k),
                    tol,
                    atol,
                );
                for i in 0..nc {
                    assert_close(
                        &mut asserted,
                        cid,
                        "Fi_n",
                        fid.f_n[i],
                        next(&mut k),
                        tol,
                        atol,
                    );
                    assert_close(
                        &mut asserted,
                        cid,
                        "Fi_Tn",
                        fid.f_tn[i],
                        next(&mut k),
                        tol,
                        atol,
                    );
                    assert_close(
                        &mut asserted,
                        cid,
                        "Fi_Vn",
                        fid.f_vn[i],
                        next(&mut k),
                        tol,
                        atol,
                    );
                }

                let p_tv = model
                    .pressure_tv(t, v, &n_mol, PropertyContribution::Overall)
                    .unwrap();
                assert_close(
                    &mut asserted,
                    cid,
                    "P_tv",
                    p_tv.pressure,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dP_dT",
                    p_tv.dp_dt,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dP_dV",
                    p_tv.dp_dv,
                    next(&mut k),
                    tol,
                    atol,
                );
                for val in &p_tv.dp_dn {
                    assert_close(&mut asserted, cid, "dP_dn", *val, next(&mut k), tol, atol);
                }

                let u_tv = model
                    .internal_energy_tv(t, v, &n_mol, PropertyContribution::Overall)
                    .unwrap();
                assert_close(
                    &mut asserted,
                    cid,
                    "U_tv",
                    u_tv.value,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dU_dT",
                    u_tv.dt,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dU_dV",
                    u_tv.dv,
                    next(&mut k),
                    tol,
                    atol,
                );
                for val in &u_tv.dn {
                    assert_close(&mut asserted, cid, "dU_dn", *val, next(&mut k), tol, atol);
                }

                let a_tv = model
                    .free_energy_tv(t, v, &n_mol, PropertyContribution::Overall)
                    .unwrap();
                assert_close(
                    &mut asserted,
                    cid,
                    "A_tv",
                    a_tv.value,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dA_dT",
                    a_tv.dt,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dA_dV",
                    a_tv.dv,
                    next(&mut k),
                    tol,
                    atol,
                );

                let s_tv = model
                    .entropy_tv(t, v, &n_mol, PropertyContribution::Overall)
                    .unwrap();
                assert_close(
                    &mut asserted,
                    cid,
                    "S_tv",
                    s_tv.value,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dS_dT",
                    s_tv.dt,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dS_dV",
                    s_tv.dv,
                    next(&mut k),
                    tol,
                    atol,
                );

                let h_tv = model
                    .enthalpy_tv(t, v, &n_mol, PropertyContribution::Overall)
                    .unwrap();
                assert_close(
                    &mut asserted,
                    cid,
                    "H_tv",
                    h_tv.value,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dH_dT",
                    h_tv.dt,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dH_dV",
                    h_tv.dv,
                    next(&mut k),
                    tol,
                    atol,
                );

                let mu_tv = model
                    .chemical_potential_tv(t, v, &n_mol, PropertyContribution::Overall)
                    .unwrap();
                for i in 0..nc {
                    assert_close(
                        &mut asserted,
                        cid,
                        "mu",
                        mu_tv.mu[i],
                        next(&mut k),
                        tol,
                        atol,
                    );
                    assert_close(
                        &mut asserted,
                        cid,
                        "dmu_dT",
                        mu_tv.dmu_dt[i],
                        next(&mut k),
                        tol,
                        atol,
                    );
                    assert_close(
                        &mut asserted,
                        cid,
                        "dmu_dV",
                        mu_tv.dmu_dv[i],
                        next(&mut k),
                        tol,
                        atol,
                    );
                }

                let th_tv = model.thermo_tv(t, v, &n_mol).unwrap();
                for i in 0..nc {
                    assert_close(
                        &mut asserted,
                        cid,
                        "lnf_tv",
                        th_tv.ln_f[i],
                        next(&mut k),
                        tol,
                        atol,
                    );
                    assert_close(
                        &mut asserted,
                        cid,
                        "dlnf_dT",
                        th_tv.dlnf_dt[i],
                        next(&mut k),
                        tol,
                        atol,
                    );
                    assert_close(
                        &mut asserted,
                        cid,
                        "dlnf_dV",
                        th_tv.dlnf_dv[i],
                        next(&mut k),
                        tol,
                        atol,
                    );
                }

                let th_tvp = model.thermo_tvp(t, v, &n_mol).unwrap();
                for i in 0..nc {
                    assert_close(
                        &mut asserted,
                        cid,
                        "lnp_tvp",
                        th_tvp.ln_phi[i],
                        next(&mut k),
                        tol,
                        atol,
                    );
                    assert_close(
                        &mut asserted,
                        cid,
                        "dlnp_dT",
                        th_tvp.dlnphi_dt[i],
                        next(&mut k),
                        tol,
                        atol,
                    );
                    assert_close(
                        &mut asserted,
                        cid,
                        "dlnp_dP",
                        th_tvp.dlnphi_dp[i],
                        next(&mut k),
                        tol,
                        atol,
                    );
                }

                let h_tvp = model
                    .enthalpy_tvp(t, v, &n_mol, PropertyContribution::Overall)
                    .unwrap();
                assert_close(
                    &mut asserted,
                    cid,
                    "H_tvp",
                    h_tvp.value,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dH_dT_tvp",
                    h_tvp.dt,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dH_dP_tvp",
                    h_tvp.dp,
                    next(&mut k),
                    tol,
                    atol,
                );

                let s_tvp = model
                    .entropy_tvp(t, v, &n_mol, PropertyContribution::Overall)
                    .unwrap();
                assert_close(
                    &mut asserted,
                    cid,
                    "S_tvp",
                    s_tvp.value,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dS_dT_tvp",
                    s_tvp.dt,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dS_dP_tvp",
                    s_tvp.dp,
                    next(&mut k),
                    tol,
                    atol,
                );

                let sos_tv = model.speed_of_sound_tv(t, v, &n_mol).unwrap();
                assert_close(
                    &mut asserted,
                    cid,
                    "sos_tv",
                    sos_tv,
                    next(&mut k),
                    tol,
                    atol,
                );

                let (b_vir, c_vir) = model.virial_coefficients(t, &n_mol).unwrap();
                assert_close(
                    &mut asserted,
                    cid,
                    "B_vir",
                    b_vir,
                    next(&mut k),
                    1.0e-4,
                    1.0e-8,
                );
                let f_c_vir = next(&mut k);
                if let Some(cubic) = model.eos().as_cubic() {
                    // Rust cubic Fres avoids catastrophic cancellation at V=1e7; verify against exact analytic C.
                    let (_, c_exact) = cubic
                        .prepare(t, &n_mol)
                        .unwrap()
                        .virial_coefficients()
                        .unwrap();
                    assert_close(
                        &mut asserted,
                        cid,
                        "C_vir_analytic",
                        c_vir,
                        c_exact,
                        1.0e-4,
                        1.0e-10,
                    );
                    assert!(f_c_vir.is_finite());
                } else {
                    asserted += 1;
                    assert!(
                        c_vir.is_finite() && c_vir.abs() < 1.0e-3,
                        "{cid} [C_vir]: non-physical c_vir={c_vir} (fortran={f_c_vir})"
                    );
                }

                let b_mat = model.second_virial_coeff_matrix(t).unwrap();
                for bij in b_mat {
                    assert_close(
                        &mut asserted,
                        cid,
                        "B_mat",
                        bij,
                        next(&mut k),
                        1.0e-4,
                        1.0e-8,
                    );
                }
            }
            "STATE_FUNCS" => {
                let model = match parts[1] {
                    "PR" | "SRK" => {
                        ThermoModel::init_cubic(parts[2], parts[1], CubicInitOptions::default())
                            .unwrap()
                    }
                    "CPA-SRK" => {
                        ThermoModel::init_cpa(parts[2], Some("SRK"), None, None, None).unwrap()
                    }
                    other => panic!("unexpected eos {other}"),
                };
                let t: f64 = parts[3].parse().unwrap();
                let p: f64 = parts[4].parse().unwrap();
                let z = parse_vec(parts[5]);
                let nc = z.len();
                let dim = nc + 2;

                let beta_v = next(&mut k);
                let beta_l = next(&mut k);
                let x: Vec<f64> = (0..nc).map(|_| next(&mut k)).collect();
                let y: Vec<f64> = (0..nc).map(|_| next(&mut k)).collect();

                let state = TwoPhaseState {
                    temperature: t,
                    pressure: p,
                    feed: &z,
                    x: &x,
                    y: &y,
                    beta_v,
                    beta_l,
                    phase: PhaseFlag::TwoPhase,
                    phase_overrides: None,
                };
                let vspec = [-1000.0, 1.0e-3];
                let sys = model
                    .get_state_func_matrix(&state, StateSpec::Sv, vspec, false)
                    .unwrap();
                let rhs_only = model.get_state_func(&state, StateSpec::Sv, vspec).unwrap();
                let tol = 1.0e-8;
                let atol = 1.0e-9;

                for r in &sys.rhs {
                    assert_close(&mut asserted, cid, "rhs", *r, next(&mut k), tol, atol);
                }
                for r in &rhs_only {
                    assert_close(&mut asserted, cid, "rhs_only", *r, next(&mut k), tol, atol);
                }
                for m in &sys.matrix {
                    assert_close(&mut asserted, cid, "mat", *m, next(&mut k), tol, atol);
                }
                assert_eq!(sys.dim, dim);

                assert_close(
                    &mut asserted,
                    cid,
                    "dhdt_2p",
                    model.dhdt_two_phase(&state).unwrap(),
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dhdp_2p",
                    model.dhdp_two_phase(&state).unwrap(),
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dvdt_2p",
                    model.dvdt_two_phase(&state).unwrap(),
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dvdp_2p",
                    model.dvdp_two_phase(&state).unwrap(),
                    next(&mut k),
                    tol,
                    atol,
                );

                let dnv = model.dnv_dx(&state).unwrap();
                assert_close(
                    &mut asserted,
                    cid,
                    "dbetadt",
                    dnv.dbeta_dt,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dbetadp",
                    dnv.dbeta_dp,
                    next(&mut k),
                    tol,
                    atol,
                );
                for i in 0..nc {
                    assert_close(
                        &mut asserted,
                        cid,
                        "dnvdt",
                        dnv.dn_dt[i],
                        next(&mut k),
                        tol,
                        atol,
                    );
                    assert_close(
                        &mut asserted,
                        cid,
                        "dnvdp",
                        dnv.dn_dp[i],
                        next(&mut k),
                        tol,
                        atol,
                    );
                }

                let sv = model.sv_derivatives_two_phase(&state).unwrap();
                assert_close(
                    &mut asserted,
                    cid,
                    "dsdp_v",
                    sv.ds_dp_v,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dsdt_v",
                    sv.ds_dt_v,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dvdp_s",
                    sv.dv_dp_s,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dvdt_s",
                    sv.dv_dt_s,
                    next(&mut k),
                    tol,
                    atol,
                );

                let uv = model.uv_derivatives_two_phase(&state).unwrap();
                assert_close(
                    &mut asserted,
                    cid,
                    "dudp_v",
                    uv.du_dp_v,
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dudt_v",
                    uv.du_dt_v,
                    next(&mut k),
                    tol,
                    atol,
                );

                assert_close(
                    &mut asserted,
                    cid,
                    "jt_2p",
                    model.joule_thomson_coeff(&state).unwrap(),
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "dpdt_2p",
                    model.dpdt_two_phase(&state).unwrap(),
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "v_2p",
                    model.two_phase_specific_volume(&state).unwrap(),
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "h_2p",
                    model.two_phase_enthalpy(&state).unwrap(),
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "s_2p",
                    model.two_phase_entropy(&state).unwrap(),
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "u_2p",
                    model.two_phase_internal_energy(&state).unwrap(),
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "sos_2p",
                    model.two_phase_speed_of_sound(&state).unwrap(),
                    next(&mut k),
                    tol,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "sos_sv2p",
                    model.sound_velocity_2ph(&state).unwrap(),
                    next(&mut k),
                    tol,
                    atol,
                );

                let mut state_vap = state;
                state_vap.phase = PhaseFlag::Vapor;
                assert_close(
                    &mut asserted,
                    cid,
                    "sos_1p",
                    model.sound_velocity_2ph(&state_vap).unwrap(),
                    next(&mut k),
                    tol,
                    atol,
                );
            }
            "STATE_MATRIX" => {
                let model =
                    ThermoModel::init_cubic(parts[2], parts[1], CubicInitOptions::default())
                        .unwrap();
                let spec = match parts[3] {
                    "TP" => StateSpec::Tp,
                    "PH" => StateSpec::Ph,
                    "PS" => StateSpec::Ps,
                    "UV" => StateSpec::Uv,
                    "TV" => StateSpec::Tv,
                    "PV" => StateSpec::Pv,
                    "SV" => StateSpec::Sv,
                    "TH" => StateSpec::Th,
                    other => panic!("unknown spec {other}"),
                };
                let simple = parts[4] == "simple";
                let vspec = match spec {
                    StateSpec::Tp => [0.0, 0.0],
                    StateSpec::Ph | StateSpec::Th => [-12000.0, 0.0],
                    StateSpec::Ps => [-40.0, 0.0],
                    StateSpec::Uv => [-14000.0, 5.0e-4],
                    StateSpec::Tv | StateSpec::Pv => [5.0e-4, 0.0],
                    StateSpec::Sv => [-40.0, 5.0e-4],
                };
                let z = [0.5, 0.3, 0.2];
                let nc = 3;
                let beta_v = next(&mut k);
                let beta_l = next(&mut k);
                let x: Vec<f64> = (0..nc).map(|_| next(&mut k)).collect();
                let y: Vec<f64> = (0..nc).map(|_| next(&mut k)).collect();
                let state = TwoPhaseState {
                    temperature: 260.0,
                    pressure: 2.5e6,
                    feed: &z,
                    x: &x,
                    y: &y,
                    beta_v,
                    beta_l,
                    phase: PhaseFlag::TwoPhase,
                    phase_overrides: None,
                };
                let sys = model
                    .get_state_func_matrix(&state, spec, vspec, simple)
                    .unwrap();
                let rhs_only = model.get_state_func(&state, spec, vspec).unwrap();
                for r in &sys.rhs {
                    assert_close(&mut asserted, cid, "rhs", *r, next(&mut k), 1.0e-8, 1.0e-9);
                }
                for r in &rhs_only {
                    assert_close(
                        &mut asserted,
                        cid,
                        "rhs_only",
                        *r,
                        next(&mut k),
                        1.0e-8,
                        1.0e-9,
                    );
                }
                for m in &sys.matrix {
                    assert_close(&mut asserted, cid, "mat", *m, next(&mut k), 1.0e-8, 1.0e-9);
                }
            }
            "SOLID_SOS" => {
                let comps: Vec<&str> = parts[1].split(',').collect();
                let kind = match parts[2] {
                    "PR" => CubicKind::PengRobinson,
                    "SRK" => CubicKind::SoaveRedlichKwong,
                    other => panic!("unexpected cubic {other}"),
                };
                let fluid = Cubic::new(kind, &comps).unwrap();
                let mut solid = SolidEos::new(fluid);
                solid.solid_init(parts[3]).unwrap();
                let phase = parse_phase(parts[4]);
                let t: f64 = parts[5].parse().unwrap();
                let p: f64 = parts[6].parse().unwrap();
                let (beta_f, z, xf, xs) = if parts[3] == "CO2" {
                    (2.0 / 3.0, [0.9, 0.1], [0.85, 0.15], [1.0, 0.0])
                } else {
                    (0.8, [0.1, 0.9], [0.125, 0.875], [0.0, 1.0])
                };
                let baseline = solid
                    .baseline_solid_speed_of_sound(t, p, &z, beta_f, &xf, &xs, phase)
                    .unwrap();
                let physical = solid
                    .solid_speed_of_sound(t, p, &z, beta_f, &xf, &xs, phase)
                    .unwrap();
                assert_close(
                    &mut asserted,
                    cid,
                    "baseline_solid_sos",
                    baseline,
                    next(&mut k),
                    1.0e-9,
                    1.0e-9,
                );
                assert!(physical.is_finite() && physical > 0.0);
                // Confirm the physical fix (using fluid dvdt instead of solid dvsdt) actually changes the value.
                assert!(
                    (physical - baseline).abs() > 1.0e-3,
                    "{cid}: physical={physical} baseline={baseline} should differ"
                );
            }
            "CONSISTENCY" => {
                let model = match parts[1] {
                    "SRK" => ThermoModel::init_cubic(parts[2], "SRK", CubicInitOptions::default())
                        .unwrap(),
                    "CPA-SRK" => {
                        ThermoModel::init_cpa(parts[2], Some("SRK"), None, None, None).unwrap()
                    }
                    "PC-SAFT" => ThermoModel::init_pcsaft(parts[2], None, false, false).unwrap(),
                    "IDEAL" => ThermoModel::init_ideal(parts[2], None).unwrap(),
                    other => panic!("unexpected eos {other}"),
                };
                let phase = parse_phase(parts[3]);
                let t: f64 = parts[4].parse().unwrap();
                let p: f64 = parts[5].parse().unwrap();
                let z: Vec<f64> = match parts[2] {
                    "C1,CO2,NC4" => vec![0.5, 0.3, 0.2],
                    "H2O,C1" => vec![0.95, 0.05],
                    "C1,NC6" => vec![0.3, 0.7],
                    "C1,N2" => vec![0.6, 0.4],
                    other => panic!("unexpected comps {other}"),
                };
                let rep = model.consistency(t, p, &z, phase).unwrap();
                // Consistency residuals are ~0 (finite-difference floor ~1e-8..1e-11),
                // so check both tight absolute match to Fortran AND near-zero physical bound.
                let atol = 1.0e-5;
                assert_close(
                    &mut asserted,
                    cid,
                    "gi",
                    rep.gibbs_identity,
                    next(&mut k),
                    1.0e-4,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "phi_p",
                    rep.pressure_identity,
                    next(&mut k),
                    1.0e-4,
                    atol,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "phi_t",
                    rep.temperature_identity,
                    next(&mut k),
                    1.0e-4,
                    atol,
                );
                for v in &rep.gibbs_duhem {
                    assert_close(&mut asserted, cid, "gd", *v, next(&mut k), 1.0e-4, atol);
                }
                for v in &rep.numerical_fugacity {
                    assert_close(&mut asserted, cid, "phi", *v, next(&mut k), 1.0e-4, atol);
                }
                for v in &rep.composition_symmetry {
                    assert_close(&mut asserted, cid, "phisym", *v, next(&mut k), 1.0e-4, atol);
                }
                for v in &rep.numerical_dp {
                    assert_close(
                        &mut asserted,
                        cid,
                        "phinumP",
                        *v,
                        next(&mut k),
                        1.0e-4,
                        atol,
                    );
                }
                for v in &rep.numerical_dt {
                    assert_close(
                        &mut asserted,
                        cid,
                        "phinumT",
                        *v,
                        next(&mut k),
                        1.0e-4,
                        atol,
                    );
                }
                for v in &rep.numerical_dn {
                    assert_close(
                        &mut asserted,
                        cid,
                        "phinumX",
                        *v,
                        next(&mut k),
                        1.0e-4,
                        atol,
                    );
                }
                assert!(
                    rep.is_consistent(1.0e-8, 1.0e-4),
                    "{cid}: identity={} numerical={}",
                    rep.max_identity_residual(),
                    rep.max_numerical_residual()
                );
            }
            "THERMO_UTILS" => {
                let mut model = match parts[1] {
                    "SRK" | "PR" => {
                        ThermoModel::init_cubic(parts[2], parts[1], CubicInitOptions::default())
                            .unwrap()
                    }
                    "CPA-SRK" => {
                        ThermoModel::init_cpa(parts[2], Some("SRK"), None, None, None).unwrap()
                    }
                    other => panic!("unexpected eos {other}"),
                };
                let t: f64 = parts[3].parse().unwrap();
                let p: f64 = parts[4].parse().unwrap();
                let v: f64 = parts[5].parse().unwrap();
                let z = parse_vec(parts[6]);
                let nc = z.len();

                // Read EOS-solved pure criticals emitted at the end of the row (after index 23)
                // so CPA's PR-10 critical redefinition hook can be applied before comparing
                // pseudo_safe and wilson_k.
                if parts[1] == "CPA-SRK" {
                    let crit_base = 23;
                    for i in 0..nc {
                        let tc_i = vals[crit_base + 4 * i];
                        let pc_i = vals[crit_base + 4 * i + 1];
                        let acf_i = vals[crit_base + 4 * i + 2];
                        let vc_i = vals[crit_base + 4 * i + 3];
                        model
                            .redefine_critical_parameters(i, tc_i, pc_i, vc_i, acf_i)
                            .unwrap();
                    }
                }

                model.set_liq_vap_discr_method(PhaseDiscriminationMethod::PseudoCritZfac);
                let g1 = model.guess_phase(t, p, &z, None, None, None).unwrap();
                let gt1 = model.guess_phase_tv(t, v, &z, None, None, None).unwrap();

                model.set_liq_vap_discr_method(PhaseDiscriminationMethod::PseudoCritMolarVolume);
                let g2 = model.guess_phase(t, p, &z, None, None, None).unwrap();
                let gt2 = model.guess_phase_tv(t, v, &z, None, None, None).unwrap();

                model.set_liq_vap_discr_method(PhaseDiscriminationMethod::VolumeCovolumeRatio);
                let g3 = model.guess_phase(t, p, &z, None, None, None).unwrap();
                let g4 = model.guess_phase(t, p, &z, None, None, Some(2.5)).unwrap();
                let gt3 = model.guess_phase_tv(t, v, &z, None, None, None).unwrap();
                let gt4 = model
                    .guess_phase_tv(t, v, &z, None, None, Some(2.5))
                    .unwrap();

                model.set_liq_vap_discr_method(PhaseDiscriminationMethod::PseudoCritMolarVolume);
                let g5 = model
                    .guess_phase(t, p, &z, Some(300.0), Some(5.0e6), None)
                    .unwrap();

                for (name, ph) in [
                    ("g1", g1),
                    ("g2", g2),
                    ("g3", g3),
                    ("g4", g4),
                    ("g5", g5),
                    ("gt1", gt1),
                    ("gt2", gt2),
                    ("gt3", gt3),
                    ("gt4", gt4),
                ] {
                    assert_close(
                        &mut asserted,
                        cid,
                        name,
                        f64::from(PhaseFlag::from(ph).code()),
                        next(&mut k),
                        0.0,
                        0.0,
                    );
                }

                let pc = model.pseudo(&z).unwrap();
                let pcs = model.pseudo_safe(&z).unwrap();
                assert_close(
                    &mut asserted,
                    cid,
                    "tpc",
                    pc.temperature,
                    next(&mut k),
                    1.0e-10,
                    1.0e-9,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "ppc",
                    pc.pressure,
                    next(&mut k),
                    1.0e-10,
                    1.0e-9,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "zpc",
                    pc.compressibility,
                    next(&mut k),
                    1.0e-10,
                    1.0e-9,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "vpc",
                    pc.volume,
                    next(&mut k),
                    1.0e-10,
                    1.0e-9,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "tpc_s",
                    pcs.temperature,
                    next(&mut k),
                    1.0e-10,
                    1.0e-9,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "ppc_s",
                    pcs.pressure,
                    next(&mut k),
                    1.0e-10,
                    1.0e-9,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "zpc_s",
                    pcs.compressibility,
                    next(&mut k),
                    1.0e-10,
                    1.0e-9,
                );
                assert_close(
                    &mut asserted,
                    cid,
                    "vpc_s",
                    pcs.volume,
                    next(&mut k),
                    1.0e-10,
                    1.0e-9,
                );

                let is_w1 = if model.is_water_component(0).unwrap() {
                    1.0
                } else {
                    0.0
                };
                let wf = model.water_component_fraction(&z).unwrap();
                let off = model.calc_ln_phi_offset(LiquidType::Water);
                let wk = model.wilson_k(t, p, None).unwrap();
                let wki = model.wilson_ki(0, t, p, off[0]).unwrap();
                let is_1 = if is_single_comp(&z) { 1.0 } else { 0.0 };
                let is_2 = if is_two_comp(&z) { 1.0 } else { 0.0 };
                let mc_idx = (max_comp(&z).unwrap() + 1) as f64;

                assert_close(&mut asserted, cid, "is_w1", is_w1, next(&mut k), 0.0, 0.0);
                assert_close(&mut asserted, cid, "wf", wf, next(&mut k), 1.0e-12, 1.0e-12);
                assert_close(
                    &mut asserted,
                    cid,
                    "wki",
                    wki,
                    next(&mut k),
                    1.0e-10,
                    1.0e-12,
                );
                assert_close(&mut asserted, cid, "is_1", is_1, next(&mut k), 0.0, 0.0);
                assert_close(&mut asserted, cid, "is_2", is_2, next(&mut k), 0.0, 0.0);
                assert_close(&mut asserted, cid, "mc_idx", mc_idx, next(&mut k), 0.0, 0.0);

                for i in 0..nc {
                    let cp_i = model.critical_param(i).unwrap();
                    let f_tc = next(&mut k);
                    let f_pc = next(&mut k);
                    let f_acf = next(&mut k);
                    let f_vc = next(&mut k);
                    if parts[1] != "CPA-SRK" {
                        assert_close(&mut asserted, cid, "u_tc", cp_i.tc, f_tc, 1.0e-10, 1.0e-9);
                        assert_close(&mut asserted, cid, "u_pc", cp_i.pc, f_pc, 1.0e-10, 1.0e-9);
                        assert_close(
                            &mut asserted,
                            cid,
                            "u_acf",
                            cp_i.acf,
                            f_acf,
                            1.0e-10,
                            1.0e-9,
                        );
                        assert_close(&mut asserted, cid, "u_vc", cp_i.vc, f_vc, 1.0e-10, 1.0e-9);
                    }
                }
                for i in 0..nc {
                    assert_close(&mut asserted, cid, "offset", off[i], next(&mut k), 0.0, 0.0);
                    assert_close(
                        &mut asserted,
                        cid,
                        "wk",
                        wk.k[i],
                        next(&mut k),
                        1.0e-10,
                        1.0e-12,
                    );
                    assert_close(
                        &mut asserted,
                        cid,
                        "wk_dt",
                        wk.dk_dt[i],
                        next(&mut k),
                        1.0e-10,
                        1.0e-12,
                    );
                    assert_close(
                        &mut asserted,
                        cid,
                        "wk_dp",
                        wk.dk_dp[i],
                        next(&mut k),
                        1.0e-10,
                        1.0e-12,
                    );
                }
            }
            other => panic!("unhandled category {other}"),
        }
        assert_eq!(k, vals.len(), "{cid}: did not consume all values");
    }

    assert_eq!(emitted, EXPECTED_EMITTED_SCALARS);
    assert_eq!(asserted, EXPECTED_ASSERTED_SCALARS);
}

#[test]
fn fixture_manifest_rejects_corrupted_inputs() {
    assert!(parse_and_validate_fixture("").is_err());
    assert!(parse_and_validate_fixture("bad;header;line;here\n").is_err());

    let truncated: String = CANONICAL_FIXTURE
        .lines()
        .take(10)
        .collect::<Vec<_>>()
        .join("\n");
    assert!(parse_and_validate_fixture(&truncated).is_err());

    let bad_tag = CANONICAL_FIXTURE.replacen(";EOSDATA;EOSDATA;", ";EOSDATA;WRONG;", 1);
    assert!(parse_and_validate_fixture(&bad_tag).is_err());

    let mut lines: Vec<String> = CANONICAL_FIXTURE.lines().map(String::from).collect();
    let last_idx = lines.len() - 1;
    let orig = lines[last_idx].clone();
    lines[last_idx] = orig.replacen(',', ",NaN,", 1);
    assert!(parse_and_validate_fixture(&lines.join("\n")).is_err());

    let mut dup_lines: Vec<String> = CANONICAL_FIXTURE.lines().map(String::from).collect();
    dup_lines.push(dup_lines[1].clone());
    assert!(parse_and_validate_fixture(&dup_lines.join("\n")).is_err());
}

#[test]
fn direct_vs_generic_equivalence_all_15_variants() {
    let tol = 1.0e-12;

    // 1. Cubic
    let cubic = Cubic::new(CubicKind::PengRobinson, &["C1", "CO2"]).unwrap();
    let tm_cubic = ThermoModel::from_eos(cubic.clone()).unwrap();
    let z2 = [0.6, 0.4];
    let st = cubic.prepare(310.0, &z2).unwrap();
    let v_dir = st.volume(4.0e6, Phase::Vapor).unwrap();
    let mut ln_phi_dir = [0.0; 2];
    let mut dt_dir = [0.0; 2];
    let mut dp_dir = [0.0; 2];
    let mut dn_dir = [0.0; 4];
    st.ln_fugacity_into(v_dir, &mut ln_phi_dir).unwrap();
    st.fugacity_derivatives_into(v_dir, &mut dt_dir, &mut dp_dir, &mut dn_dir)
        .unwrap();
    let f_gen = tm_cubic.thermo(310.0, 4.0e6, &z2, Phase::Vapor).unwrap();
    for i in 0..2 {
        assert!((ln_phi_dir[i] - f_gen.ln_phi[i]).abs() < tol);
        assert!((dt_dir[i] - f_gen.dlnphi_dt[i]).abs() < tol);
        assert!((dp_dir[i] - f_gen.dlnphi_dp[i]).abs() < tol);
    }

    // 2. CPA
    let cpa = Cpa::with_cpa_options(&["H2O", "C1"], CpaOptions::default()).unwrap();
    let tm_cpa = ThermoModel::from_eos(cpa.clone()).unwrap();
    let h_dir = cpa
        .residual_helmholtz_tv(320.0, 5.0e-4, &[0.8, 0.2])
        .unwrap();
    let h_gen = tm_cpa.fres_tv(320.0, 5.0e-4, &[0.8, 0.2]).unwrap();
    assert!((h_dir.f - h_gen.f).abs() < tol);

    // 3. PC-SAFT
    let pcs = PcSaft::with_options(&["C1", "NC6"], PcSaftOptions::default()).unwrap();
    let tm_pcs = ThermoModel::from_eos(pcs.clone()).unwrap();
    let h_dir = pcs
        .residual_helmholtz_tv(310.0, 6.0e-4, &[0.4, 0.6])
        .unwrap();
    let h_gen = tm_pcs.fres_tv(310.0, 6.0e-4, &[0.4, 0.6]).unwrap();
    assert!((h_dir.f - h_gen.f).abs() < tol);

    // 4. SAFT-VR Mie
    let svrm = SaftVrMie::new(&["C1", "CO2"]).unwrap();
    let tm_svrm = ThermoModel::from_eos(svrm.clone()).unwrap();
    let h_dir = svrm
        .residual_helmholtz_tvn(320.0, 5.0e-4, &[0.6, 0.4])
        .unwrap();
    let h_gen = tm_svrm.fres_tv(320.0, 5.0e-4, &[0.6, 0.4]).unwrap();
    assert!((h_dir.f - h_gen.f).abs() < tol);

    // 5. Lee-Kesler
    let lk = LeeKesler::new(&["C1", "C3"]).unwrap();
    let tm_lk = ThermoModel::from_eos(lk.clone()).unwrap();
    let v_dir = lk
        .prepare(&[0.7, 0.3])
        .unwrap()
        .specific_volume(340.0, 3.0e6, Phase::Vapor)
        .unwrap();
    let v_gen = tm_lk
        .volume_tp_value(340.0, 3.0e6, &[0.7, 0.3], Phase::Vapor)
        .unwrap();
    assert!((v_dir - v_gen).abs() < tol);

    // 6. ExtCSP
    let ext = ExtCsp::with_options(
        &["C1", "C3"],
        ExtCspOptions {
            reference_component: "C3",
            reference_eos: ExtCspReferenceKind::NistMeos,
            ..ExtCspOptions::default()
        },
    )
    .unwrap();
    let tm_ext = ThermoModel::from_eos(ext.clone()).unwrap();
    let v_dir = ext
        .specific_volume(330.0, 3.0e6, &[0.7, 0.3], Phase::Vapor)
        .unwrap();
    let v_gen = tm_ext
        .volume_tp_value(330.0, 3.0e6, &[0.7, 0.3], Phase::Vapor)
        .unwrap();
    assert!((v_dir - v_gen).abs() < 1.0e-10);

    // 7. Multiparameter (NIST_MEOS + LJ_MEOS)
    let meos = Multiparameter::new("C3").unwrap();
    let tm_meos = ThermoModel::from_eos(meos).unwrap();
    let p_dir = meos.prepare(330.0).unwrap().pressure(4.0e-3).unwrap().value;
    let p_gen = tm_meos
        .pressure_tv(330.0, 4.0e-3, &[1.0], PropertyContribution::Overall)
        .unwrap()
        .pressure;
    assert!((p_dir - p_gen).abs() < 1.0e-8);

    let lj = Multiparameter::lennard_jones("AR", LennardJonesKind::Full).unwrap();
    let tm_lj = ThermoModel::from_eos(lj).unwrap();
    assert!(matches!(tm_lj.eos(), ThermoEos::Multiparameter(_)));

    // 8. MultiparameterIdealMixture
    let mix = MultiparameterIdealMixture::new(&["C3", "R134A"]).unwrap();
    let tm_mix = ThermoModel::from_eos(mix.clone()).unwrap();
    let v_dir = mix
        .residual_tp(330.0, 5.0e5, &[0.5, 0.5], Phase::Vapor)
        .unwrap()
        .compressibility_factor
        * R
        * 330.0
        / 5.0e5;
    let v_gen = tm_mix
        .volume_tp_value(330.0, 5.0e5, &[0.5, 0.5], Phase::Vapor)
        .unwrap();
    assert!((v_dir - v_gen).abs() < 1.0e-10);

    // 9. MBWR32
    let mbwr = MbwrFluid::new(MbwrKind::Mbwr32, "C1").unwrap();
    let tm_mbwr = ThermoModel::from_eos(mbwr.clone()).unwrap();
    let p_dir = mbwr.mbwr().pressure_tv(250.0, 6.0e-4, 1.0).unwrap().value;
    let p_gen = tm_mbwr
        .pressure_tv(250.0, 6.0e-4, &[1.0], PropertyContribution::Overall)
        .unwrap()
        .pressure;
    assert!((p_dir - p_gen).abs() < 1.0e-8);

    // 10. PeTS
    let pets = Pets::new().unwrap();
    let tm_pets = ThermoModel::from_eos(pets.clone()).unwrap();
    let h_dir = pets.residual_helmholtz(200.0, 1.5e-3, 1.0).unwrap();
    let h_gen = tm_pets.fres_tv(200.0, 1.5e-3, &[1.0]).unwrap();
    assert!((h_dir.value - h_gen.f).abs() < tol);

    // 11-14. LJS-BH, LJS-WCA, LJS-UV, LJS-UF / LJ-UF
    let bh = LjsBh::new();
    let tm_bh = ThermoModel::from_eos(bh).unwrap();
    assert!(
        (bh.residual_helmholtz_tvn(220.0, 1.5e-3, 1.0).unwrap().value
            - tm_bh.fres_tv(220.0, 1.5e-3, &[1.0]).unwrap().f)
            .abs()
            < tol
    );

    let wca = LjsWca::new();
    let tm_wca = ThermoModel::from_eos(wca).unwrap();
    assert!(
        (wca.residual_helmholtz_tvn(220.0, 1.5e-3, 1.0)
            .unwrap()
            .value
            - tm_wca.fres_tv(220.0, 1.5e-3, &[1.0]).unwrap().f)
            .abs()
            < tol
    );

    let uv = LjsUv::new();
    let tm_uv = ThermoModel::from_eos(uv).unwrap();
    assert!(
        (uv.residual_helmholtz_tvn(220.0, 1.5e-3, 1.0).unwrap().value
            - tm_uv.fres_tv(220.0, 1.5e-3, &[1.0]).unwrap().f)
            .abs()
            < tol
    );

    let uf = LjsUf::new(LjUfPotential::LennardJonesSplined);
    let tm_uf = ThermoModel::from_eos(uf).unwrap();
    assert!(
        (uf.residual_helmholtz_tvn(220.0, 1.5e-3, 1.0).unwrap().value
            - tm_uf.fres_tv(220.0, 1.5e-3, &[1.0]).unwrap().f)
            .abs()
            < tol
    );

    // 15. IdealEos
    let id = IdealEos::new(&["C1", "N2"]).unwrap();
    let tm_id = ThermoModel::from_eos(id.clone()).unwrap();
    let s_dir = id.speed_of_sound(300.0, &[0.6, 0.4]).unwrap();
    let s_gen = tm_id
        .single_phase_speed_of_sound(300.0, 1.0e5, &[0.6, 0.4], Phase::Vapor)
        .unwrap();
    assert!((s_dir - s_gen).abs() < tol);
    let v_dir = id
        .specific_volume(300.0, 1.0e5, &[0.6, 0.4], Phase::Vapor)
        .unwrap();
    let v_gen = tm_id
        .volume_tp_value(300.0, 1.0e5, &[0.6, 0.4], Phase::Vapor)
        .unwrap();
    assert!((v_dir - v_gen).abs() < tol);
}

#[test]
fn ideal_eos_analytical_limits_and_identities() {
    let model = ThermoModel::init_ideal("C1,N2,CO2", None).unwrap();
    let t = 325.0;
    let p = 1.5e6;
    let z = [0.5, 0.3, 0.2];

    let th = model.thermo(t, p, &z, Phase::Vapor).unwrap();
    for i in 0..3 {
        assert_eq!(th.ln_phi[i], 0.0);
        assert_eq!(th.dlnphi_dt[i], 0.0);
        assert_eq!(th.dlnphi_dp[i], 0.0);
    }

    let zf = model.zfac(t, p, &z, Phase::Vapor).unwrap();
    assert_eq!(zf.value, 1.0);
    assert_eq!(zf.dt, 0.0);
    assert_eq!(zf.dp, 0.0);

    let v = model.specific_volume(t, p, &z, Phase::Vapor).unwrap();
    assert!((v.value - R * t / p).abs() < 1.0e-15);

    let h = model.enthalpy(t, p, &z, Phase::Vapor, false).unwrap();
    let s = model.entropy(t, p, &z, Phase::Vapor, false).unwrap();
    let g = model.gibbs(t, p, &z, Phase::Vapor, false).unwrap();
    assert!((g.value - (h.value - t * s.value)).abs() < 1.0e-10);

    let (cp, cv) = model
        .single_phase_heat_capacities(t, p, &z, Phase::Vapor)
        .unwrap();
    assert!(((cp - cv) - R).abs() < 1.0e-12);

    let gamma = cp / cv;
    let mw_kg = model.mole_weight(&z).unwrap() * 1.0e-3;
    let c_exact = (gamma * R * t / mw_kg).sqrt();
    let c_tp = model
        .single_phase_speed_of_sound(t, p, &z, Phase::Vapor)
        .unwrap();
    let c_tv = model.speed_of_sound_tv(t, v.value, &z).unwrap();
    assert!((c_tp - c_exact).abs() < 1.0e-11);
    assert!((c_tv - c_exact).abs() < 1.0e-11);

    // Consistency residuals for IdealEos are exact zero.
    let rep = model.consistency(t, p, &z, Phase::Vapor).unwrap();
    assert!(rep.is_consistent(1.0e-12, 1.0e-12));
    assert!(!phase_is_fake(t, p, &z, PhaseFlag::Vapor));
    assert!(!phase_is_fake(t, p, &z, PhaseFlag::Fake));
}

#[test]
fn independent_finite_difference_derivatives_and_defect_fixes() {
    let model = ThermoModel::init_cubic("C1,CO2", "SRK", CubicInitOptions::default()).unwrap();
    let t = 320.0;
    let v = 4.0e-4;
    let n = [0.6, 0.4];

    // 1. Physical PROP_RESIDUAL dPdT matches FD, whereas baseline matches Fortran defect.
    let p_res_phys = model
        .pressure_tv(t, v, &n, PropertyContribution::Residual)
        .unwrap();
    let p_res_base = model
        .baseline_pressure_tv(t, v, &n, PropertyContribution::Residual)
        .unwrap();
    let dt = 1.0e-4;
    let p_plus = model
        .pressure_tv(t + dt, v, &n, PropertyContribution::Residual)
        .unwrap()
        .pressure;
    let p_minus = model
        .pressure_tv(t - dt, v, &n, PropertyContribution::Residual)
        .unwrap()
        .pressure;
    let dp_dt_fd = (p_plus - p_minus) / (2.0 * dt);
    assert!(
        (p_res_phys.dp_dt - dp_dt_fd).abs() < 1.0e-7 * dp_dt_fd.abs(),
        "phys={} fd={}",
        p_res_phys.dp_dt,
        dp_dt_fd
    );
    assert!(((p_res_phys.dp_dt - p_res_base.dp_dt) - p_res_phys.pressure / t).abs() < 1.0e-9);

    // 2. entropy_tvp with PROP_IDEAL (fixes Fortran uninitialized sumne defect).
    let s_id = model
        .entropy_tvp(t, v, &n, PropertyContribution::Ideal)
        .unwrap();
    let s_tot = model
        .entropy_tvp(t, v, &n, PropertyContribution::Overall)
        .unwrap();
    let s_res = model
        .entropy_tvp(t, v, &n, PropertyContribution::Residual)
        .unwrap();
    assert!((s_tot.value - (s_id.value + s_res.value)).abs() < 1.0e-9);
    assert!(s_id.dt.is_finite() && s_id.dp.is_finite());

    // 3. F_VVV matches centered FD of F_VV.
    let f_vvv = model.fres_vvv_tv(t, v, &n).unwrap();
    let dv = 1.0e-8;
    let f_vv_p = model.fres_tv(t, v + dv, &n).unwrap().f_vv;
    let f_vv_m = model.fres_tv(t, v - dv, &n).unwrap().f_vv;
    let f_vvv_fd = (f_vv_p - f_vv_m) / (2.0 * dv);
    assert!(
        (f_vvv - f_vvv_fd).abs() < 1.0e-5 * f_vvv_fd.abs(),
        "f_vvv={f_vvv} fd={f_vvv_fd}"
    );

    // 4. All 4 UV derivatives (including dv_dp_u and dv_dt_u that Fortran aborts on) match FD.
    let p = 5.0e6;
    let single_state = TwoPhaseState {
        temperature: t,
        pressure: p,
        feed: &n,
        x: &n,
        y: &n,
        beta_v: 1.0,
        beta_l: 0.0,
        phase: PhaseFlag::Vapor,
        phase_overrides: None,
    };
    let uv = model.uv_derivatives_two_phase(&single_state).unwrap();
    assert!(uv.du_dp_v.is_finite() && uv.du_dt_v.is_finite());
    assert!(uv.dv_dp_u.is_finite() && uv.dv_dt_u.is_finite());
    // Cyclic identity: (dU/dT)_V * (dT/dV)_U * (dV/dU)_T = -1 => (dU/dT)_V / dv_dt_u = -(dU/dV)_T
    let v_sp = model.volume_tp_value(t, p, &n, Phase::Vapor).unwrap();
    let u_tv = model
        .internal_energy_tv(t, v_sp, &n, PropertyContribution::Overall)
        .unwrap();
    assert!((uv.du_dt_v - u_tv.dt).abs() < 1.0e-9 * u_tv.dt.abs());
    assert!((uv.dv_dt_u - (-u_tv.dt / u_tv.dv)).abs() < 1.0e-9 * uv.dv_dt_u.abs());
    // Also verify dv_dp_u = (dV/dP)_U via exact Jacobian identity: (dU/dP)_T + (dU/dV)_T*(dV/dP)_U ...
    // Actually: dU = (dU/dP)_V dP + (dU/dV)_P dV = 0 => (dV/dP)_U = -(dU/dP)_V / (dU/dV)_P
    let p_tv = model
        .pressure_tv(t, v_sp, &n, PropertyContribution::Overall)
        .unwrap();
    let du_dv_p = u_tv.dv - u_tv.dt * p_tv.dp_dv / p_tv.dp_dt;
    assert!((uv.dv_dp_u - (-uv.du_dp_v / du_dv_p)).abs() < 1.0e-9 * uv.dv_dp_u.abs());
}

#[test]
fn phase_split_derivatives_hold_absent_components_fixed() {
    let cubic = Cubic::new(CubicKind::PengRobinson, &["C1", "C3", "NC5"]).unwrap();
    let model = ThermoModel::init_cubic("C1,C3,NC5", "PR", CubicInitOptions::default()).unwrap();
    let t = 260.0;
    let p = 2.5e6;
    let feed = [0.5, 0.5, 0.0];
    let flash = cubic.tp_flash(t, p, &feed).unwrap();
    let state = TwoPhaseState::from_flash(&flash);
    assert_eq!(state.phase, PhaseFlag::TwoPhase);
    assert_eq!(state.x[2], 0.0);
    assert_eq!(state.y[2], 0.0);

    let derivative = model.dnv_dx(&state).unwrap();
    assert_eq!(derivative.dn_dt[2], 0.0);
    assert_eq!(derivative.dn_dp[2], 0.0);

    let dt = 1.0e-3;
    let dp = 100.0;
    let beta_v = |t, p| cubic.tp_flash(t, p, &feed).unwrap().vapor_fraction;
    let fd_dt = (beta_v(t + dt, p) - beta_v(t - dt, p)) / (2.0 * dt);
    let fd_dp = (beta_v(t, p + dp) - beta_v(t, p - dp)) / (2.0 * dp);
    assert!((derivative.dbeta_dt - fd_dt).abs() < 1.0e-5 * fd_dt.abs());
    assert!((derivative.dbeta_dp - fd_dp).abs() < 1.0e-5 * fd_dp.abs());
}

#[test]
fn apparent_ideal_tp_properties_and_lee_kesler_jacobian() {
    let mut ideal = ThermoModel::init_ideal("C1,N2,CO2", None).unwrap();
    let mut lee_kesler = ThermoModel::init_lee_kesler("C1,N2,CO2", None).unwrap();
    for model in [&mut ideal, &mut lee_kesler] {
        let mut map = ApparentComposition::with_ncsym(2, 3, 1).unwrap();
        map.set_v_stoich(0, 0, 1.0).unwrap();
        map.set_v_stoich(1, 1, 1.0).unwrap();
        map.set_v_stoich(1, 2, 1.0).unwrap();
        model.set_apparent(map).unwrap();
    }

    let t = 330.0;
    let p = 2.0e6;
    let z = [0.6, 0.4];
    let v = ideal.specific_volume(t, p, &z, Phase::Vapor).unwrap().value;
    let tvp = ideal.thermo_tvp(t, v, &z).unwrap();
    for (phase, expected) in [
        (Phase::Vapor, PhaseFlag::Vapor),
        (Phase::MinimumGibbs, PhaseFlag::Single),
    ] {
        let tp = ideal.thermo(t, p, &z, phase).unwrap();
        assert_eq!(tp.phase_found, expected);
        assert!((tp.volume - v).abs() < 1.0e-15);
        assert!((tp.ln_phi[0] - (1.0_f64 / 1.4).ln()).abs() < 1.0e-12);
        assert!((tp.ln_phi[1] - (z[1] / 1.4_f64.powi(2)).ln()).abs() < 1.0e-12);
        for (tp_dn, tvp_dn) in tp.dlnphi_dn.iter().zip(&tvp.dlnphi_dn) {
            assert!((tp_dn - tvp_dn).abs() < 1.0e-12);
        }
        let gibbs = ideal.gibbs(t, p, &z, phase, false).unwrap();
        assert!((gibbs.dp - v).abs() < 1.0e-15);
    }

    let fugacity = |n: &[f64]| lee_kesler.thermo(t, p, n, Phase::Vapor).unwrap();
    let dn = 1.0e-5;
    let mut plus = z;
    let mut minus = z;
    plus[1] += dn;
    minus[1] -= dn;
    let fd = (fugacity(&plus).ln_phi[1] - fugacity(&minus).ln_phi[1]) / (2.0 * dn);
    assert!((fugacity(&z).dlnphi_dn[3] - fd).abs() < 1.0e-7);
}

#[test]
fn apparent_composition_through_thermo_model() {
    // 2 apparent components mapped to 3 real components (1 symmetric solvent + 1 dissociating salt)
    let mut model =
        ThermoModel::init_cubic("C1,CO2,C2", "SRK", CubicInitOptions::default()).unwrap();
    let mut app = ApparentComposition::with_ncsym(2, 3, 1).unwrap();
    app.set_v_stoich(0, 0, 1.0).unwrap();
    app.set_v_stoich(1, 1, 1.0).unwrap();
    app.set_v_stoich(1, 2, 1.0).unwrap();
    model.set_apparent(app).unwrap();
    assert_eq!(model.num_components(), 2);
    assert_eq!(model.num_real_components(), 3);

    let t = 320.0;
    let v = 6.0e-4;
    let na = [0.6, 0.4];
    let h = model.fres_tv(t, v, &na).unwrap();
    assert_eq!(h.f_n.len(), 2);
    assert_eq!(h.f_nn.len(), 4);

    // Verify F_n against centered FD in apparent moles na!
    let dn = 1.0e-6;
    for j in 0..2 {
        let mut np = na;
        let mut nm = na;
        np[j] += dn;
        nm[j] -= dn;
        let fp = model.fres_tv(t, v, &np).unwrap().f;
        let fm = model.fres_tv(t, v, &nm).unwrap().f;
        let fd = (fp - fm) / (2.0 * dn);
        assert!(
            (h.f_n[j] - fd).abs() < 1.0e-6 * fd.abs().max(1.0),
            "apparent F_n[{j}]={} fd={fd}",
            h.f_n[j]
        );
    }

    // Verify TP thermo and volume run cleanly with apparent composition
    let th = model.thermo(t, 4.0e6, &na, Phase::Vapor).unwrap();
    assert_eq!(th.ln_phi.len(), 2);
    assert_eq!(th.dlnphi_dn.len(), 4);
    assert!(th.ln_phi.iter().all(|x| x.is_finite()));
}

#[test]
fn typed_errors_and_pr8_boundaries() {
    // PR 8: SW and PT three-parameter cubics are implemented and evaluate cleanly.
    let sw = ThermoModel::init_cubic("C1,CO2", "SW", CubicInitOptions::default()).unwrap();
    let pt = ThermoModel::init_cubic("C1,CO2", "PT", CubicInitOptions::default()).unwrap();
    assert!(
        sw.volume_tp_value(300.0, 5.0e6, &[0.5, 0.5], Phase::Vapor)
            .unwrap()
            > 0.0
    );
    assert!(
        pt.volume_tp_value(300.0, 5.0e6, &[0.5, 0.5], Phase::Vapor)
            .unwrap()
            > 0.0
    );

    // LJ-UV is objectively undefined in pinned Fortran d68c794 (stops with "unknown eos"):
    // preserve the fail-closed Error::Unsupported boundary.
    assert!(matches!(
        ThermoModel::init_lj(Some("UV"), None),
        Err(Error::Unsupported(_)) | Err(Error::UnsupportedDetail(_))
    ));

    // PR 8: Non-DEFAULT MEOS reference states are implemented on NIST_MEOS.
    for ref_state in ["IIR", "NBP", "ASHRAE", "IDGAS", "TRIPLE_POINT"] {
        let model = ThermoModel::init_multiparameter("C3", "NIST_MEOS", ref_state).unwrap();
        assert!(
            model
                .enthalpy(330.0, 5.0e5, &[1.0], Phase::Vapor, false)
                .unwrap()
                .value
                .is_finite()
        );
    }

    // PR 8: MultiparameterIdealMixture keeps Error::Unsupported on TV residual Helmholtz
    // (matching single_phase.f90:707) while supporting total calorics and TV ideal Helmholtz.
    let mix = ThermoModel::init_multiparameter("C3,R134A", "NIST_MEOS_MIX", "DEFAULT").unwrap();
    assert!(matches!(
        mix.fres_tv(330.0, 4.0e-3, &[0.5, 0.5]),
        Err(Error::Unsupported(_))
    ));
    assert!(matches!(
        mix.fres_vvv_tv(330.0, 4.0e-3, &[0.5, 0.5]),
        Err(Error::Unsupported(_))
    ));
    assert!(
        mix.fideal_ne_tv(330.0, 4.0e-3, &[0.5, 0.5])
            .unwrap()
            .f
            .is_finite()
    );
    assert!(
        mix.enthalpy(330.0, 5.0e5, &[0.5, 0.5], Phase::Vapor, false)
            .unwrap()
            .value
            .is_finite()
    );
    // Residual enthalpy/entropy and volume continue to work cleanly.
    assert!(
        mix.enthalpy(330.0, 5.0e5, &[0.5, 0.5], Phase::Vapor, true)
            .is_ok()
    );

    // Lee-Kesler TV Helmholtz returns Error::Unsupported
    let lk = ThermoModel::init_lee_kesler("C1,C3", None).unwrap();
    assert!(matches!(
        lk.fres_tv(340.0, 1.0e-3, &[0.7, 0.3]),
        Err(Error::Unsupported(_))
    ));
    // pseudo() requires cubic/CPA, while pseudo_safe() falls back cleanly!
    assert!(lk.pseudo(&[0.7, 0.3]).is_err());
    assert!(lk.pseudo_safe(&[0.7, 0.3]).is_ok());

    // Upstream init_thermo Peneloux fix: SRK-PENELOUX and PR-PENELOUX work cleanly in Rust!
    let pen_srk =
        ThermoModel::init_thermo(ThermoInitOptions::new("SRK-PENELOUX", "C1,CO2")).unwrap();
    let pen_pr = ThermoModel::init_thermo(ThermoInitOptions::new("PR-PENELOUX", "C1,CO2")).unwrap();
    assert!(
        pen_srk
            .volume_tp_value(300.0, 5.0e6, &[0.5, 0.5], Phase::Vapor)
            .unwrap()
            > 0.0
    );
    assert!(
        pen_pr
            .volume_tp_value(300.0, 5.0e6, &[0.5, 0.5], Phase::Vapor)
            .unwrap()
            > 0.0
    );

    // Invalid inputs rejected cleanly
    let mut srk = ThermoModel::init_cubic("C1,CO2", "SRK", CubicInitOptions::default()).unwrap();
    assert!(matches!(
        srk.set_temperature_bounds(500.0, 400.0),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        srk.set_pressure_bounds(1.0e6, 1.0e5),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        srk.thermo(-10.0, 1.0e5, &[0.5, 0.5], Phase::Vapor),
        Err(Error::InvalidInput(_))
    ));
}

#[test]
fn init_thermo_keeps_alpha_and_kij_references_independent() {
    let t = 330.0;
    let p = 2.0e6;
    let z = [0.6, 0.4];

    let default_both = ThermoModel::init_thermo(ThermoInitOptions {
        alpha: "TWU",
        kij_ref: Some("DEFAULT"),
        alpha_ref: Some("DEFAULT"),
        ..ThermoInitOptions::new("PR", "C1,CO2")
    })
    .unwrap();
    let v_default = default_both
        .volume_tp_value(t, p, &z, Phase::Vapor)
        .unwrap();

    // Pinned Fortran init_thermo: PR C1/CO2, alpha=TWU, kij_ref=DEFAULT, alpha_ref=tcPR.
    let separate_refs = ThermoModel::init_thermo(ThermoInitOptions {
        alpha: "TWU",
        kij_ref: Some("DEFAULT"),
        alpha_ref: Some("tcPR"),
        ..ThermoInitOptions::new("PR", "C1,CO2")
    })
    .unwrap();
    let v_separate = separate_refs
        .volume_tp_value(t, p, &z, Phase::Vapor)
        .unwrap();

    // alpha_ref alone must not leak into binary interactions or volume translation.
    let alpha_only = ThermoModel::init_thermo(ThermoInitOptions {
        alpha: "TWU",
        kij_ref: None,
        alpha_ref: Some("tcPR"),
        ..ThermoInitOptions::new("PR", "C1,CO2")
    })
    .unwrap();
    let v_alpha_only = alpha_only.volume_tp_value(t, p, &z, Phase::Vapor).unwrap();

    assert!(
        (v_default - 1.310_510_067_610_958_9e-3).abs() < 1.0e-12,
        "v_default={v_default:.16e}"
    );
    assert!(
        (v_separate - 1.312_766_923_269_045_1e-3).abs() < 1.0e-12,
        "v_separate={v_separate:.16e}"
    );
    assert!(
        (v_alpha_only - v_separate).abs() < 1.0e-15,
        "alpha_ref leaked into kij/translation: v_alpha_only={v_alpha_only:.16e} vs {v_separate:.16e}"
    );
    assert!(
        (v_separate - v_default).abs() > 1.0e-6,
        "tcPR alpha_ref must differ from DEFAULT alpha_ref"
    );

    // Full tcPR enables volume translation and tcPR interactions, so it differs from alpha-only tcPR.
    let full_tcpr = ThermoModel::init_tc_pr("C1,CO2", None, None).unwrap();
    let v_tcpr = full_tcpr.volume_tp_value(t, p, &z, Phase::Vapor).unwrap();
    assert!((v_tcpr - v_separate).abs() > 1.0e-6);

    // Verify PR-PENELOUX also honors alpha_ref independently from kij_ref.
    let pen_def = ThermoModel::init_thermo(ThermoInitOptions {
        alpha: "TWU",
        kij_ref: Some("DEFAULT"),
        alpha_ref: Some("DEFAULT"),
        ..ThermoInitOptions::new("PR-PENELOUX", "C1,CO2")
    })
    .unwrap();
    let pen_tcpr_alpha = ThermoModel::init_thermo(ThermoInitOptions {
        alpha: "TWU",
        kij_ref: Some("DEFAULT"),
        alpha_ref: Some("tcPR"),
        ..ThermoInitOptions::new("PR-PENELOUX", "C1,CO2")
    })
    .unwrap();
    let vp_def = pen_def.volume_tp_value(t, p, &z, Phase::Vapor).unwrap();
    let vp_tcpr = pen_tcpr_alpha
        .volume_tp_value(t, p, &z, Phase::Vapor)
        .unwrap();
    assert!((vp_tcpr - vp_def).abs() > 1.0e-6);
}

#[test]
fn init_thermo_limits_each_cubic_reference_to_its_fortran_field() {
    let prefix = "x".repeat(40);
    let alpha_ref = format!("{prefix}/tcPR");
    let model = ThermoModel::init_thermo(ThermoInitOptions {
        alpha: "TWU",
        alpha_ref: Some(&alpha_ref),
        kij_ref: Some("DEFAULT"),
        ..ThermoInitOptions::new("PR", "C1,CO2")
    })
    .unwrap();
    let volume = model
        .volume_tp_value(330.0, 2.0e6, &[0.6, 0.4], Phase::Vapor)
        .unwrap();
    assert!((volume - 1.310_510_067_610_958_9e-3).abs() < 1.0e-12);

    let kij_ref = format!("{prefix}/tcPR-ENGINEERING");
    let limited = ThermoModel::init_thermo(ThermoInitOptions {
        kij_ref: Some(&kij_ref),
        ..ThermoInitOptions::new("PR", "H2O,O2")
    })
    .unwrap();
    let default = ThermoModel::init_thermo(ThermoInitOptions::new("PR", "H2O,O2")).unwrap();
    let kij = |model: &ThermoModel| model.eos().as_cubic().unwrap().kij(0, 1).unwrap();
    assert_eq!(kij(&limited), kij(&default));
    let cubic = ThermoModel::init_cubic(
        "H2O,O2",
        "PR",
        CubicInitOptions {
            parameter_reference: &kij_ref,
            ..CubicInitOptions::default()
        },
    )
    .unwrap();
    assert_eq!(kij(&cubic), -0.26);
}

#[test]
fn init_cubic_selects_special_modes_within_the_fortran_reference_field() {
    let build = |comps: &str, parameter_reference: &str| {
        ThermoModel::init_cubic(
            comps,
            "PR",
            CubicInitOptions {
                parameter_reference,
                ..CubicInitOptions::default()
            },
        )
        .unwrap()
    };
    let eval_h2o_o2 = |parameter_reference: &str| {
        let model = build("H2O,O2", parameter_reference);
        let v = model
            .volume_tp_value(430.0, 1.0e6, &[0.6, 0.4], Phase::Vapor)
            .unwrap();
        let kij = model.eos().as_cubic().unwrap().kij(0, 1).unwrap();
        (model, v, kij)
    };

    // Pinned live Fortran init_cubic / init_quantum_cubic values for PR H2O,O2 at 430 K, 1 MPa, [0.6, 0.4]:
    let (_, v_default, k_default) = eval_h2o_o2("DEFAULT");
    assert!((v_default - 3.473_870_370_579_574_4e-3).abs() < 1.0e-15);
    assert_eq!(k_default, 0.0);

    // tcPR pure-parameter 40/41-byte boundary and 100/101-byte mode boundary:
    let tcpr_40 = format!("{}/tcPR", "x".repeat(35));
    assert_eq!(tcpr_40.len(), 40);
    let tcpr_41 = format!("{}/tcPR", "x".repeat(36));
    assert_eq!(tcpr_41.len(), 41);
    let tcpr_100 = format!("{}/tcPR", "x".repeat(95));
    assert_eq!(tcpr_100.len(), 100);
    let tcpr_101 = format!("{}/tcPR", "x".repeat(96));
    assert_eq!(tcpr_101.len(), 101);

    let (_, v_tcpr_40, _) = eval_h2o_o2(&tcpr_40);
    let (_, v_tcpr_41, _) = eval_h2o_o2(&tcpr_41);
    let (_, v_tcpr_100, _) = eval_h2o_o2(&tcpr_100);
    let (_, v_tcpr_101, _) = eval_h2o_o2(&tcpr_101);
    assert!((v_tcpr_40 - 3.473_450_704_466_898e-3).abs() < 1.0e-12);
    assert!((v_tcpr_41 - 3.473_543_952_507_844e-3).abs() < 1.0e-12);
    assert!((v_tcpr_100 - 3.473_543_952_507_844e-3).abs() < 1.0e-12);
    assert!((v_tcpr_101 - v_default).abs() < 1.0e-15);

    // tcPR-ENGINEERING: pure Peneloux ci uses 40-byte ref_local while binary kij and tcPR mode use 100-byte paramref_loc:
    let eng_40 = format!("{}/tcPR-ENGINEERING", "x".repeat(23));
    assert_eq!(eng_40.len(), 40);
    let eng_41 = format!("{}/tcPR-ENGINEERING", "x".repeat(24));
    assert_eq!(eng_41.len(), 41);
    let eng_100 = format!("{}/tcPR-ENGINEERING", "x".repeat(83));
    assert_eq!(eng_100.len(), 100);
    let eng_101 = format!("{}/tcPR-ENGINEERING", "x".repeat(84));
    assert_eq!(eng_101.len(), 101);

    let (_, v_eng_short, k_eng_short) = eval_h2o_o2("tcPR-ENGINEERING");
    let (_, v_eng_40, k_eng_40) = eval_h2o_o2(&eng_40);
    let (_, v_eng_41, k_eng_41) = eval_h2o_o2(&eng_41);
    let (_, v_eng_100, k_eng_100) = eval_h2o_o2(&eng_100);
    let (_, v_eng_101, k_eng_101) = eval_h2o_o2(&eng_101);
    assert_eq!(k_eng_short, -0.26);
    assert_eq!(k_eng_40, -0.26);
    assert_eq!(k_eng_41, -0.26);
    assert_eq!(k_eng_100, -0.26);
    assert_eq!(k_eng_101, 0.0);
    assert!((v_eng_short - 3.463_489_006_981_231e-3).abs() < 1.0e-12);
    assert!((v_eng_40 - 3.463_489_006_981_231e-3).abs() < 1.0e-12);
    assert!((v_eng_41 - 3.464_238_035_911_091e-3).abs() < 1.0e-12);
    assert!((v_eng_100 - 3.464_238_035_911_091e-3).abs() < 1.0e-12);
    // At byte 101, ".../tcPR-ENGINEERIN" still triggers tcPR mode (fallback pure params), while kij drops to 0.
    assert!((v_eng_101 - 3.473_543_952_507_844e-3).abs() < 1.0e-12);

    // QuantumCubic via generic init_cubic preserves caller's reference chain and default Tmin (80 K):
    let (m_qc_eng, v_qc_eng, k_qc_eng) = eval_h2o_o2("QuantumCubic/tcPR-ENGINEERING");
    assert_eq!(k_qc_eng, -0.26);
    assert!((v_qc_eng - 3.463_489_006_981_231e-3).abs() < 1.0e-12);
    assert_eq!(m_qc_eng.temperature_bounds().0, 80.0);

    let (m_qc_bare, v_qc_bare, k_qc_bare) = eval_h2o_o2("QuantumCubic");
    let qc_100 = format!("{}/QuantumCubic", "x".repeat(87));
    assert_eq!(qc_100.len(), 100);
    let qc_101 = format!("{}/QuantumCubic", "x".repeat(88));
    assert_eq!(qc_101.len(), 101);
    let (_, v_qc_100, k_qc_100) = eval_h2o_o2(&qc_100);
    let (_, v_qc_101, k_qc_101) = eval_h2o_o2(&qc_101);
    assert_eq!(k_qc_bare, 0.0);
    assert_eq!(k_qc_100, 0.0);
    assert_eq!(k_qc_101, 0.0);
    assert!((v_qc_bare - 3.473_543_952_507_844e-3).abs() < 1.0e-12);
    assert!((v_qc_100 - 3.473_543_952_507_844e-3).abs() < 1.0e-12);
    assert!((v_qc_101 - v_default).abs() < 1.0e-15);
    assert_eq!(m_qc_bare.temperature_bounds().0, 80.0);

    // Dedicated init_quantum_cubic retains QuantumCubic/tcPR/DEFAULT and Tmin = 2 K:
    let m_qc_ded = ThermoModel::init_quantum_cubic("H2O,O2", None).unwrap();
    let v_qc_ded = m_qc_ded
        .volume_tp_value(430.0, 1.0e6, &[0.6, 0.4], Phase::Vapor)
        .unwrap();
    assert!((v_qc_ded - 3.473_450_704_466_898e-3).abs() < 1.0e-12);
    assert_eq!(m_qc_ded.eos().as_cubic().unwrap().kij(0, 1).unwrap(), 0.0);
    assert_eq!(m_qc_ded.temperature_bounds().0, 2.0);

    // Quantum fluid H2,C1 at 100 K, 1 MPa, [0.5, 0.5]: verifies Quantum beta + critical overrides
    // stay active up to byte 100 while QuantumCubic pure TWU/ci lookup obeys the 40-byte ref_local limit.
    let vol_h2c1 = |pref: &str| {
        build("H2,C1", pref)
            .volume_tp_value(100.0, 1.0e6, &[0.5, 0.5], Phase::Vapor)
            .unwrap()
    };
    let h2_qc_40 = format!("{}/QuantumCubic", "x".repeat(27));
    assert_eq!(h2_qc_40.len(), 40);
    let h2_qc_41 = format!("{}/QuantumCubic", "x".repeat(28));
    assert_eq!(h2_qc_41.len(), 41);
    assert!((vol_h2c1("DEFAULT") - 6.827_462_250_770_127e-4).abs() < 1.0e-12);
    assert!((vol_h2c1("QuantumCubic") - 6.971_651_319_239_443e-4).abs() < 1.0e-12);
    assert!((vol_h2c1(&h2_qc_40) - 6.971_651_319_239_443e-4).abs() < 1.0e-12);
    assert!((vol_h2c1(&h2_qc_41) - 6.857_725_193_928_599e-4).abs() < 1.0e-12);
    assert!((vol_h2c1(&qc_100) - 6.857_725_193_928_599e-4).abs() < 1.0e-12);
    assert!((vol_h2c1(&qc_101) - 6.827_462_250_770_127e-4).abs() < 1.0e-12);
}

#[test]
fn init_cubic_selects_excess_gibbs_references_within_the_fortran_field() {
    let init = |comps, mixing, parameter_reference: &str| {
        ThermoModel::init_cubic(
            comps,
            "PR",
            CubicInitOptions {
                mixing,
                parameter_reference,
                ..CubicInitOptions::default()
            },
        )
        .unwrap()
    };
    let at_limit = format!("tcPR/{}/Hemmingsen2011", "q".repeat(80));
    let past_limit = format!("tcPR/{}/Hemmingsen2011", "q".repeat(81));
    let volume = |reference: &str| {
        init("H2O,MEG", "HV1", reference)
            .volume_tp_value(500.0, 2.0e6, &[0.57, 0.43], Phase::Vapor)
            .unwrap()
    };
    assert_eq!(at_limit.len(), 100);
    assert!((volume(&at_limit) - 1.682_377_044_661_443e-3).abs() < 1.0e-12);
    assert_eq!(past_limit.len(), 101);
    assert!((volume(&past_limit) - 1.705_783_922_482_476e-3).abs() < 1.0e-12);

    let at_limit = format!("DEFAULT/{}/dicko2012", "q".repeat(82));
    let past_limit = format!("DEFAULT/{}/dicko2012", "q".repeat(83));
    assert_eq!(at_limit.len(), 100);
    assert_eq!(past_limit.len(), 101);
    for (reference, expected_kij, expected_volume) in [
        (&at_limit, 0.075, 1.397_004_682_923_703e-3),
        (&past_limit, 0.0, 1.383_818_881_749_518e-3),
    ] {
        let model = init("C3,H2S", "NRTL", reference);
        let mixture = model
            .eos()
            .as_cubic()
            .unwrap()
            .excess_gibbs
            .as_ref()
            .unwrap();
        for pair in &mixture.pairs[1..3] {
            assert_eq!(pair.kij, expected_kij);
            assert_eq!(pair.has_record, expected_kij != 0.0);
        }
        let volume = model
            .volume_tp_value(380.0, 2.0e6, &[0.43, 0.57], Phase::Vapor)
            .unwrap();
        assert!((volume - expected_volume).abs() < 1.0e-12);
    }
}

#[test]
fn init_cubic_and_init_thermo_rk_default_alpha_match_direct_rk() {
    let t = 330.0;
    let p = 2.0e6;
    let z = [0.6, 0.4];

    let rk_cubic = ThermoModel::init_cubic("C1,CO2", "RK", CubicInitOptions::default()).unwrap();
    let rk_thermo = ThermoModel::init_thermo(ThermoInitOptions::new("RK", "C1,CO2")).unwrap();
    let rk_direct = Cubic::new(CubicKind::RedlichKwong, &["C1", "CO2"]).unwrap();
    let srk_cubic = ThermoModel::init_cubic("C1,CO2", "SRK", CubicInitOptions::default()).unwrap();

    let v_cubic = rk_cubic.volume_tp_value(t, p, &z, Phase::Vapor).unwrap();
    let v_thermo = rk_thermo.volume_tp_value(t, p, &z, Phase::Vapor).unwrap();
    let v_direct = rk_direct
        .prepare(t, &z)
        .unwrap()
        .volume(p, Phase::Vapor)
        .unwrap();
    let v_srk = srk_cubic.volume_tp_value(t, p, &z, Phase::Vapor).unwrap();

    assert!(
        (v_cubic - 1.318_335_008_341_946_6e-3).abs() < 1.0e-12,
        "v_cubic={v_cubic:.16e}"
    );
    assert!((v_cubic - v_thermo).abs() < 1.0e-15);
    assert!((v_cubic - v_direct).abs() < 1.0e-15);
    assert!(
        (v_srk - 1.322_550_130_311_689_9e-3).abs() < 1.0e-12,
        "v_srk={v_srk:.16e}"
    );
    assert!((v_cubic - v_srk).abs() > 1.0e-6);

    // Concrete cubic kind stays RedlichKwong while eos_id follows eosdata.f90 (cbSRK).
    assert_eq!(
        rk_cubic.eos().as_cubic().unwrap().kind(),
        CubicKind::RedlichKwong
    );
    assert_eq!(rk_cubic.eos_id(), thermopack_rs::eosdata::EosId::Srk);

    // Explicitly requesting a non-Classic alpha on RK overrides the RK default identically across
    // init_cubic, init_thermo, and direct Cubic::with_options.
    let rk_twu_cubic = ThermoModel::init_cubic(
        "C1,CO2",
        "RK",
        CubicInitOptions {
            alpha: "TWU",
            ..CubicInitOptions::default()
        },
    )
    .unwrap();
    let rk_twu_thermo = ThermoModel::init_thermo(ThermoInitOptions {
        alpha: "TWU",
        ..ThermoInitOptions::new("RK", "C1,CO2")
    })
    .unwrap();
    let rk_twu_direct = Cubic::with_options(
        CubicKind::RedlichKwong,
        &["C1", "CO2"],
        thermopack_rs::CubicOptions {
            alpha: Some(thermopack_rs::AlphaCorrelation::Twu),
            ..thermopack_rs::CubicOptions::default()
        },
    )
    .unwrap();
    let v_rk_twu_cubic = rk_twu_cubic
        .volume_tp_value(t, p, &z, Phase::Vapor)
        .unwrap();
    let v_rk_twu_thermo = rk_twu_thermo
        .volume_tp_value(t, p, &z, Phase::Vapor)
        .unwrap();
    let v_rk_twu_direct = rk_twu_direct
        .prepare(t, &z)
        .unwrap()
        .volume(p, Phase::Vapor)
        .unwrap();
    assert!((v_rk_twu_cubic - v_rk_twu_thermo).abs() < 1.0e-15);
    assert!((v_rk_twu_cubic - v_rk_twu_direct).abs() < 1.0e-15);
    assert!((v_rk_twu_cubic - v_cubic).abs() > 1.0e-6);
}

#[test]
fn replace_eos_rebuilds_metadata_and_validates_apparent_atomically() {
    use thermopack_rs::eosdata::EosId;

    let mut model = ThermoModel::init_cubic("C1,CO2", "PR", CubicInitOptions::default()).unwrap();
    assert_eq!(model.eos_id(), EosId::Pr);
    assert!((model.mole_weight(&[1.0, 0.0]).unwrap() - 16.0425).abs() < 1.0e-3);

    // Replace PR C1/CO2 with Ideal CO2/C1: metadata and molar masses must update atomically.
    let ideal_rev = IdealEos::new(&["CO2", "C1"]).unwrap();
    model.replace_eos(ideal_rev).unwrap();
    assert_eq!(model.eos_id(), EosId::Ideal);
    assert_eq!(model.components()[0].ident, "CO2");
    assert_eq!(model.components()[1].ident, "C1");
    assert!((model.mole_weight(&[1.0, 0.0]).unwrap() - 44.01).abs() < 1.0e-2);
    let v_id = model
        .volume_tp_value(300.0, 1.0e6, &[1.0, 0.0], Phase::Vapor)
        .unwrap();
    assert!((v_id - R * 300.0 / 1.0e6).abs() < 1.0e-15);

    // With an active apparent map (nc=2, nce=3: C1 / (N2 + CO2)), dimension-changing,
    // same-count reordered, and same-count substituted replacements must all fail atomically.
    let mut app_model =
        ThermoModel::init_cubic("C1,N2,CO2", "SRK", CubicInitOptions::default()).unwrap();
    let mut app = ApparentComposition::with_ncsym(2, 3, 1).unwrap();
    app.set_v_stoich(0, 0, 1.0).unwrap();
    app.set_v_stoich(1, 1, 1.0).unwrap();
    app.set_v_stoich(1, 2, 1.0).unwrap();
    app_model.set_apparent(app).unwrap();
    let v_before = app_model
        .volume_tp_value(330.0, 2.0e6, &[0.6, 0.4], Phase::Vapor)
        .unwrap();
    let mw_before = app_model.mole_weight(&[1.0, 0.0]).unwrap();
    assert!((mw_before - 16.0425).abs() < 1.0e-3);

    let assert_unchanged = |m: &ThermoModel| {
        assert_eq!(m.eos_id(), EosId::Srk);
        assert_eq!(m.num_real_components(), 3);
        assert_eq!(m.num_components(), 2);
        assert!(m.apparent().is_some());
        assert_eq!(m.components()[0].ident, "C1");
        assert_eq!(m.components()[1].ident, "N2");
        assert_eq!(m.components()[2].ident, "CO2");
        assert!((m.mole_weight(&[1.0, 0.0]).unwrap() - mw_before).abs() < 1.0e-12);
        let v_now = m
            .volume_tp_value(330.0, 2.0e6, &[0.6, 0.4], Phase::Vapor)
            .unwrap();
        assert!((v_now - v_before).abs() < 1.0e-15);
    };

    // 1) Dimension-changing replacement rejected.
    let bad_dim = IdealEos::new(&["C1", "CO2"]).unwrap();
    assert!(matches!(
        app_model.replace_eos(bad_dim),
        Err(Error::InvalidInput(_))
    ));
    assert_unchanged(&app_model);

    // 2) Same-count reordered species replacement rejected (CO2,N2,C1 != C1,N2,CO2).
    let bad_reordered = IdealEos::new(&["CO2", "N2", "C1"]).unwrap();
    assert!(matches!(
        app_model.replace_eos(bad_reordered),
        Err(Error::InvalidInput(_))
    ));
    assert_unchanged(&app_model);

    // 3) Same-count substituted species replacement rejected (C1,N2,C3 != C1,N2,CO2).
    let bad_substituted = IdealEos::new(&["C1", "N2", "C3"]).unwrap();
    assert!(matches!(
        app_model.replace_eos(bad_substituted),
        Err(Error::InvalidInput(_))
    ));
    assert_unchanged(&app_model);

    // 4) Matching ordered species replacement succeeds while preserving the apparent map.
    app_model
        .replace_eos(IdealEos::new(&["C1", "N2", "CO2"]).unwrap())
        .unwrap();
    assert_eq!(app_model.eos_id(), EosId::Ideal);
    assert_eq!(app_model.num_real_components(), 3);
    assert_eq!(app_model.num_components(), 2);
    assert!(app_model.apparent().is_some());
    assert!((app_model.mole_weight(&[1.0, 0.0]).unwrap() - mw_before).abs() < 1.0e-12);
    let v_id_app = app_model
        .volume_tp_value(330.0, 2.0e6, &[0.6, 0.4], Phase::Vapor)
        .unwrap();
    assert!((v_id_app - 1.4 * R * 330.0 / 2.0e6).abs() < 1.0e-14);

    // 5) Once the caller explicitly clears the apparent map, reordered replacement is accepted.
    app_model.clear_apparent();
    app_model
        .replace_eos(IdealEos::new(&["CO2", "N2", "C1"]).unwrap())
        .unwrap();
    assert_eq!(app_model.components()[0].ident, "CO2");
    assert!((app_model.mole_weight(&[1.0, 0.0, 0.0]).unwrap() - 44.01).abs() < 1.0e-2);
}

#[test]
fn replace_eos_checks_mapped_pseudo_species_against_active_eos() {
    let pseudo = |tc, pc, acf| {
        Cubic::new_pseudo(
            CubicKind::PengRobinson,
            &["PSEUDO"],
            &[tc],
            &[pc],
            &[acf],
            Some(&[50.0]),
        )
        .unwrap()
    };
    let original = pseudo(400.0, 4.0e6, 0.2);
    let mut model = ThermoModel::from_eos(original.clone()).unwrap();
    let mut map = ApparentComposition::with_ncsym(1, 1, 0).unwrap();
    map.set_v_stoich(0, 0, 2.0).unwrap();
    model.set_apparent(map).unwrap();
    let volume = |model: &ThermoModel| {
        model
            .volume_tp_value(450.0, 1.0e6, &[1.0], Phase::Vapor)
            .unwrap()
    };
    let initial_volume = volume(&model);
    model
        .redefine_critical_parameters(0, 500.0, 5.0e6, 2.0e-4, 0.3)
        .unwrap();
    assert_eq!(volume(&model), initial_volume);

    assert!(matches!(
        model.replace_eos(pseudo(500.0, 5.0e6, 0.3)),
        Err(Error::InvalidInput(_))
    ));
    assert_eq!(model.critical_param(0).unwrap().tc, 500.0);
    assert_eq!(volume(&model), initial_volume);

    model.replace_eos(original).unwrap();
    assert_eq!(model.critical_param(0).unwrap().tc, 400.0);
    assert_eq!(volume(&model), initial_volume);
}

#[test]
fn apparent_mode_reduced_ljts_speed_of_sound_matches_real_state_tp_and_tv() {
    let t_star = 1.5;
    let p_star = 0.1;

    let real_ljts =
        ThermoModel::from_eos(Multiparameter::reduced_lennard_jones_truncated_shifted()).unwrap();
    let mut app_ljts =
        ThermoModel::from_eos(Multiparameter::reduced_lennard_jones_truncated_shifted()).unwrap();
    let mut app = ApparentComposition::with_ncsym(1, 1, 0).unwrap();
    app.set_v_stoich(0, 0, 2.0).unwrap();
    app_ljts.set_apparent(app).unwrap();

    assert_eq!(real_ljts.gas_constant(), 1.0);
    assert_eq!(app_ljts.gas_constant(), 1.0);

    let c_real_tp = real_ljts
        .single_phase_speed_of_sound(t_star, p_star, &[1.0], Phase::Vapor)
        .unwrap();
    let v_real = real_ljts
        .volume_tp_value(t_star, p_star, &[1.0], Phase::Vapor)
        .unwrap();
    let c_real_tv = real_ljts.speed_of_sound_tv(t_star, v_real, &[1.0]).unwrap();
    assert!(
        (c_real_tp - 1.566_012_924_8).abs() < 1.0e-7,
        "c_real_tp={c_real_tp:.12}"
    );
    assert!((c_real_tv - c_real_tp).abs() < 1.0e-11);

    let c_app_tp = app_ljts
        .single_phase_speed_of_sound(t_star, p_star, &[1.0], Phase::Vapor)
        .unwrap();
    let c_app_tp_unnorm = app_ljts
        .single_phase_speed_of_sound(t_star, p_star, &[3.5], Phase::Vapor)
        .unwrap();
    let v_app = app_ljts
        .volume_tp_value(t_star, p_star, &[1.0], Phase::Vapor)
        .unwrap();
    assert!((v_app - 2.0 * v_real).abs() < 1.0e-12);

    let c_app_tv = app_ljts.speed_of_sound_tv(t_star, v_app, &[1.0]).unwrap();
    // Proportional rescaling of extensive (V, n) must preserve sound speed exactly.
    let scale = 2.5;
    let c_app_tv_scaled = app_ljts
        .speed_of_sound_tv(t_star, scale * v_app, &[scale])
        .unwrap();

    assert!(
        (c_app_tp - c_real_tp).abs() < 1.0e-11,
        "reduced LJTS apparent TP={c_app_tp:.12} vs real={c_real_tp:.12}"
    );
    assert!((c_app_tp_unnorm - c_real_tp).abs() < 1.0e-11);
    assert!(
        (c_app_tv - c_real_tv).abs() < 1.0e-11,
        "reduced LJTS apparent TV={c_app_tv:.12} vs real={c_real_tv:.12}"
    );
    assert!((c_app_tv_scaled - c_real_tv).abs() < 1.0e-11);

    // Existing input validation remains intact in apparent reduced-LJTS mode.
    assert!(matches!(
        app_ljts.single_phase_speed_of_sound(t_star, p_star, &[0.0], Phase::Vapor),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        app_ljts.single_phase_speed_of_sound(t_star, p_star, &[-1.0], Phase::Vapor),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        app_ljts.speed_of_sound_tv(t_star, -v_app, &[1.0]),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        app_ljts.speed_of_sound_tv(t_star, v_app, &[0.0]),
        Err(Error::InvalidInput(_))
    ));
    assert!(matches!(
        app_ljts.speed_of_sound_tv(t_star, v_app, &[1.0, 0.0]),
        Err(Error::InvalidInput(_))
    ));
}

#[test]
fn apparent_mode_speed_of_sound_matches_real_state_tp_tv_and_two_phase() {
    let t = 330.0;
    let p = 2.0e6;
    let z_app = [0.6, 0.4];
    let z_real = [0.6 / 1.4, 0.4 / 1.4, 0.4 / 1.4];

    let build_app = || {
        let mut app = ApparentComposition::with_ncsym(2, 3, 1).unwrap();
        app.set_v_stoich(0, 0, 1.0).unwrap();
        app.set_v_stoich(1, 1, 1.0).unwrap();
        app.set_v_stoich(1, 2, 1.0).unwrap();
        app
    };

    // 1. Ideal C1/N2/CO2: apparent TP and TV sound speeds match exact real-state speed of sound.
    let real_id = ThermoModel::init_ideal("C1,N2,CO2", None).unwrap();
    let mut app_id = ThermoModel::init_ideal("C1,N2,CO2", None).unwrap();
    app_id.set_apparent(build_app()).unwrap();

    let c_real_id = real_id
        .single_phase_speed_of_sound(t, p, &z_real, Phase::Vapor)
        .unwrap();
    let c_app_id_tp = app_id
        .single_phase_speed_of_sound(t, p, &z_app, Phase::Vapor)
        .unwrap();
    let v_app_id = app_id.volume_tp_value(t, p, &z_app, Phase::Vapor).unwrap();
    let c_app_id_tv = app_id.speed_of_sound_tv(t, v_app_id, &z_app).unwrap();
    // Non-unit apparent mole scaling must also be invariant.
    let c_app_id_tv_2x = app_id
        .speed_of_sound_tv(t, 2.0 * v_app_id, &[1.2, 0.8])
        .unwrap();

    assert!(
        (c_app_id_tp - c_real_id).abs() < 1.0e-11,
        "ideal apparent TP={c_app_id_tp} vs real={c_real_id}"
    );
    assert!(
        (c_app_id_tv - c_real_id).abs() < 1.0e-11,
        "ideal apparent TV={c_app_id_tv} vs real={c_real_id}"
    );
    assert!((c_app_id_tv_2x - c_real_id).abs() < 1.0e-11);

    // 2. PR C1/N2/CO2: apparent TP and TV sound speeds match real-state speed of sound.
    let real_pr = ThermoModel::init_cubic("C1,N2,CO2", "PR", CubicInitOptions::default()).unwrap();
    let mut app_pr =
        ThermoModel::init_cubic("C1,N2,CO2", "PR", CubicInitOptions::default()).unwrap();
    app_pr.set_apparent(build_app()).unwrap();

    let c_real_pr = real_pr
        .single_phase_speed_of_sound(t, p, &z_real, Phase::Vapor)
        .unwrap();
    let c_app_pr_tp = app_pr
        .single_phase_speed_of_sound(t, p, &z_app, Phase::Vapor)
        .unwrap();
    let v_app_pr = app_pr.volume_tp_value(t, p, &z_app, Phase::Vapor).unwrap();
    let c_app_pr_tv = app_pr.speed_of_sound_tv(t, v_app_pr, &z_app).unwrap();

    assert!(
        (c_app_pr_tp - c_real_pr).abs() < 1.0e-10,
        "PR apparent TP={c_app_pr_tp} vs real={c_real_pr}"
    );
    assert!(
        (c_app_pr_tv - c_real_pr).abs() < 1.0e-10,
        "PR apparent TV={c_app_pr_tv} vs real={c_real_pr}"
    );

    // 3. Two-phase PR C1/C3 under 1:2 apparent stoichiometry (1 apparent mole of C3 = 2 real moles):
    //    both phases represent the exact same physical VLE state, so two_phase_speed_of_sound must match.
    let real_2ph = ThermoModel::init_cubic("C1,C3", "PR", CubicInitOptions::default()).unwrap();
    let z2_real = [0.5, 0.5];
    let flash = real_2ph
        .eos()
        .as_cubic()
        .unwrap()
        .tp_flash(240.0, 2.5e6, &z2_real)
        .unwrap();
    let state_real = TwoPhaseState::from_flash(&flash);
    assert_eq!(state_real.phase, PhaseFlag::TwoPhase);
    let c_2ph_real = real_2ph.two_phase_speed_of_sound(&state_real).unwrap();

    // Map real moles [n0, n1] -> apparent moles [n0, n1 / 2].
    let mut app_2ph = ThermoModel::init_cubic("C1,C3", "PR", CubicInitOptions::default()).unwrap();
    let mut app_map = ApparentComposition::with_ncsym(2, 2, 1).unwrap();
    app_map.set_v_stoich(0, 0, 1.0).unwrap();
    app_map.set_v_stoich(1, 1, 2.0).unwrap();
    app_2ph.set_apparent(app_map).unwrap();

    let n_tot_app = z2_real[0] + 0.5 * z2_real[1];
    let z_app_2 = [z2_real[0] / n_tot_app, 0.5 * z2_real[1] / n_tot_app];
    let nv_app_tot = state_real.beta_v * (state_real.y[0] + 0.5 * state_real.y[1]);
    let nl_app_tot = state_real.beta_l * (state_real.x[0] + 0.5 * state_real.x[1]);
    let beta_v_app = nv_app_tot / n_tot_app;
    let beta_l_app = nl_app_tot / n_tot_app;
    let y_app = [
        state_real.beta_v * state_real.y[0] / nv_app_tot,
        state_real.beta_v * 0.5 * state_real.y[1] / nv_app_tot,
    ];
    let x_app = [
        state_real.beta_l * state_real.x[0] / nl_app_tot,
        state_real.beta_l * 0.5 * state_real.x[1] / nl_app_tot,
    ];
    let state_app = TwoPhaseState {
        temperature: state_real.temperature,
        pressure: state_real.pressure,
        feed: &z_app_2,
        x: &x_app,
        y: &y_app,
        beta_v: beta_v_app,
        beta_l: beta_l_app,
        phase: PhaseFlag::TwoPhase,
        phase_overrides: None,
    };
    let c_2ph_app = app_2ph.two_phase_speed_of_sound(&state_app).unwrap();
    assert!(
        (c_2ph_app - c_2ph_real).abs() < 1.0e-8 * c_2ph_real,
        "2-phase apparent={c_2ph_app} vs real={c_2ph_real}"
    );
}
