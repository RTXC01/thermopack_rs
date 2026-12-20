//! Live exact-source parity and independent thermodynamic verification for:
//! - `solideos` (`solideos.f90` + `h2o_gibbs` / `co2_gibbs` fluid-reference coupling)
//! - `vls` (`vls.f90` single-phase/multiphase properties, VLWS mapping, VLS TP flash)
//! - `solid_saturation` (`solid_saturation.f90` multicomponent, 3-phase VLS, triple
//!   lines, critical end points, envelopes, and EOS-scaled melting/sublimation lines)
//! - `hydrate` (`hydrate.f90` Kihara, Langmuir, Poynting, ice Ih, van der Waals-Platteeuw)
//! - `hydrate_curves` (`hydrate_curves.f90` 1-/2-/3-phase fluid hydrate curves)
//!
//! Copyright thermotools and Contributors. Apache-2.0.

#![allow(clippy::excessive_precision)]

use std::collections::HashMap;

use thermopack_rs::hydrate::{
    HydrateModel, KiharaCellParam, calc_zero_kihara_integrand, kihara_integrand_diff,
    kihara_w_over_kt, lookup_kihara_params,
};
use thermopack_rs::hydrate_curves::{
    SinglePhaseHydrateSpec, ThreePhaseHydrateSpec, TwoPhaseHydrateSpec,
};
use thermopack_rs::solid::{melting_line_scaled_to_eos, sublimation_line_scaled_to_eos};
use thermopack_rs::solid_saturation::{
    SolidSaturationSpecification, ThreePhaseMode, ThreePhaseSpec,
};
use thermopack_rs::solideos::{FluidSolidModel, SolidEos, solid_water_with_fluid_reference};
use thermopack_rs::vls::{
    PhaseComposition, VlsPhase, VlsState, VlwsPhaseInput, inverse_phase_mapping_vlws,
};
use thermopack_rs::{Cpa, CpaCubicKind, CpaOptions, Cubic, CubicKind, Error, FlashPhase, Phase};

const CANONICAL_FIXTURE: &str = include_str!("fixtures/hydrates_solids_vls.csv");
const EXPECTED_HEADER: &str = "case_id;category;tag;values";
const EXPECTED_CASE_COUNT: usize = 47;
const EXPECTED_EMITTED_SCALARS: usize = 459;
const EXPECTED_ASSERTED_SCALARS: usize = 446;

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
            .ok_or_else(|| format!("unexpected case_id {cid:?} not in canonical manifest"))?;
        if cat != exp_cat {
            return Err(format!(
                "{cid}: category mismatch (expected {exp_cat:?}, got {cat:?})"
            ));
        }
        if seen.insert(cid.to_string(), ()).is_some() {
            return Err(format!("duplicate case_id {cid:?}"));
        }
        let mut values = Vec::with_capacity(*exp_count);
        for tok in vals_str.split(',') {
            let v = tok
                .trim()
                .parse::<f64>()
                .map_err(|e| format!("{cid}: failed to parse scalar {tok:?}: {e}"))?;
            if !v.is_finite() {
                return Err(format!("{cid}: non-finite scalar {tok:?}"));
            }
            values.push(v);
        }
        if values.len() != *exp_count {
            return Err(format!(
                "{cid}: expected {exp_count} scalars, got {}",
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
        let missing: Vec<&String> = manifest
            .keys()
            .filter(|k| !seen.contains_key(*k))
            .take(5)
            .collect();
        return Err(format!(
            "fixture row count mismatch: expected {}, got {} (sample missing: {missing:?})",
            manifest.len(),
            rows.len()
        ));
    }
    if emitted_scalars != EXPECTED_EMITTED_SCALARS {
        return Err(format!(
            "emitted scalar count mismatch: expected {EXPECTED_EMITTED_SCALARS}, got {emitted_scalars}"
        ));
    }
    Ok((rows, emitted_scalars))
}

fn assert_close(label: &str, actual: f64, expected: f64, rtol: f64, atol: f64) {
    assert!(
        actual.is_finite() && expected.is_finite(),
        "{label}: non-finite actual={actual} expected={expected}"
    );
    let diff = (actual - expected).abs();
    let tol = atol + rtol * expected.abs();
    assert!(
        diff <= tol,
        "{label}: actual={actual:.16e} expected={expected:.16e} diff={diff:.3e} tol={tol:.3e}"
    );
}

fn parse_phase_flag(flag: i32) -> VlsPhase {
    match flag {
        1 => VlsPhase::Liquid,
        2 => VlsPhase::Vapor,
        3 => VlsPhase::MinimumGibbs,
        4 => VlsPhase::Single,
        5 => VlsPhase::Solid,
        _ => panic!("unknown phase flag {flag}"),
    }
}

fn parse_vec(s: &str) -> Vec<f64> {
    s.split(',')
        .map(|tok| tok.trim().parse::<f64>().unwrap())
        .collect()
}

fn build_cubic(comps: &str, eos: &str) -> Cubic {
    let names: Vec<&str> = comps.split(',').collect();
    let kind = match eos {
        "SRK" => CubicKind::SoaveRedlichKwong,
        "PR" => CubicKind::PengRobinson,
        other => panic!("unsupported cubic kind {other}"),
    };
    Cubic::new(kind, &names).unwrap()
}

fn build_cpa(comps: &str, eos: &str) -> Cpa {
    let names: Vec<&str> = comps.split(',').collect();
    let cubic_kind = match eos {
        "CPA-SRK" => CpaCubicKind::Srk,
        "CPA-PR" => CpaCubicKind::Pr,
        other => panic!("unsupported CPA kind {other}"),
    };
    Cpa::with_cpa_options(
        &names,
        CpaOptions {
            cubic_kind,
            ..Default::default()
        },
    )
    .unwrap()
}

fn run_solid_coupled_case<M: FluidSolidModel>(
    cid: &str,
    fluid: M,
    solid_comp: &str,
    t: f64,
    p: f64,
    z: &[f64],
    exp: &[f64],
) {
    let mut seos = SolidEos::new(fluid);
    let sidx = seos.solid_init(solid_comp).unwrap();
    let (t_tr, p_tr) = seos.triple_point(sidx).unwrap();
    let sf = seos.solid_thermo(t, p, z).unwrap();
    let h = seos.solid_enthalpy_baseline(t, p, z).unwrap();
    let s = seos.solid_entropy(t, p, z).unwrap();
    let v = seos.solid_specific_volume(t, p, z).unwrap();

    // CO2 initDryIce updates ttr/ptr; H2O initIce leaves compdb ttr/ptr unchanged in Fortran.
    if solid_comp == "CO2" {
        assert_close(&format!("{cid}:t_tr"), t_tr, exp[0], 1e-8, 1e-8);
        assert_close(&format!("{cid}:p_tr"), p_tr, exp[1], 1e-6, 1e-2);
    }
    assert_close(
        &format!("{cid}:lnfugs"),
        sf.ln_fugacity,
        exp[2],
        1e-9,
        1e-10,
    );
    assert_close(
        &format!("{cid}:lnfugst"),
        sf.dln_fugacity_dt,
        exp[3],
        1e-9,
        1e-10,
    );
    assert_close(
        &format!("{cid}:lnfugsp"),
        sf.dln_fugacity_dp,
        exp[4],
        1e-9,
        1e-12,
    );
    assert_close(&format!("{cid}:h"), h.value, exp[5], 1e-8, 1e-5);
    assert_close(&format!("{cid}:dhdt"), h.dt, exp[6], 1e-9, 1e-10);
    assert_close(&format!("{cid}:dhdp"), h.dp, exp[7], 1e-9, 1e-12);
    assert_close(&format!("{cid}:s"), s.value, exp[8], 1e-8, 1e-7);
    assert_close(&format!("{cid}:dsdt"), s.dt, exp[9], 1e-9, 1e-10);
    assert_close(&format!("{cid}:dsdp"), s.dp, exp[10], 1e-9, 1e-12);
    assert_close(&format!("{cid}:v"), v.value, exp[11], 1e-10, 1e-13);
    assert_close(&format!("{cid}:dvdt"), v.dt, exp[12], 1e-10, 1e-14);
    assert_close(&format!("{cid}:dvdp"), v.dp, exp[13], 1e-10, 1e-18);
}

#[test]
fn exact_source_hydrates_solids_vls() {
    let text = match std::env::var("HYDRATES_SOLIDS_VLS_FIXTURE") {
        Ok(path) => std::fs::read_to_string(path).unwrap(),
        Err(_) => include_str!("fixtures/hydrates_solids_vls.csv").to_string(),
    };
    let (rows, emitted_scalars) = parse_and_validate_fixture(&text).unwrap();
    assert_eq!(rows.len(), EXPECTED_CASE_COUNT);
    assert_eq!(emitted_scalars, EXPECTED_EMITTED_SCALARS);
    let mut asserted_scalars = 0usize;

    for row in &rows {
        let cid = row.case_id.as_str();
        let cat = row.category.as_str();
        let exp = &row.values;
        let parts: Vec<&str> = cid.split('|').collect();

        match cat {
            "SOLID_COUPLED" => {
                let (comps, eos, solid_comp) = (parts[1], parts[2], parts[5]);
                let t: f64 = parts[6].parse().unwrap();
                let p: f64 = parts[7].parse().unwrap();
                let z = parse_vec(parts[8]);
                if eos.starts_with("CPA-") {
                    run_solid_coupled_case(cid, build_cpa(comps, eos), solid_comp, t, p, &z, exp);
                } else {
                    run_solid_coupled_case(cid, build_cubic(comps, eos), solid_comp, t, p, &z, exp);
                }
                asserted_scalars += if solid_comp == "CO2" { 14 } else { 12 };
            }
            "SOLID_FORMING" => {
                let (comps, eos, solid_comp) = (parts[1], parts[2], parts[5]);
                let pflag: i32 = parts[6].parse().unwrap();
                let t: f64 = parts[7].parse().unwrap();
                let p: f64 = parts[8].parse().unwrap();
                let z = parse_vec(parts[9]);
                let seos = SolidEos::with_solid(build_cubic(comps, eos), solid_comp).unwrap();
                let (is_form, beta_sol) = seos
                    .is_forming_solid(
                        t,
                        p,
                        &z,
                        &[1.0],
                        std::slice::from_ref(&z),
                        &[parse_phase_flag(pflag)],
                    )
                    .unwrap();
                assert_eq!(is_form, exp[0] > 0.5, "{cid}: isFormingSolid mismatch");
                assert_close(&format!("{cid}:beta_sol"), beta_sol, exp[1], 1e-8, 1e-9);
            }
            "VLS_SINGLE" => {
                let (comps, eos, solid_comp) = (parts[1], parts[2], parts[5]);
                let pflag: i32 = parts[6].parse().unwrap();
                let t: f64 = parts[7].parse().unwrap();
                let p: f64 = parts[8].parse().unwrap();
                let z = parse_vec(parts[9]);
                let nc = z.len();
                let phase = parse_phase_flag(pflag);
                let seos = SolidEos::with_solid(build_cubic(comps, eos), solid_comp).unwrap();
                let th = seos.vls_thermo(t, p, &z, phase, true).unwrap();
                let vol = seos.vls_specific_volume(t, p, &z, phase, true).unwrap();
                let h = seos.vls_enthalpy_baseline(t, p, &z, phase, true).unwrap();
                let s = seos.vls_entropy(t, p, &z, phase, true).unwrap();

                let mut off = 0;
                for i in 0..nc {
                    assert_close(
                        &format!("{cid}:lnfug[{i}]"),
                        th.ln_fug[i],
                        exp[off + i],
                        1e-8,
                        1e-9,
                    );
                }
                off += nc;
                for i in 0..nc {
                    assert_close(
                        &format!("{cid}:lnfugt[{i}]"),
                        th.dln_fug_dt.as_ref().unwrap()[i],
                        exp[off + i],
                        1e-8,
                        1e-9,
                    );
                }
                off += nc;
                for i in 0..nc {
                    assert_close(
                        &format!("{cid}:lnfugp[{i}]"),
                        th.dln_fug_dp.as_ref().unwrap()[i],
                        exp[off + i],
                        1e-8,
                        1e-11,
                    );
                }
                off += nc;
                assert_close(&format!("{cid}:v"), vol.value, exp[off], 1e-9, 1e-12);
                assert_close(
                    &format!("{cid}:dvdt"),
                    vol.dt.unwrap(),
                    exp[off + 1],
                    1e-8,
                    1e-12,
                );
                assert_close(
                    &format!("{cid}:dvdp"),
                    vol.dp.unwrap(),
                    exp[off + 2],
                    1e-8,
                    1e-16,
                );
                assert_close(&format!("{cid}:h"), h.value, exp[off + 3], 1e-8, 1e-5);
                assert_close(
                    &format!("{cid}:dhdt"),
                    h.dt.unwrap(),
                    exp[off + 4],
                    1e-8,
                    1e-8,
                );
                assert_close(
                    &format!("{cid}:dhdp"),
                    h.dp.unwrap(),
                    exp[off + 5],
                    1e-8,
                    1e-11,
                );
                assert_close(&format!("{cid}:s"), s.value, exp[off + 6], 1e-8, 1e-7);
                assert_close(
                    &format!("{cid}:dsdt"),
                    s.dt.unwrap(),
                    exp[off + 7],
                    1e-8,
                    1e-9,
                );
                assert_close(
                    &format!("{cid}:dsdp"),
                    s.dp.unwrap(),
                    exp[off + 8],
                    1e-8,
                    1e-11,
                );
                off += 9;
                for i in 0..nc {
                    assert_close(
                        &format!("{cid}:dvdx[{i}]"),
                        vol.dn.as_ref().unwrap()[i],
                        exp[off + i],
                        1e-8,
                        1e-11,
                    );
                }
                off += nc;
                for i in 0..nc {
                    assert_close(
                        &format!("{cid}:dhdx[{i}]"),
                        h.dn.as_ref().unwrap()[i],
                        exp[off + i],
                        1e-8,
                        1e-4,
                    );
                }
                off += nc;
                for i in 0..nc {
                    assert_close(
                        &format!("{cid}:dsdx[{i}]"),
                        s.dn.as_ref().unwrap()[i],
                        exp[off + i],
                        1e-8,
                        1e-6,
                    );
                }
            }
            "VLS_VLWS" => {
                let (comps, eos, solid_comp) = (parts[1], parts[2], parts[5]);
                let t: f64 = parts[6].parse().unwrap();
                let p: f64 = parts[7].parse().unwrap();
                let betas = parse_vec(parts[8]);
                let (y, x, w, zs) = if comps == "CO2,N2" {
                    ([0.8, 0.2], [0.97, 0.03], [0.0, 0.0], [1.0, 0.0])
                } else {
                    ([0.99, 0.01], [0.0, 0.0], [0.02, 0.98], [0.0, 1.0])
                };
                let z = [
                    betas[0] * y[0] + betas[1] * x[0] + betas[2] * w[0] + betas[3] * zs[0],
                    betas[0] * y[1] + betas[1] * x[1] + betas[2] * w[1] + betas[3] * zs[1],
                ];
                let gas = (betas[0] > 0.0).then_some(VlwsPhaseInput {
                    fraction: betas[0],
                    composition: &y,
                });
                let liq = (betas[1] > 0.0).then_some(VlwsPhaseInput {
                    fraction: betas[1],
                    composition: &x,
                });
                let wat = (betas[2] > 0.0).then_some(VlwsPhaseInput {
                    fraction: betas[2],
                    composition: &w,
                });
                let sol = (betas[3] > 0.0).then_some(VlwsPhaseInput {
                    fraction: betas[3],
                    composition: &zs,
                });
                let seos = SolidEos::with_solid(build_cubic(comps, eos), solid_comp).unwrap();
                let v = seos
                    .specific_volume_vlws(t, p, &z, gas, liq, wat, sol)
                    .unwrap();
                let h = seos
                    .specific_enthalpy_vlws(t, p, &z, gas, liq, wat, sol)
                    .unwrap();
                let s = seos
                    .specific_entropy_vlws(t, p, &z, gas, liq, wat, sol)
                    .unwrap();
                assert_close(&format!("{cid}:v"), v, exp[0], 1e-9, 1e-12);
                assert_close(&format!("{cid}:h"), h, exp[1], 1e-8, 1e-5);
                assert_close(&format!("{cid}:s"), s, exp[2], 1e-8, 1e-7);
            }
            "SOLID_SINGLE_EQ" => {
                let (comps, eos, solid_comp) = (parts[1], parts[2], parts[3]);
                let pflag: i32 = parts[4].parse().unwrap();
                let t_guess: f64 = parts[5].parse().unwrap();
                let p_spec: f64 = parts[6].parse().unwrap();
                let phase = if pflag == 2 {
                    Phase::Vapor
                } else {
                    Phase::Liquid
                };
                let seos = SolidEos::with_solid(build_cubic(comps, eos), solid_comp).unwrap();
                let res = seos
                    .solid_fluid_eq_single_comp(
                        &[1.0],
                        t_guess,
                        p_spec,
                        SolidSaturationSpecification::FixedPressure(p_spec),
                        phase,
                    )
                    .unwrap();
                assert_close(&format!("{cid}:T"), res.temperature, exp[0], 1e-8, 1e-8);
                assert_close(&format!("{cid}:P"), res.pressure, exp[1], 1e-12, 1e-6);
                assert_close(&format!("{cid}:dTdP"), res.dt_dp, exp[2], 1e-7, 1e-12);
            }
            "SOLID_POINT_ENV" => {
                let (comps, eos, solid_comp) = (parts[1], parts[2], parts[3]);
                let pflag: i32 = parts[4].parse().unwrap();
                let t: f64 = parts[5].parse().unwrap();
                let p: f64 = parts[6].parse().unwrap();
                let beta_sol: f64 = parts[7].parse().unwrap();
                let s_flag: i32 = parts[8].parse().unwrap();
                let dln_s: f64 = parts[9].parse().unwrap();
                let z = parse_vec(parts[10]);
                let phase = if pflag == 2 {
                    Phase::Vapor
                } else {
                    Phase::Liquid
                };
                let seos = SolidEos::with_solid(build_cubic(comps, eos), solid_comp).unwrap();
                let sidx = seos.solid_components()[0];
                let spec = if s_flag == 1 {
                    SolidSaturationSpecification::FixedTemperature(t)
                } else {
                    SolidSaturationSpecification::FixedPressure(p)
                };
                let sol = seos
                    .solid_point_on_envelope(&z, t, p, phase, beta_sol, sidx, spec)
                    .unwrap();
                let ext = seos
                    .newton_extrapolate_solid(
                        &z,
                        sol.temperature,
                        sol.pressure,
                        beta_sol,
                        phase,
                        sidx,
                        s_flag == 2,
                        dln_s,
                    )
                    .unwrap();
                assert_close(&format!("{cid}:T"), sol.temperature, exp[0], 1e-7, 1e-7);
                assert_close(&format!("{cid}:P"), sol.pressure, exp[1], 1e-6, 1e-2);
                assert_close(&format!("{cid}:dx0"), ext.dx_ds[0], exp[2], 1e-6, 1e-8);
                assert_close(&format!("{cid}:dx1"), ext.dx_ds[1], exp[3], 1e-6, 1e-8);
                assert_close(&format!("{cid}:T_ext"), ext.temperature, exp[4], 1e-6, 1e-6);
                assert_close(&format!("{cid}:P_ext"), ext.pressure, exp[5], 1e-6, 1e-2);
            }
            "SOLID_THREE_PH" => {
                let (comps, eos, solid_comp) = (parts[1], parts[2], parts[3]);
                let p_spec: f64 = parts[4].parse().unwrap();
                let z = parse_vec(parts[5]);
                let nc = z.len();
                let seos = SolidEos::with_solid(build_cubic(comps, eos), solid_comp).unwrap();
                let sidx = seos.solid_components()[0];
                let edge_lo = seos.triple_area_edge(&z, sidx, true).unwrap();
                let edge_hi = seos.triple_area_edge(&z, sidx, false).unwrap();
                let pt = seos.three_phase_line_temperature(p_spec, &z, sidx).unwrap();
                let diff = seos
                    .triple_line_diff(&z, &pt.k, pt.temperature, p_spec, pt.beta, sidx)
                    .unwrap();
                assert_close(
                    &format!("{cid}:T_lo"),
                    edge_lo.temperature,
                    exp[0],
                    1e-7,
                    1e-6,
                );
                assert_close(&format!("{cid}:P_lo"), edge_lo.pressure, exp[1], 1e-6, 1.0);
                assert_close(
                    &format!("{cid}:T_hi"),
                    edge_hi.temperature,
                    exp[2],
                    1e-7,
                    1e-6,
                );
                assert_close(&format!("{cid}:P_hi"), edge_hi.pressure, exp[3], 1e-6, 1.0);
                assert_close(&format!("{cid}:T_line"), pt.temperature, exp[4], 1e-7, 1e-6);
                assert_close(&format!("{cid}:beta"), pt.beta, exp[5], 1e-6, 1e-7);
                assert_close(
                    &format!("{cid}:db_dlnp"),
                    diff.dbeta_dlnp,
                    exp[6],
                    1e-5,
                    1e-7,
                );
                assert_close(
                    &format!("{cid}:dlnt_dlnp"),
                    diff.dlnt_dlnp,
                    exp[7],
                    1e-5,
                    1e-7,
                );
                assert_close(&format!("{cid}:db_dbs"), diff.db_dbs, exp[8], 1e-5, 1e-7);
                for i in 0..nc {
                    assert_close(&format!("{cid}:X[{i}]"), pt.x[i], exp[9 + i], 1e-6, 1e-7);
                    assert_close(
                        &format!("{cid}:Y[{i}]"),
                        pt.y[i],
                        exp[9 + nc + i],
                        1e-6,
                        1e-7,
                    );
                }
            }
            "SOLID_CORR_SCALED" => {
                let (kind, comps, eos) = (parts[1], parts[2], parts[3]);
                let comp_idx = parts[4].parse::<usize>().unwrap() - 1;
                let t_lim: f64 = parts[5].parse().unwrap();
                let n_pts: usize = parts[6].parse().unwrap();
                let model = build_cubic(comps, eos);
                let line = if kind == "melting" {
                    melting_line_scaled_to_eos(&model, comp_idx, t_lim, n_pts).unwrap()
                } else {
                    sublimation_line_scaled_to_eos(&model, comp_idx, t_lim, n_pts).unwrap()
                };
                for i in 0..n_pts {
                    assert_close(
                        &format!("{cid}:T[{i}]"),
                        line.temperature[i],
                        exp[2 * i],
                        1e-12,
                        1e-12,
                    );
                    assert_close(
                        &format!("{cid}:P[{i}]"),
                        line.pressure[i],
                        exp[2 * i + 1],
                        1e-8,
                        1e-4,
                    );
                }
            }
            "HYDRATE_KERNEL" => {
                let (comps, eos, param_ref) = (parts[1], parts[2], parts[3]);
                let t: f64 = parts[4].parse().unwrap();
                let r_eval: f64 = parts[5].parse().unwrap();
                let hyd = HydrateModel::new(build_cubic(comps, eos), param_ref, true).unwrap();
                let kp = match cid {
                    c if c.contains("|DEFAULT|273.16|") => KiharaCellParam {
                        z_cav: 20.0,
                        r_cav: 3.95,
                        alpha: 0.7530,
                        sigma: 2.9040,
                        eps_over_k: 171.97,
                        temperature: 273.16,
                    },
                    c if c.contains("|SLOAN|") => KiharaCellParam {
                        z_cav: 24.0,
                        r_cav: 4.33,
                        alpha: 0.6805,
                        sigma: 2.97638,
                        eps_over_k: 175.405,
                        temperature: 265.0,
                    },
                    c if c.contains("|JAGER|") => KiharaCellParam {
                        z_cav: 20.0,
                        r_cav: 3.95,
                        alpha: 0.6805,
                        sigma: 2.9463252,
                        eps_over_k: 175.405,
                        temperature: 280.0,
                    },
                    c if c.contains("|AVALONITIS|") => KiharaCellParam {
                        z_cav: 24.0,
                        r_cav: 4.33,
                        alpha: 0.295,
                        sigma: 3.067,
                        eps_over_k: 199.5,
                        temperature: 275.0,
                    },
                    _ => KiharaCellParam {
                        z_cav: 20.0,
                        r_cav: 3.95,
                        alpha: 0.2950,
                        sigma: 3.2512,
                        eps_over_k: 153.69,
                        temperature: 270.0,
                    },
                };
                let (w_kt, w_kt_r) = kihara_w_over_kt(r_eval, &kp);
                let (kfun, kfun_t, kfun_r) = kihara_integrand_diff(r_eval, &kp);
                let (r0, r0_t) = calc_zero_kihara_integrand(&kp).unwrap();
                let (c_lang, ct_lang) = hyd.langmuir_constants_kihara(t).unwrap();
                assert_close(
                    &format!("{cid}:Ptriple"),
                    hyd.p_triple(),
                    exp[0],
                    1e-8,
                    1e-4,
                );
                assert_close(&format!("{cid}:w_kt"), w_kt, exp[1], 1e-12, 1e-12);
                assert_close(&format!("{cid}:w_kt_r"), w_kt_r, exp[2], 1e-12, 1e-12);
                assert_close(&format!("{cid}:kfun"), kfun, exp[3], 1e-12, 1e-15);
                assert_close(&format!("{cid}:kfun_t"), kfun_t, exp[4], 1e-12, 1e-15);
                assert_close(&format!("{cid}:kfun_r"), kfun_r, exp[5], 1e-12, 1e-15);
                assert_close(&format!("{cid}:r0"), r0, exp[6], 1e-10, 1e-11);
                assert_close(&format!("{cid}:r0_t"), r0_t, exp[7], 1e-9, 1e-11);
                for (i, (ci, cti)) in c_lang.iter().zip(&ct_lang).enumerate() {
                    let base = 8 + 4 * i;
                    assert_close(&format!("{cid}:C[{i},0]"), ci[0], exp[base], 1e-10, 1e-18);
                    assert_close(
                        &format!("{cid}:C[{i},1]"),
                        ci[1],
                        exp[base + 1],
                        1e-10,
                        1e-18,
                    );
                    assert_close(
                        &format!("{cid}:CT[{i},0]"),
                        cti[0],
                        exp[base + 2],
                        1e-10,
                        1e-18,
                    );
                    assert_close(
                        &format!("{cid}:CT[{i},1]"),
                        cti[1],
                        exp[base + 3],
                        1e-10,
                        1e-18,
                    );
                }
            }
            "HYDRATE_POYNTING" => {
                let (comps, eos) = (parts[1], parts[2]);
                let t: f64 = parts[3].parse().unwrap();
                let p: f64 = parts[4].parse().unwrap();
                let hyd = HydrateModel::new(build_cubic(comps, eos), "DEFAULT", false).unwrap();
                let res = hyd.poynting_water_ice(t, p).unwrap();
                assert_close(&format!("{cid}:fug_w"), res.fugacity, exp[0], 1e-9, 1e-10);
                assert_close(
                    &format!("{cid}:base_dt"),
                    res.baseline_df_dt,
                    exp[1],
                    1e-9,
                    1e-10,
                );
                assert_close(&format!("{cid}:df_dp"), res.df_dp, exp[2], 1e-9, 1e-12);
            }
            "HYDRATE_TVN" => {
                let (comps, eos, param_ref) = (parts[1], parts[2], parts[3]);
                let pflag: i32 = parts[4].parse().unwrap();
                let t: f64 = parts[5].parse().unwrap();
                let v: f64 = parts[6].parse().unwrap();
                let p: f64 = parts[7].parse().unwrap();
                let use_ice = parts[8] == "ice";
                let z = parse_vec(parts[9]);
                let phase = if pflag == 2 {
                    Phase::Vapor
                } else {
                    Phase::Liquid
                };
                if eos.starts_with("CPA-") {
                    let mut hyd =
                        HydrateModel::new(build_cpa(comps, eos), param_ref, use_ice).unwrap();
                    hyd.set_baseline_poynting_dt(!use_ice);
                    let tvn = hyd.fugacity_water_in_hydrate_tvn(t, v, &z).unwrap();
                    let tpx_base = hyd
                        .baseline_fugacity_water_in_hydrate_tpx(t, p, &z, phase)
                        .unwrap();
                    let t_melt = hyd.pure_water_melting_temperature(p).unwrap();
                    assert_close(&format!("{cid}:fug_wh"), tvn.fugacity, exp[0], 1e-8, 1e-8);
                    assert_close(&format!("{cid}:df_dt"), tvn.df_dt, exp[1], 1e-8, 1e-8);
                    assert_close(&format!("{cid}:df_dv"), tvn.df_dv, exp[2], 1e-8, 1e-4);
                    assert_close(&format!("{cid}:tpx_base"), tpx_base, exp[3], 1e-8, 1e-8);
                    assert_close(&format!("{cid}:t_melt"), t_melt, exp[4], 1e-7, 1e-6);
                    for (i, &dfn) in tvn.df_dn.iter().enumerate() {
                        assert_close(&format!("{cid}:df_dn[{i}]"), dfn, exp[5 + i], 1e-8, 1e-7);
                    }
                } else {
                    let mut hyd =
                        HydrateModel::new(build_cubic(comps, eos), param_ref, use_ice).unwrap();
                    hyd.set_baseline_poynting_dt(!use_ice);
                    let tvn = hyd.fugacity_water_in_hydrate_tvn(t, v, &z).unwrap();
                    let tpx_base = hyd
                        .baseline_fugacity_water_in_hydrate_tpx(t, p, &z, phase)
                        .unwrap();
                    let t_melt = hyd.pure_water_melting_temperature(p).unwrap();
                    assert_close(&format!("{cid}:fug_wh"), tvn.fugacity, exp[0], 1e-8, 1e-8);
                    assert_close(&format!("{cid}:df_dt"), tvn.df_dt, exp[1], 1e-8, 1e-8);
                    assert_close(&format!("{cid}:df_dv"), tvn.df_dv, exp[2], 1e-8, 1e-4);
                    assert_close(&format!("{cid}:tpx_base"), tpx_base, exp[3], 1e-8, 1e-8);
                    assert_close(&format!("{cid}:t_melt"), t_melt, exp[4], 1e-7, 1e-6);
                    for (i, &dfn) in tvn.df_dn.iter().enumerate() {
                        assert_close(&format!("{cid}:df_dn[{i}]"), dfn, exp[5 + i], 1e-8, 1e-7);
                    }
                }
            }
            "HYDRATE_CURVE_1PH" => {
                let (comps, eos, param_ref) = (parts[1], parts[2], parts[3]);
                let s_flag: i32 = parts[6].parse().unwrap();
                let z = parse_vec(parts[7]);
                let t_in = 263.94514142386441_f64;
                let v_in = 6.1210979165482525e-4_f64;
                let hyd = HydrateModel::new(build_cubic(comps, eos), param_ref, true).unwrap();
                let spec = match s_flag {
                    1 => SinglePhaseHydrateSpec::LogT(t_in.ln()),
                    2 => SinglePhaseHydrateSpec::LogV(v_in.ln()),
                    _ => {
                        let p_in = hyd
                            .fluid()
                            .tvn_thermo(t_in, v_in, &z, false)
                            .unwrap()
                            .pressure;
                        SinglePhaseHydrateSpec::LogP(p_in.ln())
                    }
                };
                let pt = hyd
                    .newton_single_phase_fluid_hydrate_curve(&z, [t_in.ln(), v_in.ln()], spec)
                    .unwrap();
                assert_close(&format!("{cid}:T"), pt.temperature, exp[0], 1e-8, 1e-7);
                assert_close(&format!("{cid}:v"), pt.volume, exp[1], 1e-8, 1e-11);
                assert_close(&format!("{cid}:P"), pt.pressure, exp[2], 1e-8, 1e-2);
            }
            "HYDRATE_CURVE_2PH" => {
                let (comps, eos, param_ref) = (parts[1], parts[2], parts[3]);
                let z = parse_vec(parts[5]);
                let x_init = [
                    1.9652658382049047e-3,
                    -3.0268140104256873,
                    5.5757412839164209,
                    -7.3985988934060671,
                    -9.8895239674956770,
                    0.99,
                ];
                let hyd = HydrateModel::new(build_cubic(comps, eos), param_ref, true).unwrap();
                let pt = hyd
                    .newton_two_phase_fluid_hydrate_curve(
                        &z,
                        &x_init,
                        TwoPhaseHydrateSpec::Beta(0.99),
                    )
                    .unwrap();
                assert_close(&format!("{cid}:T"), pt.temperature, exp[0], 1e-7, 1e-6);
                assert_close(&format!("{cid}:P"), pt.pressure, exp[1], 1e-7, 1.0);
                for (i, &xi) in pt.xvar.iter().enumerate() {
                    assert_close(&format!("{cid}:xvar[{i}]"), xi, exp[2 + i], 1e-7, 1e-7);
                }
            }
            "HYDRATE_MAP" => {
                let (comps, eos, param_ref) = (parts[1], parts[2], parts[3]);
                let p_lo: f64 = parts[4].parse().unwrap();
                let p_hi: f64 = parts[5].parse().unwrap();
                let t_lo: f64 = parts[6].parse().unwrap();
                let z = parse_vec(parts[7]);
                let hyd = HydrateModel::new(build_cubic(comps, eos), param_ref, true).unwrap();
                let curve = hyd
                    .map_hydrate_appearance_curve(&z, p_lo, p_hi, t_lo)
                    .unwrap();
                assert!(curve.points.len() >= 10, "{cid}: too few curve points");
                // Check start and end temperatures/pressures match live Fortran curve endpoints.
                let first = curve.points.first().unwrap();
                let last = curve.points.last().unwrap();
                // Allow matching either ordering (low-P to high-P or high-P to low-P).
                let (lo_pt, hi_pt) = if first.pressure <= last.pressure {
                    (first, last)
                } else {
                    (last, first)
                };
                let (exp_lo_t, exp_lo_p, exp_hi_t, exp_hi_p) = if exp[2] <= exp[6] {
                    (exp[1], exp[2], exp[5], exp[6])
                } else {
                    (exp[5], exp[6], exp[1], exp[2])
                };
                assert_close(
                    &format!("{cid}:T_lo"),
                    lo_pt.temperature,
                    exp_lo_t,
                    5e-4,
                    5e-2,
                );
                assert_close(&format!("{cid}:P_lo"), lo_pt.pressure, exp_lo_p, 1e-3, 5.0);
                assert_close(
                    &format!("{cid}:T_hi"),
                    hi_pt.temperature,
                    exp_hi_t,
                    5e-4,
                    5e-2,
                );
                assert_close(&format!("{cid}:P_hi"), hi_pt.pressure, exp_hi_p, 1e-3, 1e3);
                // HYDRATE_MAP asserts the 4 endpoint coordinates (T_lo, P_lo, T_hi, P_hi);
                // adaptive point count (exp[0]) and midpoint (exp[3..5]) are emitted but not asserted.
                asserted_scalars += 4;
            }
            other => panic!("unexpected category {other}"),
        }
        if cat != "SOLID_COUPLED" && cat != "HYDRATE_MAP" {
            asserted_scalars += exp.len();
        }
    }
    assert_eq!(asserted_scalars, EXPECTED_ASSERTED_SCALARS);
}

#[test]
fn fixture_manifest_rejects_missing_and_malformed_rows() {
    // 1. Truncated 35-row fixture (missing hydrate curve and map rows) must fail closed.
    let truncated: String = CANONICAL_FIXTURE
        .lines()
        .take(36)
        .collect::<Vec<_>>()
        .join("\n");
    assert!(
        parse_and_validate_fixture(&truncated).is_err(),
        "truncated 35-row fixture must be rejected"
    );

    // 2. Wrong header must fail closed.
    let bad_header = CANONICAL_FIXTURE.replacen(EXPECTED_HEADER, "id;cat;tag;vals", 1);
    assert!(parse_and_validate_fixture(&bad_header).is_err());

    // 3. Truncated scalar list on a single row must fail closed.
    let mut lines: Vec<String> = CANONICAL_FIXTURE.lines().map(String::from).collect();
    let orig = lines[1].clone();
    let trimmed = orig.rsplit_once(',').unwrap().0.to_string();
    lines[1] = trimmed;
    assert!(parse_and_validate_fixture(&lines.join("\n")).is_err());

    // 4. Non-finite scalar (`NaN`) must fail closed.
    let mut nan_lines: Vec<String> = CANONICAL_FIXTURE.lines().map(String::from).collect();
    let (prefix, _) = nan_lines[1].rsplit_once(',').unwrap();
    nan_lines[1] = format!("{prefix},NaN");
    assert!(parse_and_validate_fixture(&nan_lines.join("\n")).is_err());

    // 5. Category / tag mismatch must fail closed.
    let mut tag_lines: Vec<String> = CANONICAL_FIXTURE.lines().map(String::from).collect();
    tag_lines[1] = tag_lines[1].replacen(
        ";SOLID_COUPLED;SOLID_COUPLED;",
        ";SOLID_COUPLED;VLS_SINGLE;",
        1,
    );
    assert!(parse_and_validate_fixture(&tag_lines.join("\n")).is_err());
}

#[test]
fn solid_water_reference_coupling_closes_melting_point_on_cubic_and_cpa() {
    for (name, res) in [
        (
            "SRK",
            solid_water_with_fluid_reference(
                &Cubic::new(CubicKind::SoaveRedlichKwong, &["H2O"]).unwrap(),
            ),
        ),
        (
            "PR",
            solid_water_with_fluid_reference(
                &Cubic::new(CubicKind::PengRobinson, &["H2O"]).unwrap(),
            ),
        ),
        (
            "CPA-SRK",
            solid_water_with_fluid_reference(&Cpa::new(&["H2O"]).unwrap()),
        ),
    ] {
        let ice = res.unwrap();
        let st = ice.state(273.152519, 101325.0).unwrap();
        assert!(st.volume > 0.0 && st.heat_capacity_p > 0.0, "{name}");
    }

    // Verify coupled ice fugacity equals liquid water fugacity at (T0_H2O, P0_H2O).
    let mut seos = SolidEos::new(Cpa::new(&["H2O"]).unwrap());
    let idx = seos.solid_init("H2O").unwrap();
    assert_eq!(idx, 0);
    let sf = seos.solid_gibbs_fugacity(273.152519, 101325.0, 0).unwrap();
    let fl = seos
        .fluid()
        .tp_fugacity(273.152519, 101325.0, &[1.0], Phase::Liquid, false)
        .unwrap();
    assert_close(
        "CPA H2O melting reference fugacity",
        sf.ln_fugacity,
        fl.ln_phi[0],
        1e-10,
        1e-10,
    );

    // Physical solid_enthalpy dt matches centered FD of enthalpy (not MW-scaled baseline).
    let h0 = seos.solid_enthalpy(250.0, 1.0e5, &[1.0]).unwrap();
    let dt = 1.0e-4;
    let hp = seos
        .solid_enthalpy(250.0 + dt, 1.0e5, &[1.0])
        .unwrap()
        .value;
    let hm = seos
        .solid_enthalpy(250.0 - dt, 1.0e5, &[1.0])
        .unwrap()
        .value;
    assert_close(
        "H2O physical solid Cp vs FD",
        h0.dt,
        (hp - hm) / (2.0 * dt),
        1e-7,
        1e-7,
    );
}

#[test]
fn solid_saturation_jacobians_and_fixes_verified_by_fd() {
    let seos = SolidEos::with_solid(
        Cubic::new(CubicKind::PengRobinson, &["CO2", "N2"]).unwrap(),
        "CO2",
    )
    .unwrap();
    let z = [0.95, 0.05];
    let zs = [1.0, 0.0];
    let t = 212.0;
    let p = 1.2e6;
    let bs = 0.15;

    // 1. satSolid df_dt, df_dp, and exact df_dbeta_sol (fixing Fortran missing /(1-betaSol))
    let r0 = seos.sat_solid(&z, &zs, t, p, bs, Phase::Vapor).unwrap();
    let h_t = 1.0e-5;
    let fd_t = (seos
        .sat_solid(&z, &zs, t + h_t, p, bs, Phase::Vapor)
        .unwrap()
        .f
        - seos
            .sat_solid(&z, &zs, t - h_t, p, bs, Phase::Vapor)
            .unwrap()
            .f)
        / (2.0 * h_t);
    let h_p = 1.0;
    let fd_p = (seos
        .sat_solid(&z, &zs, t, p + h_p, bs, Phase::Vapor)
        .unwrap()
        .f
        - seos
            .sat_solid(&z, &zs, t, p - h_p, bs, Phase::Vapor)
            .unwrap()
            .f)
        / (2.0 * h_p);
    let h_b = 1.0e-6;
    let fd_b = (seos
        .sat_solid(&z, &zs, t, p, bs + h_b, Phase::Vapor)
        .unwrap()
        .f
        - seos
            .sat_solid(&z, &zs, t, p, bs - h_b, Phase::Vapor)
            .unwrap()
            .f)
        / (2.0 * h_b);
    assert_close("satSolid df_dt", r0.df_dt, fd_t, 1e-6, 1e-8);
    assert_close("satSolid df_dp", r0.df_dp, fd_p, 1e-6, 1e-10);
    assert_close("satSolid exact df_dbs", r0.df_dbeta_sol, fd_b, 1e-6, 1e-8);

    // 2. Three-phase Jacobian matches centered FD for Triple, VarFluid, and VarSolid,
    // including inactive zero-feed components.
    let edge = seos.triple_area_edge(&z, 0, true).unwrap();
    for (mode, beta_var, fixed) in [
        (ThreePhaseMode::Triple, 0.0, 1.0),
        (ThreePhaseMode::VarFluid, 0.3, 0.05),
        (ThreePhaseMode::VarFluid, 0.7, 0.05),
        (ThreePhaseMode::VarSolid, 0.05, 0.6),
    ] {
        let xvar = vec![
            edge.k[0].ln(),
            edge.k[1].ln(),
            edge.temperature.ln(),
            edge.pressure.ln(),
            beta_var,
        ];
        let spec = ThreePhaseSpec::LogP(edge.pressure.ln());
        let jac = seos
            .sat_diff_newton_three_ph(&z, &xvar, fixed, spec, mode, 0)
            .unwrap();
        let dim = xvar.len();
        for col in 0..dim {
            let eps = 1.0e-6;
            let mut xp = xvar.clone();
            let mut xm = xvar.clone();
            xp[col] += eps;
            xm[col] -= eps;
            let gp = seos
                .sat_fun_newton_three_ph(&z, &xp, fixed, spec, mode, 0)
                .unwrap();
            let gm = seos
                .sat_fun_newton_three_ph(&z, &xm, fixed, spec, mode, 0)
                .unwrap();
            for row in 0..dim {
                let fd = (gp[row] - gm[row]) / (2.0 * eps);
                assert_close(
                    &format!("3ph jac ({mode:?}) [{row},{col}]"),
                    jac[row * dim + col],
                    fd,
                    1e-5,
                    1e-6,
                );
            }
        }
    }

    // Zero-feed component consistency in Triple, VarFluid, and VarSolid modes
    let seos_zero = SolidEos::with_solid(
        Cubic::new(CubicKind::PengRobinson, &["CO2", "N2", "C1"]).unwrap(),
        "CO2",
    )
    .unwrap();
    let z_zero = [0.95, 0.05, 0.0];
    for (mode, beta_var, fixed) in [
        (ThreePhaseMode::Triple, 0.0, 1.0),
        (ThreePhaseMode::VarFluid, 0.3, 0.05),
        (ThreePhaseMode::VarSolid, 0.05, 0.6),
    ] {
        let xvar = vec![
            edge.k[0].ln(),
            edge.k[1].ln(),
            0.25, // nonzero inactive ln K to verify pinned residual g[2] = xvar[2]
            edge.temperature.ln(),
            edge.pressure.ln(),
            beta_var,
        ];
        let spec = ThreePhaseSpec::LogP(edge.pressure.ln());
        let jac = seos_zero
            .sat_diff_newton_three_ph(&z_zero, &xvar, fixed, spec, mode, 0)
            .unwrap();
        let dim = xvar.len();
        for col in 0..dim {
            let eps = 1.0e-6;
            let mut xp = xvar.clone();
            let mut xm = xvar.clone();
            xp[col] += eps;
            xm[col] -= eps;
            let gp = seos_zero
                .sat_fun_newton_three_ph(&z_zero, &xp, fixed, spec, mode, 0)
                .unwrap();
            let gm = seos_zero
                .sat_fun_newton_three_ph(&z_zero, &xm, fixed, spec, mode, 0)
                .unwrap();
            for row in 0..dim {
                let fd = (gp[row] - gm[row]) / (2.0 * eps);
                assert_close(
                    &format!("3ph jac zero-feed ({mode:?}) [{row},{col}]"),
                    jac[row * dim + col],
                    fd,
                    1e-5,
                    1e-6,
                );
            }
        }
    }

    // 3. Single-component solidFluidEqSingleComp works for BOTH FixedPressure and FixedTemperature
    let seos_pure = SolidEos::with_solid(
        Cubic::new(CubicKind::PengRobinson, &["CO2"]).unwrap(),
        "CO2",
    )
    .unwrap();
    let eq_p = seos_pure
        .solid_fluid_eq_single_comp(
            &[1.0],
            220.0,
            1.0e7,
            SolidSaturationSpecification::FixedPressure(1.0e7),
            Phase::Liquid,
        )
        .unwrap();
    let eq_t = seos_pure
        .solid_fluid_eq_single_comp(
            &[1.0],
            eq_p.temperature,
            9.0e6,
            SolidSaturationSpecification::FixedTemperature(eq_p.temperature),
            Phase::Liquid,
        )
        .unwrap();
    assert_close(
        "single comp T<->P round trip",
        eq_t.pressure,
        eq_p.pressure,
        1e-8,
        1.0,
    );
}

#[test]
fn vls_tp_flash_and_envelope_close_equilibrium_and_balances() {
    // 1. Binary CO2 + N2: pure solid-vapor below sublimation line, fluid-only above
    let seos = SolidEos::with_solid(
        Cubic::new(CubicKind::PengRobinson, &["CO2", "N2"]).unwrap(),
        "CO2",
    )
    .unwrap();
    let z = [0.95, 0.05];

    // Warm single-phase vapor (no solid)
    let warm = seos.vls_tp_flash(260.0, 1.0e6, &z).unwrap();
    assert!(!warm.has_solid());
    assert_eq!(warm.phases.len(), 1);
    assert_eq!(warm.phases[0].phase, VlsPhase::Vapor);
    assert!(warm.mass_balance_residual < 1e-12);

    // Cold vapor + solid CO2 coexistence (verify phase identities, fugacity, stability, balance)
    let cold = seos.vls_tp_flash(195.0, 5.0e5, &z).unwrap();
    assert!(cold.has_solid());
    assert_eq!(cold.phases.len(), 2);
    assert_eq!(cold.phases[0].phase, VlsPhase::Vapor);
    assert_eq!(cold.phases[1].phase, VlsPhase::Solid);
    assert!(cold.solid_fraction() > 0.1 && cold.solid_fraction() < z[0]);
    assert!(cold.fugacity_residual < 1e-9);
    assert!(cold.mass_balance_residual < 1e-12);
    assert!(
        seos.fluid()
            .stability(195.0, 5.0e5, &cold.phases[0].composition)
            .unwrap()
            .stable,
        "residual vapor in binary V+S must be stable"
    );

    // Ternary CO2/C1/N2 at 208 K, 3 MPa, z = [0.92, 0.056, 0.024]: must NOT return
    // the unstable S+Liquid split; must converge to the globally stable V+S assemblage.
    let seos3 = SolidEos::with_solid(
        Cubic::new(CubicKind::PengRobinson, &["CO2", "C1", "N2"]).unwrap(),
        "CO2",
    )
    .unwrap();
    let z3_vls = [0.92, 0.056, 0.024];
    let flash_208 = seos3.vls_tp_flash(208.0, 3.0e6, &z3_vls).unwrap();
    assert_eq!(flash_208.phases.len(), 2);
    assert_eq!(flash_208.phases[0].phase, VlsPhase::Vapor);
    assert_eq!(flash_208.phases[1].phase, VlsPhase::Solid);
    assert!(flash_208.fugacity_residual < 1e-10);
    assert!(flash_208.mass_balance_residual < 1e-12);
    assert!(
        seos3
            .fluid()
            .stability(208.0, 3.0e6, &flash_208.phases[0].composition)
            .unwrap()
            .stable,
        "208 K residual vapor must be stable"
    );
    assert_ne!(
        seos3
            .fluid()
            .tp_flash(208.0, 3.0e6, &flash_208.phases[0].composition)
            .unwrap()
            .phase,
        FlashPhase::TwoPhase,
        "208 K residual vapor must not split on reflash"
    );

    // Genuine 3-phase V+L+S flash: PR CO2/C1/N2 across 212.9..213.3 K, 3 MPa, z = [0.92, 0.056, 0.024]
    for t_vls in [212.9, 213.0, 213.1, 213.2, 213.3] {
        let flash_vls = seos3.vls_tp_flash(t_vls, 3.0e6, &z3_vls).unwrap();
        assert_eq!(
            flash_vls.phases.len(),
            3,
            "expected genuine 3-phase V+L+S assemblage at T={t_vls}, got {:?}",
            flash_vls.phases
        );
        let p_v = flash_vls
            .phases
            .iter()
            .find(|p| p.phase == VlsPhase::Vapor)
            .expect("vapor phase required");
        let p_l = flash_vls
            .phases
            .iter()
            .find(|p| p.phase == VlsPhase::Liquid)
            .expect("liquid phase required");
        let p_s = flash_vls
            .phases
            .iter()
            .find(|p| p.phase == VlsPhase::Solid)
            .expect("solid phase required");
        assert!(p_v.fraction > 0.0 && p_l.fraction > 0.0 && p_s.fraction > 0.0);
        assert_close(
            "VLS phase fraction sum",
            p_v.fraction + p_l.fraction + p_s.fraction,
            1.0,
            1e-12,
            1e-12,
        );
        assert!(flash_vls.fugacity_residual < 1e-10);
        assert!(flash_vls.mass_balance_residual < 1e-12);
        // Verify fugacity equality across all 3 phases and fluid stability of residual fluid.
        let fv_3 = seos3
            .fluid()
            .tp_fugacity(t_vls, 3.0e6, &p_v.composition, Phase::Vapor, false)
            .unwrap();
        let fl_3 = seos3
            .fluid()
            .tp_fugacity(t_vls, 3.0e6, &p_l.composition, Phase::Liquid, false)
            .unwrap();
        let fs_3 = seos3.solid_gibbs_fugacity(t_vls, 3.0e6, 0).unwrap();
        for i in 0..3 {
            assert_close(
                &format!("3ph VLS T={t_vls} V=L fugacity[{i}]"),
                fv_3.ln_phi[i] + p_v.composition[i].ln(),
                fl_3.ln_phi[i] + p_l.composition[i].ln(),
                1e-9,
                1e-9,
            );
        }
        assert_close(
            &format!("3ph VLS T={t_vls} L=S fugacity"),
            fl_3.ln_phi[0] + p_l.composition[0].ln(),
            fs_3.ln_fugacity,
            1e-9,
            1e-9,
        );
        let fluid_tot = p_v.fraction + p_l.fraction;
        let z_fluid: Vec<f64> = (0..3)
            .map(|i| {
                (p_v.fraction * p_v.composition[i] + p_l.fraction * p_l.composition[i]) / fluid_tot
            })
            .collect();
        let reflash = seos3.fluid().tp_flash(t_vls, 3.0e6, &z_fluid).unwrap();
        assert_eq!(reflash.phase, FlashPhase::TwoPhase);
        assert_close(
            &format!("3ph VLS T={t_vls} residual fluid vapor fraction"),
            reflash.vapor_fraction,
            p_v.fraction / fluid_tot,
            1e-6,
            1e-7,
        );
    }

    // Common-tangent certification & feed-independent ternary coexistence across nearby
    // feeds: PR CO2/C1/H2O, CO2 solid, 208 K, 3 MPa.
    // All four feeds lie inside the same invariant V(C1-rich) + L(H2O-rich) + S(CO2)
    // tie-triangle, including [0.5, 0.25, 0.25] (where the initial fluid-only flash was
    // metastable L2+L1 with TPD = -0.2002 and wrongly ruled out solid formation) and the
    // perturbed feeds [0.75, 0.10, 0.15] and [0.92, 0.056, 0.024].
    {
        let seos_h2o = SolidEos::with_solid(
            Cubic::new(CubicKind::PengRobinson, &["CO2", "C1", "H2O"]).unwrap(),
            "CO2",
        )
        .unwrap();
        let t_c = 208.0;
        let p_c = 3.0e6;
        let ln_fugs_c = seos_h2o
            .solid_gibbs_fugacity(t_c, p_c, 0)
            .unwrap()
            .ln_fugacity;
        let trials = [
            [0.125, 0.874_999, 1.0e-6],
            [
                0.144_308_243_351_195_46,
                0.855_691_439_285_370_5,
                3.173_634_338_567_538_6e-7,
            ],
            [0.999_998, 1.0e-6, 1.0e-6],
            [1.0e-6, 0.999_998, 1.0e-6],
            [1.0e-6, 1.0e-6, 0.999_998],
            [0.5, 0.25, 0.25],
        ];
        let cases: [([f64; 3], Option<[f64; 3]>); 4] = [
            ([0.75, 0.125, 0.125], None),
            (
                [0.5, 0.25, 0.25],
                Some([0.292_161_39, 0.250_219_83, 0.457_618_78]),
            ),
            (
                [0.75, 0.10, 0.15],
                Some([
                    0.116_864_555_850_54,
                    0.150_131_915_242_23,
                    0.733_003_528_907_23,
                ]),
            ),
            ([0.92, 0.056, 0.024], None),
        ];

        let mut ref_y: Option<Vec<f64>> = None;
        let mut ref_x: Option<Vec<f64>> = None;
        for (z_h2o, expected_betas) in cases {
            let res = seos_h2o.vls_tp_flash(t_c, p_c, &z_h2o).unwrap();
            assert_eq!(
                res.phases.len(),
                3,
                "expected 3-phase V+L+S for z={z_h2o:?}, got {:?}",
                res.phases
            );
            assert!(
                res.fugacity_residual < 1e-11,
                "z={z_h2o:?} fugacity_residual={}",
                res.fugacity_residual
            );
            assert!(
                res.mass_balance_residual < 1e-13,
                "z={z_h2o:?} mass_balance_residual={}",
                res.mass_balance_residual
            );
            let p_v = res
                .phases
                .iter()
                .find(|p| p.phase == VlsPhase::Vapor)
                .expect("C1-rich vapor phase expected");
            let p_l = res
                .phases
                .iter()
                .find(|p| p.phase == VlsPhase::Liquid)
                .expect("H2O-rich liquid phase expected");
            let p_s = res
                .phases
                .iter()
                .find(|p| p.phase == VlsPhase::Solid)
                .expect("CO2 solid phase expected");
            assert!(
                p_v.composition[1] > 0.8,
                "z={z_h2o:?} vapor must be C1-rich: {:?}",
                p_v.composition
            );
            assert!(
                p_l.composition[2] > 0.99,
                "z={z_h2o:?} liquid must be H2O-rich: {:?}",
                p_l.composition
            );
            assert!(p_v.fraction > 0.0 && p_l.fraction > 0.0 && p_s.fraction > 0.0);
            if let Some(exp) = expected_betas {
                assert_close(
                    &format!("CO2/C1/H2O z={z_h2o:?} beta_v"),
                    p_v.fraction,
                    exp[0],
                    1e-7,
                    1e-7,
                );
                assert_close(
                    &format!("CO2/C1/H2O z={z_h2o:?} beta_l"),
                    p_l.fraction,
                    exp[1],
                    1e-7,
                    1e-7,
                );
                assert_close(
                    &format!("CO2/C1/H2O z={z_h2o:?} beta_s"),
                    p_s.fraction,
                    exp[2],
                    1e-7,
                    1e-7,
                );
            }
            // Independent component material-balance and 3-phase fugacity checks.
            for i in 0..3 {
                let reconstructed = p_v.fraction * p_v.composition[i]
                    + p_l.fraction * p_l.composition[i]
                    + p_s.fraction * p_s.composition[i];
                assert_close(
                    &format!("CO2/C1/H2O z={z_h2o:?} balance[{i}]"),
                    reconstructed,
                    z_h2o[i],
                    1e-12,
                    1e-13,
                );
            }
            let fv_ref = seos_h2o
                .fluid()
                .tp_fugacity(t_c, p_c, &p_v.composition, Phase::Vapor, false)
                .unwrap();
            let fl_ref = seos_h2o
                .fluid()
                .tp_fugacity(t_c, p_c, &p_l.composition, Phase::Liquid, false)
                .unwrap();
            for i in 0..3 {
                assert_close(
                    &format!("CO2/C1/H2O z={z_h2o:?} V=L fugacity[{i}]"),
                    p_v.composition[i].ln() + fv_ref.ln_phi[i],
                    p_l.composition[i].ln() + fl_ref.ln_phi[i],
                    1e-10,
                    1e-10,
                );
            }
            assert_close(
                &format!("CO2/C1/H2O z={z_h2o:?} L=S fugacity"),
                p_l.composition[0].ln() + fl_ref.ln_phi[0],
                ln_fugs_c,
                1e-10,
                1e-10,
            );
            // Verify the coexisting fluid pair (y, x) is invariant across all feeds at fixed (T, P).
            if let (Some(ry), Some(rx)) = (&ref_y, &ref_x) {
                for i in 0..3 {
                    assert_close(
                        &format!("CO2/C1/H2O z={z_h2o:?} invariant y[{i}]"),
                        p_v.composition[i],
                        ry[i],
                        1e-8,
                        1e-10,
                    );
                    assert_close(
                        &format!("CO2/C1/H2O z={z_h2o:?} invariant x[{i}]"),
                        p_l.composition[i],
                        rx[i],
                        1e-8,
                        1e-10,
                    );
                }
            } else {
                ref_y = Some(p_v.composition.clone());
                ref_x = Some(p_l.composition.clone());
            }
            // Verify non-negative common-tangent TPD across competing trial compositions on both roots.
            let d_ref: Vec<f64> = (0..3)
                .map(|i| p_v.composition[i].ln() + fv_ref.ln_phi[i])
                .collect();
            for w_probe in trials {
                for trial_ph in [Phase::Vapor, Phase::Liquid] {
                    let ft = seos_h2o
                        .fluid()
                        .tp_fugacity(t_c, p_c, &w_probe, trial_ph, false)
                        .unwrap();
                    let tpd: f64 = (0..3)
                        .map(|i| w_probe[i] * (w_probe[i].ln() + ft.ln_phi[i] - d_ref[i]))
                        .sum();
                    assert!(
                        tpd >= -1e-6,
                        "returned PR CO2/C1/H2O VLS z={z_h2o:?} has negative TPD={tpd} at {w_probe:?} ({trial_ph:?}): {:?}",
                        res.phases
                    );
                }
            }
        }

        // Fluid-only tangent qualification without solids registered: at 208 K, 3 MPa,
        // z=[0.5, 0.25, 0.25], the 2-phase fluid split is metastable against the C1-rich
        // vapor trial, so `vls_tp_flash` must either return a stability-certified fluid
        // assemblage or propagate explicit `Error::NotConverged` (never the metastable split).
        let no_solid =
            SolidEos::new(Cubic::new(CubicKind::PengRobinson, &["CO2", "C1", "H2O"]).unwrap());
        match no_solid.vls_tp_flash(t_c, p_c, &[0.5, 0.25, 0.25]) {
            Ok(fl_only) => {
                let fp = fl_only.phases[0].phase.to_fluid_phase().unwrap();
                let f0 = no_solid
                    .fluid()
                    .tp_fugacity(t_c, p_c, &fl_only.phases[0].composition, fp, false)
                    .unwrap();
                let d0: Vec<f64> = (0..3)
                    .map(|i| fl_only.phases[0].composition[i].ln() + f0.ln_phi[i])
                    .collect();
                for w_probe in trials {
                    for trial_ph in [Phase::Vapor, Phase::Liquid] {
                        let ft = no_solid
                            .fluid()
                            .tp_fugacity(t_c, p_c, &w_probe, trial_ph, false)
                            .unwrap();
                        let tpd: f64 = (0..3)
                            .map(|i| w_probe[i] * (w_probe[i].ln() + ft.ln_phi[i] - d0[i]))
                            .sum();
                        assert!(
                            tpd >= -1e-6,
                            "fluid-only return must satisfy TPD >= 0, got {tpd} at {w_probe:?}"
                        );
                    }
                }
            }
            Err(Error::NotConverged(_)) => {}
            Err(other) => panic!("expected certified fluid or NotConverged, got {other:?}"),
        }

        // Recoverable initial fluid TP NotConverged: PR CO2/C1/H2O, CO2 solid, 208 K, 3 MPa,
        // z=[0.5293166847806758, 0.47058322857781665, 0.00010008664150747434].
        // Raw fluid tp_flash fails to converge, yet vls_tp_flash recovers the exact
        // invariant V+L+S tie triangle [0.549945, 0.0001, 0.449955].
        let z_rec = [
            0.529_316_684_780_675_8,
            0.470_583_228_577_816_65,
            0.000_100_086_641_507_474_34,
        ];
        assert!(
            matches!(
                seos_h2o.fluid().tp_flash(t_c, p_c, &z_rec),
                Err(Error::NotConverged(_))
            ),
            "expected raw fluid tp_flash to return NotConverged on recoverable VLS probe"
        );
        let rec = seos_h2o.vls_tp_flash(t_c, p_c, &z_rec).unwrap();
        assert_eq!(rec.phases.len(), 3);
        let pv_rec = rec
            .phases
            .iter()
            .find(|p| p.phase == VlsPhase::Vapor)
            .unwrap();
        let pl_rec = rec
            .phases
            .iter()
            .find(|p| p.phase == VlsPhase::Liquid)
            .unwrap();
        let ps_rec = rec
            .phases
            .iter()
            .find(|p| p.phase == VlsPhase::Solid)
            .unwrap();
        assert_close("recoverable beta_v", pv_rec.fraction, 0.549_945, 1e-6, 1e-7);
        assert_close("recoverable beta_l", pl_rec.fraction, 0.000_1, 1e-6, 1e-9);
        assert_close("recoverable beta_s", ps_rec.fraction, 0.449_955, 1e-6, 1e-7);
        assert!(rec.fugacity_residual < 1e-11);
        assert!(rec.mass_balance_residual < 1e-13);

        // Canonical Vapor/Liquid phase identities across a disappearance sweep of beta_L
        // (1e-4 down to 1e-12) plus the exact 1e-8 probe: C1-rich dilute vapor
        // (~4.32438e-4 m^3/mol) must remain Vapor and H2O-rich dense liquid
        // (~2.02333e-5 m^3/mol) must remain Liquid through property aggregation & stability.
        let y_inv = ref_y.as_ref().unwrap();
        let x_inv = ref_x.as_ref().unwrap();
        let sweep_feeds: Vec<(&str, [f64; 3], f64)> = vec![
            (
                "exact z_bl=1e-8",
                [
                    0.529_369_528_558_229_6,
                    0.470_630_286_900_672_55,
                    1.845_410_977_830_181_9e-7,
                ],
                1.0e-8,
            ),
            (
                "sweep bl=1e-4",
                [
                    (0.55 - 0.55e-4) * y_inv[0] + 1.0e-4 * x_inv[0] + (0.45 - 0.45e-4),
                    (0.55 - 0.55e-4) * y_inv[1] + 1.0e-4 * x_inv[1],
                    (0.55 - 0.55e-4) * y_inv[2] + 1.0e-4 * x_inv[2],
                ],
                1.0e-4,
            ),
            (
                "sweep bl=1e-6",
                [
                    (0.55 - 0.55e-6) * y_inv[0] + 1.0e-6 * x_inv[0] + (0.45 - 0.45e-6),
                    (0.55 - 0.55e-6) * y_inv[1] + 1.0e-6 * x_inv[1],
                    (0.55 - 0.55e-6) * y_inv[2] + 1.0e-6 * x_inv[2],
                ],
                1.0e-6,
            ),
            (
                "sweep bl=1e-10",
                [
                    (0.55 - 0.55e-10) * y_inv[0] + 1.0e-10 * x_inv[0] + (0.45 - 0.45e-10),
                    (0.55 - 0.55e-10) * y_inv[1] + 1.0e-10 * x_inv[1],
                    (0.55 - 0.55e-10) * y_inv[2] + 1.0e-10 * x_inv[2],
                ],
                1.0e-10,
            ),
            (
                "sweep bl=1e-12",
                [
                    (0.55 - 0.55e-12) * y_inv[0] + 1.0e-12 * x_inv[0] + (0.45 - 0.45e-12),
                    (0.55 - 0.55e-12) * y_inv[1] + 1.0e-12 * x_inv[1],
                    (0.55 - 0.55e-12) * y_inv[2] + 1.0e-12 * x_inv[2],
                ],
                1.0e-12,
            ),
        ];
        for (label, z_sw, bl_exp) in sweep_feeds {
            let fl = seos_h2o.vls_tp_flash(t_c, p_c, &z_sw).unwrap();
            assert_eq!(fl.phases.len(), 3, "{label} must be 3-phase V+L+S");
            let pv = fl
                .phases
                .iter()
                .find(|p| p.phase == VlsPhase::Vapor)
                .unwrap();
            let pl = fl
                .phases
                .iter()
                .find(|p| p.phase == VlsPhase::Liquid)
                .unwrap();
            assert!(
                pv.composition[1] > 0.8 && pl.composition[2] > 0.99,
                "{label} inverted vapor/liquid labels: V={:?} L={:?}",
                pv.composition,
                pl.composition
            );
            assert_close(&format!("{label} beta_l"), pl.fraction, bl_exp, 1e-4, 0.0);
            let vv = seos_h2o
                .fluid()
                .tp_fugacity(t_c, p_c, &pv.composition, Phase::Vapor, false)
                .unwrap()
                .volume;
            let vl = seos_h2o
                .fluid()
                .tp_fugacity(t_c, p_c, &pl.composition, Phase::Liquid, false)
                .unwrap()
                .volume;
            assert!(
                vv > 4.0e-4 && vl < 3.0e-5 && vv > vl,
                "{label} unexpected phase volumes vV={vv} vL={vl}"
            );
            let v_mp = seos_h2o.mp_specific_volume(t_c, p_c, &fl.phases).unwrap();
            let h_mp = seos_h2o.mp_enthalpy(t_c, p_c, &fl.phases).unwrap();
            let s_mp = seos_h2o.mp_entropy(t_c, p_c, &fl.phases).unwrap();
            assert!(v_mp.is_finite() && v_mp > 2.0e-4 && h_mp.is_finite() && s_mp.is_finite());
            assert!(fl.fugacity_residual < 1e-9 && fl.mass_balance_residual < 1e-13);
        }

        // Small positive vapor fraction (5e-13), exact vapor-free L+S edge, and 1e-10 neighbor.
        let z_small_v = [
            0.550_395_509_159_107_3,
            8.828_238_378_785_258e-12,
            0.449_604_490_832_064_5,
        ];
        let fl_small_v = seos_h2o.vls_tp_flash(t_c, p_c, &z_small_v).unwrap();
        assert_eq!(fl_small_v.phases.len(), 3);
        let pv_s = fl_small_v
            .phases
            .iter()
            .find(|p| p.phase == VlsPhase::Vapor)
            .unwrap();
        let pl_s = fl_small_v
            .phases
            .iter()
            .find(|p| p.phase == VlsPhase::Liquid)
            .unwrap();
        let ps_s = fl_small_v
            .phases
            .iter()
            .find(|p| p.phase == VlsPhase::Solid)
            .unwrap();
        assert_close("5e-13 beta_v", pv_s.fraction, 5.0e-13, 1e-4, 0.0);
        assert_close(
            "5e-13 beta_l",
            pl_s.fraction,
            0.449_999_999_999_775,
            1e-10,
            1e-12,
        );
        assert_close(
            "5e-13 beta_s",
            ps_s.fraction,
            0.549_999_999_999_725,
            1e-10,
            1e-12,
        );
        assert!(fl_small_v.fugacity_residual < 1e-11 && fl_small_v.mass_balance_residual < 1e-14);

        let z_edge_ls = [0.45 * x_inv[0] + 0.55, 0.45 * x_inv[1], 0.45 * x_inv[2]];
        let fl_edge = seos_h2o.vls_tp_flash(t_c, p_c, &z_edge_ls).unwrap();
        assert_eq!(fl_edge.phases.len(), 2);
        assert_eq!(fl_edge.phases[0].phase, VlsPhase::Liquid);
        assert_eq!(fl_edge.phases[1].phase, VlsPhase::Solid);
        assert_close(
            "edge L+S beta_l",
            fl_edge.phases[0].fraction,
            0.45,
            1e-9,
            1e-10,
        );
        assert!(fl_edge.fugacity_residual < 1e-11 && fl_edge.mass_balance_residual < 1e-14);

        let z_1e10_v = [
            1.0e-10 * y_inv[0] + (0.45 - 0.5e-10) * x_inv[0] + (0.55 - 0.5e-10),
            1.0e-10 * y_inv[1] + (0.45 - 0.5e-10) * x_inv[1],
            1.0e-10 * y_inv[2] + (0.45 - 0.5e-10) * x_inv[2],
        ];
        let fl_1e10 = seos_h2o.vls_tp_flash(t_c, p_c, &z_1e10_v).unwrap();
        assert_eq!(fl_1e10.phases.len(), 3);
        let pv_1e10 = fl_1e10
            .phases
            .iter()
            .find(|p| p.phase == VlsPhase::Vapor)
            .unwrap();
        assert_close("1e-10 beta_v", pv_1e10.fraction, 1.0e-10, 1e-6, 0.0);
        assert!(fl_1e10.fugacity_residual < 1e-11 && fl_1e10.mass_balance_residual < 1e-14);
    }

    // Trace nonfreezing component closure for PR CO2/N2 at 195 K and 500 kPa.
    {
        let t_tr = 195.0;
        let p_tr = 5.0e5;
        let fs_tr = seos
            .solid_gibbs_fugacity(t_tr, p_tr, 0)
            .unwrap()
            .ln_fugacity;
        // Independent scalar bisection in vapor-composition space for y_CO2.
        let (mut lo, mut hi) = (0.05_f64, 0.99_f64);
        for _ in 0..80 {
            let m = 0.5 * (lo + hi);
            let phi = seos
                .fluid()
                .tp_fugacity(t_tr, p_tr, &[m, 1.0 - m], Phase::Vapor, false)
                .unwrap()
                .ln_phi[0];
            if m.ln() + phi > fs_tr {
                hi = m;
            } else {
                lo = m;
            }
        }
        let y_co2_ref = 0.5 * (lo + hi);
        assert_close(
            "independent y_CO2 ref",
            y_co2_ref,
            0.223_542_294_949_076_3,
            1e-12,
            1e-12,
        );

        for q_n2 in [1.0e-6_f64, 1.0e-8_f64, 1.0e-15_f64, 1.0e-17_f64] {
            let z_tr = [1.0 - q_n2, q_n2];
            let expected_beta_v = q_n2 / (1.0 - y_co2_ref);
            let res = seos.vls_tp_flash(t_tr, p_tr, &z_tr).unwrap();
            assert_eq!(res.phases.len(), 2);
            assert_eq!(res.phases[0].phase, VlsPhase::Vapor);
            assert_eq!(res.phases[1].phase, VlsPhase::Solid);
            assert_close(
                &format!("trace z_N2={q_n2:e} y_CO2"),
                res.phases[0].composition[0],
                y_co2_ref,
                1e-10,
                1e-11,
            );
            assert_close(
                &format!("trace z_N2={q_n2:e} beta_v"),
                res.phases[0].fraction,
                expected_beta_v,
                1e-10,
                0.0,
            );
            assert_close(
                &format!("trace z_N2={q_n2:e} nitrogen inventory"),
                res.phases[0].fraction * res.phases[0].composition[1],
                q_n2,
                1e-10,
                0.0,
            );
            assert!(
                res.fugacity_residual < 1e-11,
                "trace z_N2={q_n2:e} fugacity residual {} >= 1e-11",
                res.fugacity_residual
            );
            assert!(
                res.mass_balance_residual < 1e-14,
                "trace z_N2={q_n2:e} mass balance residual {} >= 1e-14",
                res.mass_balance_residual
            );
            let st = seos
                .fluid()
                .stability(t_tr, p_tr, &res.phases[0].composition)
                .unwrap();
            assert!(
                st.stable && st.liquid_trial.tpd > 0.3,
                "trace z_N2={q_n2:e} vapor must be stable (liquid TPD={})",
                st.liquid_trial.tpd
            );
        }
    }

    // 2. CPA homogeneous phase resolution (no cubic fallback) and explicit Unsupported on mixtures
    let cpa_h2o = SolidEos::new(Cpa::new(&["H2O"]).unwrap());
    let cpa_vap = cpa_h2o.vls_tp_flash(373.15, 50.0e3, &[1.0]).unwrap();
    assert_eq!(cpa_vap.phases.len(), 1);
    assert_eq!(cpa_vap.phases[0].phase, VlsPhase::Vapor);
    let v_mp = cpa_h2o
        .mp_specific_volume(373.15, 50.0e3, &cpa_vap.phases)
        .unwrap();
    let v_ref = cpa_h2o
        .fluid()
        .volume_tp(373.15, 50.0e3, &[1.0], Phase::MinimumGibbs)
        .unwrap();
    assert_close(
        "CPA H2O 373.15 K / 50 kPa vapor volume",
        v_mp,
        v_ref,
        1e-12,
        1e-12,
    );
    assert!(
        v_mp > 0.06 && v_mp < 0.063,
        "expected CPA vapor volume ~0.061153 m^3/mol, got {v_mp}"
    );
    // Direct VlsPhase::Single must also use minimum-Gibbs CPA root (not forced liquid).
    let v_single = cpa_h2o
        .vls_specific_volume(373.15, 50.0e3, &[1.0], VlsPhase::Single, false)
        .unwrap()
        .value;
    assert_close("CPA VlsPhase::Single volume", v_single, v_ref, 1e-12, 1e-12);

    let cpa_h2o_solid = SolidEos::with_solid(Cpa::new(&["H2O"]).unwrap(), "H2O").unwrap();
    let cpa_ice = cpa_h2o_solid.vls_tp_flash(255.0, 1.0e5, &[1.0]).unwrap();
    assert_eq!(cpa_ice.phases.len(), 1);
    assert_eq!(cpa_ice.phases[0].phase, VlsPhase::Solid);

    let cpa_mix = SolidEos::with_solid(Cpa::new(&["CO2", "H2O"]).unwrap(), "H2O").unwrap();
    assert!(matches!(
        cpa_mix.vls_tp_flash(260.0, 1.0e6, &[0.5, 0.5]),
        Err(Error::Unsupported(_))
    ));

    // 3. Multi-solid registration evaluates every accepted solid in chemical-potential units
    // while preserving per-solid APIs.
    // Even a trace supersaturated second solid (PR CO2/N2/H2O, both solids registered,
    // 160 K, 500 kPa, z=[0.94999999999, 0.05, 1e-11], ln(f_ice/P)-ln(f_water,v/P)=-0.795)
    // must be rejected as Unsupported in EITHER registration order (never waived by an
    // absolute fraction cutoff).
    for order in [["CO2", "H2O"], ["H2O", "CO2"]] {
        let mut dual =
            SolidEos::new(Cubic::new(CubicKind::PengRobinson, &["CO2", "N2", "H2O"]).unwrap());
        dual.solid_init(order[0]).unwrap();
        dual.solid_init(order[1]).unwrap();
        assert!(
            matches!(
                dual.vls_tp_flash(160.0, 5.0e5, &[0.949_999_999_99, 0.05, 1.0e-11]),
                Err(Error::Unsupported(_))
            ),
            "trace supersaturated H2O ice must return Unsupported in order {order:?}"
        );
        // Undersaturated trace H2O at 195 K, 500 kPa must still allow valid single-solid CO2.
        let ok_single = dual
            .vls_tp_flash(195.0, 5.0e5, &[0.95, 0.05 - 1.0e-15, 1.0e-15])
            .unwrap();
        assert_eq!(ok_single.phases.len(), 2);
        assert_eq!(ok_single.phases[0].phase, VlsPhase::Vapor);
        assert_eq!(ok_single.phases[1].phase, VlsPhase::Solid);
    }

    let mut multi_solid =
        SolidEos::new(Cubic::new(CubicKind::SoaveRedlichKwong, &["CO2", "H2O"]).unwrap());
    assert_eq!(multi_solid.solid_init("CO2").unwrap(), 0);
    assert_eq!(multi_solid.solid_init("H2O").unwrap(), 1);
    assert_eq!(multi_solid.solid_components(), &[0, 1]);
    // Per-solid property APIs work for both registered solids.
    assert!(multi_solid.solid_thermo(200.0, 1.0e5, &[1.0, 0.0]).is_ok());
    assert!(multi_solid.solid_thermo(255.0, 1.0e5, &[0.0, 1.0]).is_ok());
    // Pure-water feed at 255 K, 100 kPa resolves to solid ice (NOT false liquid).
    let water_solid = multi_solid.vls_tp_flash(255.0, 1.0e5, &[0.0, 1.0]).unwrap();
    assert_eq!(water_solid.phases.len(), 1);
    assert_eq!(water_solid.phases[0].phase, VlsPhase::Solid);
    // Pure-CO2 feed at 190 K, 100 kPa resolves to dry ice.
    let co2_solid = multi_solid.vls_tp_flash(190.0, 1.0e5, &[1.0, 0.0]).unwrap();
    assert_eq!(co2_solid.phases.len(), 1);
    assert_eq!(co2_solid.phases[0].phase, VlsPhase::Solid);
    // Simultaneous dry-ice + water-ice precipitation fails closed as Unsupported.
    assert!(matches!(
        multi_solid.vls_tp_flash(180.0, 1.0e5, &[0.5, 0.5]),
        Err(Error::Unsupported(_))
    ));

    // 4. VLWS phase mapping validation guards (including globally balancing invalid phases)
    assert!(inverse_phase_mapping_vlws(&[0.5, 0.5], None, None, None, None).is_err());
    assert!(
        inverse_phase_mapping_vlws(
            &[0.5, 0.5],
            Some(VlwsPhaseInput {
                fraction: 0.6,
                composition: &[0.5, 0.5]
            }),
            None,
            None,
            None
        )
        .is_err()
    );
    // Negative component fractions whose errors cancel globally must be rejected.
    assert!(
        inverse_phase_mapping_vlws(
            &[0.5, 0.5],
            Some(VlwsPhaseInput {
                fraction: 0.5,
                composition: &[1.1, -0.1]
            }),
            Some(VlwsPhaseInput {
                fraction: 0.5,
                composition: &[-0.1, 1.1]
            }),
            None,
            None
        )
        .is_err(),
        "negative phase compositions balancing globally must be rejected"
    );
    // Unnormalized non-negative compositions balancing globally must be rejected.
    assert!(
        inverse_phase_mapping_vlws(
            &[0.5, 0.5],
            Some(VlwsPhaseInput {
                fraction: 0.5,
                composition: &[0.8, 0.4]
            }),
            Some(VlwsPhaseInput {
                fraction: 0.5,
                composition: &[0.2, 0.6]
            }),
            None,
            None
        )
        .is_err(),
        "unnormalized phase compositions balancing globally must be rejected"
    );
    assert!(
        VlsState::new(
            250.0,
            1.0e5,
            vec![0.5, 0.5],
            vec![
                PhaseComposition {
                    phase: VlsPhase::Vapor,
                    fraction: 0.5,
                    composition: vec![1.1, -0.1],
                },
                PhaseComposition {
                    phase: VlsPhase::Liquid,
                    fraction: 0.5,
                    composition: vec![-0.1, 1.1],
                },
            ],
        )
        .is_err()
    );
    let st = VlsState::new(195.0, 5.0e5, z.to_vec(), cold.phases.clone()).unwrap();
    let formatted = seos.format_current_phases(&st).unwrap();
    assert!(formatted.contains("SOLID"));

    // 3. Single-component and mixture solid envelopes
    let pure_seos = SolidEos::with_solid(
        Cubic::new(CubicKind::PengRobinson, &["CO2"]).unwrap(),
        "CO2",
    )
    .unwrap();
    let single_env = pure_seos
        .solid_envelope_plot_single(&[1.0], 170.0, 1.0e5, true, 2.0e7, 15)
        .unwrap();
    assert_eq!(single_env.sublimation.len(), 15);
    assert_eq!(single_env.fusion.len(), 15);
    assert!(single_env.sublimation.last().unwrap().1 < single_env.triple_point.1);
    assert!(single_env.fusion.last().unwrap().1 > single_env.triple_point.1);

    let mix_env = seos
        .solid_envelope_plot(&[0.98, 0.02], 180.0, 1.0e5, 2.0e7, true, 12)
        .unwrap();
    assert!(!mix_env.gs.is_empty());
    assert!(!mix_env.ls.is_empty());
    assert!(!mix_env.gls_solid_appearance.is_empty());
    assert!(mix_env.triple_2.is_some());
    assert!(mix_env.triple_1.internal_energy.is_some());
}

#[test]
fn hydrate_physical_tpx_matches_tvn_and_jacobians_match_fd() {
    // 1. Kihara fallback selects KALORAZI/DEFAULT cleanly for unknown reference
    let def_co2 = lookup_kihara_params("CO2", "DEFAULT").unwrap();
    let unk_co2 = lookup_kihara_params("CO2", "UNKNOWN_REF").unwrap();
    assert_eq!(def_co2, unk_co2);

    // 2. Physical TPx matches TVn at the exact same (T, P, v, x) state (both Cubic and CPA)
    for is_cpa in [false, true] {
        let z = [0.85, 0.1499, 0.0001];
        let t = 268.0;
        let p = 2.5e6;
        if is_cpa {
            let hyd = HydrateModel::new(Cpa::new(&["CO2", "N2", "H2O"]).unwrap(), "DEFAULT", true)
                .unwrap();
            let v = hyd
                .fluid()
                .tp_volume(t, p, &z, Phase::Vapor, false)
                .unwrap()
                .value;
            let f_tpx = hyd
                .fugacity_water_in_hydrate_tpx(t, p, &z, Phase::Vapor)
                .unwrap();
            let f_tvn = hyd.fugacity_water_in_hydrate_tvn(t, v, &z).unwrap();
            assert_close(
                "CPA hydrate TPx vs TVn",
                f_tpx,
                f_tvn.fugacity,
                1e-10,
                1e-10,
            );
        } else {
            let hyd = HydrateModel::new(
                Cubic::new(CubicKind::SoaveRedlichKwong, &["CO2", "N2", "H2O"]).unwrap(),
                "DEFAULT",
                true,
            )
            .unwrap();
            let v = hyd
                .fluid()
                .tp_volume(t, p, &z, Phase::Vapor, false)
                .unwrap()
                .value;
            let f_tpx = hyd
                .fugacity_water_in_hydrate_tpx(t, p, &z, Phase::Vapor)
                .unwrap();
            let f_tvn = hyd.fugacity_water_in_hydrate_tvn(t, v, &z).unwrap();
            assert_close(
                "SRK hydrate TPx vs TVn",
                f_tpx,
                f_tvn.fugacity,
                1e-11,
                1e-11,
            );

            // Exact TVn derivatives vs centered FD
            let eps_t = 1.0e-5 * t;
            let fd_t = (hyd
                .fugacity_water_in_hydrate_tvn(t + eps_t, v, &z)
                .unwrap()
                .fugacity
                - hyd
                    .fugacity_water_in_hydrate_tvn(t - eps_t, v, &z)
                    .unwrap()
                    .fugacity)
                / (2.0 * eps_t);
            let eps_v = 1.0e-5 * v;
            let fd_v = (hyd
                .fugacity_water_in_hydrate_tvn(t, v + eps_v, &z)
                .unwrap()
                .fugacity
                - hyd
                    .fugacity_water_in_hydrate_tvn(t, v - eps_v, &z)
                    .unwrap()
                    .fugacity)
                / (2.0 * eps_v);
            assert_close("hydrate df_dt vs FD", f_tvn.df_dt, fd_t, 1e-6, 1e-7);
            assert_close("hydrate df_dv vs FD", f_tvn.df_dv, fd_v, 1e-6, 1e-4);
            for i in 0..z.len() {
                let dn = (1.0e-5 * z[i]).max(1.0e-6);
                let mut zp = z;
                let mut zm = z;
                zp[i] += dn;
                zm[i] -= dn;
                let fd_n = (hyd
                    .fugacity_water_in_hydrate_tvn(t, v, &zp)
                    .unwrap()
                    .fugacity
                    - hyd
                        .fugacity_water_in_hydrate_tvn(t, v, &zm)
                        .unwrap()
                        .fugacity)
                    / (2.0 * dn);
                assert_close(
                    &format!("hydrate df_dn[{i}] vs FD"),
                    f_tvn.df_dn[i],
                    fd_n,
                    1e-6,
                    1e-6,
                );
            }
        }
    }

    // 2b. Zero guest loading mole derivative: SRK C1/CO2/H2O, DEFAULT, ice coupling,
    // 270 K, 1e-3 m^3, n = [0.99, 0.0, 0.01] verified against one-sided positive FD.
    {
        let hyd_zero = HydrateModel::new(
            Cubic::new(CubicKind::SoaveRedlichKwong, &["C1", "CO2", "H2O"]).unwrap(),
            "DEFAULT",
            true,
        )
        .unwrap();
        let t0 = 270.0;
        let v0 = 1.0e-3;
        let n0 = [0.99, 0.0, 0.01];
        let base = hyd_zero.fugacity_water_in_hydrate_tvn(t0, v0, &n0).unwrap();
        let eps = 1.0e-7;
        let np = [0.99, eps, 0.01];
        let perturbed = hyd_zero.fugacity_water_in_hydrate_tvn(t0, v0, &np).unwrap();
        let fd_co2 = (perturbed.fugacity - base.fugacity) / eps;
        assert!(
            base.df_dn[1] < -100.0 && base.df_dn[1] > -120.0,
            "expected negative CO2 hydrate stabilization derivative ~-108.47, got {}",
            base.df_dn[1]
        );
        assert_close(
            "hydrate zero-CO2 df_dn[1] vs one-sided FD",
            base.df_dn[1],
            fd_co2,
            1e-4,
            1e-3,
        );
    }

    // 3. Exact Poynting dT derivative matches centered FD
    let hyd_poynt = HydrateModel::new(
        Cubic::new(CubicKind::SoaveRedlichKwong, &["CO2", "H2O"]).unwrap(),
        "DEFAULT",
        false,
    )
    .unwrap();
    let t_p = 260.0;
    let p_p = 5.0e6;
    let res_p = hyd_poynt.poynting_water_ice(t_p, p_p).unwrap();
    let dt = 1.0e-5;
    let fd_pt = (hyd_poynt
        .poynting_water_ice(t_p + dt, p_p)
        .unwrap()
        .fugacity
        - hyd_poynt
            .poynting_water_ice(t_p - dt, p_p)
            .unwrap()
            .fugacity)
        / (2.0 * dt);
    assert_close("exact Poynting df_dt vs FD", res_p.df_dt, fd_pt, 1e-7, 1e-7);

    // 4. 1-phase, 2-phase, and 3-phase hydrate curve Jacobians match centered FD
    let hyd = HydrateModel::new(
        Cubic::new(CubicKind::SoaveRedlichKwong, &["CO2", "H2O"]).unwrap(),
        "DEFAULT",
        true,
    )
    .unwrap();
    let z = [1.0 - 100.0e-6, 100.0e-6];
    let x1 = [263.945_f64.ln(), (6.121e-4_f64).ln()];
    for spec in [
        SinglePhaseHydrateSpec::LogT(x1[0]),
        SinglePhaseHydrateSpec::LogV(x1[1]),
        SinglePhaseHydrateSpec::LogP((2.5e6_f64).ln()),
    ] {
        let jac = hyd.hyd_single_diff_newton_tv(&z, x1, spec).unwrap();
        for col in 0..2 {
            let eps = 1.0e-6;
            let mut xp = x1;
            let mut xm = x1;
            xp[col] += eps;
            xm[col] -= eps;
            let gp = hyd.hyd_single_fun_newton_tv(&z, xp, spec).unwrap();
            let gm = hyd.hyd_single_fun_newton_tv(&z, xm, spec).unwrap();
            for row in 0..2 {
                let fd = (gp[row] - gm[row]) / (2.0 * eps);
                assert_close(
                    &format!("1ph jac [{row},{col}]"),
                    jac[row * 2 + col],
                    fd,
                    1e-5,
                    1e-6,
                );
            }
        }
    }

    let x2 = [
        1.9652658382049047e-3,
        -3.0268140104256873,
        5.5757412839164209,
        -7.3985988934060671,
        -9.8895239674956770,
        0.99,
    ];
    for spec in [
        TwoPhaseHydrateSpec::Beta(0.99),
        TwoPhaseHydrateSpec::LogP((2.5e6_f64).ln()),
    ] {
        let jac = hyd.hyd_twoph_diff_newton_tv(&z, &x2, spec).unwrap();
        let dim = x2.len();
        for col in 0..dim {
            let eps = 1.0e-6;
            let mut xp = x2;
            let mut xm = x2;
            xp[col] += eps;
            xm[col] -= eps;
            let gp = hyd.hyd_twoph_fun_newton_tv(&z, &xp, spec).unwrap();
            let gm = hyd.hyd_twoph_fun_newton_tv(&z, &xm, spec).unwrap();
            for row in 0..dim {
                let fd = (gp[row] - gm[row]) / (2.0 * eps);
                assert_close(
                    &format!("2ph jac [{row},{col}]"),
                    jac[row * dim + col],
                    fd,
                    1e-5,
                    1e-5,
                );
            }
        }
    }

    // 3-phase hydrate curve Jacobian (verifies fixed row 2*nc+1, col 2*nc+5!)
    let z3 = [0.5, 0.5];
    let x3 = [
        4.0,
        -6.0,
        5.0,
        -5.0,
        275.0_f64.ln(),
        0.3,
        (6.0e-4_f64).ln(),
        (6.0e-5_f64).ln(),
        (4.0e-5_f64).ln(),
        0.4,
        0.3,
    ];
    for spec in [
        ThreePhaseHydrateSpec::BetaW(0.4),
        ThreePhaseHydrateSpec::LogP((3.0e6_f64).ln()),
    ] {
        let jac = hyd.hyd_threeph_diff_newton_tv(&z3, &x3, spec).unwrap();
        let dim = x3.len();
        for col in 0..dim {
            let eps = 1.0e-6;
            let mut xp = x3;
            let mut xm = x3;
            xp[col] += eps;
            xm[col] -= eps;
            let gp = hyd.hyd_threeph_fun_newton_tv(&z3, &xp, spec).unwrap();
            let gm = hyd.hyd_threeph_fun_newton_tv(&z3, &xm, spec).unwrap();
            for row in 0..dim {
                let fd = (gp[row] - gm[row]) / (2.0 * eps);
                assert_close(
                    &format!("3ph hyd jac [{row},{col}]"),
                    jac[row * dim + col],
                    fd,
                    1e-4,
                    1e-4,
                );
            }
        }
    }
}
