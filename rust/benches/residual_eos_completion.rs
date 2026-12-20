use std::{hint::black_box, time::Instant};
use thermopack_rs::eosdata::PropertyContribution;
use thermopack_rs::mbwr::MbwrKind;
use thermopack_rs::mbwr_caloric::MbwrFluid;
use thermopack_rs::multiparameter::Multiparameter;
use thermopack_rs::multiparameter_ideal_mixture::MultiparameterIdealMixture;
use thermopack_rs::pets::Pets;
use thermopack_rs::thermo_model::{CubicInitOptions, ThermoModel};
use thermopack_rs::{Cpa, Cubic, CubicKind, PcSaft, Phase, SaftVrMie};

fn bench_ns<F: FnMut(usize) -> f64>(name: &str, rounds: usize, iters: usize, mut f: F) -> f64 {
    let mut acc = 0.0;
    for i in 0..(iters / 10).max(5) {
        acc += f(i);
    }
    black_box(acc);

    let mut samples = Vec::with_capacity(rounds);
    let mut checksum = 0.0;
    for _ in 0..rounds {
        let mut s = 0.0;
        let start = Instant::now();
        for i in 0..iters {
            s += f(i);
        }
        let ns = start.elapsed().as_nanos() as f64 / iters as f64;
        checksum = black_box(s);
        samples.push(ns);
    }
    samples.sort_by(f64::total_cmp);
    let median = samples[rounds / 2];
    println!(
        "{name}: median={median:.1} ns (min={:.1}, max={:.1}) checksum={checksum:.12e}",
        samples[0],
        samples[rounds - 1]
    );
    checksum
}

fn main() {
    let rounds = if cfg!(debug_assertions) { 1 } else { 5 };
    let scale = if cfg!(debug_assertions) { 100 } else { 1 };
    let z3 = [0.5, 0.3, 0.2];
    let z2 = [0.6, 0.4];

    // 1. Three-parameter cubics: SW and PT (direct vs ThermoModel::thermo bit-exact checksum)
    for (label, kind, eos_name) in [
        ("sw", CubicKind::SchmidtWenzel, "SW"),
        ("pt", CubicKind::PatelTeja, "PT"),
    ] {
        let cubic = Cubic::new(kind, &["C1", "C2", "C3"]).unwrap();
        let tm =
            ThermoModel::init_cubic("C1,C2,C3", eos_name, CubicInitOptions::default()).unwrap();
        let iters = (40_000 / scale).max(10);

        let ck_direct = bench_ns(
            &format!("direct_cubic_{label}_3comp_thermo"),
            rounds,
            iters,
            |i| {
                let t = 280.0 + (i % 40) as f64;
                let p = 2.0e6 + (i % 25) as f64 * 2.0e5;
                let st = black_box(&cubic)
                    .prepare(black_box(t), black_box(&z3))
                    .unwrap();
                let v = st.volume(black_box(p), Phase::Vapor).unwrap();
                let mut lnf = [0.0; 3];
                let mut dt = [0.0; 3];
                let mut dp = [0.0; 3];
                let mut dn = [0.0; 9];
                st.ln_fugacity_tp_into(p, v, &mut lnf).unwrap();
                st.fugacity_derivatives_into(v, &mut dt, &mut dp, &mut dn)
                    .unwrap();
                lnf[0] + dt[1] * 100.0 + dp[2] * 1.0e6 + dn[4]
            },
        );

        let ck_facade = bench_ns(
            &format!("thermo_model_{label}_3comp_thermo"),
            rounds,
            iters,
            |i| {
                let t = 280.0 + (i % 40) as f64;
                let p = 2.0e6 + (i % 25) as f64 * 2.0e5;
                let res = black_box(&tm)
                    .thermo(black_box(t), black_box(p), black_box(&z3), Phase::Vapor)
                    .unwrap();
                res.ln_phi[0]
                    + res.dlnphi_dt[1] * 100.0
                    + res.dlnphi_dp[2] * 1.0e6
                    + res.dlnphi_dn[4]
            },
        );
        assert_eq!(
            ck_direct.to_bits(),
            ck_facade.to_bits(),
            "{label} direct vs ThermoModel::thermo checksum mismatch"
        );

        bench_ns(
            &format!("thermo_model_{label}_3comp_pressure_tv_fvvv"),
            rounds,
            (80_000 / scale).max(10),
            |i| {
                let t = 300.0 + (i % 40) as f64;
                let v = 4.0e-4 + (i % 20) as f64 * 1.0e-5;
                let p = black_box(&tm)
                    .pressure_tv(
                        black_box(t),
                        black_box(v),
                        black_box(&z3),
                        PropertyContribution::Overall,
                    )
                    .unwrap();
                p.pressure * 1.0e-6 + p.d2p_dv2.unwrap() * 1.0e-12
            },
        );
    }

    // 2. MultiparameterIdealMixture total calorics & TV ideal Helmholtz
    let mix = MultiparameterIdealMixture::new(&["C3", "R134A"]).unwrap();
    let tm_mix = ThermoModel::init_multiparameter("C3,R134A", "NIST_MEOS_MIX", "DEFAULT").unwrap();
    let mix_iters = (20_000 / scale).max(10);

    let ck_mix_direct = bench_ns("direct_meos_mix_total_tp", rounds, mix_iters, |i| {
        let t = 320.0 + (i % 30) as f64;
        let p = 4.0e5 + (i % 20) as f64 * 1.0e4;
        let st = black_box(&mix)
            .total_tp(black_box(t), black_box(p), black_box(&z2), Phase::Vapor)
            .unwrap();
        st.enthalpy * 1.0e-3 + st.entropy + st.volume * 1.0e3 + st.enthalpy_dn[0] * 1.0e-3
    });
    let ck_mix_facade = bench_ns("thermo_model_meos_mix_calorics", rounds, mix_iters, |i| {
        let t = 320.0 + (i % 30) as f64;
        let p = 4.0e5 + (i % 20) as f64 * 1.0e4;
        let h = black_box(&tm_mix)
            .enthalpy(
                black_box(t),
                black_box(p),
                black_box(&z2),
                Phase::Vapor,
                false,
            )
            .unwrap();
        let s = black_box(&tm_mix)
            .entropy(
                black_box(t),
                black_box(p),
                black_box(&z2),
                Phase::Vapor,
                false,
            )
            .unwrap();
        let v = black_box(&tm_mix)
            .specific_volume(black_box(t), black_box(p), black_box(&z2), Phase::Vapor)
            .unwrap();
        h.value * 1.0e-3 + s.value + v.value * 1.0e3 + h.dn[0] * 1.0e-3
    });
    assert!(
        (ck_mix_direct - ck_mix_facade).abs() <= 1e-9 * ck_mix_direct.abs().max(1.0),
        "meos_mix direct vs ThermoModel checksum mismatch: {ck_mix_direct} vs {ck_mix_facade}"
    );

    // Selective residual-only & scalar volume facade paths vs direct residual_tp
    let ck_mix_vol_res = bench_ns(
        "direct_meos_mix_residual_tp_volume",
        rounds,
        mix_iters,
        |i| {
            let t = 320.0 + (i % 30) as f64;
            let p = 4.0e5 + (i % 20) as f64 * 1.0e4;
            let st = black_box(&mix)
                .residual_tp(black_box(t), black_box(p), black_box(&z2), Phase::Vapor)
                .unwrap();
            st.compressibility_factor * thermopack_rs::R * t / p
        },
    );
    let ck_mix_vol_tm = bench_ns(
        "thermo_model_meos_mix_volume_scalar",
        rounds,
        mix_iters,
        |i| {
            let t = 320.0 + (i % 30) as f64;
            let p = 4.0e5 + (i % 20) as f64 * 1.0e4;
            black_box(&tm_mix)
                .volume_tp_value(black_box(t), black_box(p), black_box(&z2), Phase::Vapor)
                .unwrap()
        },
    );
    assert!(
        (ck_mix_vol_res - ck_mix_vol_tm).abs() <= 1e-12 * ck_mix_vol_res.abs().max(1.0),
        "meos_mix volume checksum mismatch: {ck_mix_vol_res} vs {ck_mix_vol_tm}"
    );

    let ck_mix_fug_res = bench_ns(
        "direct_meos_mix_residual_tp_fugacity",
        rounds,
        mix_iters,
        |i| {
            let t = 320.0 + (i % 30) as f64;
            let p = 4.0e5 + (i % 20) as f64 * 1.0e4;
            let st = black_box(&mix)
                .residual_tp(black_box(t), black_box(p), black_box(&z2), Phase::Vapor)
                .unwrap();
            st.ln_fugacity_coefficients[0] + st.ln_fugacity_coefficients_dt[1] * 100.0
        },
    );
    let ck_mix_fug_tm = bench_ns("thermo_model_meos_mix_thermo", rounds, mix_iters, |i| {
        let t = 320.0 + (i % 30) as f64;
        let p = 4.0e5 + (i % 20) as f64 * 1.0e4;
        let th = black_box(&tm_mix)
            .thermo(black_box(t), black_box(p), black_box(&z2), Phase::Vapor)
            .unwrap();
        th.ln_phi[0] + th.dlnphi_dt[1] * 100.0
    });
    assert!(
        (ck_mix_fug_res - ck_mix_fug_tm).abs() <= 1e-12 * ck_mix_fug_res.abs().max(1.0),
        "meos_mix thermo checksum mismatch: {ck_mix_fug_res} vs {ck_mix_fug_tm}"
    );

    let ck_mix_hres_direct = bench_ns(
        "direct_meos_mix_residual_tp_enthalpy",
        rounds,
        mix_iters,
        |i| {
            let t = 320.0 + (i % 30) as f64;
            let p = 4.0e5 + (i % 20) as f64 * 1.0e4;
            let st = black_box(&mix)
                .residual_tp(black_box(t), black_box(p), black_box(&z2), Phase::Vapor)
                .unwrap();
            st.residual_enthalpy * 1.0e-3 + st.residual_enthalpy_dt
        },
    );
    let ck_mix_hres_tm = bench_ns(
        "thermo_model_meos_mix_residual_enthalpy",
        rounds,
        mix_iters,
        |i| {
            let t = 320.0 + (i % 30) as f64;
            let p = 4.0e5 + (i % 20) as f64 * 1.0e4;
            let h = black_box(&tm_mix)
                .enthalpy(
                    black_box(t),
                    black_box(p),
                    black_box(&z2),
                    Phase::Vapor,
                    true,
                )
                .unwrap();
            h.value * 1.0e-3 + h.dt
        },
    );
    assert!(
        (ck_mix_hres_direct - ck_mix_hres_tm).abs() <= 1e-12 * ck_mix_hres_direct.abs().max(1.0),
        "meos_mix residual enthalpy checksum mismatch: {ck_mix_hres_direct} vs {ck_mix_hres_tm}"
    );

    let ck_fid_direct = bench_ns(
        "direct_meos_mix_fideal_tv",
        rounds,
        (50_000 / scale).max(10),
        |i| {
            let t = 320.0 + (i % 30) as f64;
            let v = 3.5e-3 + (i % 20) as f64 * 5.0e-5;
            let f = black_box(&mix)
                .ideal_helmholtz_tv(black_box(t), black_box(v), black_box(&z2))
                .unwrap();
            f.f + f.f_t * 10.0 + f.f_n[0]
        },
    );
    let ck_fid_facade = bench_ns(
        "thermo_model_meos_mix_fideal_tv",
        rounds,
        (50_000 / scale).max(10),
        |i| {
            let t = 320.0 + (i % 30) as f64;
            let v = 3.5e-3 + (i % 20) as f64 * 5.0e-5;
            let f = black_box(&tm_mix)
                .fideal_ne_tv(black_box(t), black_box(v), black_box(&z2))
                .unwrap();
            f.f + f.f_t * 10.0 + f.f_n[0]
        },
    );
    assert_eq!(
        ck_fid_direct.to_bits(),
        ck_fid_facade.to_bits(),
        "meos_mix Fideal direct vs ThermoModel checksum mismatch"
    );

    // 3. MBWR completion: TP flash, PH flash, stable_density, equilibrium speed of sound, F_VVV
    let mbwr = MbwrFluid::new(MbwrKind::Mbwr32, "C1").unwrap();
    let crit_c1 = mbwr.mbwr().source_density_parameters().unwrap();
    let tm_mbwr = ThermoModel::init_multiparameter("C1", "MBWR32", "DEFAULT").unwrap();

    bench_ns(
        "mbwr32_c1_tp_flash_and_sound",
        rounds,
        (10_000 / scale).max(10),
        |i| {
            let t = 220.0 + (i % 40) as f64;
            let p = 2.0e6 + (i % 20) as f64 * 1.0e5;
            let fl = black_box(&mbwr)
                .tp_flash(black_box(t), black_box(p))
                .unwrap();
            black_box(&mbwr).equilibrium_speed_of_sound(&fl).unwrap()
        },
    );

    let fl_2p = mbwr.saturated_flash(150.0, 0.4).unwrap();
    let p_2p = fl_2p.pressure;
    let h_2p = mbwr.equilibrium_properties(&fl_2p).unwrap().enthalpy;
    bench_ns(
        "mbwr32_c1_ph_flash_2phase",
        rounds,
        (2_000 / scale).max(10),
        |i| {
            let dh = (i % 10) as f64 * 10.0;
            let fl = black_box(&mbwr)
                .ph_flash(black_box(p_2p), black_box(h_2p + dh))
                .unwrap();
            fl.temperature + fl.vapor_fraction * 100.0
        },
    );

    bench_ns(
        "mbwr32_c1_stable_density_si",
        rounds,
        (10_000 / scale).max(10),
        |i| {
            let t = 140.0 + (i % 30) as f64;
            let p = 1.0e6 + (i % 20) as f64 * 5.0e4;
            black_box(mbwr.mbwr())
                .stable_density(black_box(t), black_box(p), crit_c1)
                .unwrap()
                .density
        },
    );

    // 4. PeTS completion: dispersion + hard_sphere + 2-phase speed of sound + F_VVV
    let pets = Pets::new().unwrap();
    let tm_pets = ThermoModel::init_pets(None).unwrap();
    bench_ns(
        "pets_dispersion_and_hs_tvn",
        rounds,
        (50_000 / scale).max(10),
        |i| {
            let t = 150.0 + (i % 40) as f64;
            let v = 1.0e-3 + (i % 20) as f64 * 5.0e-5;
            let d = black_box(&pets)
                .dispersion_tvn(black_box(t), black_box(v), 1.0)
                .unwrap();
            let hs = black_box(&pets)
                .hard_sphere_tvn(black_box(t), black_box(v), 1.0)
                .unwrap();
            d.value + hs.value + d.dv * 1.0e-3
        },
    );

    let pets_2p = pets.saturated_flash(115.0, 0.35).unwrap();
    bench_ns(
        "pets_2phase_equilibrium_sound",
        rounds,
        (20_000 / scale).max(10),
        |_| {
            black_box(&pets)
                .equilibrium_speed_of_sound(black_box(&pets_2p))
                .unwrap()
        },
    );

    // 5. Analytic non-cubic F_VVV (direct vs ThermoModel::fres_vvv_tv bit-exact where available)
    let fvvv_iters = (40_000 / scale).max(10);

    let meos_c3 = Multiparameter::new("C3").unwrap();
    let tm_meos = ThermoModel::init_multiparameter("C3", "NIST_MEOS", "DEFAULT").unwrap();
    let ck_meos_dir = bench_ns("direct_meos_c3_fres_vvv", rounds, fvvv_iters, |i| {
        let t = 310.0 + (i % 30) as f64;
        let v = 3.5e-3 + (i % 20) as f64 * 5.0e-5;
        black_box(&meos_c3)
            .fres_vvv(black_box(t), black_box(v), 1.0)
            .unwrap()
            * 1.0e-12
    });
    let ck_meos_tm = bench_ns("thermo_model_meos_c3_fres_vvv", rounds, fvvv_iters, |i| {
        let t = 310.0 + (i % 30) as f64;
        let v = 3.5e-3 + (i % 20) as f64 * 5.0e-5;
        black_box(&tm_meos)
            .fres_vvv_tv(black_box(t), black_box(v), black_box(&[1.0]))
            .unwrap()
            * 1.0e-12
    });
    assert_eq!(ck_meos_dir.to_bits(), ck_meos_tm.to_bits());

    let ck_mbwr_dir = bench_ns("direct_mbwr32_c1_fres_vvv", rounds, fvvv_iters, |i| {
        let t = 220.0 + (i % 30) as f64;
        let v = 1.2e-3 + (i % 20) as f64 * 2.0e-5;
        black_box(&mbwr)
            .fres_vvv(black_box(t), black_box(v), 1.0)
            .unwrap()
            * 1.0e-12
    });
    let ck_mbwr_tm = bench_ns("thermo_model_mbwr32_c1_fres_vvv", rounds, fvvv_iters, |i| {
        let t = 220.0 + (i % 30) as f64;
        let v = 1.2e-3 + (i % 20) as f64 * 2.0e-5;
        black_box(&tm_mbwr)
            .fres_vvv_tv(black_box(t), black_box(v), black_box(&[1.0]))
            .unwrap()
            * 1.0e-12
    });
    assert_eq!(ck_mbwr_dir.to_bits(), ck_mbwr_tm.to_bits());

    let ck_pets_dir = bench_ns("direct_pets_fres_vvv", rounds, fvvv_iters, |i| {
        let t = 150.0 + (i % 30) as f64;
        let v = 1.2e-3 + (i % 20) as f64 * 2.0e-5;
        black_box(&pets)
            .fres_vvv(black_box(t), black_box(v), 1.0)
            .unwrap()
            * 1.0e-12
    });
    let ck_pets_tm = bench_ns("thermo_model_pets_fres_vvv", rounds, fvvv_iters, |i| {
        let t = 150.0 + (i % 30) as f64;
        let v = 1.2e-3 + (i % 20) as f64 * 2.0e-5;
        black_box(&tm_pets)
            .fres_vvv_tv(black_box(t), black_box(v), black_box(&[1.0]))
            .unwrap()
            * 1.0e-12
    });
    assert_eq!(ck_pets_dir.to_bits(), ck_pets_tm.to_bits());

    let assoc_iters = (15_000 / scale).max(10);
    let n_assoc = [0.7, 0.3];

    let cpa = Cpa::new(&["H2O", "C1"]).unwrap();
    let tm_cpa = ThermoModel::init_cpa("H2O,C1", Some("SRK"), None, None, None).unwrap();
    let ck_cpa_dir = bench_ns("direct_cpa_h2o_c1_fres_vvv", rounds, assoc_iters, |i| {
        let t = 340.0 + (i % 20) as f64;
        let v = 4.0e-4 + (i % 15) as f64 * 1.0e-5;
        black_box(&cpa)
            .fres_vvv(black_box(t), black_box(v), black_box(&n_assoc))
            .unwrap()
            * 1.0e-12
    });
    let ck_cpa_tm = bench_ns(
        "thermo_model_cpa_h2o_c1_fres_vvv",
        rounds,
        assoc_iters,
        |i| {
            let t = 340.0 + (i % 20) as f64;
            let v = 4.0e-4 + (i % 15) as f64 * 1.0e-5;
            black_box(&tm_cpa)
                .fres_vvv_tv(black_box(t), black_box(v), black_box(&n_assoc))
                .unwrap()
                * 1.0e-12
        },
    );
    assert_eq!(ck_cpa_dir.to_bits(), ck_cpa_tm.to_bits());

    let pcsaft = PcSaft::new(&["H2O", "C1"]).unwrap();
    let tm_pcsaft = ThermoModel::init_pcsaft("H2O,C1", None, false, false).unwrap();
    let ck_pc_dir = bench_ns("direct_pcsaft_h2o_c1_fres_vvv", rounds, assoc_iters, |i| {
        let t = 340.0 + (i % 20) as f64;
        let v = 4.0e-4 + (i % 15) as f64 * 1.0e-5;
        black_box(&pcsaft)
            .fres_vvv(black_box(t), black_box(v), black_box(&n_assoc))
            .unwrap()
            * 1.0e-12
    });
    let ck_pc_tm = bench_ns(
        "thermo_model_pcsaft_h2o_c1_fres_vvv",
        rounds,
        assoc_iters,
        |i| {
            let t = 340.0 + (i % 20) as f64;
            let v = 4.0e-4 + (i % 15) as f64 * 1.0e-5;
            black_box(&tm_pcsaft)
                .fres_vvv_tv(black_box(t), black_box(v), black_box(&n_assoc))
                .unwrap()
                * 1.0e-12
        },
    );
    assert_eq!(ck_pc_dir.to_bits(), ck_pc_tm.to_bits());

    let svm = SaftVrMie::new(&["H2O", "C1"]).unwrap();
    let tm_svm = ThermoModel::init_saftvrmie("H2O,C1", None).unwrap();
    let ck_svm_dir = bench_ns(
        "direct_saftvrmie_h2o_c1_fres_vvv",
        rounds,
        assoc_iters,
        |i| {
            let t = 340.0 + (i % 20) as f64;
            let v = 4.0e-4 + (i % 15) as f64 * 1.0e-5;
            black_box(&svm)
                .fres_vvv(black_box(t), black_box(v), black_box(&n_assoc))
                .unwrap()
                * 1.0e-12
        },
    );
    let ck_svm_tm = bench_ns(
        "thermo_model_saftvrmie_h2o_c1_fres_vvv",
        rounds,
        assoc_iters,
        |i| {
            let t = 340.0 + (i % 20) as f64;
            let v = 4.0e-4 + (i % 15) as f64 * 1.0e-5;
            black_box(&tm_svm)
                .fres_vvv_tv(black_box(t), black_box(v), black_box(&n_assoc))
                .unwrap()
                * 1.0e-12
        },
    );
    assert_eq!(ck_svm_dir.to_bits(), ck_svm_tm.to_bits());

    let tm_extcsp = ThermoModel::init_extcsp(
        "C1,C3",
        "SRK",
        "VDW",
        "CLASSIC",
        "NIST_MEOS",
        "C3",
        None,
        Some("DEFAULT"),
    )
    .unwrap();
    bench_ns(
        "thermo_model_extcsp_c1_c3_fres_vvv",
        rounds,
        assoc_iters,
        |i| {
            let t = 320.0 + (i % 20) as f64;
            let v = 5.0e-4 + (i % 15) as f64 * 1.0e-5;
            black_box(&tm_extcsp)
                .fres_vvv_tv(black_box(t), black_box(v), black_box(&z2))
                .unwrap()
                * 1.0e-12
        },
    );

    let tm_ljs_wca = ThermoModel::init_ljs(Some("WCA"), None).unwrap();
    bench_ns("thermo_model_ljs_wca_fres_vvv", rounds, fvvv_iters, |i| {
        let t = 180.0 + (i % 20) as f64;
        let v = 8.0e-4 + (i % 15) as f64 * 2.0e-5;
        black_box(&tm_ljs_wca)
            .fres_vvv_tv(black_box(t), black_box(v), black_box(&[1.0]))
            .unwrap()
            * 1.0e-12
    });

    let tm_ljs_uv = ThermoModel::init_ljs(Some("UV"), None).unwrap();
    bench_ns("thermo_model_ljs_uv_fres_vvv", rounds, fvvv_iters, |i| {
        let t = 180.0 + (i % 20) as f64;
        let v = 8.0e-4 + (i % 15) as f64 * 2.0e-5;
        black_box(&tm_ljs_uv)
            .fres_vvv_tv(black_box(t), black_box(v), black_box(&[1.0]))
            .unwrap()
            * 1.0e-12
    });
}
