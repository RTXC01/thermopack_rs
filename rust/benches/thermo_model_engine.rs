use std::{hint::black_box, time::Instant};
use thermopack_rs::eosdata::{PhaseFlag, PropertyContribution};
use thermopack_rs::state_functions::StateSpec;
use thermopack_rs::thermo_model::{CubicInitOptions, ThermoModel, TwoPhaseState};
use thermopack_rs::{Cubic, CubicKind, Phase};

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

    // 1. Direct Cubic vs generic ThermoModel::thermo and scalar volume (PR C1,C2,C3)
    let cubic = Cubic::new(CubicKind::PengRobinson, &["C1", "C2", "C3"]).unwrap();
    let tm_pr = ThermoModel::from_eos(cubic.clone()).unwrap();

    let thermo_iters = (50_000 / scale).max(10);
    let ck_direct_stack = bench_ns(
        "direct_cubic_pr_3comp_thermo_stack",
        rounds,
        thermo_iters,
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

    let ck_direct_vec = bench_ns(
        "direct_cubic_pr_3comp_thermo_vec",
        rounds,
        thermo_iters,
        |i| {
            let t = 280.0 + (i % 40) as f64;
            let p = 2.0e6 + (i % 25) as f64 * 2.0e5;
            let st = black_box(&cubic)
                .prepare(black_box(t), black_box(&z3))
                .unwrap();
            let v = st.volume(black_box(p), Phase::Vapor).unwrap();
            let mut lnf = vec![0.0; 3];
            let mut dt = vec![0.0; 3];
            let mut dp = vec![0.0; 3];
            let mut dn = vec![0.0; 9];
            st.ln_fugacity_tp_into(p, v, &mut lnf).unwrap();
            st.fugacity_derivatives_into(v, &mut dt, &mut dp, &mut dn)
                .unwrap();
            lnf[0] + dt[1] * 100.0 + dp[2] * 1.0e6 + dn[4]
        },
    );

    let ck_facade_thermo = bench_ns("thermo_model_pr_3comp_thermo", rounds, thermo_iters, |i| {
        let t = 280.0 + (i % 40) as f64;
        let p = 2.0e6 + (i % 25) as f64 * 2.0e5;
        let res = black_box(&tm_pr)
            .thermo(black_box(t), black_box(p), black_box(&z3), Phase::Vapor)
            .unwrap();
        res.ln_phi[0] + res.dlnphi_dt[1] * 100.0 + res.dlnphi_dp[2] * 1.0e6 + res.dlnphi_dn[4]
    });
    assert_eq!(
        ck_direct_stack.to_bits(),
        ck_direct_vec.to_bits(),
        "stack vs vec direct cubic thermo checksum mismatch"
    );
    assert_eq!(
        ck_direct_stack.to_bits(),
        ck_facade_thermo.to_bits(),
        "direct vs ThermoModel::thermo checksum mismatch"
    );

    let vol_iters = (100_000 / scale).max(10);
    let ck_direct_vol = bench_ns(
        "direct_cubic_pr_3comp_volume_scalar",
        rounds,
        vol_iters,
        |i| {
            let t = 280.0 + (i % 40) as f64;
            let p = 2.0e6 + (i % 25) as f64 * 2.0e5;
            black_box(&cubic)
                .prepare(black_box(t), black_box(&z3))
                .unwrap()
                .volume(black_box(p), Phase::Vapor)
                .unwrap()
        },
    );

    let ck_facade_vol = bench_ns(
        "thermo_model_pr_3comp_volume_scalar",
        rounds,
        vol_iters,
        |i| {
            let t = 280.0 + (i % 40) as f64;
            let p = 2.0e6 + (i % 25) as f64 * 2.0e5;
            black_box(&tm_pr)
                .volume_tp_value(black_box(t), black_box(p), black_box(&z3), Phase::Vapor)
                .unwrap()
        },
    );
    assert_eq!(
        ck_direct_vol.to_bits(),
        ck_facade_vol.to_bits(),
        "direct vs ThermoModel::volume_tp_value checksum mismatch"
    );

    bench_ns(
        "thermo_model_pr_3comp_enthalpy",
        rounds,
        (50_000 / scale).max(10),
        |i| {
            let t = 280.0 + (i % 40) as f64;
            let p = 2.0e6 + (i % 25) as f64 * 2.0e5;
            let h = black_box(&tm_pr)
                .enthalpy(
                    black_box(t),
                    black_box(p),
                    black_box(&z3),
                    Phase::Vapor,
                    false,
                )
                .unwrap();
            h.value + h.dt
        },
    );

    bench_ns(
        "thermo_model_pr_3comp_speed_of_sound",
        rounds,
        (50_000 / scale).max(10),
        |i| {
            let t = 280.0 + (i % 40) as f64;
            let p = 2.0e6 + (i % 25) as f64 * 2.0e5;
            black_box(&tm_pr)
                .single_phase_speed_of_sound(
                    black_box(t),
                    black_box(p),
                    black_box(&z3),
                    Phase::Vapor,
                )
                .unwrap()
        },
    );

    // 2. TV pressure & Fres (SRK C1,CO2)
    let tm_srk = ThermoModel::init_cubic("C1,CO2", "SRK", CubicInitOptions::default()).unwrap();
    bench_ns(
        "thermo_model_srk_2comp_pressure_tv",
        rounds,
        (100_000 / scale).max(10),
        |i| {
            let t = 300.0 + (i % 40) as f64;
            let v = 3.5e-4 + (i % 20) as f64 * 1.0e-5;
            let res = black_box(&tm_srk)
                .pressure_tv(
                    black_box(t),
                    black_box(v),
                    black_box(&z2),
                    PropertyContribution::Overall,
                )
                .unwrap();
            res.pressure * 1.0e-6 + res.dp_dt * 1.0e-3
        },
    );

    // 3. IdealEos through ThermoModel
    let tm_ideal = ThermoModel::init_ideal("C1,N2,CO2", None).unwrap();
    bench_ns(
        "thermo_model_ideal_3comp_speed_of_sound",
        rounds,
        (200_000 / scale).max(10),
        |i| {
            let t = 280.0 + (i % 50) as f64;
            black_box(&tm_ideal)
                .single_phase_speed_of_sound(black_box(t), 1.0e6, black_box(&z3), Phase::Vapor)
                .unwrap()
        },
    );

    // 4. Non-cubic families through ThermoModel
    let tm_cpa = ThermoModel::init_cpa("H2O,C1", Some("SRK"), None, None, None).unwrap();
    bench_ns(
        "thermo_model_cpa_2comp_fres_tv",
        rounds,
        (20_000 / scale).max(10),
        |i| {
            let t = 310.0 + (i % 30) as f64;
            let v = 5.0e-4 + (i % 20) as f64 * 1.0e-5;
            let h = black_box(&tm_cpa)
                .fres_tv(black_box(t), black_box(v), black_box(&[0.8, 0.2]))
                .unwrap();
            h.f + h.f_v * 1.0e-4
        },
    );

    let tm_pcsaft = ThermoModel::init_pcsaft("C1,NC6", None, false, false).unwrap();
    bench_ns(
        "thermo_model_pcsaft_2comp_fres_tv",
        rounds,
        (20_000 / scale).max(10),
        |i| {
            let t = 310.0 + (i % 30) as f64;
            let v = 5.0e-4 + (i % 20) as f64 * 1.0e-5;
            let h = black_box(&tm_pcsaft)
                .fres_tv(black_box(t), black_box(v), black_box(&[0.4, 0.6]))
                .unwrap();
            h.f + h.f_v * 1.0e-4
        },
    );

    let tm_meos = ThermoModel::init_multiparameter("C3", "NIST_MEOS", "DEFAULT").unwrap();
    bench_ns(
        "thermo_model_meos_c3_speed_of_sound_tv",
        rounds,
        (50_000 / scale).max(10),
        |i| {
            let t = 310.0 + (i % 40) as f64;
            let v = 3.5e-3 + (i % 20) as f64 * 5.0e-5;
            black_box(&tm_meos)
                .speed_of_sound_tv(black_box(t), black_box(v), black_box(&[1.0]))
                .unwrap()
        },
    );

    // 5. Two-phase state_functions & two_phase_speed_of_sound (PR C1,C3,NC5)
    let tm_2ph = ThermoModel::init_cubic("C1,C3,NC5", "PR", CubicInitOptions::default()).unwrap();
    let flash = tm_2ph
        .eos()
        .as_cubic()
        .unwrap()
        .tp_flash(260.0, 2.5e6, &z3)
        .unwrap();
    let state = TwoPhaseState::from_flash(&flash);
    assert_eq!(state.phase, PhaseFlag::TwoPhase);

    bench_ns(
        "state_functions_pr_3comp_sv_matrix",
        rounds,
        (20_000 / scale).max(10),
        |i| {
            let shift = (i % 10) as f64 * 1.0e-3;
            let sys = black_box(&tm_2ph)
                .get_state_func_matrix(
                    black_box(&state),
                    StateSpec::Sv,
                    [-40.0 + shift, 5.0e-4],
                    false,
                )
                .unwrap();
            sys.rhs[0] + sys.matrix[0]
        },
    );

    bench_ns(
        "speed_of_sound_pr_3comp_two_phase",
        rounds,
        (20_000 / scale).max(10),
        |_| {
            black_box(&tm_2ph)
                .two_phase_speed_of_sound(black_box(&state))
                .unwrap()
        },
    );

    // 6. Consistency diagnostics (SRK C1,CO2,NC4)
    let tm_cons =
        ThermoModel::init_cubic("C1,CO2,NC4", "SRK", CubicInitOptions::default()).unwrap();
    bench_ns(
        "consistency_srk_3comp",
        rounds,
        (5_000 / scale).max(10),
        |i| {
            let t = 310.0 + (i % 20) as f64;
            let p = 3.0e6 + (i % 15) as f64 * 1.0e5;
            let rep = black_box(&tm_cons)
                .consistency(black_box(t), black_box(p), black_box(&z3), Phase::Vapor)
                .unwrap();
            rep.max_identity_residual() + rep.max_numerical_residual()
        },
    );
}
