"""Validate PR 7 unified thermodynamic model engine (ThermoEos, ThermoModel,
eosdata, eoslibinit, eos, eostv, ideal_eos, state_functions, speed_of_sound,
consistency, thermo_utils) against live exact-source Fortran."""
import argparse
import csv
import hashlib
import json
import math
import os
from pathlib import Path
import shutil
import subprocess
import tempfile

ROOT = Path(__file__).resolve().parents[2]
FIXTURE = ROOT / "tests/fixtures/thermo_model_engine.csv"
PROBE = Path(__file__).with_name("thermo_model_engine_probe.f90")

EXPECTED_TAGS = {
    "EOSDATA": "EOSDATA",
    "TP_MODEL": "TP_MODEL",
    "TV_MODEL": "TV_MODEL",
    "STATE_FUNCS": "STATE_FUNCS",
    "STATE_MATRIX": "STATE_MATRIX",
    "SOLID_SOS": "SOLID_SOS",
    "CONSISTENCY": "CONSISTENCY",
    "THERMO_UTILS": "THERMO_UTILS",
}


def _fmt_vec(vals):
    return " ".join(repr(float(v)) for v in vals)


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def cases():
    """Yield (case_id, category, expected_count, stdin_text) tuples."""

    def header(mode, init_kind, comps, eos, mix, alpha, ref, extra1, extra2, nc, phase_flag):
        return [
            mode,
            init_kind,
            comps,
            eos,
            mix,
            alpha,
            ref,
            extra1,
            extra2,
            f"{nc} {phase_flag}",
        ]

    # ---- 1. EOSDATA (eosdata.f90 metadata + classifiers) ----
    for label in [
        "SRK", "PR", "VDW", "CPA-SRK", "CPA-PR", "PC-SAFT", "SPC-SAFT",
        "PCP-SAFT", "SPCP-SAFT", "SAFT-VR-MIE", "LK", "CSP-SRK", "CSP-PR",
        "NIST_MEOS", "LJ_MEOS", "LJTS_MEOS", "MBWR19", "MBWR32",
        "PETS", "LJS-BH", "LJS-WCA", "LJS-UV", "LJS-UF", "LJ-UF", "IDEAL",
    ]:
        yield (f"eosdata|{label}", "EOSDATA", 5, f"EOSDATA\n{label}\n")

    # ---- 2. TP_MODEL (eos.f90 + ideal_eos + eoslibinit across all families) ----
    def tp_case(cid, init_kind, comps, eos, mix, alpha, ref, extra1, extra2, phase_flag, t, p, z):
        nc = len(z)
        gamma_count = (nc - 1) * (nc - 1) if nc >= 2 else 0
        count = nc * nc + gamma_count + 7 * nc + 41
        lines = header("TP_MODEL", init_kind, comps, eos, mix, alpha, ref, extra1, extra2, nc, phase_flag)
        lines += [f"{t!r} {p!r}", _fmt_vec(z)]
        return (cid, "TP_MODEL", count, "\n".join(lines) + "\n")

    # Phase flags: 1=LIQPH, 2=VAPPH, 3=MINGIBBSPH
    yield tp_case("tp|ideal|C1,N2,CO2|2|310|2e6|0.5,0.3,0.2", "ideal", "C1,N2,CO2", "IDEAL", "VDW", "Classic", "DEFAULT", "", "", 2, 310.0, 2.0e6, [0.5, 0.3, 0.2])
    yield tp_case("tp|ideal|H2,CO2|2|280|5e5|0.7,0.3", "ideal", "H2,CO2", "IDEAL", "VDW", "Classic", "DEFAULT", "", "", 2, 280.0, 5.0e5, [0.7, 0.3])
    yield tp_case("tp|cubic|C1,CO2,NC4|SRK|VDW|Classic|DEFAULT|2|320|4e6|0.5,0.3,0.2", "cubic", "C1,CO2,NC4", "SRK", "VDW", "Classic", "DEFAULT", "", "", 2, 320.0, 4.0e6, [0.5, 0.3, 0.2])
    yield tp_case("tp|cubic|C1,C2,C3|PR|VDW|Classic|DEFAULT|3|250|6e6|0.4,0.3,0.3", "cubic", "C1,C2,C3", "PR", "VDW", "Classic", "DEFAULT", "", "", 3, 250.0, 6.0e6, [0.4, 0.3, 0.3])
    yield tp_case("tp|cubic|C1,C2,C3|PR|VDW|Classic|DEFAULT|1|220|8e6|0.2,0.3,0.5", "cubic", "C1,C2,C3", "PR", "VDW", "Classic", "DEFAULT", "", "", 1, 220.0, 8.0e6, [0.2, 0.3, 0.5])
    yield tp_case("tp|tcpr|CO2,H2O|tcPR|VDW|Twu|DEFAULT|1|310|5e6|0.05,0.95", "tcpr", "CO2,H2O", "tcPR", "VDW", "Twu", "DEFAULT", "", "", 1, 310.0, 5.0e6, [0.05, 0.95])
    yield tp_case("tp|qcubic|H2,N2|SRK|VDW|Quantum|DEFAULT|2|150|3e6|0.6,0.4", "quantum_cubic", "H2,N2", "SRK", "VDW", "Quantum", "DEFAULT", "", "", 2, 150.0, 3.0e6, [0.6, 0.4])
    yield tp_case("tp|cpa|H2O,C1|SRK|VDW|Classic|DEFAULT|1|310|5e6|0.95,0.05", "cpa", "H2O,C1", "SRK", "VDW", "Classic", "DEFAULT", "", "", 1, 310.0, 5.0e6, [0.95, 0.05])
    yield tp_case("tp|pcsaft|C1,NC6|PC-SAFT|VDW|Classic|DEFAULT|1|310|6e6|0.3,0.7", "pcsaft", "C1,NC6", "PC-SAFT", "VDW", "Classic", "DEFAULT", "", "", 1, 310.0, 6.0e6, [0.3, 0.7])
    yield tp_case("tp|saftvrmie|C1,CO2|SAFT-VR-MIE|VDW|Classic|DEFAULT|2|320|3e6|0.6,0.4", "saftvrmie", "C1,CO2", "SAFT-VR-MIE", "VDW", "Classic", "DEFAULT", "", "", 2, 320.0, 3.0e6, [0.6, 0.4])
    yield tp_case("tp|lk|C1,C3|LK|VDW|Classic|DEFAULT|2|340|3e6|0.7,0.3", "lk", "C1,C3", "LK", "VDW", "Classic", "DEFAULT", "", "", 2, 340.0, 3.0e6, [0.7, 0.3])
    yield tp_case("tp|extcsp|C1,C3|SRK|VDW|Classic|DEFAULT|NIST_MEOS|C3|2|330|3e6|0.7,0.3", "extcsp", "C1,C3", "SRK", "VDW", "Classic", "DEFAULT", "NIST_MEOS", "C3", 2, 330.0, 3.0e6, [0.7, 0.3])
    yield tp_case("tp|meos|C3|NIST_MEOS|VDW|Classic|DEFAULT|2|330|5e5|1.0", "multiparameter", "C3", "NIST_MEOS", "VDW", "Classic", "DEFAULT", "", "", 2, 330.0, 5.0e5, [1.0])
    yield tp_case("tp|mbwr32|C1|MBWR32|VDW|Classic|DEFAULT|2|250|3e6|1.0", "multiparameter", "C1", "MBWR32", "VDW", "Classic", "DEFAULT", "", "", 2, 250.0, 3.0e6, [1.0])
    yield tp_case("tp|pets|AR|PETS|VDW|Classic|DEFAULT|2|200|1e6|1.0", "pets", "AR", "PETS", "VDW", "Classic", "DEFAULT", "", "", 2, 200.0, 1.0e6, [1.0])
    yield tp_case("tp|ljs|AR|WCA|VDW|Classic|DEFAULT|2|220|1e6|1.0", "ljs", "AR", "WCA", "VDW", "Classic", "DEFAULT", "", "", 2, 220.0, 1.0e6, [1.0])
    yield tp_case("tp|ljs|AR|BH|VDW|Classic|DEFAULT|2|220|1e6|1.0", "ljs", "AR", "BH", "VDW", "Classic", "DEFAULT", "", "", 2, 220.0, 1.0e6, [1.0])
    yield tp_case("tp|ljs|AR|UV|VDW|Classic|DEFAULT|2|220|1e6|1.0", "ljs", "AR", "UV", "VDW", "Classic", "DEFAULT", "", "", 2, 220.0, 1.0e6, [1.0])
    yield tp_case("tp|thermo|C1,N2|SRK|VDW|Classic|DEFAULT|2|300|2e6|0.8,0.2", "thermo", "C1,N2", "SRK", "VDW", "Classic", "DEFAULT", "", "", 2, 300.0, 2.0e6, [0.8, 0.2])

    # ---- 3. TV_MODEL (eostv.f90 full suite across TV-capable families) ----
    def tv_case(cid, init_kind, comps, eos, mix, alpha, ref, extra1, extra2, t, v, n_mol):
        nc = len(n_mol)
        count = 2 * nc * nc + 17 * nc + 36
        lines = header("TV_MODEL", init_kind, comps, eos, mix, alpha, ref, extra1, extra2, nc, 0)
        lines += [f"{t!r} {v!r}", _fmt_vec(n_mol)]
        return (cid, "TV_MODEL", count, "\n".join(lines) + "\n")

    yield tv_case("tv|ideal|C1,N2|300|2e-3|0.6,0.4", "ideal", "C1,N2", "IDEAL", "VDW", "Classic", "DEFAULT", "", "", 300.0, 2.0e-3, [0.6, 0.4])
    yield tv_case("tv|cubic|C1,CO2|SRK|320|4e-4|0.6,0.4", "cubic", "C1,CO2", "SRK", "VDW", "Classic", "DEFAULT", "", "", 320.0, 4.0e-4, [0.6, 0.4])
    yield tv_case("tv|cubic|C1,C2,C3|PR|290|5e-4|0.5,0.3,0.2", "cubic", "C1,C2,C3", "PR", "VDW", "Classic", "DEFAULT", "", "", 290.0, 5.0e-4, [0.5, 0.3, 0.2])
    yield tv_case("tv|cpa|H2O,C1|SRK|340|8e-4|0.3,0.7", "cpa", "H2O,C1", "SRK", "VDW", "Classic", "DEFAULT", "", "", 340.0, 8.0e-4, [0.3, 0.7])
    yield tv_case("tv|pcsaft|C1,NC6|PC-SAFT|330|6e-4|0.5,0.5", "pcsaft", "C1,NC6", "PC-SAFT", "VDW", "Classic", "DEFAULT", "", "", 330.0, 6.0e-4, [0.5, 0.5])
    yield tv_case("tv|saftvrmie|C1,CO2|SAFT-VR-MIE|320|5e-4|0.6,0.4", "saftvrmie", "C1,CO2", "SAFT-VR-MIE", "VDW", "Classic", "DEFAULT", "", "", 320.0, 5.0e-4, [0.6, 0.4])
    yield tv_case("tv|extcsp|C1,C3|SRK|NIST_MEOS|C3|330|8e-4|0.7,0.3", "extcsp", "C1,C3", "SRK", "VDW", "Classic", "DEFAULT", "NIST_MEOS", "C3", 330.0, 8.0e-4, [0.7, 0.3])
    yield tv_case("tv|meos|C3|NIST_MEOS|330|4e-3|1.0", "multiparameter", "C3", "NIST_MEOS", "VDW", "Classic", "DEFAULT", "", "", 330.0, 4.0e-3, [1.0])
    yield tv_case("tv|mbwr32|C1|MBWR32|250|6e-4|1.0", "multiparameter", "C1", "MBWR32", "VDW", "Classic", "DEFAULT", "", "", 250.0, 6.0e-4, [1.0])
    yield tv_case("tv|pets|AR|PETS|200|1.5e-3|1.0", "pets", "AR", "PETS", "VDW", "Classic", "DEFAULT", "", "", 200.0, 1.5e-3, [1.0])
    yield tv_case("tv|ljs|AR|WCA|220|1.5e-3|1.0", "ljs", "AR", "WCA", "VDW", "Classic", "DEFAULT", "", "", 220.0, 1.5e-3, [1.0])
    yield tv_case("tv|ljs|AR|UV|220|1.5e-3|1.0", "ljs", "AR", "UV", "VDW", "Classic", "DEFAULT", "", "", 220.0, 1.5e-3, [1.0])

    # ---- 4. STATE_FUNCS (two-phase state_functions + twoPhase* + twoPhaseSpeedOfSound) ----
    def state_funcs_case(cid, init_kind, comps, eos, mix, alpha, ref, t, p, z):
        nc = len(z)
        dim_s = nc + 2
        count = dim_s * dim_s + 2 * dim_s + 4 * nc + 23
        lines = header("STATE_FUNCS", init_kind, comps, eos, mix, alpha, ref, "", "", nc, 0)
        lines += [f"{t!r} {p!r}", _fmt_vec(z)]
        return (cid, "STATE_FUNCS", count, "\n".join(lines) + "\n")

    yield state_funcs_case("state_funcs|PR|C1,C3,NC5|260|2.5e6|0.5,0.3,0.2", "cubic", "C1,C3,NC5", "PR", "VDW", "Classic", "DEFAULT", 260.0, 2.5e6, [0.5, 0.3, 0.2])
    yield state_funcs_case("state_funcs|SRK|C1,CO2|230|3.0e6|0.5,0.5", "cubic", "C1,CO2", "SRK", "VDW", "Classic", "DEFAULT", 230.0, 3.0e6, [0.5, 0.5])
    yield state_funcs_case("state_funcs|CPA-SRK|C1,H2O|320|5.0e6|0.5,0.5", "cpa", "C1,H2O", "SRK", "VDW", "Classic", "DEFAULT", 320.0, 5.0e6, [0.5, 0.5])

    # ---- 5. STATE_MATRIX (all 8 Michelsen state specs + simpleMatrix=.true.) ----
    def state_mat_case(cid, spec, mode_str, v1, v2):
        nc = 3
        dim_s = nc if spec == "TP" else (nc + 2 if spec in ("UV", "SV") else nc + 1)
        count = 2 + 2 * nc + 2 * dim_s + dim_s * dim_s
        lines = header("STATE_MATRIX", "cubic", "C1,C3,NC5", "PR", "VDW", "Classic", "DEFAULT", spec, mode_str, nc, 0)
        lines += [f"{260.0!r} {2.5e6!r} {v1!r} {v2!r}", _fmt_vec([0.5, 0.3, 0.2])]
        return (cid, "STATE_MATRIX", count, "\n".join(lines) + "\n")

    for spec, v1, v2 in [
        ("TP", 0.0, 0.0),
        ("PH", -12000.0, 0.0),
        ("PS", -40.0, 0.0),
        ("UV", -14000.0, 5.0e-4),
        ("TV", 5.0e-4, 0.0),
        ("PV", 5.0e-4, 0.0),
        ("SV", -40.0, 5.0e-4),
        ("TH", -12000.0, 0.0),
    ]:
        yield state_mat_case(f"state_mat|PR|C1,C3,NC5|{spec}|full", spec, "full", v1, v2)
    yield state_mat_case("state_mat|PR|C1,C3,NC5|SV|simple", "SV", "simple", -40.0, 5.0e-4)
    yield state_mat_case("state_mat|PR|C1,C3,NC5|PH|simple", "PH", "simple", -12000.0, 0.0)

    # ---- 6. SOLID_SOS (speed_of_sound::solidSpeedOfSound baseline parity) ----
    def solid_sos_case(cid, comps, eos, solid_comp, phase_flag, t, p, beta_f, z, xf, xs):
        lines = header("SOLID_SOS", "cubic", comps, eos, "VDW", "Classic", "DEFAULT", solid_comp, "", len(z), phase_flag)
        lines += [f"{t!r} {p!r} {beta_f!r}", _fmt_vec(z), _fmt_vec(xf), _fmt_vec(xs)]
        return (cid, "SOLID_SOS", 1, "\n".join(lines) + "\n")

    yield solid_sos_case("solid_sos|CO2,N2|PR|CO2|2|205|2e6", "CO2,N2", "PR", "CO2", 2, 205.0, 2.0e6, 2.0 / 3.0, [0.9, 0.1], [0.85, 0.15], [1.0, 0.0])
    yield solid_sos_case("solid_sos|CO2,H2O|SRK|H2O|1|260|1e6", "CO2,H2O", "SRK", "H2O", 1, 260.0, 1.0e6, 0.8, [0.1, 0.9], [0.125, 0.875], [0.0, 1.0])

    # ---- 7. CONSISTENCY (consistency.f90) ----
    def cons_case(cid, init_kind, comps, eos, phase_flag, t, p, z):
        nc = len(z)
        count = 3 + 4 * nc + (nc * nc - nc) // 2 + nc * nc
        lines = header("CONSISTENCY", init_kind, comps, eos, "VDW", "Classic", "DEFAULT", "", "", nc, phase_flag)
        lines += [f"{t!r} {p!r}", _fmt_vec(z)]
        return (cid, "CONSISTENCY", count, "\n".join(lines) + "\n")

    yield cons_case("consistency|SRK|C1,CO2,NC4|2|320|4e6", "cubic", "C1,CO2,NC4", "SRK", 2, 320.0, 4.0e6, [0.5, 0.3, 0.2])
    yield cons_case("consistency|CPA-SRK|H2O,C1|1|310|5e6", "cpa", "H2O,C1", "SRK", 1, 310.0, 5.0e6, [0.95, 0.05])
    yield cons_case("consistency|PC-SAFT|C1,NC6|1|310|6e6", "pcsaft", "C1,NC6", "PC-SAFT", 1, 310.0, 6.0e6, [0.3, 0.7])
    yield cons_case("consistency|IDEAL|C1,N2|2|300|1e6", "ideal", "C1,N2", "IDEAL", 2, 300.0, 1.0e6, [0.6, 0.4])

    # ---- 8. THERMO_UTILS (guessPhase, guessPhaseTV, pseudo, water, wilsonK, predicates) ----
    def utils_case(cid, init_kind, comps, eos, t, p, v, z):
        nc = len(z)
        count = 23 + 8 * nc
        lines = header("THERMO_UTILS", init_kind, comps, eos, "VDW", "Classic", "DEFAULT", "", "", nc, 0)
        lines += [f"{t!r} {p!r} {v!r}", _fmt_vec(z)]
        return (cid, "THERMO_UTILS", count, "\n".join(lines) + "\n")

    yield utils_case("thermo_utils|SRK|C1,CO2,H2O|350|1.5e7|1.2e-4|0.5,0.3,0.2", "cubic", "C1,CO2,H2O", "SRK", 350.0, 1.5e7, 1.2e-4, [0.5, 0.3, 0.2])
    yield utils_case("thermo_utils|PR|C1,CO2|220|1.0e6|1.6e-3|0.8,0.2", "cubic", "C1,CO2", "PR", 220.0, 1.0e6, 1.6e-3, [0.8, 0.2])
    yield utils_case("thermo_utils|CPA-SRK|H2O,C1|310|5.0e6|2.2e-5|0.95,0.05", "cpa", "H2O,C1", "SRK", 310.0, 5.0e6, 2.2e-5, [0.95, 0.05])


def validate_case_definitions(all_cases):
    seen = set()
    for cid, category, expected_count, _stdin in all_cases:
        if cid in seen:
            raise RuntimeError(f"Duplicate case_id: {cid}")
        seen.add(cid)
        if category not in EXPECTED_TAGS:
            raise RuntimeError(f"Unknown category: {category}")
        if expected_count <= 0:
            raise RuntimeError(f"Invalid expected_count for {cid}: {expected_count}")


def extract_live_case_row(cid, category, expected_count, stdout):
    expected_tag = EXPECTED_TAGS[category]
    matches = []
    for line in stdout.splitlines():
        parts = line.strip().split()
        if parts and parts[0] == expected_tag:
            matches.append(parts)
    if len(matches) != 1:
        raise RuntimeError(f"{cid}: expected 1 '{expected_tag}' line, found {len(matches)} in:\n{stdout}")
    vals = matches[0][1:]
    if len(vals) != expected_count:
        raise RuntimeError(f"{cid}: expected {expected_count} values, got {len(vals)}")
    for v in vals:
        x = float(v)
        if not math.isfinite(x):
            raise RuntimeError(f"{cid}: non-finite value {v!r}")
    return expected_tag, vals


def verify_defect_pressure_res_dpdt(stdout):
    lines = [ln.strip().split() for ln in stdout.splitlines() if ln.strip().startswith("DEFECT_PRESSURE_RES_DPDT")]
    if len(lines) != 1 or len(lines[0]) != 4:
        raise RuntimeError(f"Unexpected DEFECT_PRESSURE_RES_DPDT output: {stdout!r}")
    p_res, dp_dt_fortran, dp_dt_fd = float(lines[0][1]), float(lines[0][2]), float(lines[0][3])
    if not (math.isfinite(p_res) and math.isfinite(dp_dt_fortran) and math.isfinite(dp_dt_fd)):
        raise RuntimeError("Non-finite DEFECT_PRESSURE_RES_DPDT values")
    # Fortran omits P_res / T (T = 320 K) from dPdT when contribution == PROP_RESIDUAL.
    expected_gap = p_res / 320.0
    actual_gap = dp_dt_fd - dp_dt_fortran
    if abs(expected_gap) < 1.0 or abs(actual_gap - expected_gap) > 1.0e-3 * abs(expected_gap):
        raise RuntimeError(
            f"Expected PROP_RESIDUAL dPdT gap ~= P_res/T ({expected_gap}), got {actual_gap}"
        )


RGAS_DEFAULT = 8.31446261815324


def _solve_3x3_last_component(m, rhs):
    """Independently solve a 3x3 linear system M * x = rhs via partial-pivoting elimination."""
    a = [[float(m[r][c]) for c in range(3)] + [float(rhs[r])] for r in range(3)]
    for col in range(3):
        piv = max(range(col, 3), key=lambda r: abs(a[r][col]))
        if abs(a[piv][col]) <= 0.0 or not math.isfinite(a[piv][col]):
            raise RuntimeError("Singular 3x3 matrix in solid SOS verification")
        a[col], a[piv] = a[piv], a[col]
        diag = a[col][col]
        for r in range(col + 1, 3):
            factor = a[r][col] / diag
            for c in range(col, 4):
                a[r][c] -= factor * a[col][c]
    x = [0.0, 0.0, 0.0]
    for r in range(2, -1, -1):
        s = a[r][3] - sum(a[r][c] * x[c] for c in range(r + 1, 3))
        x[r] = s / a[r][r]
    if not all(math.isfinite(val) for val in x):
        raise RuntimeError("Non-finite solution in solid SOS verification")
    return x[2]


def _independent_solid_sos(
    t, p, beta_f, xf_s, mw,
    dlnphi_dt, dlnphi_dp, dlnphi_dn, ds_fl_dt, v_fl, dv_fl_dt, dv_fl_dp,
    dlnphis_dt, dlnphis_dp, ds_sol_dt, v_sol, dv_sol_dt, dv_sol_dp,
    use_legacy_dvsdt,
):
    m00 = 1.0 / (xf_s * beta_f) - 1.0 / beta_f + dlnphi_dn / beta_f
    m01 = t * (dlnphi_dt - dlnphis_dt)
    m02 = p * (dlnphi_dp - dlnphis_dp)
    m11 = -(t * (beta_f * ds_fl_dt + (1.0 - beta_f) * ds_sol_dt)) / RGAS_DEFAULT
    v_mix = beta_f * v_fl + (1.0 - beta_f) * v_sol
    dv_dp = beta_f * dv_fl_dp + (1.0 - beta_f) * dv_sol_dp
    dv_dt = dv_sol_dt if use_legacy_dvsdt else (beta_f * dv_fl_dt + (1.0 - beta_f) * dv_sol_dt)
    m12 = p * dv_dt / RGAS_DEFAULT
    m22 = p * p * dv_dp / (RGAS_DEFAULT * t)
    mat = [
        [m00, m01, m02],
        [m01, m11, m12],
        [m02, m12, m22],
    ]
    x2 = _solve_3x3_last_component(mat, [0.0, 0.0, p / (RGAS_DEFAULT * t)])
    dp_dv = p * x2
    c2 = -1000.0 * dp_dv * v_mix * v_mix / mw
    if not (math.isfinite(c2) and c2 > 0.0):
        raise RuntimeError(f"Non-positive squared solid SOS: {c2!r}")
    return math.sqrt(c2)


def verify_defect_solid_sos_dvdt(stdout):
    lines = [ln.strip().split() for ln in stdout.splitlines() if ln.strip().startswith("DEFECT_SOLID_SOS")]
    if len(lines) != 1 or len(lines[0]) != 20:
        raise RuntimeError(f"Unexpected DEFECT_SOLID_SOS output: {stdout!r}")
    vals = [float(tok) for tok in lines[0][1:]]
    if not all(math.isfinite(x) for x in vals):
        raise RuntimeError("Non-finite DEFECT_SOLID_SOS values")
    sos_actual = vals[0]
    args = vals[1:]
    if sos_actual <= 0.0:
        raise RuntimeError(f"Expected positive solid SOS, got {sos_actual}")
    sos_legacy = _independent_solid_sos(*args, use_legacy_dvsdt=True)
    sos_physical = _independent_solid_sos(*args, use_legacy_dvsdt=False)
    separation = abs(sos_legacy - sos_physical)
    if separation <= 1.0e-2 * max(sos_legacy, sos_physical):
        raise RuntimeError(
            f"Legacy and physical solid SOS are not separated: legacy={sos_legacy}, physical={sos_physical}"
        )
    if abs(sos_actual - sos_legacy) > 1.0e-8 * sos_legacy:
        raise RuntimeError(
            f"Observed solid SOS ({sos_actual}) does not match legacy defect formula ({sos_legacy}); "
            f"physical={sos_physical}"
        )
    if abs(sos_actual - sos_physical) <= 1.0e-2 * max(sos_actual, sos_physical):
        raise RuntimeError(
            f"Observed solid SOS ({sos_actual}) is indistinguishable from physical fix ({sos_physical})"
        )


def verify_defect_meos_ref_state(stdout_default, stdout_iir):
    def parse(tag, out):
        lines = [ln.strip().split() for ln in out.splitlines() if ln.strip().startswith(tag)]
        if len(lines) != 1 or len(lines[0]) != 2:
            raise RuntimeError(f"Unexpected {tag} output: {out!r}")
        val = float(lines[0][1])
        if not math.isfinite(val):
            raise RuntimeError(f"Non-finite {tag} value: {val!r}")
        return val

    h_def = parse("DEFECT_MEOS_DEFAULT", stdout_default)
    h_iir = parse("DEFECT_MEOS_IIR", stdout_iir)
    if abs(h_def - h_iir) > 1.0e-12 * max(1.0, abs(h_def)):
        raise RuntimeError(
            f"Expected dead-code ref_state check in init_multiparameter to yield identical enthalpies, got {h_def} vs {h_iir}"
        )


def verify_defect_mbwr_caloric(stdout):
    lines = [ln.strip().split() for ln in stdout.splitlines() if ln.strip().startswith("DEFECT_MBWR_CALORIC")]
    if len(lines) != 1 or len(lines[0]) != 9:
        raise RuntimeError(f"Unexpected DEFECT_MBWR_CALORIC output: {stdout!r}")
    vals = [float(x) for x in lines[0][1:]]
    if not all(math.isfinite(x) for x in vals):
        raise RuntimeError("Non-finite DEFECT_MBWR_CALORIC values")
    h, hr, dhdx, s, sr, dsdx, sos, sos_tv = vals
    # single_component.f90:103 writes dhdz_id = dhdz + dhdz_id, leaving dhdx == hr instead of h.
    if abs(dhdx - hr) > 1.0e-6 * max(1.0, abs(hr)) or abs(h - hr) < 100.0:
        raise RuntimeError(f"Expected single_component MBWR dhdz == hr != h, got h={h}, hr={hr}, dhdx={dhdx}")
    # single_component.f90:162 writes dsdz_id = dsdz + dsdz_id, leaving dsdx == sr instead of s.
    if abs(dsdx - sr) > 1.0e-6 * max(1.0, abs(sr)) or abs(s - sr) < 10.0:
        raise RuntimeError(f"Expected single_component MBWR dsdz == sr != s, got s={s}, sr={sr}, dsdx={dsdx}")
    # Broken MBWR_Sres pressure-response signs corrupt TP speed of sound vs TV speed of sound.
    if abs(sos - sos_tv) < 10.0:
        raise RuntimeError(f"Expected MBWR TP vs TV sound speed mismatch, got sos={sos}, sos_tv={sos_tv}")


def verify_defect_virial_c(stdout):
    lines = [ln.strip().split() for ln in stdout.splitlines() if ln.strip().startswith("DEFECT_VIRIAL_C")]
    if len(lines) != 1 or len(lines[0]) != 3:
        raise RuntimeError(f"Unexpected DEFECT_VIRIAL_C output: {stdout!r}")
    b_vir, c_vir = float(lines[0][1]), float(lines[0][2])
    if not (math.isfinite(b_vir) and math.isfinite(c_vir)):
        raise RuntimeError("Non-finite DEFECT_VIRIAL_C values")
    # At V=1e7, Fortran F_VV + 2*F_V/V suffers catastrophic cancellation (|C| >> 1e-4 vs physical ~3.4e-9).
    if abs(c_vir) < 1.0e-4:
        raise RuntimeError(f"Expected catastrophic cancellation in Fortran C_vir at V=1e7, got {c_vir}")


def verify_upstream_defects(exe, env):
    def run_defect(variant):
        proc = subprocess.run(
            [exe],
            input=f"DEFECT\n{variant}\n",
            text=True,
            env=env,
            capture_output=True,
            timeout=30,
        )
        if proc.returncode != 0:
            raise RuntimeError(f"DEFECT {variant} failed ({proc.returncode}): {proc.stdout} {proc.stderr}")
        return proc.stdout

    verify_defect_pressure_res_dpdt(run_defect("eostv_pressure_res_dpdt"))
    verify_defect_solid_sos_dvdt(run_defect("solid_sos_dvdt"))
    verify_defect_meos_ref_state(
        run_defect("meos_ref_state_dead_code"),
        run_defect("meos_ref_state_iir"),
    )
    verify_defect_mbwr_caloric(run_defect("mbwr_single_component_caloric_derivs"))
    verify_defect_virial_c(run_defect("virial_c_cancellation"))


def self_test():
    def must_reject(fn, *args):
        try:
            fn(*args)
        except RuntimeError:
            return
        raise RuntimeError(f"Expected {fn.__name__}{args!r} to raise RuntimeError")

    must_reject(verify_defect_pressure_res_dpdt, "DEFECT_PRESSURE_RES_DPDT -3200.0 100.0 100.0\n")
    must_reject(verify_defect_pressure_res_dpdt, "DEFECT_PRESSURE_RES_DPDT nan 100.0 90.0\n")
    verify_defect_pressure_res_dpdt("DEFECT_PRESSURE_RES_DPDT -3200.0 100.0 90.0\n")

    # Mutation-style negative test for DEFECT_SOLID_SOS: construct a physically valid 19-scalar state,
    # confirm the legacy buggy value passes, and confirm substituting the corrected physical value fails.
    synth_args = [
        205.0, 2.0e6, 2.0 / 3.0, 0.85, 42.408,
        1.5e-2, -2.0e-7, -0.4, 45.0, 7.5e-4, 1.2e-5, -4.0e-10,
        2.5e-2, 1.0e-8, 50.0, 2.8e-5, 2.0e-8, -5.0e-12,
    ]
    synth_legacy = _independent_solid_sos(*synth_args, use_legacy_dvsdt=True)
    synth_physical = _independent_solid_sos(*synth_args, use_legacy_dvsdt=False)
    tail = " ".join(repr(v) for v in synth_args)
    verify_defect_solid_sos_dvdt(f"DEFECT_SOLID_SOS {synth_legacy!r} {tail}\n")
    must_reject(verify_defect_solid_sos_dvdt, f"DEFECT_SOLID_SOS {synth_physical!r} {tail}\n")
    must_reject(verify_defect_solid_sos_dvdt, f"DEFECT_SOLID_SOS 0.0 {tail}\n")
    must_reject(verify_defect_solid_sos_dvdt, f"DEFECT_SOLID_SOS nan {tail}\n")
    must_reject(verify_defect_solid_sos_dvdt, "DEFECT_SOLID_SOS 93.33 1.2e-5\n")

    must_reject(verify_defect_meos_ref_state, "DEFECT_MEOS_DEFAULT 100.0\n", "DEFECT_MEOS_IIR 200.0\n")
    must_reject(verify_defect_meos_ref_state, "DEFECT_MEOS_DEFAULT nan\n", "DEFECT_MEOS_IIR nan\n")
    verify_defect_meos_ref_state("DEFECT_MEOS_DEFAULT 100.0\n", "DEFECT_MEOS_IIR 100.0\n")

    must_reject(
        verify_defect_mbwr_caloric,
        "DEFECT_MBWR_CALORIC 7662.0 -672.0 7662.0 75.8 -1.89 75.8 394.9 394.9\n",
    )
    must_reject(
        verify_defect_mbwr_caloric,
        "DEFECT_MBWR_CALORIC 7662.0 -672.0 -672.0 75.8 -1.89 -1.89 nan 394.9\n",
    )
    verify_defect_mbwr_caloric(
        "DEFECT_MBWR_CALORIC 7662.0 -672.0 -672.0 75.8 -1.89 -1.89 226.2 394.9\n"
    )

    must_reject(verify_defect_virial_c, "DEFECT_VIRIAL_C -5e-5 3.4e-9\n")
    must_reject(verify_defect_virial_c, "DEFECT_VIRIAL_C -5e-5 nan\n")
    verify_defect_virial_c("DEFECT_VIRIAL_C -5e-5 2.37e-2\n")

    all_cases = list(cases())
    validate_case_definitions(all_cases)
    must_reject(validate_case_definitions, [all_cases[0], all_cases[0]])
    must_reject(validate_case_definitions, [("bad", "UNKNOWN", 1, "")])
    must_reject(extract_live_case_row, "c1", "SOLID_SOS", 1, "SOLID_SOS 1.0 2.0\n")
    must_reject(extract_live_case_row, "c1", "SOLID_SOS", 1, "SOLID_SOS NaN\n")
    tag, vals = extract_live_case_row("c1", "SOLID_SOS", 1, "SOLID_SOS 205.5\n")
    if tag != "SOLID_SOS" or vals != ["205.5"]:
        raise RuntimeError(f"Unexpected live parse: {(tag, vals)!r}")
    print(f"Self-test passed ({len(all_cases)} pinned case definitions and 5 defect validators)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--compiler", default="gfortran")
    parser.add_argument("--reference-dir", default=None)
    parser.add_argument("--write-fixture", action="store_true")
    parser.add_argument("--self-test", action="store_true")
    args = parser.parse_args()
    if args.self_test:
        self_test()
        return

    ref = Path(args.reference_dir).resolve() if args.reference_dir else (ROOT / ".reference")
    compiler = Path(shutil.which(args.compiler) or args.compiler).resolve()
    env = dict(os.environ)
    env["PATH"] = os.pathsep.join([str(ref), str(compiler.parent), env["PATH"]])
    lib = ref / ("thermopack.dll" if os.name == "nt" else "libthermopack.so")
    flags = ["-Wl,--stack,33554432"] if os.name == "nt" else ["-Wl,-rpath," + str(ref)]
    all_cases = list(cases())
    validate_case_definitions(all_cases)

    # Use system temp directory so the reference directory stays strictly read-only.
    with tempfile.TemporaryDirectory() as tmp:
        exe = Path(tmp) / ("thermo_model_engine_probe.exe" if os.name == "nt" else "thermo_model_engine_probe")
        subprocess.run(
            [compiler, "-fdefault-real-8", "-fdefault-double-8", "-I", ref, PROBE, lib, *flags, "-o", exe],
            check=True,
            env=env,
        )
        verify_upstream_defects(exe, env)
        live = Path(tmp) / "live.csv"
        with live.open("w", newline="", encoding="utf-8") as handle:
            writer = csv.writer(handle, delimiter=";", lineterminator="\n")
            writer.writerow(["case_id", "category", "tag", "values"])
            for cid, category, expected_count, stdin in all_cases:
                proc = subprocess.run([exe], input=stdin, text=True, env=env, capture_output=True, timeout=60)
                if proc.returncode:
                    raise RuntimeError((cid, proc.stdout, proc.stderr))
                tag, values = extract_live_case_row(cid, category, expected_count, proc.stdout)
                writer.writerow([cid, category, tag, ",".join(values)])

        env["THERMO_MODEL_ENGINE_FIXTURE"] = str(live)
        subprocess.run(
            ["cargo", "test", "--test", "thermo_model_engine", "exact_source_thermo_model_engine"],
            cwd=ROOT,
            env=env,
            check=True,
        )
        if args.write_fixture:
            FIXTURE.write_bytes(live.read_bytes())
            metadata = {
                "cases": len(all_cases),
                "fixture_sha256": sha(FIXTURE),
                "probe_sha256": sha(PROBE),
                "build": json.loads((ref / "metadata.json").read_text(encoding="utf-8")),
            }
            FIXTURE.with_suffix(".metadata.json").write_text(
                json.dumps(metadata, indent=2) + "\n", encoding="utf-8"
            )
    print(f"{len(all_cases)} live thermo_model_engine parity cases passed")


if __name__ == "__main__":
    main()
