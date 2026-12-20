//! Hydrate appearance curves in `(T, V)` coordinates for single-phase,
//! two-phase, and three-phase fluid mixtures in equilibrium with incipient sI
//! clathrate hydrate.
//! Ported from `src/hydrate_curves.f90`.
//! Copyright thermotools and Contributors. Apache-2.0.

use crate::R;
use crate::cubic::{Cubic, Phase};
use crate::envelope::{EnvelopeConstraint, EnvelopeOptions};
use crate::error::{Error, Result, positive};
use crate::hydrate::HydrateModel;
use crate::numerics::solve_linear_in_place;
use crate::solid_saturation::pegasus_bracket;
use crate::solideos::FluidSolidModel;

/// Specification variable for single-phase fluid hydrate curve Newton solves.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum SinglePhaseHydrateSpec {
    /// Fix `ln(T)` (`s = 1` in Fortran).
    LogT(f64),
    /// Fix `ln(v)` (`s = 2` in Fortran).
    LogV(f64),
    /// Fix `ln(P)` (`s = 3` in Fortran).
    LogP(f64),
}

/// Specification variable for two-phase fluid hydrate curve Newton solves.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum TwoPhaseHydrateSpec {
    /// Fix `ln(K[component])` (`s = 1..nc`).
    LogK { component: usize, value: f64 },
    /// Fix `ln(T)` (`s = nc + 1`).
    LogT(f64),
    /// Fix `ln(v1)` (`s = nc + 2`).
    LogV1(f64),
    /// Fix `ln(v2)` (`s = nc + 3`).
    LogV2(f64),
    /// Fix fluid phase fraction `beta` (`s = nc + 4`).
    Beta(f64),
    /// Fix `ln(P)` (`s = nc + 5`).
    LogP(f64),
}

/// Specification variable for three-phase fluid hydrate curve Newton solves.
#[derive(Debug, Clone, Copy, PartialEq)]
pub enum ThreePhaseHydrateSpec {
    /// Fix `ln(Kx[component])` (`s = 1..nc`).
    LogKx { component: usize, value: f64 },
    /// Fix `ln(Ky[component])` (`s = nc+1..2*nc`).
    LogKy { component: usize, value: f64 },
    /// Fix `ln(T)` (`s = 2*nc + 1`).
    LogT(f64),
    /// Fix vapor fraction `beta` (`s = 2*nc + 2`).
    Beta(f64),
    /// Fix `ln(vY)` (`s = 2*nc + 3`).
    LogVY(f64),
    /// Fix `ln(vX)` (`s = 2*nc + 4`).
    LogVX(f64),
    /// Fix `ln(vW)` (`s = 2*nc + 5`).
    LogVW(f64),
    /// Fix aqueous fraction `betaW` (`s = 2*nc + 6`).
    BetaW(f64),
    /// Fix liquid fraction `betaL` (`s = 2*nc + 7`).
    BetaL(f64),
    /// Fix `ln(P)` (`s = 2*nc + 8`).
    LogP(f64),
}

/// Converged single-phase fluid hydrate equilibrium state.
#[derive(Debug, Clone, Copy, PartialEq)]
pub struct SinglePhaseHydratePoint {
    /// Temperature (K).
    pub temperature: f64,
    /// Molar volume (m^3/mol).
    pub volume: f64,
    /// Pressure (Pa).
    pub pressure: f64,
    /// Residual norm at convergence.
    pub residual: f64,
    /// Newton iterations used.
    pub iterations: usize,
}

/// Converged two-phase fluid hydrate equilibrium state.
#[derive(Debug, Clone)]
pub struct TwoPhaseHydratePoint {
    /// Raw variable vector `[ln K_0..nc-1, ln T, ln v1, ln v2, beta]`.
    pub xvar: Vec<f64>,
    /// Equilibrium K-values `X1 / X2`.
    pub k: Vec<f64>,
    /// Temperature (K).
    pub temperature: f64,
    /// Pressure (Pa).
    pub pressure: f64,
    /// Phase-1 molar volume (m^3/mol).
    pub v1: f64,
    /// Phase-2 molar volume (m^3/mol).
    pub v2: f64,
    /// Phase-1 molar fraction `beta` (-).
    pub beta: f64,
    /// Phase-1 composition `X1`.
    pub x1: Vec<f64>,
    /// Phase-2 composition `X2`.
    pub x2: Vec<f64>,
    /// Residual norm at convergence.
    pub residual: f64,
    /// Newton iterations used.
    pub iterations: usize,
}

/// Converged three-phase fluid hydrate equilibrium state.
#[derive(Debug, Clone)]
pub struct ThreePhaseHydratePoint {
    /// Raw variable vector `[ln Kx, ln Ky, ln T, beta, ln vY, ln vX, ln vW, betaW, betaL]`.
    pub xvar: Vec<f64>,
    /// `Kx = X / W`.
    pub kx: Vec<f64>,
    /// `Ky = Y / W`.
    pub ky: Vec<f64>,
    /// Temperature (K).
    pub temperature: f64,
    /// Pressure (Pa).
    pub pressure: f64,
    /// Vapor molar volume (m^3/mol).
    pub v_y: f64,
    /// Liquid molar volume (m^3/mol).
    pub v_x: f64,
    /// Aqueous molar volume (m^3/mol).
    pub v_w: f64,
    /// Vapor phase fraction `beta` (-).
    pub beta: f64,
    /// Liquid phase fraction `betaL` (-).
    pub beta_l: f64,
    /// Aqueous phase fraction `betaW` (-).
    pub beta_w: f64,
    /// Vapor composition `Y`.
    pub y: Vec<f64>,
    /// Liquid composition `X`.
    pub x: Vec<f64>,
    /// Aqueous composition `W`.
    pub w: Vec<f64>,
    /// Residual norm at convergence.
    pub residual: f64,
    /// Newton iterations used.
    pub iterations: usize,
}

/// A point stored along a hydrate appearance curve (`type multi_phase_point`).
#[derive(Debug, Clone)]
pub struct HydrateCurvePoint {
    /// Temperature (K).
    pub temperature: f64,
    /// Pressure (Pa).
    pub pressure: f64,
    /// Number of coexisting fluid phases (`1`, `2`, or `3`).
    pub num_fluid_phases: usize,
    /// Phase-1 molar volume (m^3/mol).
    pub v1: f64,
    /// Phase-2 molar volume (m^3/mol) (`0.0` if 1-phase).
    pub v2: f64,
    /// Phase-3 molar volume (m^3/mol) (`0.0` if <3-phase).
    pub v3: f64,
    /// Phase-1 fraction (-).
    pub beta1: f64,
    /// Phase-2 fraction (-).
    pub beta2: f64,
    /// Phase-3 fraction (-).
    pub beta3: f64,
    /// Phase-1 composition.
    pub x1: Vec<f64>,
    /// Phase-2 composition.
    pub x2: Vec<f64>,
    /// Phase-3 composition.
    pub x3: Vec<f64>,
}

/// Complete hydrate appearance curve (`hydrate_curves::map_hydrate_appearance_curve`).
#[derive(Debug, Clone)]
pub struct HydrateAppearanceCurve {
    /// Ordered points along the hydrate appearance curve.
    pub points: Vec<HydrateCurvePoint>,
}

impl HydrateAppearanceCurve {
    /// Convenience temperatures vector (K).
    pub fn temperatures(&self) -> Vec<f64> {
        self.points.iter().map(|p| p.temperature).collect()
    }

    /// Convenience pressures vector (Pa).
    pub fn pressures(&self) -> Vec<f64> {
        self.points.iter().map(|p| p.pressure).collect()
    }
}

#[allow(clippy::type_complexity)]
fn unpack_two_phase_vars(
    xvar: &[f64],
    z: &[f64],
) -> Result<(f64, f64, f64, f64, Vec<f64>, Vec<f64>, Vec<f64>)> {
    let nc = z.len();
    if xvar.len() != nc + 4 {
        return Err(Error::InvalidInput("two-phase xvar length must be nc + 4"));
    }
    let k: Vec<f64> = xvar[..nc].iter().map(|v| v.exp()).collect();
    let t = xvar[nc].exp();
    let v1 = xvar[nc + 1].exp();
    let v2 = xvar[nc + 2].exp();
    let beta = xvar[nc + 3];
    let mut x1 = vec![0.0; nc];
    let mut x2 = vec![0.0; nc];
    for i in 0..nc {
        let denom = 1.0 - beta + beta * k[i];
        if !denom.is_finite() || denom <= 0.0 {
            return Err(Error::InvalidInput("invalid two-phase denominator"));
        }
        x2[i] = z[i] / denom;
        x1[i] = k[i] * x2[i];
    }
    Ok((t, v1, v2, beta, k, x1, x2))
}

#[allow(clippy::type_complexity)]
fn unpack_three_phase_vars(
    xvar: &[f64],
    z: &[f64],
) -> Result<(
    f64,
    f64,
    f64,
    f64,
    f64,
    f64,
    f64,
    Vec<f64>,
    Vec<f64>,
    Vec<f64>,
    Vec<f64>,
    Vec<f64>,
)> {
    let nc = z.len();
    if xvar.len() != 2 * nc + 7 {
        return Err(Error::InvalidInput(
            "three-phase xvar length must be 2*nc + 7",
        ));
    }
    let kx: Vec<f64> = xvar[..nc].iter().map(|v| v.exp()).collect();
    let ky: Vec<f64> = xvar[nc..2 * nc].iter().map(|v| v.exp()).collect();
    let t = xvar[2 * nc].exp();
    let beta = xvar[2 * nc + 1];
    let v_y = xvar[2 * nc + 2].exp();
    let v_x = xvar[2 * nc + 3].exp();
    let v_w = xvar[2 * nc + 4].exp();
    let beta_w = xvar[2 * nc + 5];
    let beta_l = xvar[2 * nc + 6];
    let mut w = vec![0.0; nc];
    let mut x = vec![0.0; nc];
    let mut y = vec![0.0; nc];
    for i in 0..nc {
        if z[i] > 0.0 {
            let denom = beta_w + beta * ky[i] + beta_l * kx[i];
            if !denom.is_finite() || denom <= 0.0 {
                return Err(Error::InvalidInput("invalid three-phase denominator"));
            }
            w[i] = z[i] / denom;
            x[i] = kx[i] * w[i];
            y[i] = ky[i] * w[i];
        }
    }
    Ok((t, v_y, v_x, v_w, beta, beta_l, beta_w, kx, ky, y, x, w))
}

impl<M: FluidSolidModel> HydrateModel<M> {
    // -----------------------------------------------------------------------
    // Single-phase fluid + hydrate system (2x2)
    // -----------------------------------------------------------------------

    /// Residual vector `G` (length 2) for single-phase fluid in equilibrium with
    /// incipient sI hydrate (`hydrate_curves::hyd_single_fun_newton_tv`).
    pub fn hyd_single_fun_newton_tv(
        &self,
        z: &[f64],
        xvar: [f64; 2],
        spec: SinglePhaseHydrateSpec,
    ) -> Result<[f64; 2]> {
        let t = xvar[0].exp();
        let v = xvar[1].exp();
        let tvn = self.fluid().tvn_thermo(t, v, z, false)?;
        let hyd = self.fugacity_water_in_hydrate_tvn(t, v, z)?;
        let g0 = tvn.ln_fugacity[self.water_index()] - hyd.fugacity.ln();
        let g1 = match spec {
            SinglePhaseHydrateSpec::LogT(ln_t) => xvar[0] - ln_t,
            SinglePhaseHydrateSpec::LogV(ln_v) => xvar[1] - ln_v,
            SinglePhaseHydrateSpec::LogP(ln_p) => {
                let ps = ln_p.exp();
                (tvn.pressure - ps) * v / (R * t)
            }
        };
        Ok([g0, g1])
    }

    /// Analytic 2x2 row-major Jacobian for single-phase fluid in equilibrium with
    /// incipient sI hydrate (`hydrate_curves::hyd_single_diff_newton_tv`).
    pub fn hyd_single_diff_newton_tv(
        &self,
        z: &[f64],
        xvar: [f64; 2],
        spec: SinglePhaseHydrateSpec,
    ) -> Result<[f64; 4]> {
        let t = xvar[0].exp();
        let v = xvar[1].exp();
        let tvn = self.fluid().tvn_thermo(t, v, z, true)?;
        let hyd = self.fugacity_water_in_hydrate_tvn(t, v, z)?;
        let lnfug_wh_t = hyd.df_dt / hyd.fugacity;
        let lnfug_wh_v = hyd.df_dv / hyd.fugacity;
        let w = self.water_index();

        let j00 = t * (tvn.dln_fugacity_dt[w] - lnfug_wh_t);
        let j01 = v * (tvn.dln_fugacity_dv[w] - lnfug_wh_v);
        let (j10, j11) = match spec {
            SinglePhaseHydrateSpec::LogT(_) => (1.0, 0.0),
            SinglePhaseHydrateSpec::LogV(_) => (0.0, 1.0),
            SinglePhaseHydrateSpec::LogP(ln_p) => {
                let ps = ln_p.exp();
                let fac = v / (R * t);
                (
                    t * tvn.dp_dt * fac - (tvn.pressure - ps) * fac,
                    v * tvn.dp_dv * fac + (tvn.pressure - ps) * fac,
                )
            }
        };
        Ok([j00, j01, j10, j11])
    }

    /// Solve for a single-phase fluid hydrate equilibrium point in `(ln T, ln v)`
    /// (`hydrate_curves::newton_single_phase_fluid_hydrate_curve`).
    pub fn newton_single_phase_fluid_hydrate_curve(
        &self,
        z: &[f64],
        x_init: [f64; 2],
        spec: SinglePhaseHydrateSpec,
    ) -> Result<SinglePhaseHydratePoint> {
        let (t_min, t_max) = self.solid_eos().temperature_bounds();
        let mut x = x_init;
        let b_min = self.fluid().min_covolume(x[0].exp(), z)? + 1.0e-12;
        let x_min = [t_min.ln(), b_min.ln()];
        let x_max = [t_max.ln(), 100.0_f64.ln()];
        x[0] = x[0].clamp(x_min[0], x_max[0]);
        x[1] = x[1].clamp(x_min[1], x_max[1]);

        for iter in 1..=60 {
            let g = self.hyd_single_fun_newton_tv(z, x, spec)?;
            let norm = g[0].abs().max(g[1].abs());
            if norm < 1.0e-9 {
                let t = x[0].exp();
                let v = x[1].exp();
                let p = self.fluid().tvn_thermo(t, v, z, false)?.pressure;
                return Ok(SinglePhaseHydratePoint {
                    temperature: t,
                    volume: v,
                    pressure: p,
                    residual: norm,
                    iterations: iter,
                });
            }
            let mut jac = self.hyd_single_diff_newton_tv(z, x, spec)?;
            let mut dx = [-g[0], -g[1]];
            solve_linear_in_place(&mut jac, &mut dx)?;

            let mut scale: f64 = 1.0;
            for k in 0..2 {
                if dx[k].abs() > 0.5 {
                    scale = scale.min(0.5 / dx[k].abs());
                }
                if x[k] + scale * dx[k] < x_min[k] && dx[k] < 0.0 {
                    scale = scale.min(0.95 * (x_min[k] - x[k]) / dx[k]);
                } else if x[k] + scale * dx[k] > x_max[k] && dx[k] > 0.0 {
                    scale = scale.min(0.95 * (x_max[k] - x[k]) / dx[k]);
                }
            }

            let mut alpha = scale;
            let mut accepted = false;
            for _ in 0..8 {
                let xc = [
                    (x[0] + alpha * dx[0]).clamp(x_min[0], x_max[0]),
                    (x[1] + alpha * dx[1]).clamp(x_min[1], x_max[1]),
                ];
                if let Ok(gc) = self.hyd_single_fun_newton_tv(z, xc, spec) {
                    let cn = gc[0].abs().max(gc[1].abs());
                    if cn < norm || alpha < 1.0e-3 {
                        x = xc;
                        accepted = true;
                        break;
                    }
                }
                alpha *= 0.5;
            }
            if !accepted {
                x = [
                    (x[0] + 0.1 * scale * dx[0]).clamp(x_min[0], x_max[0]),
                    (x[1] + 0.1 * scale * dx[1]).clamp(x_min[1], x_max[1]),
                ];
            }
        }
        Err(Error::NotConverged(
            "newton_single_phase_fluid_hydrate_curve did not converge",
        ))
    }

    /// Sensitivities `(dX/ds, dP/ds)` along the single-phase fluid hydrate curve
    /// (`hydrate_curves::hyd_newton_tv_extrapolate`).
    pub fn hyd_newton_tv_extrapolate(
        &self,
        z: &[f64],
        xvar: [f64; 2],
        spec: SinglePhaseHydrateSpec,
    ) -> Result<([f64; 2], f64)> {
        let t = xvar[0].exp();
        let v = xvar[1].exp();
        let tvn = self.fluid().tvn_thermo(t, v, z, true)?;
        let mut jac = self.hyd_single_diff_newton_tv(z, xvar, spec)?;
        let mut dx_ds = match spec {
            SinglePhaseHydrateSpec::LogT(_) | SinglePhaseHydrateSpec::LogV(_) => [0.0, 1.0],
            SinglePhaseHydrateSpec::LogP(_) => [0.0, tvn.pressure * v / (R * t)],
        };
        solve_linear_in_place(&mut jac, &mut dx_ds)?;
        let dp_ds = v * tvn.dp_dv * dx_ds[1] + t * tvn.dp_dt * dx_ds[0];
        Ok((dx_ds, dp_ds))
    }

    /// Map a single-phase fluid hydrate appearance curve starting from an equilibrium
    /// seed `(t_init, v_init)` and marching direction `sgn_ln_v` (`+1.0` or `-1.0`)
    /// (`hydrate_curves::map_hydrate_curve_single_phase_fluid`).
    #[allow(clippy::too_many_arguments)]
    pub fn map_hydrate_curve_single_phase_fluid(
        &self,
        z: &[f64],
        t_init: f64,
        v_init: f64,
        sgn_init: f64,
        p_min: f64,
        p_max: f64,
        t_min: f64,
        max_points: usize,
    ) -> Result<Vec<SinglePhaseHydratePoint>> {
        let first = self.newton_single_phase_fluid_hydrate_curve(
            z,
            [t_init.ln(), v_init.ln()],
            SinglePhaseHydrateSpec::LogV(v_init.ln()),
        )?;
        let mut out = vec![first];
        let mut x = [first.temperature.ln(), first.volume.ln()];
        let mut p = first.pressure;
        let mut s_kind: usize = 1; // 0 = LogT, 1 = LogV, 2 = LogP
        let mut sgn = if sgn_init >= 0.0 { 1.0 } else { -1.0 };

        let tvn0 = self
            .fluid()
            .tvn_thermo(first.temperature, first.volume, z, true)?;
        let ds_max = 0.25_f64;
        let ds_min = 0.01 / (tvn0.dp_dv.abs() * 1.0e-9).clamp(1.0, 1.0e5);
        let mut ds = ds_min;
        let tuning = 1.2;
        let max_dt = 25.0;
        let max_dp_bar = 15.0;

        let make_spec = |sk: usize, val: f64| match sk {
            0 => SinglePhaseHydrateSpec::LogT(val),
            1 => SinglePhaseHydrateSpec::LogV(val),
            _ => SinglePhaseHydrateSpec::LogP(val),
        };

        let mut x_old = x;
        while out.len() < max_points {
            let cur_spec = make_spec(s_kind, if s_kind < 2 { x[s_kind] } else { p.ln() });
            let (mut dx_ds, mut dp_ds) = self.hyd_newton_tv_extrapolate(z, x, cur_spec)?;
            let smax = usize::from(dx_ds[1].abs() > dx_ds[0].abs());
            if smax != s_kind && out.len() > 1 {
                s_kind = smax;
                sgn = (x[s_kind] - x_old[s_kind]).signum();
                if sgn == 0.0 {
                    sgn = 1.0;
                }
                let scale = dx_ds[s_kind];
                dp_ds /= scale;
                dx_ds[0] /= scale;
                dx_ds[1] /= scale;
            }

            let dp_bar = (dp_ds * ds).abs() / 1.0e5;
            if dp_bar > max_dp_bar {
                ds = (ds * max_dp_bar / dp_bar).clamp(ds_min * 0.05, ds_max);
            }

            let p_old = p;
            x_old = x;
            let t_old = x_old[0].exp();

            let try_step = |fac: f64| -> Result<SinglePhaseHydratePoint> {
                let x_pred = [
                    x_old[0] + dx_ds[0] * ds * sgn * fac,
                    x_old[1] + dx_ds[1] * ds * sgn * fac,
                ];
                let spec_val = if s_kind == 2 {
                    p_old.ln() + ds * sgn * fac
                } else {
                    x_pred[s_kind]
                };
                self.newton_single_phase_fluid_hydrate_curve(z, x_pred, make_spec(s_kind, spec_val))
            };

            let mut sol = try_step(1.0);
            if !sol
                .as_ref()
                .is_ok_and(|pt| (pt.temperature - t_old).abs() <= max_dt)
            {
                sol = try_step(0.5);
            }
            if !sol
                .as_ref()
                .is_ok_and(|pt| (pt.temperature - t_old).abs() <= max_dt)
            {
                sol = try_step(2.0);
            }
            let Ok(mut pt) = sol else {
                break;
            };
            x = [pt.temperature.ln(), pt.volume.ln()];
            p = pt.pressure;

            let mut recalc: Option<(usize, f64)> = None;
            if p < p_min {
                recalc = Some((2, p_min.ln()));
            } else if p >= p_max {
                recalc = Some((2, p_max.ln()));
            }
            if x[0] - x_old[0] < 0.0 && pt.temperature < t_min + 0.01 {
                recalc = Some((0, t_min.ln()));
            }

            if let Some((rs, r_ln_spec)) = recalc {
                let r_ds = if rs < 2 {
                    r_ln_spec - x_old[rs]
                } else if dp_ds.abs() > 10.0 {
                    (r_ln_spec.exp() - p_old) / dp_ds
                } else {
                    ds * sgn
                };
                let x_pred = [x_old[0] + dx_ds[0] * r_ds, x_old[1] + dx_ds[1] * r_ds];
                if let Ok(end_pt) = self.newton_single_phase_fluid_hydrate_curve(
                    z,
                    x_pred,
                    make_spec(rs, r_ln_spec),
                ) {
                    pt = end_pt;
                }
                out.push(pt);
                break;
            }

            let it = pt.iterations;
            out.push(pt);
            if it < 3 {
                ds *= tuning;
            } else if it > 5 {
                ds /= tuning;
            }
            ds = ds.clamp(ds_min, ds_max);
        }
        Ok(out)
    }

    // -----------------------------------------------------------------------
    // Two-phase fluid + hydrate system ((nc + 4) x (nc + 4))
    // -----------------------------------------------------------------------

    /// Residual vector `G` (length `nc + 4`) for two-phase fluid + hydrate
    /// (`hydrate_curves::hyd_twoph_fun_newton_tv`).
    pub fn hyd_twoph_fun_newton_tv(
        &self,
        z: &[f64],
        xvar: &[f64],
        spec: TwoPhaseHydrateSpec,
    ) -> Result<Vec<f64>> {
        let nc = self.fluid().num_components();
        let (t, v1, v2, _beta, _k, x1, x2) = unpack_two_phase_vars(xvar, z)?;
        let tvn1 = self.fluid().tvn_thermo(t, v1, &x1, false)?;
        let tvn2 = self.fluid().tvn_thermo(t, v2, &x2, false)?;
        let hyd = self.fugacity_water_in_hydrate_tvn(t, v1, &x1)?;
        let vs = 2.0 / (1.0 / v1 + 1.0 / v2);
        let fac = vs / (R * t);

        let mut g = vec![0.0; nc + 4];
        for i in 0..nc {
            if z[i] > 0.0 {
                g[i] = tvn1.ln_fugacity[i] - tvn2.ln_fugacity[i];
            }
        }
        g[nc] = x1.iter().zip(&x2).map(|(a, b)| a - b).sum();
        g[nc + 1] = match spec {
            TwoPhaseHydrateSpec::LogK { component, value } => xvar[component] - value,
            TwoPhaseHydrateSpec::LogT(val) => xvar[nc] - val,
            TwoPhaseHydrateSpec::LogV1(val) => xvar[nc + 1] - val,
            TwoPhaseHydrateSpec::LogV2(val) => xvar[nc + 2] - val,
            TwoPhaseHydrateSpec::Beta(val) => xvar[nc + 3] - val,
            TwoPhaseHydrateSpec::LogP(ln_p) => (tvn1.pressure - ln_p.exp()) * fac,
        };
        g[nc + 2] = (tvn1.pressure - tvn2.pressure) * fac;
        g[nc + 3] = tvn1.ln_fugacity[self.water_index()] - hyd.fugacity.ln();
        Ok(g)
    }

    /// Analytic `(nc + 4) x (nc + 4)` row-major Jacobian for two-phase fluid + hydrate
    /// (`hydrate_curves::hyd_twoph_diff_newton_tv`).
    pub fn hyd_twoph_diff_newton_tv(
        &self,
        z: &[f64],
        xvar: &[f64],
        spec: TwoPhaseHydrateSpec,
    ) -> Result<Vec<f64>> {
        let nc = self.fluid().num_components();
        let dim = nc + 4;
        let (t, v1, v2, beta, _k, x1, x2) = unpack_two_phase_vars(xvar, z)?;
        let tvn1 = self.fluid().tvn_thermo(t, v1, &x1, true)?;
        let tvn2 = self.fluid().tvn_thermo(t, v2, &x2, true)?;
        let hyd = self.fugacity_water_in_hydrate_tvn(t, v1, &x1)?;
        let lnfug_wh_t = hyd.df_dt / hyd.fugacity;
        let lnfug_wh_v = hyd.df_dv / hyd.fugacity;
        let lnfug_wh_n: Vec<f64> = hyd.df_dn.iter().map(|&d| d / hyd.fugacity).collect();

        let vs = 2.0 / (1.0 / v1 + 1.0 / v2);
        let fac = vs / (R * t);
        let dvs_dv1_over_vs = 1.0 / ((1.0 / v1 + 1.0 / v2) * v1 * v1);
        let dvs_dv2_over_vs = 1.0 / ((1.0 / v1 + 1.0 / v2) * v2 * v2);

        let mut dx1_db = vec![0.0; nc];
        let mut dx2_db = vec![0.0; nc];
        for i in 0..nc {
            if z[i] > 0.0 {
                let c = -(x1[i] - x2[i]) / z[i];
                dx1_db[i] = x1[i] * c;
                dx2_db[i] = x2[i] * c;
            }
        }

        let mut jac = vec![0.0; dim * dim];
        let w = self.water_index();

        // Rows 0..nc: ln_f1[i] - ln_f2[i]
        for i in 0..nc {
            if z[i] > 0.0 {
                for j in 0..nc {
                    if z[j] > 0.0 {
                        let d_j = x1[j] * x2[j] / z[j];
                        let dx1_dlnkj = (1.0 - beta) * d_j;
                        let dx2_dlnkj = -beta * d_j;
                        jac[i * dim + j] = tvn1.dln_fugacity_dn[i * nc + j] * dx1_dlnkj
                            - tvn2.dln_fugacity_dn[i * nc + j] * dx2_dlnkj;
                    }
                }
                jac[i * dim + nc] = t * (tvn1.dln_fugacity_dt[i] - tvn2.dln_fugacity_dt[i]);
                jac[i * dim + nc + 1] = v1 * tvn1.dln_fugacity_dv[i];
                jac[i * dim + nc + 2] = -v2 * tvn2.dln_fugacity_dv[i];
                let mut db_val = 0.0;
                for j in 0..nc {
                    db_val += tvn1.dln_fugacity_dn[i * nc + j] * dx1_db[j]
                        - tvn2.dln_fugacity_dn[i * nc + j] * dx2_db[j];
                }
                jac[i * dim + nc + 3] = db_val;
            } else {
                jac[i * dim + i] = 1.0;
            }
        }

        // Row nc: sum(X1 - X2)
        for j in 0..nc {
            if z[j] > 0.0 {
                jac[nc * dim + j] = x1[j] * x2[j] / z[j];
            }
        }
        jac[nc * dim + nc + 3] = dx1_db.iter().zip(&dx2_db).map(|(a, b)| a - b).sum();

        // Row nc + 2: (P1 - P2) * vs / (R * T)
        let dp_diff = tvn1.pressure - tvn2.pressure;
        for j in 0..nc {
            if z[j] > 0.0 {
                let d_j = x1[j] * x2[j] / z[j];
                let dx1_j = (1.0 - beta) * d_j;
                let dx2_j = -beta * d_j;
                jac[(nc + 2) * dim + j] = (tvn1.dp_dn[j] * dx1_j - tvn2.dp_dn[j] * dx2_j) * fac;
            }
        }
        jac[(nc + 2) * dim + nc] = t * (tvn1.dp_dt - tvn2.dp_dt) * fac - dp_diff * fac;
        jac[(nc + 2) * dim + nc + 1] = v1 * tvn1.dp_dv * fac + v1 * dvs_dv1_over_vs * dp_diff * fac;
        jac[(nc + 2) * dim + nc + 2] =
            -v2 * tvn2.dp_dv * fac + v2 * dvs_dv2_over_vs * dp_diff * fac;
        jac[(nc + 2) * dim + nc + 3] = (0..nc)
            .map(|j| tvn1.dp_dn[j] * dx1_db[j] - tvn2.dp_dn[j] * dx2_db[j])
            .sum::<f64>()
            * fac;

        // Row nc + 3: ln_f1[w] - ln(fug_wh)
        for j in 0..nc {
            if z[j] > 0.0 {
                let dx1_j = (1.0 - beta) * x1[j] * x2[j] / z[j];
                jac[(nc + 3) * dim + j] =
                    (tvn1.dln_fugacity_dn[w * nc + j] - lnfug_wh_n[j]) * dx1_j;
            }
        }
        jac[(nc + 3) * dim + nc] = t * (tvn1.dln_fugacity_dt[w] - lnfug_wh_t);
        jac[(nc + 3) * dim + nc + 1] = v1 * (tvn1.dln_fugacity_dv[w] - lnfug_wh_v);
        jac[(nc + 3) * dim + nc + 3] = (0..nc)
            .map(|j| dx1_db[j] * (tvn1.dln_fugacity_dn[w * nc + j] - lnfug_wh_n[j]))
            .sum();

        // Row nc + 1: specification
        match spec {
            TwoPhaseHydrateSpec::LogK { component, .. } => jac[(nc + 1) * dim + component] = 1.0,
            TwoPhaseHydrateSpec::LogT(_) => jac[(nc + 1) * dim + nc] = 1.0,
            TwoPhaseHydrateSpec::LogV1(_) => jac[(nc + 1) * dim + nc + 1] = 1.0,
            TwoPhaseHydrateSpec::LogV2(_) => jac[(nc + 1) * dim + nc + 2] = 1.0,
            TwoPhaseHydrateSpec::Beta(_) => jac[(nc + 1) * dim + nc + 3] = 1.0,
            TwoPhaseHydrateSpec::LogP(ln_p) => {
                let ps = ln_p.exp();
                let dp1 = tvn1.pressure - ps;
                for j in 0..nc {
                    if z[j] > 0.0 {
                        let dx1_j = (1.0 - beta) * x1[j] * x2[j] / z[j];
                        jac[(nc + 1) * dim + j] = fac * tvn1.dp_dn[j] * dx1_j;
                    }
                }
                jac[(nc + 1) * dim + nc] = t * tvn1.dp_dt * fac - dp1 * fac;
                jac[(nc + 1) * dim + nc + 1] =
                    v1 * tvn1.dp_dv * fac + v1 * dvs_dv1_over_vs * dp1 * fac;
                jac[(nc + 1) * dim + nc + 2] = v2 * dvs_dv2_over_vs * dp1 * fac;
                jac[(nc + 1) * dim + nc + 3] =
                    (0..nc).map(|j| tvn1.dp_dn[j] * dx1_db[j]).sum::<f64>() * fac;
            }
        }
        Ok(jac)
    }

    /// Solve for a two-phase fluid + hydrate equilibrium point
    /// (`hydrate_curves::newton_two_phase_fluid_hydrate_curve`).
    pub fn newton_two_phase_fluid_hydrate_curve(
        &self,
        z: &[f64],
        x_init: &[f64],
        spec: TwoPhaseHydrateSpec,
    ) -> Result<TwoPhaseHydratePoint> {
        let nc = self.fluid().num_components();
        let dim = nc + 4;
        if x_init.len() != dim {
            return Err(Error::InvalidInput("x_init length must be nc + 4"));
        }
        let (t_min, t_max) = self.solid_eos().temperature_bounds();
        let mut x = x_init.to_vec();
        let mut x_min = vec![-1.0e100; dim];
        let mut x_max = vec![1.0e100; dim];
        x_min[nc] = t_min.ln();
        x_max[nc] = t_max.ln();
        x_min[nc + 1] = (1.0e-7_f64).ln();
        x_max[nc + 1] = (100.0_f64).ln();
        x_min[nc + 2] = (1.0e-7_f64).ln();
        x_max[nc + 2] = (100.0_f64).ln();
        x_min[nc + 3] = 0.0;
        x_max[nc + 3] = 1.0;

        let t0 = x[nc].exp().clamp(t_min, t_max);
        let mut b_pure = vec![1.0e-7; nc];
        for i in 0..nc {
            let mut ei = vec![0.0; nc];
            ei[i] = 1.0;
            b_pure[i] = self.fluid().min_covolume(t0, &ei)? + 1.0e-12;
        }
        for i in 0..dim {
            x[i] = x[i].clamp(x_min[i], x_max[i]);
        }

        for iter in 1..=60 {
            let g = self.hyd_twoph_fun_newton_tv(z, &x, spec)?;
            let norm = g.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
            if norm < 1.0e-9 {
                let (t, v1, v2, beta, k, x1, x2) = unpack_two_phase_vars(&x, z)?;
                let p = self.fluid().tvn_thermo(t, v1, &x1, false)?.pressure;
                return Ok(TwoPhaseHydratePoint {
                    xvar: x,
                    k,
                    temperature: t,
                    pressure: p,
                    v1,
                    v2,
                    beta,
                    x1,
                    x2,
                    residual: norm,
                    iterations: iter,
                });
            }
            let mut jac = self.hyd_twoph_diff_newton_tv(z, &x, spec)?;
            let mut dx: Vec<f64> = g.iter().map(|v| -v).collect();
            solve_linear_in_place(&mut jac, &mut dx)?;

            let mut scale: f64 = 1.0;
            for i in 0..dim {
                if i == nc || i == nc + 1 || i == nc + 2 {
                    if dx[i].abs() > 0.5 {
                        scale = scale.min(0.5 / dx[i].abs());
                    }
                } else if i < nc && dx[i].abs() > 2.5 {
                    scale = scale.min(2.5 / dx[i].abs());
                }
                if x[i] + scale * dx[i] < x_min[i] && dx[i] < 0.0 {
                    scale = scale.min((x_min[i] - x[i]) / dx[i]);
                } else if x[i] + scale * dx[i] > x_max[i] && dx[i] > 0.0 {
                    scale = scale.min((x_max[i] - x[i]) / dx[i]);
                }
            }
            // Covolume guard (`limit_twoph_dx_line`)
            let mut alpha = scale;
            for _ in 0..10 {
                let cand: Vec<f64> = x
                    .iter()
                    .zip(&dx)
                    .enumerate()
                    .map(|(i, (&xi, &dxi))| (xi + alpha * dxi).clamp(x_min[i], x_max[i]))
                    .collect();
                if let Ok((_, v1c, v2c, _, _, x1c, x2c)) = unpack_two_phase_vars(&cand, z) {
                    let b1: f64 = x1c.iter().zip(&b_pure).map(|(a, b)| a * b).sum();
                    let b2: f64 = x2c.iter().zip(&b_pure).map(|(a, b)| a * b).sum();
                    if v1c > b1
                        && v2c > b2
                        && let Ok(gc) = self.hyd_twoph_fun_newton_tv(z, &cand, spec)
                    {
                        let cn = gc.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
                        if cn < norm || alpha < 1.0e-3 {
                            x = cand;
                            break;
                        }
                    }
                }
                alpha *= 0.5;
            }
        }
        Err(Error::NotConverged(
            "newton_two_phase_fluid_hydrate_curve did not converge",
        ))
    }

    /// Sensitivities `(dX/ds, dP/ds)` along the two-phase fluid hydrate curve
    /// (`hydrate_curves::hyd_twoph_newton_tv_extrapolate`).
    pub fn hyd_twoph_newton_tv_extrapolate(
        &self,
        z: &[f64],
        xvar: &[f64],
        spec: TwoPhaseHydrateSpec,
    ) -> Result<(Vec<f64>, f64)> {
        let nc = self.fluid().num_components();
        let dim = nc + 4;
        let (t, v1, v2, beta, _k, x1, x2) = unpack_two_phase_vars(xvar, z)?;
        let tvn1 = self.fluid().tvn_thermo(t, v1, &x1, true)?;
        let mut jac = self.hyd_twoph_diff_newton_tv(z, xvar, spec)?;
        let mut dx_ds = vec![0.0; dim];
        dx_ds[nc + 1] = match spec {
            TwoPhaseHydrateSpec::LogP(_) => {
                let vs = 2.0 / (1.0 / v1 + 1.0 / v2);
                tvn1.pressure * vs / (R * t)
            }
            _ => 1.0,
        };
        solve_linear_in_place(&mut jac, &mut dx_ds)?;

        let mut dp_ds = v1 * tvn1.dp_dv * dx_ds[nc + 1] + t * tvn1.dp_dt * dx_ds[nc];
        for i in 0..nc {
            if z[i] > 0.0 {
                let dx1_dlnki = (1.0 - beta) * x2[i] * x1[i] / z[i];
                let dx1_dbi = -x1[i] * (x1[i] - x2[i]) / z[i];
                dp_ds += tvn1.dp_dn[i] * (dx1_dlnki * dx_ds[i] + dx1_dbi * dx_ds[nc + 3]);
            }
        }
        Ok((dx_ds, dp_ds))
    }

    // -----------------------------------------------------------------------
    // Three-phase fluid + hydrate system ((2*nc + 7) x (2*nc + 7))
    // -----------------------------------------------------------------------

    /// Residual vector `G` (length `2*nc + 7`) for three-phase fluid + hydrate
    /// (`hydrate_curves::hyd_threeph_fun_newton_tv`).
    pub fn hyd_threeph_fun_newton_tv(
        &self,
        z: &[f64],
        xvar: &[f64],
        spec: ThreePhaseHydrateSpec,
    ) -> Result<Vec<f64>> {
        let nc = self.fluid().num_components();
        let (t, v_y, v_x, v_w, beta, beta_l, beta_w, _kx, _ky, y, x, w) =
            unpack_three_phase_vars(xvar, z)?;
        let tvn_y = self.fluid().tvn_thermo(t, v_y, &y, false)?;
        let tvn_x = self.fluid().tvn_thermo(t, v_x, &x, false)?;
        let tvn_w = self.fluid().tvn_thermo(t, v_w, &w, false)?;
        let hyd = self.fugacity_water_in_hydrate_tvn(t, v_w, &w)?;

        let vs = 3.0 / (1.0 / v_w + 1.0 / v_x + 1.0 / v_y);
        let fac = vs / (R * t);
        let mut g = vec![0.0; 2 * nc + 7];
        for i in 0..nc {
            if z[i] > 0.0 {
                g[i] = tvn_x.ln_fugacity[i] - tvn_w.ln_fugacity[i];
                g[nc + i] = tvn_y.ln_fugacity[i] - tvn_w.ln_fugacity[i];
            }
        }
        g[2 * nc] = w.iter().sum::<f64>() - 1.0;
        g[2 * nc + 1] = y.iter().zip(&x).map(|(a, b)| a - b).sum();
        g[2 * nc + 2] = match spec {
            ThreePhaseHydrateSpec::LogKx { component, value } => xvar[component] - value,
            ThreePhaseHydrateSpec::LogKy { component, value } => xvar[nc + component] - value,
            ThreePhaseHydrateSpec::LogT(val) => xvar[2 * nc] - val,
            ThreePhaseHydrateSpec::Beta(val) => xvar[2 * nc + 1] - val,
            ThreePhaseHydrateSpec::LogVY(val) => xvar[2 * nc + 2] - val,
            ThreePhaseHydrateSpec::LogVX(val) => xvar[2 * nc + 3] - val,
            ThreePhaseHydrateSpec::LogVW(val) => xvar[2 * nc + 4] - val,
            ThreePhaseHydrateSpec::BetaW(val) => xvar[2 * nc + 5] - val,
            ThreePhaseHydrateSpec::BetaL(val) => xvar[2 * nc + 6] - val,
            ThreePhaseHydrateSpec::LogP(ln_p) => (tvn_w.pressure - ln_p.exp()) * fac,
        };
        g[2 * nc + 3] = (tvn_x.pressure - tvn_w.pressure) * fac;
        g[2 * nc + 4] = (tvn_y.pressure - tvn_w.pressure) * fac;
        g[2 * nc + 5] = tvn_w.ln_fugacity[self.water_index()] - hyd.fugacity.ln();
        g[2 * nc + 6] = beta + beta_l + beta_w - 1.0;
        Ok(g)
    }

    /// Analytic `(2*nc + 7) x (2*nc + 7)` row-major Jacobian for three-phase fluid + hydrate
    /// (`hydrate_curves::hyd_threeph_diff_newton_tv`).
    ///
    /// Fixes upstream Fortran line 2420 (`sum(dWdbetaW - dXdbetaW)` -> `sum(dYdbetaW - dXdbetaW)`).
    pub fn hyd_threeph_diff_newton_tv(
        &self,
        z: &[f64],
        xvar: &[f64],
        spec: ThreePhaseHydrateSpec,
    ) -> Result<Vec<f64>> {
        let nc = self.fluid().num_components();
        let dim = 2 * nc + 7;
        let (t, v_y, v_x, v_w, beta, beta_l, beta_w, kx, ky, _y, _x, w) =
            unpack_three_phase_vars(xvar, z)?;
        let y: Vec<f64> = ky.iter().zip(&w).map(|(a, b)| a * b).collect();
        let x: Vec<f64> = kx.iter().zip(&w).map(|(a, b)| a * b).collect();
        let tvn_y = self.fluid().tvn_thermo(t, v_y, &y, true)?;
        let tvn_x = self.fluid().tvn_thermo(t, v_x, &x, true)?;
        let tvn_w = self.fluid().tvn_thermo(t, v_w, &w, true)?;
        let hyd = self.fugacity_water_in_hydrate_tvn(t, v_w, &w)?;

        let lnfug_wh_t = hyd.df_dt / hyd.fugacity;
        let lnfug_wh_v = hyd.df_dv / hyd.fugacity;
        let lnfug_wh_n: Vec<f64> = hyd.df_dn.iter().map(|&d| d / hyd.fugacity).collect();

        let mut fac_vec = vec![0.0; nc];
        let mut dw_dbw = vec![0.0; nc];
        let mut dw_db = vec![0.0; nc];
        let mut dw_dbl = vec![0.0; nc];
        let mut dw_dlnkx = vec![0.0; nc];
        let mut dw_dlnky = vec![0.0; nc];
        for i in 0..nc {
            if z[i] > 0.0 {
                let fv = -w[i] / (beta_w + beta * ky[i] + beta_l * kx[i]);
                fac_vec[i] = fv;
                dw_dbw[i] = fv;
                dw_db[i] = ky[i] * fv;
                dw_dbl[i] = kx[i] * fv;
                dw_dlnkx[i] = kx[i] * beta_l * fv;
                dw_dlnky[i] = ky[i] * beta * fv;
            }
        }
        let dx_dlnkx: Vec<f64> = (0..nc)
            .map(|i| kx[i] * w[i] + kx[i] * dw_dlnkx[i])
            .collect();
        let dx_dlnky: Vec<f64> = (0..nc).map(|i| kx[i] * dw_dlnky[i]).collect();
        let dy_dlnkx: Vec<f64> = (0..nc).map(|i| ky[i] * dw_dlnkx[i]).collect();
        let dy_dlnky: Vec<f64> = (0..nc)
            .map(|i| ky[i] * w[i] + ky[i] * dw_dlnky[i])
            .collect();
        let dx_db: Vec<f64> = (0..nc).map(|i| kx[i] * dw_db[i]).collect();
        let dy_db: Vec<f64> = (0..nc).map(|i| ky[i] * dw_db[i]).collect();
        let dx_dbl: Vec<f64> = (0..nc).map(|i| kx[i] * dw_dbl[i]).collect();
        let dy_dbl: Vec<f64> = (0..nc).map(|i| ky[i] * dw_dbl[i]).collect();
        let dx_dbw: Vec<f64> = (0..nc).map(|i| kx[i] * dw_dbw[i]).collect();
        let dy_dbw: Vec<f64> = (0..nc).map(|i| ky[i] * dw_dbw[i]).collect();

        let inv_sum = 1.0 / v_y + 1.0 / v_x + 1.0 / v_w;
        let vs = 3.0 / inv_sum;
        let fac = vs / (R * t);
        let dvs_dvy_over_vs = 1.0 / (inv_sum * v_y * v_y);
        let dvs_dvx_over_vs = 1.0 / (inv_sum * v_x * v_x);
        let dvs_dvw_over_vs = 1.0 / (inv_sum * v_w * v_w);

        let mut jac = vec![0.0; dim * dim];
        let wi = self.water_index();

        // Fugacity equations rows 0..2*nc
        for r in 0..nc {
            if z[r] > 0.0 {
                for c in 0..nc {
                    jac[r * dim + c] = tvn_x.dln_fugacity_dn[r * nc + c] * dx_dlnkx[c]
                        - tvn_w.dln_fugacity_dn[r * nc + c] * dw_dlnkx[c];
                    jac[r * dim + nc + c] = tvn_x.dln_fugacity_dn[r * nc + c] * dx_dlnky[c]
                        - tvn_w.dln_fugacity_dn[r * nc + c] * dw_dlnky[c];
                    jac[(nc + r) * dim + c] = tvn_y.dln_fugacity_dn[r * nc + c] * dy_dlnkx[c]
                        - tvn_w.dln_fugacity_dn[r * nc + c] * dw_dlnkx[c];
                    jac[(nc + r) * dim + nc + c] = tvn_y.dln_fugacity_dn[r * nc + c] * dy_dlnky[c]
                        - tvn_w.dln_fugacity_dn[r * nc + c] * dw_dlnky[c];
                }
                jac[r * dim + 2 * nc] = t * (tvn_x.dln_fugacity_dt[r] - tvn_w.dln_fugacity_dt[r]);
                jac[(nc + r) * dim + 2 * nc] =
                    t * (tvn_y.dln_fugacity_dt[r] - tvn_w.dln_fugacity_dt[r]);

                jac[r * dim + 2 * nc + 3] = v_x * tvn_x.dln_fugacity_dv[r];
                jac[r * dim + 2 * nc + 4] = -v_w * tvn_w.dln_fugacity_dv[r];
                jac[(nc + r) * dim + 2 * nc + 2] = v_y * tvn_y.dln_fugacity_dv[r];
                jac[(nc + r) * dim + 2 * nc + 4] = -v_w * tvn_w.dln_fugacity_dv[r];

                for c in 0..nc {
                    jac[r * dim + 2 * nc + 1] += tvn_x.dln_fugacity_dn[r * nc + c] * dx_db[c]
                        - tvn_w.dln_fugacity_dn[r * nc + c] * dw_db[c];
                    jac[(nc + r) * dim + 2 * nc + 1] += tvn_y.dln_fugacity_dn[r * nc + c]
                        * dy_db[c]
                        - tvn_w.dln_fugacity_dn[r * nc + c] * dw_db[c];
                    jac[r * dim + 2 * nc + 5] += tvn_x.dln_fugacity_dn[r * nc + c] * dx_dbw[c]
                        - tvn_w.dln_fugacity_dn[r * nc + c] * dw_dbw[c];
                    jac[(nc + r) * dim + 2 * nc + 5] += tvn_y.dln_fugacity_dn[r * nc + c]
                        * dy_dbw[c]
                        - tvn_w.dln_fugacity_dn[r * nc + c] * dw_dbw[c];
                    jac[r * dim + 2 * nc + 6] += tvn_x.dln_fugacity_dn[r * nc + c] * dx_dbl[c]
                        - tvn_w.dln_fugacity_dn[r * nc + c] * dw_dbl[c];
                    jac[(nc + r) * dim + 2 * nc + 6] += tvn_y.dln_fugacity_dn[r * nc + c]
                        * dy_dbl[c]
                        - tvn_w.dln_fugacity_dn[r * nc + c] * dw_dbl[c];
                }
            } else {
                jac[r * dim + r] = 1.0;
                jac[(nc + r) * dim + nc + r] = 1.0;
            }
        }

        // Row 2*nc: sum(W) - 1
        for c in 0..nc {
            jac[(2 * nc) * dim + c] = dw_dlnkx[c];
            jac[(2 * nc) * dim + nc + c] = dw_dlnky[c];
        }
        jac[(2 * nc) * dim + 2 * nc + 1] = dw_db.iter().sum();
        jac[(2 * nc) * dim + 2 * nc + 5] = dw_dbw.iter().sum();
        jac[(2 * nc) * dim + 2 * nc + 6] = dw_dbl.iter().sum();

        // Row 2*nc + 1: sum(Y - X)
        for c in 0..nc {
            jac[(2 * nc + 1) * dim + c] = dy_dlnkx[c] - dx_dlnkx[c];
            jac[(2 * nc + 1) * dim + nc + c] = dy_dlnky[c] - dx_dlnky[c];
        }
        jac[(2 * nc + 1) * dim + 2 * nc + 1] = dy_db.iter().zip(&dx_db).map(|(a, b)| a - b).sum();
        // Fixed upstream typo: dYdbetaW - dXdbetaW (Fortran had dWdbetaW - dXdbetaW).
        jac[(2 * nc + 1) * dim + 2 * nc + 5] = dy_dbw.iter().zip(&dx_dbw).map(|(a, b)| a - b).sum();
        jac[(2 * nc + 1) * dim + 2 * nc + 6] = dy_dbl.iter().zip(&dx_dbl).map(|(a, b)| a - b).sum();

        // Row 2*nc + 3: vs * (Px - Pw) / (R * T), Row 2*nc + 4: vs * (Py - Pw) / (R * T)
        let dpx = tvn_x.pressure - tvn_w.pressure;
        let dpy = tvn_y.pressure - tvn_w.pressure;
        for c in 0..nc {
            jac[(2 * nc + 3) * dim + c] =
                (tvn_x.dp_dn[c] * dx_dlnkx[c] - tvn_w.dp_dn[c] * dw_dlnkx[c]) * fac;
            jac[(2 * nc + 3) * dim + nc + c] =
                (tvn_x.dp_dn[c] * dx_dlnky[c] - tvn_w.dp_dn[c] * dw_dlnky[c]) * fac;
            jac[(2 * nc + 4) * dim + c] =
                (tvn_y.dp_dn[c] * dy_dlnkx[c] - tvn_w.dp_dn[c] * dw_dlnkx[c]) * fac;
            jac[(2 * nc + 4) * dim + nc + c] =
                (tvn_y.dp_dn[c] * dy_dlnky[c] - tvn_w.dp_dn[c] * dw_dlnky[c]) * fac;
        }
        jac[(2 * nc + 3) * dim + 2 * nc] = t * (tvn_x.dp_dt - tvn_w.dp_dt) * fac - dpx * fac;
        jac[(2 * nc + 4) * dim + 2 * nc] = t * (tvn_y.dp_dt - tvn_w.dp_dt) * fac - dpy * fac;
        jac[(2 * nc + 3) * dim + 2 * nc + 2] = v_y * dvs_dvy_over_vs * dpx * fac;
        jac[(2 * nc + 3) * dim + 2 * nc + 3] =
            v_x * tvn_x.dp_dv * fac + v_x * dvs_dvx_over_vs * dpx * fac;
        jac[(2 * nc + 3) * dim + 2 * nc + 4] =
            -v_w * tvn_w.dp_dv * fac + v_w * dvs_dvw_over_vs * dpx * fac;
        jac[(2 * nc + 4) * dim + 2 * nc + 2] =
            v_y * tvn_y.dp_dv * fac + v_y * dvs_dvy_over_vs * dpy * fac;
        jac[(2 * nc + 4) * dim + 2 * nc + 3] = v_x * dvs_dvx_over_vs * dpy * fac;
        jac[(2 * nc + 4) * dim + 2 * nc + 4] =
            -v_w * tvn_w.dp_dv * fac + v_w * dvs_dvw_over_vs * dpy * fac;

        jac[(2 * nc + 3) * dim + 2 * nc + 1] = (0..nc)
            .map(|c| tvn_x.dp_dn[c] * dx_db[c] - tvn_w.dp_dn[c] * dw_db[c])
            .sum::<f64>()
            * fac;
        jac[(2 * nc + 4) * dim + 2 * nc + 1] = (0..nc)
            .map(|c| tvn_y.dp_dn[c] * dy_db[c] - tvn_w.dp_dn[c] * dw_db[c])
            .sum::<f64>()
            * fac;
        jac[(2 * nc + 3) * dim + 2 * nc + 5] = (0..nc)
            .map(|c| tvn_x.dp_dn[c] * dx_dbw[c] - tvn_w.dp_dn[c] * dw_dbw[c])
            .sum::<f64>()
            * fac;
        jac[(2 * nc + 4) * dim + 2 * nc + 5] = (0..nc)
            .map(|c| tvn_y.dp_dn[c] * dy_dbw[c] - tvn_w.dp_dn[c] * dw_dbw[c])
            .sum::<f64>()
            * fac;
        jac[(2 * nc + 3) * dim + 2 * nc + 6] = (0..nc)
            .map(|c| tvn_x.dp_dn[c] * dx_dbl[c] - tvn_w.dp_dn[c] * dw_dbl[c])
            .sum::<f64>()
            * fac;
        jac[(2 * nc + 4) * dim + 2 * nc + 6] = (0..nc)
            .map(|c| tvn_y.dp_dn[c] * dy_dbl[c] - tvn_w.dp_dn[c] * dw_dbl[c])
            .sum::<f64>()
            * fac;

        // Row 2*nc + 5: ln_fW[w] - ln(fug_wh)
        for c in 0..nc {
            if z[c] > 0.0 {
                let d_diff = tvn_w.dln_fugacity_dn[wi * nc + c] - lnfug_wh_n[c];
                jac[(2 * nc + 5) * dim + c] = d_diff * beta_l * kx[c] * fac_vec[c];
                jac[(2 * nc + 5) * dim + nc + c] = d_diff * beta * ky[c] * fac_vec[c];
            }
        }
        jac[(2 * nc + 5) * dim + 2 * nc] = t * (tvn_w.dln_fugacity_dt[wi] - lnfug_wh_t);
        jac[(2 * nc + 5) * dim + 2 * nc + 4] = v_w * (tvn_w.dln_fugacity_dv[wi] - lnfug_wh_v);
        jac[(2 * nc + 5) * dim + 2 * nc + 1] = (0..nc)
            .map(|c| dw_db[c] * (tvn_w.dln_fugacity_dn[wi * nc + c] - lnfug_wh_n[c]))
            .sum();
        jac[(2 * nc + 5) * dim + 2 * nc + 5] = (0..nc)
            .map(|c| dw_dbw[c] * (tvn_w.dln_fugacity_dn[wi * nc + c] - lnfug_wh_n[c]))
            .sum();
        jac[(2 * nc + 5) * dim + 2 * nc + 6] = (0..nc)
            .map(|c| dw_dbl[c] * (tvn_w.dln_fugacity_dn[wi * nc + c] - lnfug_wh_n[c]))
            .sum();

        // Row 2*nc + 6: beta + betaL + betaW - 1
        jac[(2 * nc + 6) * dim + 2 * nc + 1] = 1.0;
        jac[(2 * nc + 6) * dim + 2 * nc + 5] = 1.0;
        jac[(2 * nc + 6) * dim + 2 * nc + 6] = 1.0;

        // Row 2*nc + 2: specification
        match spec {
            ThreePhaseHydrateSpec::LogKx { component, .. } => {
                jac[(2 * nc + 2) * dim + component] = 1.0
            }
            ThreePhaseHydrateSpec::LogKy { component, .. } => {
                jac[(2 * nc + 2) * dim + nc + component] = 1.0
            }
            ThreePhaseHydrateSpec::LogT(_) => jac[(2 * nc + 2) * dim + 2 * nc] = 1.0,
            ThreePhaseHydrateSpec::Beta(_) => jac[(2 * nc + 2) * dim + 2 * nc + 1] = 1.0,
            ThreePhaseHydrateSpec::LogVY(_) => jac[(2 * nc + 2) * dim + 2 * nc + 2] = 1.0,
            ThreePhaseHydrateSpec::LogVX(_) => jac[(2 * nc + 2) * dim + 2 * nc + 3] = 1.0,
            ThreePhaseHydrateSpec::LogVW(_) => jac[(2 * nc + 2) * dim + 2 * nc + 4] = 1.0,
            ThreePhaseHydrateSpec::BetaW(_) => jac[(2 * nc + 2) * dim + 2 * nc + 5] = 1.0,
            ThreePhaseHydrateSpec::BetaL(_) => jac[(2 * nc + 2) * dim + 2 * nc + 6] = 1.0,
            ThreePhaseHydrateSpec::LogP(ln_p) => {
                let ps = ln_p.exp();
                let dpw = tvn_w.pressure - ps;
                for c in 0..nc {
                    if z[c] > 0.0 {
                        jac[(2 * nc + 2) * dim + c] =
                            fac * tvn_w.dp_dn[c] * beta_l * kx[c] * fac_vec[c];
                        jac[(2 * nc + 2) * dim + nc + c] =
                            fac * tvn_w.dp_dn[c] * beta * ky[c] * fac_vec[c];
                    }
                }
                jac[(2 * nc + 2) * dim + 2 * nc] = t * tvn_w.dp_dt * fac - dpw * fac;
                jac[(2 * nc + 2) * dim + 2 * nc + 2] = v_y * dvs_dvy_over_vs * dpw * fac;
                jac[(2 * nc + 2) * dim + 2 * nc + 3] = v_x * dvs_dvx_over_vs * dpw * fac;
                jac[(2 * nc + 2) * dim + 2 * nc + 4] =
                    v_w * tvn_w.dp_dv * fac + v_w * dvs_dvw_over_vs * dpw * fac;
                jac[(2 * nc + 2) * dim + 2 * nc + 1] =
                    (0..nc).map(|c| tvn_w.dp_dn[c] * dw_db[c]).sum::<f64>() * fac;
                jac[(2 * nc + 2) * dim + 2 * nc + 5] =
                    (0..nc).map(|c| tvn_w.dp_dn[c] * dw_dbw[c]).sum::<f64>() * fac;
                jac[(2 * nc + 2) * dim + 2 * nc + 6] =
                    (0..nc).map(|c| tvn_w.dp_dn[c] * dw_dbl[c]).sum::<f64>() * fac;
            }
        }
        Ok(jac)
    }

    /// Solve for a three-phase fluid + hydrate equilibrium point
    /// (`hydrate_curves::newton_three_phase_fluid_hydrate_curve`).
    pub fn newton_three_phase_fluid_hydrate_curve(
        &self,
        z: &[f64],
        x_init: &[f64],
        spec: ThreePhaseHydrateSpec,
    ) -> Result<ThreePhaseHydratePoint> {
        let nc = self.fluid().num_components();
        let dim = 2 * nc + 7;
        if x_init.len() != dim {
            return Err(Error::InvalidInput("x_init length must be 2*nc + 7"));
        }
        let (t_min, t_max) = self.solid_eos().temperature_bounds();
        let mut x = x_init.to_vec();
        let mut x_min = vec![-1.0e100; dim];
        let mut x_max = vec![1.0e100; dim];
        x_min[2 * nc] = t_min.ln();
        x_max[2 * nc] = t_max.ln();
        x_min[2 * nc + 1] = 0.0;
        x_max[2 * nc + 1] = 1.0;
        for k in (2 * nc + 2)..=(2 * nc + 4) {
            x_min[k] = (1.0e-7_f64).ln();
            x_max[k] = (100.0_f64).ln();
        }
        x_min[2 * nc + 5] = 0.0;
        x_max[2 * nc + 5] = 1.0;
        x_min[2 * nc + 6] = 0.0;
        x_max[2 * nc + 6] = 1.0;

        for i in 0..dim {
            x[i] = x[i].clamp(x_min[i], x_max[i]);
        }

        for iter in 1..=60 {
            let g = self.hyd_threeph_fun_newton_tv(z, &x, spec)?;
            let norm = g.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
            if norm < 1.0e-9 {
                let (t, v_y, v_x, v_w, beta, beta_l, beta_w, kx, ky, y, xl, w) =
                    unpack_three_phase_vars(&x, z)?;
                let p = self.fluid().tvn_thermo(t, v_y, &y, false)?.pressure;
                return Ok(ThreePhaseHydratePoint {
                    xvar: x,
                    kx,
                    ky,
                    temperature: t,
                    pressure: p,
                    v_y,
                    v_x,
                    v_w,
                    beta,
                    beta_l,
                    beta_w,
                    y,
                    x: xl,
                    w,
                    residual: norm,
                    iterations: iter,
                });
            }
            let mut jac = self.hyd_threeph_diff_newton_tv(z, &x, spec)?;
            let mut dx: Vec<f64> = g.iter().map(|v| -v).collect();
            solve_linear_in_place(&mut jac, &mut dx)?;

            // Step limiting (fixes upstream Fortran's missing minus sign on betaL).
            let mut scale: f64 = 1.0;
            for i in 0..dim {
                if (2 * nc..=2 * nc + 4).contains(&i) && i != 2 * nc + 1 && dx[i].abs() > 0.5 {
                    scale = scale.min(0.5 / dx[i].abs());
                } else if i < 2 * nc && dx[i].abs() > 2.5 {
                    scale = scale.min(2.5 / dx[i].abs());
                }
                if x[i] + scale * dx[i] < x_min[i] && dx[i] < 0.0 {
                    scale = scale.min((x_min[i] - x[i]) / dx[i]);
                } else if x[i] + scale * dx[i] > x_max[i] && dx[i] > 0.0 {
                    scale = scale.min((x_max[i] - x[i]) / dx[i]);
                }
            }
            let mut alpha = scale;
            for _ in 0..8 {
                let cand: Vec<f64> = x
                    .iter()
                    .zip(&dx)
                    .enumerate()
                    .map(|(i, (&xi, &dxi))| (xi + alpha * dxi).clamp(x_min[i], x_max[i]))
                    .collect();
                if let Ok(gc) = self.hyd_threeph_fun_newton_tv(z, &cand, spec) {
                    let cn = gc.iter().map(|v| v.abs()).fold(0.0_f64, f64::max);
                    if cn < norm || alpha < 1.0e-3 {
                        x = cand;
                        break;
                    }
                }
                alpha *= 0.5;
            }
        }
        Err(Error::NotConverged(
            "newton_three_phase_fluid_hydrate_curve did not converge",
        ))
    }

    /// Sensitivities `(dX/ds, dP/ds)` along the three-phase fluid hydrate curve
    /// (`hydrate_curves::hyd_threeph_newton_tv_extrapolate`).
    pub fn hyd_threeph_newton_tv_extrapolate(
        &self,
        z: &[f64],
        xvar: &[f64],
        spec: ThreePhaseHydrateSpec,
    ) -> Result<(Vec<f64>, f64)> {
        let nc = self.fluid().num_components();
        let dim = 2 * nc + 7;
        let (t, v_y, v_x, v_w, beta, beta_l, beta_w, kx, ky, _y, _x, w) =
            unpack_three_phase_vars(xvar, z)?;
        let tvn_w = self.fluid().tvn_thermo(t, v_w, &w, true)?;
        let mut jac = self.hyd_threeph_diff_newton_tv(z, xvar, spec)?;
        let mut dx_ds = vec![0.0; dim];
        dx_ds[2 * nc + 2] = match spec {
            ThreePhaseHydrateSpec::LogP(_) => {
                let vs = 3.0 / (1.0 / v_y + 1.0 / v_x + 1.0 / v_w);
                tvn_w.pressure * vs / (R * t)
            }
            _ => 1.0,
        };
        solve_linear_in_place(&mut jac, &mut dx_ds)?;

        let mut dp_ds = v_w * tvn_w.dp_dv * dx_ds[2 * nc + 4] + t * tvn_w.dp_dt * dx_ds[2 * nc];
        for i in 0..nc {
            if z[i] > 0.0 {
                let fv = -w[i] / (beta_w + beta * ky[i] + beta_l * kx[i]);
                let dw_dlnkx = kx[i] * beta_l * fv;
                let dw_dlnky = ky[i] * beta * fv;
                let dw_db = ky[i] * fv;
                let dw_dbw = fv;
                let dw_dbl = kx[i] * fv;
                dp_ds += tvn_w.dp_dn[i]
                    * (dw_dlnkx * dx_ds[i]
                        + dw_dlnky * dx_ds[nc + i]
                        + dw_db * dx_ds[2 * nc + 1]
                        + dw_dbw * dx_ds[2 * nc + 5]
                        + dw_dbl * dx_ds[2 * nc + 6]);
            }
        }
        Ok((dx_ds, dp_ds))
    }

    /// Solve for the hydrate appearance temperature (K) at a given pressure (Pa)
    /// in a single-phase fluid of composition `z` (starting from `t_guess` (K) and `phase`).
    pub fn hydrate_appearance_temperature_single_phase(
        &self,
        z: &[f64],
        pressure: f64,
        t_guess: f64,
        phase: Phase,
    ) -> Result<SinglePhaseHydratePoint> {
        positive(pressure, "pressure")?;
        positive(t_guess, "temperature guess")?;
        let v_guess = self
            .fluid()
            .tp_volume(t_guess, pressure, z, phase, false)?
            .value;
        self.newton_single_phase_fluid_hydrate_curve(
            z,
            [t_guess.ln(), v_guess.ln()],
            SinglePhaseHydrateSpec::LogP(pressure.ln()),
        )
    }

    /// Map a two-phase fluid hydrate appearance curve starting from an equilibrium
    /// crossing `x_init` (`[ln K, ln T, ln v1, ln v2, beta]`)
    /// (`hydrate_curves::map_hydrate_curve_two_phase_fluid`).
    #[allow(clippy::too_many_arguments)]
    pub fn map_hydrate_curve_two_phase_fluid(
        &self,
        z: &[f64],
        x_init: &[f64],
        p_min: f64,
        p_max: f64,
        t_min: f64,
        max_points: usize,
    ) -> Result<Vec<TwoPhaseHydratePoint>> {
        let nc = self.fluid().num_components();
        let beta0 = x_init[nc + 3];
        let first =
            self.newton_two_phase_fluid_hydrate_curve(z, x_init, TwoPhaseHydrateSpec::Beta(beta0))?;
        let mut out = vec![first.clone()];
        let mut x = first.xvar.clone();
        let mut p = first.pressure;
        let mut t = first.temperature;

        let mut s_idx: usize = nc + 3; // start by stepping beta downward from 1.0
        let mut sgn: f64 = if beta0 >= 0.5 { -1.0 } else { 1.0 };
        let ds_max = 0.25_f64;
        let ds_min = 0.005_f64;
        let mut ds = 0.01_f64;
        let tuning = 1.2;
        let max_dt = 10.0;
        let max_dp_bar = 15.0;
        let max_dbeta = 0.05;

        let make_spec = |s: usize, val: f64| -> TwoPhaseHydrateSpec {
            if s < nc {
                TwoPhaseHydrateSpec::LogK {
                    component: s,
                    value: val,
                }
            } else if s == nc {
                TwoPhaseHydrateSpec::LogT(val)
            } else if s == nc + 1 {
                TwoPhaseHydrateSpec::LogV1(val)
            } else if s == nc + 2 {
                TwoPhaseHydrateSpec::LogV2(val)
            } else if s == nc + 3 {
                TwoPhaseHydrateSpec::Beta(val)
            } else {
                TwoPhaseHydrateSpec::LogP(val)
            }
        };

        let mut x_old = x.clone();
        while out.len() < max_points {
            let cur_val = if s_idx == nc + 4 { p.ln() } else { x[s_idx] };
            let Ok((mut dx_ds, mut dp_ds)) =
                self.hyd_twoph_newton_tv_extrapolate(z, &x, make_spec(s_idx, cur_val))
            else {
                break;
            };
            let smax = dx_ds
                .iter()
                .enumerate()
                .max_by(|(_, a), (_, b)| a.abs().total_cmp(&b.abs()))
                .map(|(i, _)| i)
                .unwrap_or(nc + 3);
            if smax != s_idx && out.len() > 1 {
                s_idx = smax;
                sgn = (x[s_idx] - x_old[s_idx]).signum();
                if sgn == 0.0 {
                    sgn = -1.0;
                }
                let scale = dx_ds[s_idx];
                dp_ds /= scale;
                for v in &mut dx_ds {
                    *v /= scale;
                }
            }

            let dt_est = ((x[nc] + dx_ds[nc] * ds * sgn).exp() - t).abs();
            if dt_est > max_dt {
                ds = (ds * max_dt / dt_est).clamp(ds_min, ds_max);
            }
            let dp_bar = (dp_ds * ds).abs() / 1.0e5;
            if dp_bar > max_dp_bar {
                ds = (ds * max_dp_bar / dp_bar).clamp(ds_min, ds_max);
            }
            if (dx_ds[nc + 3] * ds).abs() > max_dbeta && dx_ds[nc + 3].abs() > 1.0e-12 {
                ds = (max_dbeta / dx_ds[nc + 3].abs()).clamp(ds_min, ds_max);
            }

            let beta_lin = x[nc + 3] + dx_ds[nc + 3] * ds * sgn;
            let mut hit_beta_edge: Option<f64> = None;
            if beta_lin <= 0.0 && dx_ds[nc + 3] * sgn < -1.0e-10 {
                hit_beta_edge = Some(0.0);
                ds = x[nc + 3] / dx_ds[nc + 3].abs();
                s_idx = nc + 3;
            } else if beta_lin >= 1.0 && dx_ds[nc + 3] * sgn > 1.0e-10 {
                hit_beta_edge = Some(1.0);
                ds = (1.0 - x[nc + 3]).abs() / dx_ds[nc + 3].abs();
                s_idx = nc + 3;
            }

            let p_old = p;
            x_old = x.clone();
            let t_old = t;

            let try_step = |fac: f64| -> Result<TwoPhaseHydratePoint> {
                let mut x_pred: Vec<f64> = x_old
                    .iter()
                    .zip(&dx_ds)
                    .map(|(&xo, &d)| xo + d * ds * sgn * fac)
                    .collect();
                x_pred[nc + 3] = x_pred[nc + 3].clamp(0.0, 1.0);
                let val = if let Some(b_edge) = hit_beta_edge
                    && (fac - 1.0).abs() < 1.0e-12
                {
                    b_edge
                } else if s_idx == nc + 4 {
                    p_old.ln() + ds * sgn * fac
                } else {
                    x_pred[s_idx]
                };
                self.newton_two_phase_fluid_hydrate_curve(z, &x_pred, make_spec(s_idx, val))
            };

            let mut sol = try_step(1.0);
            for fac in [0.5, 0.25, 0.125, 2.0] {
                if sol
                    .as_ref()
                    .is_ok_and(|pt| (pt.temperature - t_old).abs() <= 25.0)
                {
                    break;
                }
                sol = try_step(fac);
            }
            let Ok(mut pt) = sol else {
                break;
            };
            x = pt.xvar.clone();
            p = pt.pressure;
            t = pt.temperature;

            let mut recalc: Option<(usize, f64)> = None;
            if p < p_min {
                recalc = Some((nc + 4, p_min.ln()));
            } else if p >= p_max {
                recalc = Some((nc + 4, p_max.ln()));
            }
            if x[nc] - x_old[nc] < 0.0 && t < t_min + 0.01 {
                recalc = Some((nc, t_min.ln()));
            }
            let exit_beta = pt.beta <= 1.0e-12 || pt.beta >= 1.0 - 1.0e-12;

            if let Some((rs, r_val)) = recalc {
                let r_ds = if rs < nc + 4 {
                    r_val - x_old[rs]
                } else if dp_ds.abs() > 10.0 {
                    (r_val.exp() - p_old) / dp_ds
                } else {
                    ds * sgn
                };
                let mut x_pred: Vec<f64> = x_old
                    .iter()
                    .zip(&dx_ds)
                    .map(|(&xo, &d)| xo + d * r_ds)
                    .collect();
                x_pred[nc + 3] = x_pred[nc + 3].clamp(0.0, 1.0);
                if let Ok(end_pt) =
                    self.newton_two_phase_fluid_hydrate_curve(z, &x_pred, make_spec(rs, r_val))
                {
                    pt = end_pt;
                }
                out.push(pt);
                break;
            }

            let it = pt.iterations;
            out.push(pt);
            if exit_beta {
                break;
            }
            if it < 3 {
                ds *= tuning;
            } else if it > 5 {
                ds /= tuning;
            }
            ds = ds.clamp(ds_min, ds_max);
        }
        Ok(out)
    }
}

impl HydrateModel<Cubic> {
    /// Map the hydrate appearance curve for a cubic fluid mixture from `p_dew_start`
    /// up to `p_max` and down to `t_min` (`hydrate_curves::map_hydrate_appearance_curve`).
    ///
    /// Traces the fluid saturation envelope to locate fluid/hydrate phase-boundary
    /// crossings (`ln f_w(fluid) == ln f_w(hydrate)`), refines each crossing by
    /// bracketing, and maps the connected single-phase and two-phase fluid hydrate
    /// appearance curve segments.
    pub fn map_hydrate_appearance_curve(
        &self,
        z: &[f64],
        p_dew_start: f64,
        p_max: f64,
        t_min: f64,
    ) -> Result<HydrateAppearanceCurve> {
        positive(p_dew_start, "p_dew_start")?;
        positive(p_max, "p_max")?;
        positive(t_min, "t_min")?;
        let nc = self.fluid().num_components();
        if z.len() != nc || z[self.water_index()] <= 0.0 {
            return Err(Error::InvalidInput(
                "hydrate appearance curve requires positive water composition",
            ));
        }

        let env = self.fluid().phase_envelope(
            z,
            EnvelopeOptions {
                start: EnvelopeConstraint::Pressure(p_dew_start),
                maximum_pressure: p_max,
                minimum_temperature: Some(t_min),
                ..Default::default()
            },
        )?;
        let w = self.water_index();
        let mut deltas = Vec::with_capacity(env.points.len());
        for pt in &env.points {
            let (v_parent, x_parent) = if pt.kind == crate::SaturationKind::Dew {
                (pt.vapor_volume, &pt.vapor)
            } else {
                (pt.liquid_volume, &pt.liquid)
            };
            let tvn = self
                .fluid()
                .tvn_thermo(pt.temperature, v_parent, x_parent, false)?;
            let hyd = self.fugacity_water_in_hydrate_tvn(pt.temperature, v_parent, x_parent)?;
            deltas.push(tvn.ln_fugacity[w] - hyd.fugacity.ln());
        }

        let to_1ph_point = |pt: &SinglePhaseHydratePoint| HydrateCurvePoint {
            temperature: pt.temperature,
            pressure: pt.pressure,
            num_fluid_phases: 1,
            v1: pt.volume,
            v2: 0.0,
            v3: 0.0,
            beta1: 1.0,
            beta2: 0.0,
            beta3: 0.0,
            x1: z.to_vec(),
            x2: vec![0.0; nc],
            x3: vec![0.0; nc],
        };
        let to_2ph_point = |pt: &TwoPhaseHydratePoint| HydrateCurvePoint {
            temperature: pt.temperature,
            pressure: pt.pressure,
            num_fluid_phases: 2,
            v1: pt.v1,
            v2: pt.v2,
            v3: 0.0,
            beta1: pt.beta,
            beta2: 1.0 - pt.beta,
            beta3: 0.0,
            x1: pt.x1.clone(),
            x2: pt.x2.clone(),
            x3: vec![0.0; nc],
        };

        let mut curve_points = Vec::new();
        let mut n_cross = 0usize;
        for i in 0..env.points.len().saturating_sub(1) {
            if deltas[i] * deltas[i + 1] > 0.0 {
                continue;
            }
            n_cross += 1;
            let p_a = &env.points[i];
            let p_b = &env.points[i + 1];
            // Refine crossing along the fluid phase envelope by bracketing in pressure/temperature.
            let frac = if (deltas[i + 1] - deltas[i]).abs() > 1.0e-15 {
                (-deltas[i] / (deltas[i + 1] - deltas[i])).clamp(0.0, 1.0)
            } else {
                0.5
            };
            let t_est = p_a.temperature + frac * (p_b.temperature - p_a.temperature);
            let p_est = (p_a.pressure.ln() + frac * (p_b.pressure.ln() - p_a.pressure.ln())).exp();
            let v1_est = if p_a.kind == crate::SaturationKind::Dew {
                (p_a.vapor_volume.ln() + frac * (p_b.vapor_volume.ln() - p_a.vapor_volume.ln()))
                    .exp()
            } else {
                (p_a.liquid_volume.ln() + frac * (p_b.liquid_volume.ln() - p_a.liquid_volume.ln()))
                    .exp()
            };
            let v2_est = if p_a.kind == crate::SaturationKind::Dew {
                (p_a.liquid_volume.ln() + frac * (p_b.liquid_volume.ln() - p_a.liquid_volume.ln()))
                    .exp()
            } else {
                (p_a.vapor_volume.ln() + frac * (p_b.vapor_volume.ln() - p_a.vapor_volume.ln()))
                    .exp()
            };
            let beta_est = if p_a.kind == crate::SaturationKind::Dew {
                1.0
            } else {
                0.0
            };

            let mut x_2ph = vec![0.0; nc + 4];
            for j in 0..nc {
                let k_a = (p_a.vapor[j] / p_a.liquid[j].max(1.0e-30)).clamp(1.0e-15, 1.0e15);
                let k_b = (p_b.vapor[j] / p_b.liquid[j].max(1.0e-30)).clamp(1.0e-15, 1.0e15);
                x_2ph[j] = k_a.ln() + frac * (k_b.ln() - k_a.ln());
            }
            x_2ph[nc] = t_est.ln();
            x_2ph[nc + 1] = v1_est.ln();
            x_2ph[nc + 2] = v2_est.ln();
            x_2ph[nc + 3] = beta_est;

            let crossing = self.newton_two_phase_fluid_hydrate_curve(
                z,
                &x_2ph,
                TwoPhaseHydrateSpec::Beta(beta_est),
            );
            let (t_cross, v1_cross, x_2ph_sol) = match crossing {
                Ok(pt) => (pt.temperature, pt.v1, pt.xvar),
                Err(_) => (t_est, v1_est, x_2ph),
            };

            // Determine single-phase marching direction via VLE stability test
            // (`hydrate_single_initial_step`).
            let sgn_1ph = self.single_phase_initial_direction(z, t_cross, v1_cross, p_est)?;
            let seg_1ph = self.map_hydrate_curve_single_phase_fluid(
                z,
                t_cross,
                v1_cross,
                sgn_1ph,
                p_dew_start,
                p_max,
                t_min,
                400,
            )?;

            if n_cross == 1 {
                for pt in seg_1ph.iter().rev() {
                    curve_points.push(to_1ph_point(pt));
                }
                if let Ok(seg_2ph) = self.map_hydrate_curve_two_phase_fluid(
                    z,
                    &x_2ph_sol,
                    p_dew_start,
                    p_max,
                    t_min,
                    400,
                ) {
                    for pt in &seg_2ph {
                        curve_points.push(to_2ph_point(pt));
                    }
                    self.append_post_two_phase_continuation(
                        z,
                        &seg_2ph,
                        p_dew_start,
                        p_max,
                        t_min,
                        &mut curve_points,
                    );
                }
            } else if curve_points
                .last()
                .is_none_or(|p_last| (p_last.pressure - p_max).abs() > 1.0e-3 * p_max)
            {
                for pt in &seg_1ph {
                    curve_points.push(to_1ph_point(pt));
                }
            }
        }

        // If the primary fluid phase envelope did not cross the hydrate curve
        // (e.g. trace water where the low-pressure envelope follows the water dew
        // branch while the hydrate curve crosses the host-fluid condensation envelope),
        // trace from `p_dew_start` and detect fluid phase-boundary crossings directly
        // via Gibbs stability analysis.
        if curve_points.is_empty() {
            let t_start = pegasus_bracket(
                t_min.max(150.0),
                310.0,
                |t| {
                    let v = self
                        .fluid()
                        .tp_volume(t, p_dew_start, z, Phase::Vapor, false)?
                        .value;
                    let tvn = self.fluid().tvn_thermo(t, v, z, false)?;
                    let hyd = self.fugacity_water_in_hydrate_tvn(t, v, z)?;
                    Ok(tvn.ln_fugacity[w] - hyd.fugacity.ln())
                },
                1.0e-8,
                100,
            )?;
            let v_start = self
                .fluid()
                .tp_volume(t_start, p_dew_start, z, Phase::Vapor, false)?
                .value;
            let seg = self.map_hydrate_curve_single_phase_fluid(
                z,
                t_start,
                v_start,
                -1.0,
                p_dew_start,
                p_max,
                t_min,
                400,
            )?;

            // Locate the first fluid phase-boundary crossing along the single-phase
            // curve, detecting either a two-phase instability (`!stability.stable`) or a
            // jump of the minimum-Gibbs phase across a thin VLE coexistence band
            // (`|v_eq - v| / v > 0.05`).
            let mut crossing_2ph: Option<(usize, Vec<f64>)> = None;
            let mut saw_stable = false;
            for (idx, pt) in seg.iter().enumerate() {
                let v_eq = self
                    .fluid()
                    .tp_volume(pt.temperature, pt.pressure, z, Phase::MinimumGibbs, false)
                    .map(|r| r.value)
                    .unwrap_or(pt.volume);
                let phase_jumped = (v_eq - pt.volume).abs() > 0.05 * pt.volume.max(v_eq);
                let is_stable = !phase_jumped
                    && self
                        .fluid()
                        .stability(pt.temperature, pt.pressure, z)
                        .map(|s| s.stable)
                        .unwrap_or(true);
                if is_stable {
                    saw_stable = true;
                    continue;
                }
                if saw_stable && idx > 0 {
                    let prev = &seg[idx - 1];
                    let t_mid = 0.5 * (prev.temperature + pt.temperature);
                    let p_mid = (0.5 * (prev.pressure.ln() + pt.pressure.ln())).exp();
                    let (v_v, v_l, ln_k) = if let Ok(flash) =
                        self.fluid().tp_flash(pt.temperature, pt.pressure, z)
                        && flash.phase == crate::FlashPhase::TwoPhase
                    {
                        let vv = self
                            .fluid()
                            .tp_volume(
                                pt.temperature,
                                pt.pressure,
                                &flash.vapor,
                                Phase::Vapor,
                                false,
                            )
                            .map(|r| r.value)
                            .unwrap_or(prev.volume.max(v_eq));
                        let vl = self
                            .fluid()
                            .tp_volume(
                                pt.temperature,
                                pt.pressure,
                                &flash.liquid,
                                Phase::Liquid,
                                false,
                            )
                            .map(|r| r.value)
                            .unwrap_or(prev.volume.min(v_eq));
                        let kvec: Vec<f64> = (0..nc)
                            .map(|j| {
                                (flash.vapor[j] / flash.liquid[j].max(1.0e-30))
                                    .clamp(1.0e-15, 1.0e15)
                                    .ln()
                            })
                            .collect();
                        (vv, vl, kvec)
                    } else if let (Ok(fv), Ok(fl)) = (
                        self.fluid()
                            .tp_fugacity(t_mid, p_mid, z, Phase::Vapor, false),
                        self.fluid()
                            .tp_fugacity(t_mid, p_mid, z, Phase::Liquid, false),
                    ) {
                        let kvec: Vec<f64> = (0..nc)
                            .map(|j| (fl.ln_phi[j] - fv.ln_phi[j]).clamp(-30.0, 30.0))
                            .collect();
                        (fv.volume, fl.volume, kvec)
                    } else {
                        continue;
                    };
                    let beta_edge = if (prev.volume - v_v).abs() <= (prev.volume - v_l).abs() {
                        1.0
                    } else {
                        0.0
                    };
                    let mut x_2ph = vec![0.0; nc + 4];
                    x_2ph[..nc].copy_from_slice(&ln_k);
                    x_2ph[nc] = t_mid.ln();
                    x_2ph[nc + 1] = v_v.ln();
                    x_2ph[nc + 2] = v_l.ln();
                    x_2ph[nc + 3] = beta_edge;
                    if let Ok(solved) = self.newton_two_phase_fluid_hydrate_curve(
                        z,
                        &x_2ph,
                        TwoPhaseHydrateSpec::Beta(beta_edge),
                    ) {
                        crossing_2ph = Some((idx, solved.xvar));
                        break;
                    }
                }
            }

            if let Some((split_idx, x_cross)) = crossing_2ph {
                for pt in &seg[..split_idx] {
                    curve_points.push(to_1ph_point(pt));
                }
                if let Ok(seg_2ph) = self.map_hydrate_curve_two_phase_fluid(
                    z,
                    &x_cross,
                    p_dew_start,
                    p_max,
                    t_min,
                    400,
                ) {
                    for pt in &seg_2ph {
                        curve_points.push(to_2ph_point(pt));
                    }
                    self.append_post_two_phase_continuation(
                        z,
                        &seg_2ph,
                        p_dew_start,
                        p_max,
                        t_min,
                        &mut curve_points,
                    );
                }
            } else {
                for pt in &seg {
                    curve_points.push(to_1ph_point(pt));
                }
            }
        }

        Ok(HydrateAppearanceCurve {
            points: curve_points,
        })
    }

    fn append_post_two_phase_continuation(
        &self,
        z: &[f64],
        seg_2ph: &[TwoPhaseHydratePoint],
        p_dew_start: f64,
        p_max: f64,
        t_min: f64,
        curve_points: &mut Vec<HydrateCurvePoint>,
    ) {
        let nc = self.fluid().num_components();
        let Some(last_2ph) = seg_2ph.last() else {
            return;
        };
        if last_2ph.pressure >= p_max * (1.0 - 1.0e-4) || last_2ph.temperature <= t_min + 0.05 {
            return;
        }
        let v_cont = if last_2ph.beta <= 1.0e-9 {
            Some(last_2ph.v2)
        } else if last_2ph.beta >= 1.0 - 1.0e-9 {
            Some(last_2ph.v1)
        } else {
            None
        };
        let Some(v_start) = v_cont else {
            return;
        };
        if let Ok(sgn_cont) =
            self.single_phase_initial_direction(z, last_2ph.temperature, v_start, last_2ph.pressure)
            && let Ok(seg_cont) = self.map_hydrate_curve_single_phase_fluid(
                z,
                last_2ph.temperature,
                v_start,
                sgn_cont,
                p_dew_start,
                p_max,
                t_min,
                400,
            )
        {
            for pt in seg_cont.iter().skip(1) {
                curve_points.push(HydrateCurvePoint {
                    temperature: pt.temperature,
                    pressure: pt.pressure,
                    num_fluid_phases: 1,
                    v1: pt.volume,
                    v2: 0.0,
                    v3: 0.0,
                    beta1: 1.0,
                    beta2: 0.0,
                    beta3: 0.0,
                    x1: z.to_vec(),
                    x2: vec![0.0; nc],
                    x3: vec![0.0; nc],
                });
            }
        }
    }

    fn single_phase_initial_direction(&self, z: &[f64], t: f64, v: f64, p: f64) -> Result<f64> {
        let preferred = if p < 2.0e5 { -1.0 } else { 1.0 };
        for sgn in [preferred, -preferred] {
            let v_pert = v * (1.0 + sgn * 1.0e-3);
            if let Ok(pt) = self.newton_single_phase_fluid_hydrate_curve(
                z,
                [t.ln(), v_pert.ln()],
                SinglePhaseHydrateSpec::LogV(v_pert.ln()),
            ) && pt.pressure > 0.0
                && let Ok(stab) = self.fluid().stability(pt.temperature, pt.pressure, z)
                && stab.stable
            {
                return Ok(sgn);
            }
        }
        Ok(preferred)
    }
}
