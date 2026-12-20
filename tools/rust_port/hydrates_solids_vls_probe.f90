! Isolated exact-source Fortran probe for solideos.f90, h2o_gibbs fluid coupling,
! vls.f90, solid_saturation.f90 (multicomponent / 3-phase / scaled correlations),
! hydrate.f90, and hydrate_curves.f90.
! One model per process (ThermoPack uses module globals).
program hydrates_solids_vls_probe
  use eoslibinit, only: init_cubic, init_cpa
  use thermopack_constants, only: LIQPH, VAPPH, SOLIDPH, SINGLEPH
  use thermopack_var, only: get_active_thermo_model, thermo_model, nc, nph
  use solideos, only: solid_init, solid_thermo, solid_enthalpy, solid_entropy, &
       solid_specificVolume, solidForming, isFormingSolid, CO2GIBBSMODEL, H2OGIBBSMODEL, &
       solidComp, nSolid
  use vls, only: vlsThermo, vlsSpecificVolume, vlsEnthalpy, vlsEntropy, &
       mpSpecificVolume, mpEnthalpy, mpEntropy, &
       specificEnthalpyVLWS, specificVolumeVLWS, specificEntropyVLWS
  use solid_saturation, only: solidFluidEqSingleComp, solidPointOnEnvelope, &
       newton_extrapolate_solid, solidPointOnEnvelopeThreePh, &
       newton_extrapolate_threePh, tripleAreaEdge, threePhaseLineTemperature, &
       tripleLineDiff, melting_pressure_correlation, sublimation_pressure_correlation, &
       TRIPLE, VARFLUID, VARSOLID
  use saturation, only: specP, specT
  use hydrate, only: init_hydrate_model, fugacity_water_in_hydrate_TPx, &
       fugacity_water_in_hydrate_TVn, poynting_water_ice, &
       pure_water_melting_temperature, get_langmuir_constants_kihara, &
       kihara_w_over_kT, kihara_integrand_diff, calc_zero_kihara_integrand, &
       Ptriple, water_idx
  use hydrate_curves, only: newton_single_phase_fluid_hydrate_curve, &
       newton_two_phase_fluid_hydrate_curve, map_hydrate_appearance_curve, &
       hyd_twoph_fun_newton_tv
  use eos, only: thermo, specificVolume
  use eostv, only: pressure
  implicit none

  character(len=64) :: mode, variant, comps, eos_str, mix_str, ref_str, solid_comp
  integer :: n_comp, phase_flag, solid_idx, i, j, k, iter, ierr, use_ice_i, s_flag, n_pts
  real :: t, p, v, beta_sol, beta_v, beta_l, beta_w, dln_s
  real :: lnfugs, lnfugst, lnfugsp, h, dhdt, dhdp, s_val, dsdt, dsdp, vol, dvdt, dvdp
  real :: fug_wh, fug_wh_t, fug_wh_v, fug_w, fug_wt, fug_wp, t_melt, r0, r0_t
  real :: w_kt, w_kt_r, kfun, kfun_t, kfun_r, dt_dp, dbeta_dlnp, dlnt_dlnp, db_dbs
  real :: t_tr, p_tr, p_spec, t_lo, t_hi, p_lo, p_hi
  logical :: use_ice, is_form, is_conv
  real, allocatable :: z(:), zs(:), x(:), y(:), w_vec(:), kvec(:), fug_wh_n(:)
  real, allocatable :: lnfug(:), lnfugt(:), lnfugp(:), lnfugx(:,:)
  real, allocatable :: dvdx(:), dhdx(:), dsdx(:)
  real, allocatable :: c_lang(:,:), ct_lang(:,:)
  real, allocatable :: dng_dlnp(:), dng_dbs(:), dnl_dbs(:)
  real, allocatable :: x_2ph(:), param_2ph(:), g_2ph(:)
  real :: kparam(6), x_1ph(2), param_1ph(8), dXds_2(2)
  real :: t_arr(10), p_arr(10), t_hyd(500), p_hyd(500)
  real :: beta_arr(3), xx_arr(3, 4), beta_s_out
  integer :: ph_arr(3), n_hyd
  type(thermo_model), pointer :: act_mod

  read(*,'(A)') mode
  read(*,'(A)') variant

  ! ---- Defect probes ----
  if (trim(mode) == 'DEFECT') then
    if (trim(variant) == 'hydrate_tpx_missing_x') then
      call init_cubic('CO2,H2O', 'SRK')
      call init_hydrate_model('DEFAULT', use_solid_eos=.true.)
      allocate(z(2))
      z = (/ 0.9999, 0.0001 /)
      t = 265.0
      p = 2.0e6
      call specificVolume(t, p, z, VAPPH, v)
      call fugacity_water_in_hydrate_TPx(t, p, z, VAPPH, fug_wh)
      call fugacity_water_in_hydrate_TVn(t, v, z, fug_w)
      write(*,'(A,2(1X,ES25.16E3))') 'DEFECT_HYD_TPX', fug_wh, fug_w
      stop
    else if (trim(variant) == 'hydrate_kihara_unmatched_fallback') then
      call init_cubic('C1,H2O', 'SRK')
      call init_hydrate_model('UNKNOWN_REF', use_solid_eos=.true.)
      allocate(c_lang(2,2), ct_lang(2,2))
      call get_langmuir_constants_kihara(273.16, c_lang, ct_lang)
      write(*,'(A,2(1X,ES25.16E3))') 'DEFECT_KIHARA_FALLBACK', c_lang(1,1), c_lang(1,2)
      stop
    else if (trim(variant) == 'hydrate_poynting_dt') then
      call init_cubic('CO2,H2O', 'SRK')
      call init_hydrate_model('DEFAULT', use_solid_eos=.false.)
      t = 260.0
      p = 5.0e6
      call poynting_water_ice(t, p, fug_w, fug_wt, fug_wp)
      call poynting_water_ice(t + 1.0e-5, p, h)
      call poynting_water_ice(t - 1.0e-5, p, s_val)
      write(*,'(A,2(1X,ES25.16E3))') 'DEFECT_POYNTING_DT', fug_wt, (h - s_val)/(2.0e-5)
      stop
    else if (trim(variant) == 'solid_fluid_eq_spect') then
      call init_cubic('CO2', 'PR')
      call solid_init('CO2')
      allocate(z(1), x(1), y(1))
      z = (/ 1.0 /)
      t = 216.8
      p = 5.5e5
      call solidFluidEqSingleComp(z, y, x, t, p, specT, LIQPH, ierr=ierr)
      write(*,'(A,I6,2(1X,ES25.16E3))') 'DEFECT_SPECT', ierr, t, p
      stop
    else if (trim(variant) == 'solid_h2o_cp_mw') then
      call init_cubic('H2O', 'SRK')
      call solid_init('H2O')
      allocate(z(1))
      z = (/ 1.0 /)
      t = 250.0
      p = 1.0e5
      call solid_enthalpy(t, p, z, h, dhdt, dhdp)
      call solid_enthalpy(t + 1.0e-4, p, z, s_val)
      call solid_enthalpy(t - 1.0e-4, p, z, vol)
      write(*,'(A,2(1X,ES25.16E3))') 'DEFECT_H2O_CP', dhdt, (s_val - vol)/(2.0e-4)
      stop
    else
      write(*,'(A)') 'UNKNOWN_DEFECT'
      stop 1
    end if
  end if

  ! ---- Normal parity modes ----
  read(*,'(A)') comps
  read(*,'(A)') eos_str
  read(*,'(A)') mix_str
  read(*,'(A)') ref_str
  read(*,'(A)') solid_comp
  read(*,*) n_comp, phase_flag

  if (trim(eos_str) == 'CPA-SRK') then
    call init_cpa(trim(comps), 'SRK', mixing=trim(mix_str), parameter_reference=trim(ref_str))
  else if (trim(eos_str) == 'CPA-PR') then
    call init_cpa(trim(comps), 'PR', mixing=trim(mix_str), parameter_reference=trim(ref_str))
  else
    call init_cubic(trim(comps), trim(eos_str), mixing=trim(mix_str), parameter_reference=trim(ref_str))
  end if

  allocate(z(n_comp), zs(n_comp), x(n_comp), y(n_comp), w_vec(n_comp), kvec(n_comp))
  allocate(lnfug(n_comp), lnfugt(n_comp), lnfugp(n_comp), lnfugx(n_comp, n_comp))
  allocate(dvdx(n_comp), dhdx(n_comp), dsdx(n_comp), fug_wh_n(n_comp))

  ! 1. SOLID_COUPLED: solideos.f90 (H2O ice Ih + CO2 dry ice coupled to Cubic/CPA)
  if (trim(mode) == 'SOLID_COUPLED') then
    read(*,*) t, p
    read(*,*) z
    call solid_init(trim(solid_comp))
    act_mod => get_active_thermo_model()
    if (trim(solid_comp) == 'CO2') then
      solid_idx = CO2GIBBSMODEL
    else
      solid_idx = H2OGIBBSMODEL
    end if
    t_tr = act_mod%comps(solid_idx)%p_comp%ttr
    p_tr = act_mod%comps(solid_idx)%p_comp%ptr
    call solid_thermo(t, p, z, lnfugs, lnfugst, lnfugsp)
    call solid_enthalpy(t, p, z, h, dhdt, dhdp)
    call solid_entropy(t, p, z, s_val, dsdt, dsdp)
    call solid_specificVolume(t, p, z, vol, dvdt, dvdp)
    write(*,'(A,14(1X,ES25.16E3))') 'SOLID_COUPLED', &
         t_tr, p_tr, lnfugs, lnfugst, lnfugsp, h, dhdt, dhdp, s_val, dsdt, dsdp, vol, dvdt, dvdp

  ! 2. SOLID_FORMING: solideos::isFormingSolid
  else if (trim(mode) == 'SOLID_FORMING') then
    read(*,*) t, p
    read(*,*) z
    call solid_init(trim(solid_comp))
    beta_arr = 0.0
    beta_arr(1) = 1.0
    xx_arr = 0.0
    xx_arr(1, 1:n_comp) = z
    ph_arr = 0
    ph_arr(1) = phase_flag
    is_form = isFormingSolid(1, t, p, z, beta_arr(1:nph), xx_arr(1:nph, 1:n_comp), ph_arr(1:nph), beta_s_out)
    write(*,'(A,2(1X,ES25.16E3))') 'SOLID_FORMING', merge(1.0d0, 0.0d0, is_form), beta_s_out

  ! 3. VLS_SINGLE: vlsThermo / vlsSpecificVolume / vlsEnthalpy / vlsEntropy
  else if (trim(mode) == 'VLS_SINGLE') then
    read(*,*) t, p
    read(*,*) z
    call solid_init(trim(solid_comp))
    call vlsThermo(t, p, z, phase_flag, lnfug, lnfugt, lnfugp, lnfugx)
    call vlsSpecificVolume(t, p, z, phase_flag, vol, dvdt, dvdp, dvdx)
    call vlsEnthalpy(t, p, z, phase_flag, h, dhdt, dhdp, dhdx)
    call vlsEntropy(t, p, z, phase_flag, s_val, dsdt, dsdp, dsdx)
    write(*,'(A)', advance='no') 'VLS_SINGLE'
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') lnfug(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') lnfugt(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') lnfugp(i)
    end do
    write(*,'(9(1X,ES25.16E3))', advance='no') vol, dvdt, dvdp, h, dhdt, dhdp, s_val, dsdt, dsdp
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') dvdx(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') dhdx(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') dsdx(i)
    end do
    write(*,*)

  ! 4. VLS_VLWS: specificVolumeVLWS / specificEnthalpyVLWS / specificEntropyVLWS
  else if (trim(mode) == 'VLS_VLWS') then
    read(*,*) t, p
    read(*,*) beta_v, beta_l, beta_w, beta_sol
    read(*,*) y
    read(*,*) x
    read(*,*) w_vec
    read(*,*) zs
    z = beta_v*y + beta_l*x + beta_w*w_vec + beta_sol*zs
    call solid_init(trim(solid_comp))
    call specificVolumeVLWS(n_comp, nph, t, p, z, &
         beta_v, y, beta_v > 0.0, &
         beta_l, x, beta_l > 0.0, &
         beta_w, w_vec, beta_w > 0.0, &
         beta_sol, zs, beta_sol > 0.0, vol)
    call specificEnthalpyVLWS(n_comp, nph, t, p, z, &
         beta_v, y, beta_v > 0.0, &
         beta_l, x, beta_l > 0.0, &
         beta_w, w_vec, beta_w > 0.0, &
         beta_sol, zs, beta_sol > 0.0, h)
    call specificEntropyVLWS(n_comp, nph, t, p, z, &
         beta_v, y, beta_v > 0.0, &
         beta_l, x, beta_l > 0.0, &
         beta_w, w_vec, beta_w > 0.0, &
         beta_sol, zs, beta_sol > 0.0, s_val)
    write(*,'(A,3(1X,ES25.16E3))') 'VLS_VLWS', vol, h, s_val

  ! 5. SOLID_SINGLE_EQ: solidFluidEqSingleComp (specP)
  else if (trim(mode) == 'SOLID_SINGLE_EQ') then
    read(*,*) t, p
    read(*,*) z
    call solid_init(trim(solid_comp))
    call solidFluidEqSingleComp(z, y, x, t, p, specP, phase_flag, ierr=ierr, dTdP=dt_dp)
    if (ierr /= 0) stop 2
    write(*,'(A,3(1X,ES25.16E3))') 'SOLID_SINGLE_EQ', t, p, dt_dp

  ! 6. SOLID_POINT_ENV: solidPointOnEnvelope + newton_extrapolate_solid (multicomponent)
  else if (trim(mode) == 'SOLID_POINT_ENV') then
    read(*,*) t, p, beta_sol, s_flag, dln_s
    read(*,*) z
    call solid_init(trim(solid_comp))
    solid_idx = solidComp(1)
    if (s_flag == 1) then
      iter = solidPointOnEnvelope(z, t, p, phase_flag, beta_sol, solid_idx, 1, log(t), ierr)
    else
      iter = solidPointOnEnvelope(z, t, p, phase_flag, beta_sol, solid_idx, 2, log(p), ierr)
    end if
    if (ierr /= 0) stop 3
    t_tr = t
    p_tr = p
    call newton_extrapolate_solid(z, t_tr, p_tr, beta_sol, phase_flag, s_flag, solid_idx, &
         merge(log(t), log(p), s_flag == 1), dln_s, dXds_2)
    write(*,'(A,6(1X,ES25.16E3))') 'SOLID_POINT_ENV', t, p, dXds_2(1), dXds_2(2), t_tr, p_tr

  ! 7. SOLID_THREE_PH: tripleAreaEdge (lower & upper) + threePhaseLineTemperature + tripleLineDiff
  else if (trim(mode) == 'SOLID_THREE_PH') then
    read(*,*) p_spec
    read(*,*) z
    call solid_init(trim(solid_comp))
    solid_idx = solidComp(1)
    call tripleAreaEdge(z, t_lo, p_lo, solid_idx, .true., ierr, kvec)
    if (ierr /= 0) stop 4
    call tripleAreaEdge(z, t_hi, p_hi, solid_idx, .false., ierr)
    if (ierr /= 0) stop 5
    call threePhaseLineTemperature(t, p_spec, z, x, y, beta_v, solid_idx, is_conv)
    if (.not. is_conv) stop 6
    kvec = y / x
    allocate(dng_dlnp(n_comp), dng_dbs(n_comp), dnl_dbs(n_comp))
    call tripleLineDiff(z, kvec, t, p_spec, beta_v, solid_idx, &
         dbeta_dlnp, dlnt_dlnp, dng_dlnp, db_dbs, dng_dbs, dnl_dbs)
    write(*,'(A,9(1X,ES25.16E3))', advance='no') 'SOLID_THREE_PH', &
         t_lo, p_lo, t_hi, p_hi, t, beta_v, dbeta_dlnp, dlnt_dlnp, db_dbs
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') x(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') y(i)
    end do
    write(*,*)

  ! 8. SOLID_CORR_SCALED: melting/sublimation correlation with scale_to_eos=.true.
  else if (trim(mode) == 'SOLID_CORR_SCALED') then
    read(*,*) t, solid_idx, n_pts
    if (trim(variant) == 'melting') then
      call melting_pressure_correlation(t, solid_idx, .true., n_pts, t_arr(1:n_pts), p_arr(1:n_pts), ierr)
    else
      call sublimation_pressure_correlation(t, solid_idx, .true., n_pts, t_arr(1:n_pts), p_arr(1:n_pts), ierr)
    end if
    if (ierr /= 0) stop 7
    write(*,'(A)', advance='no') 'SOLID_CORR_SCALED'
    do i = 1, n_pts
      write(*,'(2(1X,ES25.16E3))', advance='no') t_arr(i), p_arr(i)
    end do
    write(*,*)

  ! 9. HYDRATE_KERNEL: Kihara w/kT, integrand_diff, r0/r0_T, Langmuir C/C_T, Ptriple
  else if (trim(mode) == 'HYDRATE_KERNEL') then
    read(*,*) t, r0
    read(*,*) kparam
    call init_hydrate_model(trim(ref_str), use_solid_eos=.true.)
    call kihara_w_over_kT(r0, 6, kparam, w_kt, w_kt_r)
    call kihara_integrand_diff(r0, 6, kparam, kfun, kfun_t, kfun_r)
    call calc_zero_kihara_integrand(6, kparam, t_tr, p_tr)
    allocate(c_lang(n_comp, 2), ct_lang(n_comp, 2))
    call get_langmuir_constants_kihara(t, c_lang, ct_lang)
    write(*,'(A,8(1X,ES25.16E3))', advance='no') 'HYDRATE_KERNEL', &
         Ptriple, w_kt, w_kt_r, kfun, kfun_t, kfun_r, t_tr, p_tr
    do i = 1, n_comp
      write(*,'(4(1X,ES25.16E3))', advance='no') c_lang(i,1), c_lang(i,2), ct_lang(i,1), ct_lang(i,2)
    end do
    write(*,*)

  ! 10. HYDRATE_TVN: fugacity_water_in_hydrate_TVn + baseline TPx + pure_water_melting_temperature
  else if (trim(mode) == 'HYDRATE_TVN') then
    read(*,*) t, v, p, use_ice_i
    read(*,*) z
    use_ice = (use_ice_i /= 0)
    call init_hydrate_model(trim(ref_str), use_solid_eos=use_ice)
    call fugacity_water_in_hydrate_TVn(t, v, z, fug_wh, fug_wh_t, fug_wh_v, fug_wh_n)
    call fugacity_water_in_hydrate_TPx(t, p, z, phase_flag, fug_w)
    call pure_water_melting_temperature(p, t_melt, ierr)
    write(*,'(A,5(1X,ES25.16E3))', advance='no') 'HYDRATE_TVN', &
         fug_wh, fug_wh_t, fug_wh_v, fug_w, t_melt
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') fug_wh_n(i)
    end do
    write(*,*)

  ! 11. HYDRATE_POYNTING: poynting_water_ice
  else if (trim(mode) == 'HYDRATE_POYNTING') then
    read(*,*) t, p
    call init_hydrate_model(trim(ref_str), use_solid_eos=.false.)
    call poynting_water_ice(t, p, fug_w, fug_wt, fug_wp)
    write(*,'(A,3(1X,ES25.16E3))') 'HYDRATE_POYNTING', fug_w, fug_wt, fug_wp

  ! 12. HYDRATE_CURVE_1PH: newton_single_phase_fluid_hydrate_curve
  else if (trim(mode) == 'HYDRATE_CURVE_1PH') then
    read(*,*) t, v, s_flag
    read(*,*) z
    call init_hydrate_model(trim(ref_str), use_solid_eos=.true.)
    x_1ph = (/ log(t), log(v) /)
    param_1ph(1:n_comp) = z
    param_1ph(n_comp+1) = real(s_flag)
    if (s_flag == 1) then
      param_1ph(n_comp+2) = log(t)
    else if (s_flag == 2) then
      param_1ph(n_comp+2) = log(v)
    else
      p = pressure(t, v, z)
      param_1ph(n_comp+2) = log(p)
    end if
    iter = newton_single_phase_fluid_hydrate_curve(x_1ph, param_1ph(1:n_comp+2), ierr)
    if (ierr /= 0) stop 8
    t = exp(x_1ph(1))
    v = exp(x_1ph(2))
    p = pressure(t, v, z)
    write(*,'(A,3(1X,ES25.16E3))') 'HYDRATE_CURVE_1PH', t, v, p

  ! 13. HYDRATE_CURVE_2PH: newton_two_phase_fluid_hydrate_curve
  else if (trim(mode) == 'HYDRATE_CURVE_2PH') then
    allocate(x_2ph(n_comp+4), param_2ph(n_comp+2), g_2ph(n_comp+4))
    read(*,*) x_2ph
    read(*,*) z
    call init_hydrate_model(trim(ref_str), use_solid_eos=.true.)
    param_2ph(1:n_comp) = z
    param_2ph(n_comp+1) = real(n_comp + 4)
    param_2ph(n_comp+2) = x_2ph(n_comp + 4)
    iter = newton_two_phase_fluid_hydrate_curve(x_2ph, param_2ph, t, p, ierr)
    if (ierr /= 0) stop 9
    write(*,'(A,2(1X,ES25.16E3))', advance='no') 'HYDRATE_CURVE_2PH', t, p
    do i = 1, n_comp + 4
      write(*,'(1X,ES25.16E3)', advance='no') x_2ph(i)
    end do
    write(*,*)

  ! 14. HYDRATE_MAP: map_hydrate_appearance_curve
  else if (trim(mode) == 'HYDRATE_MAP') then
    read(*,*) p_lo, p_hi, t_lo
    read(*,*) z
    call init_hydrate_model(trim(ref_str), use_solid_eos=.true.)
    call map_hydrate_appearance_curve(z, p_lo, p_hi, t_lo, 500, n_hyd, t_hyd, p_hyd, print_to_file=.false.)
    if (n_hyd < 3) stop 10
    write(*,'(A,7(1X,ES25.16E3))') 'HYDRATE_MAP', real(n_hyd), &
         t_hyd(1), p_hyd(1), t_hyd(n_hyd/2), p_hyd(n_hyd/2), t_hyd(n_hyd), p_hyd(n_hyd)

  else
    write(*,'(A)') 'UNKNOWN_MODE'
    stop 99
  end if
end program hydrates_solids_vls_probe
