! Isolated exact-source Fortran probe for PR 8 residual-EOS family completion:
! - Three-parameter cubics (SW, PT): eosdata, init_cubic, init_thermo, init_cubic_pseudo,
!   TP thermo/caloric/volume/pseudo/sound, TV Helmholtz (10 blocks) + pressure + F_VVV + virial + sound.
! - PeTS SAFT interface hooks: calc_saft_dispersion, calc_saft_hard_sphere, alpha,
!   de_Broglie_wavelength, capped potential, estimate_critical_parameters, sound_velocity_2ph.
! - MBWR completion: MBWR_stableDensity, MBWR_density, sound_velocity_2ph, TV/TP flashes.
! - NIST_MEOS_MIX: residual TP + TV ideal Helmholtz (Fideal).
! - Upstream d68c794 fail-closed defect/boundary probes:
!   lj_uv_unknown_eos, meos_ref_state_noop, mbwr_stable_density_unit_bug,
!   mbwr_meta_extrem_overwrite, tv_fres_meos_mix_stops, tv_fres_vvv_noncubic_stops.
! One model per process (ThermoPack uses module globals).
program residual_eos_completion_probe
  use eosdata, only: get_eos_index, isSRKEOS, isPREOS, isSAFTEOS
  use eoslibinit, only: init_cubic, init_cubic_pseudo, init_thermo, init_multiparameter, &
       init_pets, init_lj, init_pcsaft
  use thermopack_constants, only: LIQPH, VAPPH, TWOPH, SINGLEPH, MINGIBBSPH, &
       PROP_OVERALL, PROP_RESIDUAL, PROP_IDEAL
  use thermopack_var, only: get_active_thermo_model, get_active_eos, thermo_model, &
       base_eos_param, nc
  use eos, only: thermo, zfac, specificVolume, enthalpy, entropy, residualGibbs, &
       pseudo, moleWeight
  use eostv, only: Fres, Fideal, pressure, internal_energy_tv, free_energy_tv, &
       entropy_tv, enthalpy_tv, virial_coefficients
  use single_phase, only: TV_CalcFres
  use speed_of_sound, only: singlePhaseSpeedOfSound, sound_velocity_2ph, speed_of_sound_TV
  use saft_interface, only: calc_saft_dispersion, calc_saft_hard_sphere, alpha, &
       de_Broglie_wavelength, potential, estimate_critical_parameters
  use eos_parameters, only: single_eos, meos_idealmix, get_single_eos_pointer, single_eos_alloc
  use multiparameter_idealmix, only: calc_multiparameter_idealmix_zfac, &
       calc_multiparameter_idealmix_enthalpy, calc_multiparameter_idealmix_entropy, &
       calc_multiparameter_idealmix_Gres, calc_multiparameter_idealmix_fugacity
  use thermopack_constants, only: Rgas_default
  use mbwr, only: makeParam, MBWR_density, MBWR_pressure, newton_density, find_extremum
  use mbwr_additional, only: MBWR_stableDensity, MBWR_Gres
  use saturation, only: safe_bubP
  implicit none

  character(len=64) :: mode, submode, comps, eos_str, alpha_str, ref_str
  integer :: n_comp, phase_flag, ophase, i, j, eos_idx, eos_subidx, ph_found, ierr
  logical :: is_srk, is_pr, is_saft, found_ext
  real :: t, p, v, zf, h, dhdt, dhdp, hr, dhrdt, dhrdp, s, dsdt, dsdp
  real :: sr, dsrdt, dsrdp, gr, dgrdt, dgrdp, dvdt, dvdp, dzdt, dzdp
  real :: sos, sos_tv, tpc, ppc, acfpc, zpc, vpc, b_vir, c_vir
  real :: f_val, f_t, f_v, f_tt, f_tv, f_vv, f_vvv
  real :: p_tv, dp_dv, dp_dt, d2p_dv2, u_tv, a_tv, s_tv, h_tv
  real :: a_val, a_t, a_v, a_n(1), a_tt, a_tv_s, a_vv, a_tn(1), a_vn(1), a_nn(1,1)
  real :: h_val, h_t, h_v, h_n(1), h_tt, h_tv_s, h_vv, h_tn(1), h_vn(1), h_nn(1,1)
  real :: alpha_mat(1,1), lambda_db, tc_est, vc_est, cap_val
  real :: r_arr(5), pot_def(5), force_def(5), pot_cap(5), force_cap(5)
  real :: beta_v, beta_l, sos_2p, rho_stab, rho_l, rho_v, g_bug_l, g_bug_v, g_si_l, g_si_v
  real :: rho_meta, rho_ord, h_def, s_def, h_iir, s_iir
  real, allocatable :: z(:), x(:), y(:), n_mol(:), param(:)
  real, allocatable :: lnfug(:), lnfugt(:), lnfugp(:), lnfugx(:,:)
  real, allocatable :: dvdx(:), dzdx(:), dhdx(:), dhrdx(:), dsdx(:), dsrdx(:), dgrdx(:)
  real, allocatable :: f_n(:), f_tn(:), f_vn(:), f_nn(:,:)
  real, allocatable :: dp_dn(:)
  real, allocatable :: tc_list(:), pc_list(:), acf_list(:), mw_list(:)
  type(thermo_model), pointer :: act_mod
  class(base_eos_param), pointer :: act_eos
  class(single_eos), pointer :: p_single
  type(meos_idealmix) :: mix_eos
  character(len=32), allocatable :: comp_names(:)
  real :: alp0(0:2,0:2), tau_i, del_i, a0, a0_t, a0_tt, inv_t, inv_v, inv_v2, ni

  read(*,'(A)') mode

  ! ---- 1. EOSDATA ----
  if (trim(mode) == 'EOSDATA') then
    read(*,'(A)') eos_str
    call get_eos_index(trim(eos_str), eos_idx, eos_subidx)
    is_srk = isSRKEOS(eos_subidx)
    is_pr = isPREOS(eos_subidx)
    is_saft = isSAFTEOS(eos_idx)
    write(*,'(A,5(1X,I10))') 'EOSDATA', eos_idx, eos_subidx, &
         merge(1, 0, is_srk), merge(1, 0, is_pr), merge(1, 0, is_saft)
    stop
  end if

  ! ---- 2. CUBIC3_TP (SW / PT TP suite) ----
  if (trim(mode) == 'CUBIC3_TP') then
    read(*,'(A)') submode
    read(*,'(A)') comps
    read(*,'(A)') eos_str
    read(*,'(A)') alpha_str
    read(*,*) n_comp, phase_flag
    read(*,*) t, p
    allocate(z(n_comp), lnfug(n_comp), lnfugt(n_comp), lnfugp(n_comp), lnfugx(n_comp, n_comp))
    allocate(dvdx(n_comp), dzdx(n_comp), dhdx(n_comp), dhrdx(n_comp), dsdx(n_comp), dsrdx(n_comp), dgrdx(n_comp))
    read(*,*) z

    if (trim(submode) == 'thermo') then
      call init_thermo(trim(eos_str), 'VDW', trim(alpha_str), trim(comps), 1, silent=.true.)
    else if (trim(submode) == 'pseudo') then
      allocate(tc_list(n_comp), pc_list(n_comp), acf_list(n_comp), mw_list(n_comp))
      read(*,*) tc_list
      read(*,*) pc_list
      read(*,*) acf_list
      read(*,*) mw_list
      call init_cubic(trim(comps), trim(eos_str), mixing='VDW', alpha=trim(alpha_str))
      call init_cubic_pseudo(trim(comps), tc_list, pc_list, acf_list, mw_list, &
           mixing='VDW', alpha=trim(alpha_str))
    else
      call init_cubic(trim(comps), trim(eos_str), mixing='VDW', alpha=trim(alpha_str))
    end if

    call thermo(t, p, z, phase_flag, lnfug, lnfugt=lnfugt, lnfugp=lnfugp, lnfugx=lnfugx, ophase=ophase)
    if (phase_flag == MINGIBBSPH) phase_flag = ophase
    call specificVolume(t, p, z, phase_flag, v, dvdt=dvdt, dvdp=dvdp, dvdx=dvdx)
    call zfac(t, p, z, phase_flag, zf, dzdt=dzdt, dzdp=dzdp, dzdx=dzdx)
    call enthalpy(t, p, z, phase_flag, h, dhdt=dhdt, dhdp=dhdp, dhdx=dhdx, residual=.false.)
    call enthalpy(t, p, z, phase_flag, hr, dhdt=dhrdt, dhdp=dhrdp, dhdx=dhrdx, residual=.true.)
    call entropy(t, p, z, phase_flag, s, dsdt=dsdt, dsdp=dsdp, dsdx=dsdx, residual=.false.)
    call entropy(t, p, z, phase_flag, sr, dsdt=dsrdt, dsdp=dsrdp, dsdx=dsrdx, residual=.true.)
    call residualGibbs(t, p, z, phase_flag, gr, dgrdt=dgrdt, dgrdp=dgrdp, dgrdn=dgrdx)
    call pseudo(z, tpc, ppc, acfpc, zpc, vpc)
    sos = singlePhaseSpeedOfSound(t, p, z, phase_flag)

    write(*,'(A)',advance='no') 'CUBIC3_TP'
    write(*,'(26(1X,ES25.16E3))',advance='no') v, dvdt, dvdp, zf, dzdt, dzdp, &
         h, dhdt, dhdp, hr, dhrdt, dhrdp, s, dsdt, dsdp, sr, dsrdt, dsrdp, &
         gr, dgrdt, dgrdp, tpc, ppc, zpc, vpc, sos
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)',advance='no') lnfug(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)',advance='no') lnfugt(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)',advance='no') lnfugp(i)
    end do
    do i = 1, n_comp
      do j = 1, n_comp
        write(*,'(1X,ES25.16E3)',advance='no') lnfugx(i, j)
      end do
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)',advance='no') dvdx(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)',advance='no') dhdx(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)',advance='no') dsdx(i)
    end do
    write(*,*)
    stop
  end if

  ! ---- 3. CUBIC3_TV (SW / PT TV suite including F_VVV and virials) ----
  if (trim(mode) == 'CUBIC3_TV') then
    read(*,'(A)') comps
    read(*,'(A)') eos_str
    read(*,'(A)') alpha_str
    read(*,*) n_comp
    read(*,*) t, v
    allocate(n_mol(n_comp), f_n(n_comp), f_tn(n_comp), f_vn(n_comp), f_nn(n_comp, n_comp), dp_dn(n_comp))
    read(*,*) n_mol

    call init_cubic(trim(comps), trim(eos_str), mixing='VDW', alpha=trim(alpha_str))
    call Fres(t, v, n_mol, F=f_val, F_T=f_t, F_V=f_v, F_n=f_n, &
         F_TT=f_tt, F_TV=f_tv, F_VV=f_vv, F_Tn=f_tn, F_Vn=f_vn, F_nn=f_nn)
    p_tv = pressure(t, v, n_mol, dpdv=dp_dv, dpdt=dp_dt, d2pdv2=d2p_dv2, dpdn=dp_dn, contribution=PROP_OVERALL)
    call internal_energy_tv(t, v, n_mol, u_tv)
    call free_energy_tv(t, v, n_mol, a_tv)
    call entropy_tv(t, v, n_mol, s_tv)
    call enthalpy_tv(t, v, n_mol, h_tv)
    call virial_coefficients(t, n_mol, b_vir, c_vir)
    sos_tv = speed_of_sound_TV(t, v, n_mol)

    write(*,'(A)',advance='no') 'CUBIC3_TV'
    write(*,'(17(1X,ES25.16E3))',advance='no') f_val, f_t, f_v, f_tt, f_tv, f_vv, &
         p_tv, dp_dv, dp_dt, d2p_dv2, u_tv, a_tv, s_tv, h_tv, b_vir, c_vir, sos_tv
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)',advance='no') f_n(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)',advance='no') f_tn(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)',advance='no') f_vn(i)
    end do
    do i = 1, n_comp
      do j = 1, n_comp
        write(*,'(1X,ES25.16E3)',advance='no') f_nn(i, j)
      end do
    end do
    write(*,*)
    stop
  end if

  ! ---- 4. PETS_SAFT_HOOKS ----
  if (trim(mode) == 'PETS_SAFT_HOOKS') then
    read(*,*) t, v, p, beta_v
    allocate(n_mol(1), z(1), x(1), y(1))
    read(*,*) n_mol(1)
    z(1) = 1.0
    x(1) = 1.0
    y(1) = 1.0

    call init_pets()
    call calc_saft_dispersion(t, v, n_mol, a=a_val, a_T=a_t, a_V=a_v, a_n=a_n, &
         a_TT=a_tt, a_TV=a_tv_s, a_VV=a_vv, a_Tn=a_tn, a_Vn=a_vn, a_nn=a_nn)
    call calc_saft_hard_sphere(t, v, n_mol, a=h_val, a_T=h_t, a_V=h_v, a_n=h_n, &
         a_TT=h_tt, a_TV=h_tv_s, a_VV=h_vv, a_Tn=h_tn, a_Vn=h_vn, a_nn=h_nn)
    call alpha(t, alpha_mat)
    call de_Broglie_wavelength(1, t, lambda_db)
    call estimate_critical_parameters(1, tc_est, vc_est)

    r_arr = (/ 0.50*3.42e-10, 0.90*3.42e-10, 1.15*3.42e-10, 2.00*3.42e-10, 2.60*3.42e-10 /)
    call potential(1, 1, 5, r_arr, t, pot_def, force=force_def)
    cap_val = 10.0
    call potential(1, 1, 5, r_arr, t, pot_cap, max_pot_val_in=cap_val, force=force_cap)

    if (beta_v < 0.0) then
      ! Homogeneous state
      sos_2p = sound_velocity_2ph(t, p, z, z, z, 1.0, 0.0, SINGLEPH)
    else
      if (p <= 0.0) then
        p = safe_bubP(t, x, y, ierr)
      end if
      beta_l = 1.0 - beta_v
      sos_2p = sound_velocity_2ph(t, p, z, x, y, beta_v, beta_l, TWOPH)
    end if

    write(*,'(A)',advance='no') 'PETS_SAFT_HOOKS'
    write(*,'(26(1X,ES25.16E3))',advance='no') &
         a_val, a_t, a_v, a_n(1), a_tt, a_tv_s, a_vv, a_tn(1), a_vn(1), a_nn(1,1), &
         h_val, h_t, h_v, h_n(1), h_tt, h_tv_s, h_vv, h_tn(1), h_vn(1), h_nn(1,1), &
         alpha_mat(1,1), lambda_db, tc_est, vc_est, p, sos_2p
    write(*,'(20(1X,ES25.16E3))') pot_def, force_def, pot_cap, force_cap
    stop
  end if

  ! ---- 5. MBWR_COMPLETION ----
  if (trim(mode) == 'MBWR_COMPLETION') then
    read(*,'(A)') comps
    read(*,'(A)') eos_str
    read(*,*) t, p, beta_v
    allocate(z(1), x(1), y(1))
    z(1) = 1.0
    x(1) = 1.0
    y(1) = 1.0

    call init_multiparameter(trim(comps), trim(eos_str), 'DEFAULT')
    act_mod => get_active_thermo_model()
    p_single => get_single_eos_pointer(act_mod%eos(1)%p_eos)
    if (beta_v >= 0.0 .and. p <= 0.0) then
      p = safe_bubP(t, x, y, ierr)
    end if
    rho_stab = MBWR_stableDensity(t, p, p_single%mbwr_meos(1))
    if (beta_v < 0.0) then
      ! Homogeneous TP sound velocity
      sos_2p = sound_velocity_2ph(t, p, z, z, z, 1.0, 0.0, SINGLEPH)
    else
      beta_l = 1.0 - beta_v
      sos_2p = sound_velocity_2ph(t, p, z, x, y, beta_v, beta_l, TWOPH)
    end if

    write(*,'(A,3(1X,ES25.16E3))') 'MBWR_COMPLETION', p, rho_stab, sos_2p
    stop
  end if

  ! ---- 6. MEOS_MIX_COMPLETION (NIST_MEOS_MIX residual TP + NIST alpha0 TV Fideal) ----
  if (trim(mode) == 'MEOS_MIX_COMPLETION') then
    read(*,*) n_comp, phase_flag
    allocate(comp_names(n_comp), z(n_comp), lnfug(n_comp), lnfugt(n_comp), lnfugp(n_comp), lnfugx(n_comp, n_comp))
    allocate(dzdx(n_comp), dhrdx(n_comp), dsrdx(n_comp), dgrdx(n_comp))
    allocate(f_n(n_comp), f_tn(n_comp), f_vn(n_comp), f_nn(n_comp, n_comp))
    do i = 1, n_comp
      read(*,'(A)') comp_names(i)
    end do
    read(*,*) t, p, v
    read(*,*) z

    call init_multiparameter('C3', 'NIST_MEOS', 'DEFAULT')
    allocate(mix_eos%nist(n_comp))
    do i = 1, n_comp
      call single_eos_alloc(trim(comp_names(i)), mix_eos%nist(i)%meos, 'NIST_MEOS')
      call mix_eos%nist(i)%meos%init()
    end do

    call calc_multiparameter_idealmix_zfac(n_comp, mix_eos, t, p, z, phase_flag, zf, dzdt, dzdp, dzdx)
    call calc_multiparameter_idealmix_fugacity(n_comp, mix_eos, t, p, z, phase_flag, lnfug, lnfugt, lnfugp, lnfugx)
    call calc_multiparameter_idealmix_enthalpy(n_comp, mix_eos, t, p, z, phase_flag, hr, dhrdt, dhrdp, dhrdx)
    call calc_multiparameter_idealmix_entropy(n_comp, mix_eos, t, p, z, phase_flag, sr, dsrdt, dsrdp, dsrdx)
    call calc_multiparameter_idealmix_Gres(n_comp, mix_eos, t, p, z, phase_flag, gr, dgrdt, dgrdp)

    ! Constituent-summed NIST MEOS ideal Helmholtz F_id(T, V, n) = sum_i n_i * alpha0_i(tau_i, delta_i)
    f_val = 0.0; f_t = 0.0; f_v = 0.0; f_tt = 0.0; f_tv = 0.0; f_vv = 0.0
    f_n = 0.0; f_tn = 0.0; f_vn = 0.0; f_nn = 0.0
    inv_t = 1.0 / t
    inv_v = 1.0 / v
    inv_v2 = inv_v * inv_v
    do i = 1, n_comp
      ni = z(i)
      tau_i = mix_eos%nist(i)%meos%tc / t
      del_i = (ni / v) / mix_eos%nist(i)%meos%rc
      call mix_eos%nist(i)%meos%alpha0Derivs_taudelta(del_i, tau_i, alp0)
      ! alp0(0,0) = alpha0, alp0(0,1) = tau*d(alpha0)/dtau, alp0(0,2) = tau^2*d2(alpha0)/dtau^2
      a0 = alp0(0, 0)
      a0_t = -alp0(0, 1) * inv_t
      a0_tt = (alp0(0, 2) + 2.0 * alp0(0, 1)) * (inv_t * inv_t)
      f_val = f_val + ni * a0
      f_t = f_t + ni * a0_t
      f_v = f_v - ni * inv_v
      f_tt = f_tt + ni * a0_tt
      f_vv = f_vv + ni * inv_v2
      f_n(i) = a0 + 1.0
      f_tn(i) = a0_t
      f_vn(i) = -inv_v
      f_nn(i, i) = 1.0 / ni
    end do

    write(*,'(A)',advance='no') 'MEOS_MIX_COMPLETION'
    write(*,'(18(1X,ES25.16E3))',advance='no') zf, dzdt, dzdp, &
         hr, dhrdt, dhrdp, sr, dsrdt, dsrdp, gr, dgrdt, dgrdp, &
         f_val, f_t, f_v, f_tt, f_tv, f_vv
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)',advance='no') lnfug(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)',advance='no') f_n(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)',advance='no') f_tn(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)',advance='no') f_vn(i)
    end do
    do i = 1, n_comp
      do j = 1, n_comp
        write(*,'(1X,ES25.16E3)',advance='no') f_nn(i, j)
      end do
    end do
    write(*,*)
    stop
  end if

  ! ---- 7. DEFECT probes (fail-closed live upstream verification) ----
  if (trim(mode) == 'DEFECT') then
    read(*,'(A)') submode
    if (trim(submode) == 'lj_uv_unknown_eos') then
      call init_lj(model='UV')
      write(*,'(A)') 'UNEXPECTED_SUCCESS'
      stop
    else if (trim(submode) == 'meos_ref_state_default') then
      call init_multiparameter('C3', 'NIST_MEOS', 'DEFAULT')
      allocate(z(1))
      z(1) = 1.0
      call enthalpy(330.0, 5.0e5, z, VAPPH, h_def, residual=.false.)
      call entropy(330.0, 5.0e5, z, VAPPH, s_def, residual=.false.)
      write(*,'(A,2(1X,ES25.16E3))') 'DEFECT_MEOS_REF_DEFAULT', h_def, s_def
      stop
    else if (trim(submode) == 'meos_ref_state_iir') then
      call init_multiparameter('C3', 'NIST_MEOS', 'IIR')
      allocate(z(1))
      z(1) = 1.0
      call enthalpy(330.0, 5.0e5, z, VAPPH, h_iir, residual=.false.)
      call entropy(330.0, 5.0e5, z, VAPPH, s_iir, residual=.false.)
      write(*,'(A,2(1X,ES25.16E3))') 'DEFECT_MEOS_REF_IIR', h_iir, s_iir
      stop
    else if (trim(submode) == 'mbwr_stable_density_unit_bug') then
      call init_multiparameter('C1', 'MBWR32', 'DEFAULT')
      act_mod => get_active_thermo_model()
      p_single => get_single_eos_pointer(act_mod%eos(1)%p_eos)
      t = 150.0
      p = 1.0e6
      allocate(param(1 + p_single%mbwr_meos(1)%bplen + p_single%mbwr_meos(1)%belen))
      call makeParam(param, t, p_single%mbwr_meos(1))
      rho_l = MBWR_density(t, p, LIQPH, param, p_single%mbwr_meos(1), ph_found)
      rho_v = MBWR_density(t, p, VAPPH, param, p_single%mbwr_meos(1), ph_found)
      rho_stab = MBWR_stableDensity(t, p, p_single%mbwr_meos(1))
      call MBWR_Gres(p_single%mbwr_meos(1), t, p, 1.0/rho_l, 1.0, g_bug_l)
      call MBWR_Gres(p_single%mbwr_meos(1), t, p, 1.0/rho_v, 1.0, g_bug_v)
      call MBWR_Gres(p_single%mbwr_meos(1), t, p, 1.0/(1000.0*rho_l), 1.0, g_si_l)
      call MBWR_Gres(p_single%mbwr_meos(1), t, p, 1.0/(1000.0*rho_v), 1.0, g_si_v)
      write(*,'(A,7(1X,ES25.16E3))') 'DEFECT_MBWR_STABLE_DENSITY', &
           rho_stab, rho_l, rho_v, g_bug_l, g_bug_v, g_si_l, g_si_v
      stop
    else if (trim(submode) == 'mbwr_meta_extrem_overwrite') then
      call init_multiparameter('C1', 'MBWR32', 'DEFAULT')
      act_mod => get_active_thermo_model()
      p_single => get_single_eos_pointer(act_mod%eos(1)%p_eos)
      ! Deep liquid pressure where vapor spinodal search hits rho_new < 0 under meta_extrem=.true.
      t = 150.0
      p = 2.0e6
      allocate(param(1 + p_single%mbwr_meos(1)%bplen + p_single%mbwr_meos(1)%belen))
      call makeParam(param, t, p_single%mbwr_meos(1))
      rho_ord = 1.0e-6
      call find_extremum(MBWR_pressure, p, VAPPH, param, found_ext, rho_ord)
      rho_meta = 1.0e-6
      call newton_density(MBWR_pressure, param, t / p_single%mbwr_meos(1)%tc, p, rho_meta, &
           VAPPH, 1.0e-12, 1.0e-12, meta_extrem=.true.)
      write(*,'(A,2(1X,ES25.16E3),1X,I6)') 'DEFECT_MBWR_META_EXTREM', &
           rho_ord, rho_meta, merge(1, 0, found_ext)
      stop
    else if (trim(submode) == 'tv_fres_meos_mix_stops') then
      call init_cubic('C3,R134A', 'SRK')
      act_mod => get_active_thermo_model()
      allocate(mix_eos%nist(2))
      call single_eos_alloc('C3', mix_eos%nist(1)%meos, 'NIST_MEOS')
      call mix_eos%nist(1)%meos%init()
      call single_eos_alloc('R134A', mix_eos%nist(2)%meos, 'NIST_MEOS')
      call mix_eos%nist(2)%meos%init()
      allocate(n_mol(2))
      n_mol = (/ 0.5, 0.5 /)
      call TV_CalcFres(2, act_mod%comps, mix_eos, 330.0, 4.0e-3, n_mol, F=f_val)
      write(*,'(A,1X,ES25.16E3)') 'UNEXPECTED_SUCCESS', f_val
      stop
    else if (trim(submode) == 'tv_fres_vvv_noncubic_stops') then
      call init_pets()
      act_mod => get_active_thermo_model()
      act_eos => get_active_eos()
      allocate(n_mol(1))
      n_mol(1) = 1.0
      call TV_CalcFres(1, act_mod%comps, act_eos, 200.0, 1.5e-3, n_mol, F=f_val, F_VVV=f_vvv)
      write(*,'(A,2(1X,ES25.16E3))') 'UNEXPECTED_SUCCESS', f_val, f_vvv
      stop
    else if (trim(submode) == 'pt_pseudo_c1_co2') then
      call init_cubic('C1,CO2', 'PT')
      allocate(z(2))
      z = (/ 0.6, 0.4 /)
      call pseudo(z, tpc, ppc, acfpc, zpc, vpc)
      write(*,'(A,4(1X,ES25.16E3))') 'DEFECT_PT_PSEUDO_AB', tpc, ppc, zpc, vpc
      stop
    else if (trim(submode) == 'pt_pseudo_co2_c1') then
      call init_cubic('CO2,C1', 'PT')
      allocate(z(2))
      z = (/ 0.4, 0.6 /)
      call pseudo(z, tpc, ppc, acfpc, zpc, vpc)
      write(*,'(A,4(1X,ES25.16E3))') 'DEFECT_PT_PSEUDO_BA', tpc, ppc, zpc, vpc
      stop
    else if (trim(submode) == 'mbwr_find_extremum_liquid_sign') then
      call init_multiparameter('C1', 'MBWR32', 'DEFAULT')
      act_mod => get_active_thermo_model()
      p_single => get_single_eos_pointer(act_mod%eos(1)%p_eos)
      t = 185.0
      p = 1.0e6
      allocate(param(1 + p_single%mbwr_meos(1)%bplen + p_single%mbwr_meos(1)%belen))
      call makeParam(param, t, p_single%mbwr_meos(1))
      rho_ord = 18.0
      call find_extremum(MBWR_pressure, p, LIQPH, param, found_ext, rho_ord)
      call MBWR_pressure(rho_ord, param, p_tv, dp_dv)
      write(*,'(A,3(1X,ES25.16E3),1X,I6)') 'DEFECT_MBWR_EXTREMUM_LIQ', &
           rho_ord, p_tv, dp_dv, merge(1, 0, found_ext)
      stop
    end if
  end if

  write(*,'(A,A)') 'UNKNOWN_MODE ', trim(mode)
  stop 1
end program residual_eos_completion_probe
