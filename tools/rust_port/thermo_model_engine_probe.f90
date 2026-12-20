! Isolated exact-source Fortran probe for PR 7 unified thermodynamic model engine:
! eosdata, eoslibinit, eos, eostv, ideal_eos, state_functions, speed_of_sound,
! consistency, and thermo_utils.
! One model per process (ThermoPack uses module globals).
program thermo_model_engine_probe
  use eosdata, only: get_eos_index, isSRKEOS, isPREOS, isSAFTEOS
  use eoslibinit, only: init_ideal_eos, init_cubic, init_tcPR, init_quantum_cubic, &
       init_cpa, init_pcsaft, init_saftvrmie, init_extcsp, init_lee_kesler, &
       init_multiparameter, init_pets, init_ljs, init_thermo, init_volume_translation
  use thermopack_constants, only: LIQPH, VAPPH, TWOPH, SINGLEPH, MINGIBBSPH, &
       PSEUDO_CRIT_ZFAC, PSEUDO_CRIT_MOLAR_VOLUME, VOLUME_COVOLUME_RATIO, &
       PROP_OVERALL, PROP_RESIDUAL, PROP_IDEAL, WATER, NONWATER, STDLIQ
  use thermopack_var, only: get_active_thermo_model, thermo_model, nc, Rgas
  use eos, only: thermo, thermodynamic_factor, zfac, specificVolume, molardensity, &
       enthalpy, entropy, residualGibbs, pseudo, pseudo_safe, getCriticalParam, &
       moleWeight, compMoleWeight, ideal_enthalpy_single, &
       ideal_entropy_single, ideal_gibbs_single, twoPhaseSpecificVolume, &
       twoPhaseEnthalpy, twoPhaseEntropy, twoPhaseInternalEnergy
  use ideal, only: EstPsat
  use eostv, only: Fres, Fideal, pressure, internal_energy_tv, free_energy_tv, &
       entropy_tv, enthalpy_tv, chemical_potential_tv, thermo_tv, thermo_tvp, &
       enthalpy_tvp, entropy_tvp, virial_coefficients, secondVirialCoeffMatrix
  use state_functions, only: getStateFuncMatrix, getStateFunc, dhdt_twoPhase, &
       dhdp_twoPhase, dvdt_twoPhase, dvdp_twoPhase, dnvdX, &
       getSVDerivativesTwoPhase, getUVDerivativesTwoPhase, &
       getJouleThompsonCoeff, dpdt_twoPhase
  use speed_of_sound, only: singlePhaseSpeedOfSound, twoPhaseSpeedOfSound, &
       sound_velocity_2ph, speed_of_sound_TV, solidSpeedOfSound
  use solideos, only: solid_init, solid_thermo, solid_entropy, solid_specificVolume
  use tp_solver, only: twoPhaseTPflash
  use thermo_utils, only: guessPhase, guessPhaseTV, isWaterComponent, &
       waterComponentFraction, calcLnPhiOffset, wilsonK, wilsonKdiff, wilsonKi, &
       isSingleComp, isTwoComp, maxComp
  implicit none

  character(len=64) :: mode, init_kind, comps, eos_str, mix_str, alpha_str, ref_str
  character(len=64) :: extra1, extra2
  integer :: n_comp, phase_flag, ophase, i, j, ierr, eos_idx, eos_subidx, dim_s
  integer :: ph_out, g1, g2, g3, g4, g5, gt1, gt2, gt3, gt4, is_w1, is_1, is_2, mc_idx
  logical :: is_srk, is_pr, is_saft, res_flag, simple_flag
  real :: t, p, v, rho, zf, h, dhdt, dhdp, hr, dhrdt, dhrdp, s, dsdt, dsdp
  real :: lnf_s, lnf_st, lnf_sp, s_sol, ds_sol_dt, v_sol, dv_sol_dt, dv_sol_dp
  real :: sr, dsrdt, dsrdp, gr, dgrdt, dgrdp, dvdt, dvdp, drhodt, drhodp, dzdt, dzdp
  real :: sos, sos_tv, mw, cmw, psat_est, tci, pci, oi, vci, tnbi
  real :: hid, dhid, sid, dsidt, dsidp, gid, dgidt, dgidp
  real :: tpc, ppc, acfpc, zpc, vpc, tpc_s, ppc_s, zpc_s, vpc_s
  real :: f_val, f_t, f_v, f_tt, f_tv, f_vv
  real :: fi_val, fi_t, fi_v, fi_tt, fi_tv, fi_vv
  real :: p_tv, dp_dv, dp_dt, d2p_dv2, u_tv, du_dt, du_dv, a_tv, da_dt, da_dv
  real :: s_tv, ds_dt_tv, ds_dv_tv, h_tv, dh_dt_tv, dh_dv_tv
  real :: h_tvp, dh_dt_tvp, dh_dp_tvp, s_tvp, ds_dt_tvp, ds_dp_tvp
  real :: b_vir, c_vir, beta_v, beta_l, beta_f
  real :: dhdt_2p, dhdp_2p, dvdt_2p, dvdp_2p, dbetadt, dbetadp
  real :: dsdp_v, dsdt_v, dvdp_s, dvdt_s, dudp_v, dudt_v, jt_2p, dpdt_2p
  real :: v_2p, h_2p, s_2p, u_2p, sos_2p, sos_sv2p, sos_1p
  real :: gi, phiP, phiT, wf, wki
  real :: vspec(2), beta_vec(2)
  integer :: ph_vec(2)
  real, allocatable :: z(:), x(:), y(:), n_mol(:), xs(:)
  real, allocatable :: lnfug(:), lnfugt(:), lnfugp(:), lnfugx(:,:), gamma_mat(:,:)
  real, allocatable :: dvdx(:), drhodx(:), dzdx(:), dhdx(:), dhrdx(:), dsdx(:), dsrdx(:), dgrdx(:)
  real, allocatable :: f_n(:), f_tn(:), f_vn(:), f_nn(:,:)
  real, allocatable :: fi_n(:), fi_tn(:), fi_vn(:), fi_nn(:,:)
  real, allocatable :: dp_dn(:), du_dn(:), da_dn(:), ds_dn_tv(:), dh_dn_tv(:)
  real, allocatable :: mu_tv(:), dmu_dt(:), dmu_dv(:), dmu_dn(:,:)
  real, allocatable :: lnf_tv(:), dlnf_dt(:), dlnf_dv(:), dlnf_dn(:,:)
  real, allocatable :: lnp_tvp(:), dlnp_dt(:), dlnp_dp(:), dlnp_dn(:,:)
  real, allocatable :: dh_dn_tvp(:), ds_dn_tvp(:), b_mat(:,:)
  real, allocatable :: mat_s(:,:), rhs_s(:), rhs_only(:), dnvdt(:), dnvdp(:)
  real, allocatable :: x_vec(:,:)
  real, allocatable :: gd(:), phi_c(:), phisym(:), phinumP(:), phinumT(:), phinumX(:)
  real, allocatable :: offset(:), wk(:), wk_dt(:), wk_dp(:)
  type(thermo_model), pointer :: act_mod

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

  ! ---- 2. DEFECT probes ----
  if (trim(mode) == 'DEFECT') then
    read(*,'(A)') init_kind
    if (trim(init_kind) == 'eostv_pressure_res_dpdt') then
      call init_cubic('C1,CO2', 'SRK')
      allocate(n_mol(2))
      n_mol = (/ 0.6, 0.4 /)
      t = 320.0
      v = 4.0e-4
      p_tv = pressure(t, v, n_mol, dpdv=dp_dv, dpdt=dp_dt, contribution=PROP_RESIDUAL)
      f_val = pressure(t + 1.0e-4, v, n_mol, contribution=PROP_RESIDUAL)
      f_t = pressure(t - 1.0e-4, v, n_mol, contribution=PROP_RESIDUAL)
      write(*,'(A,3(1X,ES25.16E3))') 'DEFECT_PRESSURE_RES_DPDT', p_tv, dp_dt, (f_val - f_t) / 2.0e-4
      stop
    else if (trim(init_kind) == 'solid_sos_dvdt') then
      call init_cubic('CO2,N2', 'PR')
      call solid_init('CO2')
      allocate(z(2), x(2), xs(2), lnfug(2), lnfugt(2), lnfugp(2), lnfugx(2, 2))
      z = (/ 0.90, 0.10 /)
      x = (/ 0.85, 0.15 /)
      xs = (/ 1.0, 0.0 /)
      beta_f = 0.6666666666666666
      t = 205.0
      p = 2.0e6
      sos = solidSpeedOfSound(t, p, z, beta_f, x, xs, VAPPH)
      call solid_thermo(t, p, xs, lnf_s, lnf_st, lnf_sp)
      call solid_entropy(t, p, xs, s_sol, ds_sol_dt)
      call solid_specificVolume(t, p, xs, v_sol, dv_sol_dt, dv_sol_dp)
      call thermo(t, p, x, VAPPH, lnfug, lnfugt=lnfugt, lnfugp=lnfugp, lnfugx=lnfugx)
      call entropy(t, p, x, VAPPH, s, dsdt=dsdt)
      call specificVolume(t, p, x, VAPPH, v, dvdt=dvdt, dvdp=dvdp)
      mw = moleWeight(z)
      write(*,'(A,19(1X,ES25.16E3))') 'DEFECT_SOLID_SOS', sos, t, p, beta_f, x(1), mw, &
           lnfugt(1), lnfugp(1), lnfugx(1, 1), dsdt, v, dvdt, dvdp, &
           lnf_st, lnf_sp, ds_sol_dt, v_sol, dv_sol_dt, dv_sol_dp
      stop
    else if (trim(init_kind) == 'meos_ref_state_dead_code') then
      call init_multiparameter('C3', 'NIST_MEOS', 'DEFAULT')
      allocate(z(1))
      z = (/ 1.0 /)
      call enthalpy(300.0, 1.0e5, z, VAPPH, h)
      write(*,'(A,1X,ES25.16E3)') 'DEFECT_MEOS_DEFAULT', h
      stop
    else if (trim(init_kind) == 'meos_ref_state_iir') then
      call init_multiparameter('C3', 'NIST_MEOS', 'IIR')
      allocate(z(1))
      z = (/ 1.0 /)
      call enthalpy(300.0, 1.0e5, z, VAPPH, h)
      write(*,'(A,1X,ES25.16E3)') 'DEFECT_MEOS_IIR', h
      stop
    else if (trim(init_kind) == 'mbwr_single_component_caloric_derivs') then
      call init_multiparameter('C1', 'MBWR32', 'DEFAULT')
      allocate(z(1), dhdx(1), dhrdx(1), dsdx(1), dsrdx(1))
      z = (/ 1.0 /)
      t = 250.0
      p = 3.0e6
      call enthalpy(t, p, z, VAPPH, h, dhdt, dhdp, dhdx, residual=.false.)
      call enthalpy(t, p, z, VAPPH, hr, dhrdt, dhrdp, dhrdx, residual=.true.)
      call entropy(t, p, z, VAPPH, s, dsdt, dsdp, dsdx, residual=.false.)
      call entropy(t, p, z, VAPPH, sr, dsrdt, dsrdp, dsrdx, residual=.true.)
      call specificVolume(t, p, z, VAPPH, v)
      sos = singlePhaseSpeedOfSound(t, p, z, VAPPH)
      sos_tv = speed_of_sound_TV(t, v, z)
      write(*,'(A,8(1X,ES25.16E3))') 'DEFECT_MBWR_CALORIC', &
           h, hr, dhdx(1), s, sr, dsdx(1), sos, sos_tv
      stop
    else if (trim(init_kind) == 'virial_c_cancellation') then
      call init_cubic('C1,CO2', 'SRK')
      allocate(n_mol(2))
      n_mol = (/ 0.6, 0.4 /)
      call virial_coefficients(320.0, n_mol, b_vir, c_vir)
      write(*,'(A,2(1X,ES25.16E3))') 'DEFECT_VIRIAL_C', b_vir, c_vir
      stop
    else
      write(*,'(A)') 'UNKNOWN_DEFECT'
      stop 1
    end if
  end if

  ! ---- Common model initialization header ----
  read(*,'(A)') init_kind
  read(*,'(A)') comps
  read(*,'(A)') eos_str
  read(*,'(A)') mix_str
  read(*,'(A)') alpha_str
  read(*,'(A)') ref_str
  read(*,'(A)') extra1
  read(*,'(A)') extra2
  read(*,*) n_comp, phase_flag

  call do_init()

  ! ---- 3. TP_MODEL ----
  if (trim(mode) == 'TP_MODEL') then
    allocate(z(n_comp), lnfug(n_comp), lnfugt(n_comp), lnfugp(n_comp), lnfugx(n_comp, n_comp))
    if (n_comp >= 2) then
      allocate(gamma_mat(n_comp - 1, n_comp - 1))
    else
      allocate(gamma_mat(1, 1))
      gamma_mat = 0.0
    end if
    allocate(dvdx(n_comp), drhodx(n_comp), dzdx(n_comp), dhdx(n_comp), dhrdx(n_comp))
    allocate(dsdx(n_comp), dsrdx(n_comp), dgrdx(n_comp))
    read(*,*) t, p
    read(*,*) z

    call thermo(t, p, z, phase_flag, lnfug, lnfugt, lnfugp, lnfugx, ophase=ophase)
    if (phase_flag == MINGIBBSPH) then
      if (ophase == LIQPH .or. ophase == VAPPH) then
        ph_out = ophase
      else
        ph_out = LIQPH
      end if
    else
      ph_out = phase_flag
    end if
    call specificVolume(t, p, z, ph_out, v, dvdt, dvdp, dvdx)
    call molardensity(t, p, z, ph_out, rho, drhodt, drhodp, drhodx)
    call zfac(t, p, z, ph_out, zf, dzdt, dzdp, dzdx)
    call enthalpy(t, p, z, ph_out, h, dhdt, dhdp, dhdx, residual=.false.)
    call enthalpy(t, p, z, ph_out, hr, dhrdt, dhrdp, dhrdx, residual=.true.)
    call entropy(t, p, z, ph_out, s, dsdt, dsdp, dsdx, residual=.false.)
    call entropy(t, p, z, ph_out, sr, dsrdt, dsrdp, dsrdx, residual=.true.)
    call residualGibbs(t, p, z, ph_out, gr, dgrdt, dgrdp)
    if (n_comp >= 2) then
      call thermodynamic_factor(t, p, z, ph_out, gamma_mat)
    end if
    sos = singlePhaseSpeedOfSound(t, p, z, ph_out)
    mw = moleWeight(z)
    cmw = compMoleWeight(1)
    act_mod => get_active_thermo_model()
    psat_est = EstPsat(act_mod%comps, 1, t)
    call getCriticalParam(1, tci, pci, oi, vci, tnbi)
    call ideal_enthalpy_single(t, 1, hid, dhid)
    call ideal_entropy_single(t, p, 1, sid, dsidt, dsidp)
    call ideal_gibbs_single(t, p, 1, gid, dgidt, dgidp)

    write(*,'(A)', advance='no') 'TP_MODEL'
    write(*,'(1X,ES25.16E3)', advance='no') real(ph_out)
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') lnfug(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') lnfugt(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') lnfugp(i)
    end do
    do i = 1, n_comp
      do j = 1, n_comp
        write(*,'(1X,ES25.16E3)', advance='no') lnfugx(i, j)
      end do
    end do
    write(*,'(3(1X,ES25.16E3))', advance='no') v, dvdt, dvdp
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') dvdx(i)
    end do
    write(*,'(3(1X,ES25.16E3))', advance='no') rho, drhodt, drhodp
    write(*,'(3(1X,ES25.16E3))', advance='no') zf, dzdt, dzdp
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') dzdx(i)
    end do
    write(*,'(3(1X,ES25.16E3))', advance='no') h, dhdt, dhdp
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') dhdx(i)
    end do
    write(*,'(3(1X,ES25.16E3))', advance='no') hr, dhrdt, dhrdp
    write(*,'(3(1X,ES25.16E3))', advance='no') s, dsdt, dsdp
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') dsdx(i)
    end do
    write(*,'(3(1X,ES25.16E3))', advance='no') sr, dsrdt, dsrdp
    write(*,'(3(1X,ES25.16E3))', advance='no') gr, dgrdt, dgrdp
    if (n_comp >= 2) then
      do i = 1, n_comp - 1
        do j = 1, n_comp - 1
          write(*,'(1X,ES25.16E3)', advance='no') gamma_mat(i, j)
        end do
      end do
    end if
    write(*,'(16(1X,ES25.16E3))') sos, mw, cmw, psat_est, tci, pci, oi, vci, tnbi, &
         hid, dhid, sid, dsidt, dsidp, gid, dgidt
    stop
  end if

  ! ---- 4. TV_MODEL ----
  if (trim(mode) == 'TV_MODEL') then
    allocate(n_mol(n_comp), f_n(n_comp), f_tn(n_comp), f_vn(n_comp), f_nn(n_comp, n_comp))
    allocate(fi_n(n_comp), fi_tn(n_comp), fi_vn(n_comp), fi_nn(n_comp, n_comp))
    allocate(dp_dn(n_comp), du_dn(n_comp), da_dn(n_comp), ds_dn_tv(n_comp), dh_dn_tv(n_comp))
    allocate(mu_tv(n_comp), dmu_dt(n_comp), dmu_dv(n_comp), dmu_dn(n_comp, n_comp))
    allocate(lnf_tv(n_comp), dlnf_dt(n_comp), dlnf_dv(n_comp), dlnf_dn(n_comp, n_comp))
    allocate(lnp_tvp(n_comp), dlnp_dt(n_comp), dlnp_dp(n_comp), dlnp_dn(n_comp, n_comp))
    allocate(dh_dn_tvp(n_comp), ds_dn_tvp(n_comp), b_mat(n_comp, n_comp))
    read(*,*) t, v
    read(*,*) n_mol

    call Fres(t, v, n_mol, F=f_val, F_T=f_t, F_V=f_v, F_n=f_n, &
         F_TT=f_tt, F_TV=f_tv, F_VV=f_vv, F_Tn=f_tn, F_Vn=f_vn, F_nn=f_nn)
    call Fideal(t, v, n_mol, F=fi_val, F_T=fi_t, F_V=fi_v, F_n=fi_n, &
         F_TT=fi_tt, F_TV=fi_tv, F_VV=fi_vv, F_Tn=fi_tn, F_Vn=fi_vn, F_nn=fi_nn)
    p_tv = pressure(t, v, n_mol, dpdv=dp_dv, dpdt=dp_dt, dpdn=dp_dn, contribution=PROP_OVERALL)
    call internal_energy_tv(t, v, n_mol, u_tv, du_dt, du_dv, du_dn, contribution=PROP_OVERALL)
    call free_energy_tv(t, v, n_mol, a_tv, da_dt, da_dv, da_dn, contribution=PROP_OVERALL)
    call entropy_tv(t, v, n_mol, s_tv, ds_dt_tv, ds_dv_tv, ds_dn_tv, contribution=PROP_OVERALL)
    call enthalpy_tv(t, v, n_mol, h_tv, dh_dt_tv, dh_dv_tv, dh_dn_tv, contribution=PROP_OVERALL)
    call chemical_potential_tv(t, v, n_mol, mu_tv, dmu_dt, dmu_dv, dmu_dn, contribution=PROP_OVERALL)
    call thermo_tv(t, v, n_mol, lnf_tv, dlnf_dt, dlnf_dv, dlnf_dn)
    call thermo_tvp(t, v, n_mol, lnp_tvp, dlnp_dt, dlnp_dp, dlnp_dn)
    call enthalpy_tvp(t, v, n_mol, h_tvp, dh_dt_tvp, dh_dp_tvp, dh_dn_tvp, contribution=PROP_OVERALL)
    call entropy_tvp(t, v, n_mol, s_tvp, ds_dt_tvp, ds_dp_tvp, ds_dn_tvp, contribution=PROP_OVERALL)
    sos_tv = speed_of_sound_TV(t, v, n_mol)
    call virial_coefficients(t, n_mol, b_vir, c_vir)
    call secondVirialCoeffMatrix(t, b_mat)

    write(*,'(A)', advance='no') 'TV_MODEL'
    write(*,'(6(1X,ES25.16E3))', advance='no') f_val, f_t, f_v, f_tt, f_tv, f_vv
    do i = 1, n_comp
      write(*,'(3(1X,ES25.16E3))', advance='no') f_n(i), f_tn(i), f_vn(i)
    end do
    do i = 1, n_comp
      do j = 1, n_comp
        write(*,'(1X,ES25.16E3)', advance='no') f_nn(i, j)
      end do
    end do
    write(*,'(6(1X,ES25.16E3))', advance='no') fi_val, fi_t, fi_v, fi_tt, fi_tv, fi_vv
    do i = 1, n_comp
      write(*,'(3(1X,ES25.16E3))', advance='no') fi_n(i), fi_tn(i), fi_vn(i)
    end do
    write(*,'(3(1X,ES25.16E3))', advance='no') p_tv, dp_dt, dp_dv
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') dp_dn(i)
    end do
    write(*,'(3(1X,ES25.16E3))', advance='no') u_tv, du_dt, du_dv
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') du_dn(i)
    end do
    write(*,'(3(1X,ES25.16E3))', advance='no') a_tv, da_dt, da_dv
    write(*,'(3(1X,ES25.16E3))', advance='no') s_tv, ds_dt_tv, ds_dv_tv
    write(*,'(3(1X,ES25.16E3))', advance='no') h_tv, dh_dt_tv, dh_dv_tv
    do i = 1, n_comp
      write(*,'(3(1X,ES25.16E3))', advance='no') mu_tv(i), dmu_dt(i), dmu_dv(i)
    end do
    do i = 1, n_comp
      write(*,'(3(1X,ES25.16E3))', advance='no') lnf_tv(i), dlnf_dt(i), dlnf_dv(i)
    end do
    do i = 1, n_comp
      write(*,'(3(1X,ES25.16E3))', advance='no') lnp_tvp(i), dlnp_dt(i), dlnp_dp(i)
    end do
    write(*,'(3(1X,ES25.16E3))', advance='no') h_tvp, dh_dt_tvp, dh_dp_tvp
    write(*,'(3(1X,ES25.16E3))', advance='no') s_tvp, ds_dt_tvp, ds_dp_tvp
    write(*,'(3(1X,ES25.16E3))', advance='no') sos_tv, b_vir, c_vir
    do i = 1, n_comp
      do j = 1, n_comp
        write(*,'(1X,ES25.16E3)', advance='no') b_mat(i, j)
      end do
    end do
    write(*,*)
    stop
  end if

  ! ---- 5. STATE_FUNCS (two-phase flash + state_functions + twoPhase* + twoPhaseSpeedOfSound) ----
  if (trim(mode) == 'STATE_FUNCS') then
    allocate(z(n_comp), x(n_comp), y(n_comp), dnvdt(n_comp), dnvdp(n_comp))
    allocate(x_vec(2, n_comp))
    read(*,*) t, p
    read(*,*) z
    call twoPhaseTPflash(t, p, z, beta_v, beta_l, ph_out, x, y)
    if (ph_out /= TWOPH) then
      write(*,'(A,I6)') 'NOT_TWO_PHASE', ph_out
      stop 1
    end if

    vspec = (/ -1000.0, 1.0e-3 /)
    dim_s = n_comp + 2
    allocate(mat_s(dim_s, dim_s), rhs_s(dim_s), rhs_only(dim_s))
    call getStateFuncMatrix(t, p, z, beta_v, beta_l, x, y, 'SV', vspec, mat_s, rhs_s)
    call getStateFunc(t, p, z, beta_v, beta_l, x, y, 'SV', vspec, rhs_only)

    dhdt_2p = dhdt_twoPhase(t, p, z, beta_v, beta_l, x, y)
    dhdp_2p = dhdp_twoPhase(t, p, z, beta_v, beta_l, x, y)
    dvdt_2p = dvdt_twoPhase(t, p, z, beta_v, beta_l, x, y)
    dvdp_2p = dvdp_twoPhase(t, p, z, beta_v, beta_l, x, y)
    call dnvdX(t, p, z, beta_v, beta_l, x, y, dbetadt, dbetadp, dnvdt, dnvdp)
    call getSVDerivativesTwoPhase(t, p, z, beta_v, beta_l, x, y, TWOPH, dsdp_v, dsdt_v, dvdp_s, dvdt_s)
    call getUVDerivativesTwoPhase(t, p, z, beta_v, beta_l, x, y, TWOPH, dudp_v=dudp_v, dudt_v=dudt_v)
    jt_2p = getJouleThompsonCoeff(t, p, z, beta_v, beta_l, x, y, TWOPH)
    dpdt_2p = dpdt_twoPhase(t, p, z, beta_v, beta_l, x, y, TWOPH)
    v_2p = twoPhaseSpecificVolume(t, p, z, x, y, beta_v, TWOPH, betaL=beta_l)
    h_2p = twoPhaseEnthalpy(t, p, z, x, y, beta_v, TWOPH, betaL=beta_l)
    s_2p = twoPhaseEntropy(t, p, z, x, y, beta_v, TWOPH, betaL=beta_l)
    u_2p = twoPhaseInternalEnergy(t, p, z, x, y, beta_v, TWOPH, betaL=beta_l)

    beta_vec = (/ beta_v, beta_l /)
    x_vec(1, :) = y
    x_vec(2, :) = x
    ph_vec = (/ VAPPH, LIQPH /)
    sos_2p = twoPhaseSpeedOfSound(2, t, p, z, beta_vec, x_vec, ph_vec)
    sos_sv2p = sound_velocity_2ph(t, p, x, y, z, beta_v, beta_l, TWOPH)
    sos_1p = sound_velocity_2ph(t, p, x, y, z, beta_v, beta_l, VAPPH)

    write(*,'(A)', advance='no') 'STATE_FUNCS'
    write(*,'(2(1X,ES25.16E3))', advance='no') beta_v, beta_l
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') x(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') y(i)
    end do
    do i = 1, dim_s
      write(*,'(1X,ES25.16E3)', advance='no') rhs_s(i)
    end do
    do i = 1, dim_s
      write(*,'(1X,ES25.16E3)', advance='no') rhs_only(i)
    end do
    do i = 1, dim_s
      do j = 1, dim_s
        write(*,'(1X,ES25.16E3)', advance='no') mat_s(i, j)
      end do
    end do
    write(*,'(6(1X,ES25.16E3))', advance='no') dhdt_2p, dhdp_2p, dvdt_2p, dvdp_2p, dbetadt, dbetadp
    do i = 1, n_comp
      write(*,'(2(1X,ES25.16E3))', advance='no') dnvdt(i), dnvdp(i)
    end do
    write(*,'(15(1X,ES25.16E3))') dsdp_v, dsdt_v, dvdp_s, dvdt_s, dudp_v, dudt_v, &
         jt_2p, dpdt_2p, v_2p, h_2p, s_2p, u_2p, sos_2p, sos_sv2p, sos_1p
    stop
  end if

  ! ---- 5b. STATE_MATRIX (all 8 Michelsen state specs + simpleMatrix) ----
  if (trim(mode) == 'STATE_MATRIX') then
    allocate(z(n_comp), x(n_comp), y(n_comp))
    read(*,*) t, p, vspec(1), vspec(2)
    read(*,*) z
    call twoPhaseTPflash(t, p, z, beta_v, beta_l, ph_out, x, y)
    if (ph_out /= TWOPH) then
      write(*,'(A,I6)') 'NOT_TWO_PHASE', ph_out
      stop 1
    end if
    select case (trim(extra1))
    case ('TP')
      dim_s = n_comp
    case ('PH', 'PS', 'TV', 'PV', 'TH')
      dim_s = n_comp + 1
    case ('UV', 'SV')
      dim_s = n_comp + 2
    case default
      write(*,'(A,A)') 'UNKNOWN_SPEC ', trim(extra1)
      stop 4
    end select
    simple_flag = (trim(extra2) == 'simple')
    allocate(mat_s(dim_s, dim_s), rhs_s(dim_s), rhs_only(dim_s))
    call getStateFuncMatrix(t, p, z, beta_v, beta_l, x, y, trim(extra1), vspec, mat_s, rhs_s, simpleMatrix=simple_flag)
    call getStateFunc(t, p, z, beta_v, beta_l, x, y, trim(extra1), vspec, rhs_only)
    write(*,'(A)', advance='no') 'STATE_MATRIX'
    write(*,'(2(1X,ES25.16E3))', advance='no') beta_v, beta_l
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') x(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') y(i)
    end do
    do i = 1, dim_s
      write(*,'(1X,ES25.16E3)', advance='no') rhs_s(i)
    end do
    do i = 1, dim_s
      write(*,'(1X,ES25.16E3)', advance='no') rhs_only(i)
    end do
    do i = 1, dim_s
      do j = 1, dim_s
        write(*,'(1X,ES25.16E3)', advance='no') mat_s(i, j)
      end do
    end do
    write(*,*)
    stop
  end if

  ! ---- 6. SOLID_SOS ----
  if (trim(mode) == 'SOLID_SOS') then
    call solid_init(trim(extra1))
    allocate(z(n_comp), x(n_comp), xs(n_comp))
    read(*,*) t, p, beta_f
    read(*,*) z
    read(*,*) x
    read(*,*) xs
    sos = solidSpeedOfSound(t, p, z, beta_f, x, xs, phase_flag)
    write(*,'(A,1X,ES25.16E3)') 'SOLID_SOS', sos
    stop
  end if

  ! ---- 7. CONSISTENCY ----
  if (trim(mode) == 'CONSISTENCY') then
    allocate(z(n_comp), gd(n_comp), phi_c(n_comp), phinumP(n_comp), phinumT(n_comp))
    allocate(phinumX(n_comp * n_comp), phisym(max(1, (n_comp * n_comp - n_comp) / 2)))
    read(*,*) t, p
    read(*,*) z
    call consistency(t, p, z, phase_flag, gi, phiP, phiT, gd, phi_c, phisym, phinumP, phinumT, phinumX)
    write(*,'(A,3(1X,ES25.16E3))', advance='no') 'CONSISTENCY', gi, phiP, phiT
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') gd(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') phi_c(i)
    end do
    do i = 1, (n_comp * n_comp - n_comp) / 2
      write(*,'(1X,ES25.16E3)', advance='no') phisym(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') phinumP(i)
    end do
    do i = 1, n_comp
      write(*,'(1X,ES25.16E3)', advance='no') phinumT(i)
    end do
    do i = 1, n_comp * n_comp
      write(*,'(1X,ES25.16E3)', advance='no') phinumX(i)
    end do
    write(*,*)
    stop
  end if

  ! ---- 8. THERMO_UTILS ----
  if (trim(mode) == 'THERMO_UTILS') then
    allocate(z(n_comp), offset(n_comp), wk(n_comp), wk_dt(n_comp), wk_dp(n_comp))
    read(*,*) t, p, v
    read(*,*) z
    act_mod => get_active_thermo_model()

    act_mod%liq_vap_discr_method = PSEUDO_CRIT_ZFAC
    g1 = guessPhase(t, p, z)
    gt1 = guessPhaseTV(t, v, z)

    act_mod%liq_vap_discr_method = PSEUDO_CRIT_MOLAR_VOLUME
    g2 = guessPhase(t, p, z)
    gt2 = guessPhaseTV(t, v, z)

    act_mod%liq_vap_discr_method = VOLUME_COVOLUME_RATIO
    g3 = guessPhase(t, p, z)
    g4 = guessPhase(t, p, z, vb_ratio=2.5)
    gt3 = guessPhaseTV(t, v, z)
    gt4 = guessPhaseTV(t, v, z, vb_ratio=2.5)

    act_mod%liq_vap_discr_method = PSEUDO_CRIT_MOLAR_VOLUME
    g5 = guessPhase(t, p, z, T_comp=300.0, p_comp=5.0e6)

    call pseudo(z, tpc, ppc, acfpc, zpc, vpc)
    call pseudo_safe(z, tpc_s, ppc_s, zpc_s, vpc_s)
    is_w1 = merge(1, 0, isWaterComponent(1))
    wf = waterComponentFraction(z)
    call calcLnPhiOffset(WATER, offset)
    call wilsonK(t, p, wk, wk_dt, wk_dp)
    call wilsonKi(1, t, p, offset(1), wki)
    is_1 = merge(1, 0, isSingleComp(z))
    is_2 = merge(1, 0, isTwoComp(z))
    mc_idx = maxComp(z)

    write(*,'(A)', advance='no') 'THERMO_UTILS'
    write(*,'(9(1X,ES25.16E3))', advance='no') real(g1), real(g2), real(g3), real(g4), real(g5), &
         real(gt1), real(gt2), real(gt3), real(gt4)
    write(*,'(8(1X,ES25.16E3))', advance='no') tpc, ppc, zpc, vpc, tpc_s, ppc_s, zpc_s, vpc_s
    write(*,'(6(1X,ES25.16E3))', advance='no') real(is_w1), wf, wki, real(is_1), real(is_2), real(mc_idx)
    do i = 1, n_comp
      call getCriticalParam(i, tci, pci, oi, vci, tnbi)
      write(*,'(4(1X,ES25.16E3))', advance='no') tci, pci, oi, vci
    end do
    do i = 1, n_comp
      write(*,'(4(1X,ES25.16E3))', advance='no') offset(i), wk(i), wk_dt(i), wk_dp(i)
    end do
    write(*,*)
    stop
  end if

  write(*,'(A)') 'UNKNOWN_MODE'
  stop 1

contains

  subroutine do_init()
    select case (trim(init_kind))
    case ('ideal')
      call init_ideal_eos(trim(comps), ierr)
      if (ierr /= 0) stop 2
    case ('cubic')
      call init_cubic(trim(comps), trim(eos_str), mixing=trim(mix_str), &
           alpha=trim(alpha_str), parameter_reference=trim(ref_str))
    case ('tcpr')
      call init_tcPR(trim(comps), mixing=trim(mix_str), parameter_ref=trim(ref_str))
    case ('quantum_cubic')
      call init_quantum_cubic(trim(comps), mixing=trim(mix_str))
    case ('cpa')
      call init_cpa(trim(comps), trim(eos_str), mixing=trim(mix_str), &
           alpha=trim(alpha_str), parameter_reference=trim(ref_str))
    case ('pcsaft')
      call init_pcsaft(trim(comps), parameter_reference=trim(ref_str))
    case ('saftvrmie')
      call init_saftvrmie(trim(comps), parameter_reference=trim(ref_str))
    case ('extcsp')
      call init_extcsp(trim(comps), trim(eos_str), trim(mix_str), trim(alpha_str), &
           trim(extra1), trim(extra2))
    case ('lk')
      call init_lee_kesler(trim(comps), parameter_reference=trim(ref_str))
    case ('multiparameter')
      call init_multiparameter(trim(comps), trim(eos_str), trim(ref_str))
    case ('pets')
      call init_pets(parameter_reference=trim(ref_str))
    case ('ljs')
      call init_ljs(model=trim(eos_str), parameter_reference=trim(ref_str))
    case ('thermo')
      call init_thermo(trim(eos_str), trim(mix_str), trim(alpha_str), trim(comps), 2)
    case default
      write(*,'(A,A)') 'UNKNOWN_INIT ', trim(init_kind)
      stop 3
    end select
  end subroutine do_init

end program thermo_model_engine_probe
