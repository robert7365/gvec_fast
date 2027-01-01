! Reference driver: GVEC v1.5.1 hmap (which_hmap 21, 20 or 1) built through the parameter file, dumps tables,
! auxiliary variables, eval_all and all pointwise routines (GVECDMP1 via MODgvec_dump). Mirror: hmap_c.c.
! usage: GVEC_DUMP_DIR=dir hmap_f <parameterfile> <which_hmap>
PROGRAM hmap_f
  USE MODgvec_Globals,       ONLY: wp, TWOPI
  USE MODgvec_ReadInTools,   ONLY: FillStrings
  USE MODgvec_c_hmap,        ONLY: c_hmap, c_hmap_auxvar
  USE MODgvec_hmap,          ONLY: hmap_new, hmap_new_auxvar
  USE MODgvec_hmap_axisNB,   ONLY: t_hmap_axisNB, t_hmap_axisNB_auxvar
  USE MODgvec_hmap_frenet,   ONLY: t_hmap_frenet, t_hmap_frenet_auxvar
  USE MODgvec_hmap_RZ,       ONLY: t_hmap_RZ, t_hmap_RZ_auxvar
  USE MODgvec_dump
  IMPLICIT NONE
  INTEGER, PARAMETER :: nz = 24, npt = 16
  CHARACTER(LEN=256) :: ini, arg
  CHARACTER(LEN=8)   :: p
  INTEGER :: which, i, k, d, seed(64), nd(3), dz
  CLASS(c_hmap), ALLOCATABLE :: hm
  CLASS(c_hmap_auxvar), ALLOCATABLE :: xv(:), xv2(:)
  REAL(wp) :: zl(nz), q(3,npt), qL(3,npt), qR(3,npt), qv(3,npt)
  REAL(wp) :: r3(3,npt), rdx(3,4,npt), rddx(3,6,npt), rs(npt,4), ra3(3,npt), radx(3,4,npt), raddx(3,6,npt), ras(npt,4)
  REAL(wp), ALLOCATABLE :: inp(:,:,:,:), outp(:,:,:,:), auxp(:,:), tnb(:,:,:)
  CALL GET_COMMAND_ARGUMENT(1, ini)
  CALL GET_COMMAND_ARGUMENT(2, arg); READ(arg,*) which
  WRITE(p,'(A,I0,A)') 'h', which, '_'
  CALL RANDOM_SEED(SIZE=k); seed = 2024; CALL RANDOM_SEED(PUT=seed(1:k))
  CALL FillStrings(TRIM(ini))
  CALL hmap_new(hm, which)
  ! zeta list and points
  CALL RANDOM_NUMBER(zl); zl = TWOPI*zl; zl(1) = 0.0_wp; zl(2) = TWOPI/REAL(hm%nfp,wp); zl(3) = -0.3_wp; zl(4) = 7.0_wp
  CALL RANDOM_NUMBER(q);  q(1:2,:) = 0.1_wp*q(1:2,:)-0.05_wp; q(3,:) = TWOPI*q(3,:)
  CALL RANDOM_NUMBER(qL); qL = 2.0_wp*qL-1.0_wp
  CALL RANDOM_NUMBER(qR); qR = 2.0_wp*qR-1.0_wp
  CALL RANDOM_NUMBER(qv); qv = 2.0_wp*qv-1.0_wp
  qL(3,1:4) = 0.0_wp; qR(3,1:4) = 1.0_wp
  CALL dump_arr(TRIM(p)//'in_zl', zl); CALL dump_arr(TRIM(p)//'in_q', q); CALL dump_arr(TRIM(p)//'in_qL', qL)
  CALL dump_arr(TRIM(p)//'in_qR', qR); CALL dump_arr(TRIM(p)//'in_qv', qv)
  CALL dump_arr(TRIM(p)//'ints', (/hm%nfp, hm%n_max, hm%which_hmap/))
  ! map specific tables and the curve
  SELECT TYPE(hm)
  TYPE IS(t_hmap_axisNB)
    CALL dump_arr(TRIM(p)//'sgn_rot', (/hm%sgn_rot, hm%nzeta/))
    CALL dump_arr(TRIM(p)//'xyz_hat', hm%xyz_hat_modes); CALL dump_arr(TRIM(p)//'Nxyz_hat', hm%Nxyz_hat_modes)
    CALL dump_arr(TRIM(p)//'Bxyz_hat', hm%Bxyz_hat_modes)
    ALLOCATE(tnb(3,9,nz))
    DO i = 1, nz
      CALL hm%eval_TNB(zl(i), tnb(:,1,i), tnb(:,2,i), tnb(:,3,i), tnb(:,4,i), tnb(:,5,i), tnb(:,6,i), &
                       Tp=tnb(:,7,i), Npp=tnb(:,8,i), Bpp=tnb(:,9,i))
    END DO
    CALL dump_arr(TRIM(p)//'TNB', tnb)
    DO i = 1, nz   ! without the optional second derivatives
      CALL hm%eval_TNB(zl(i), tnb(:,1,i), tnb(:,2,i), tnb(:,3,i), tnb(:,4,i), tnb(:,5,i), tnb(:,6,i))
    END DO
    CALL dump_arr(TRIM(p)//'TNB1', tnb(:,1:6,:))
  TYPE IS(t_hmap_frenet)
    ALLOCATE(tnb(3,5,nz))
    DO i = 1, nz
      CALL hm%eval_X0(zl(i), tnb(:,1,i), tnb(:,2,i), tnb(:,3,i), tnb(:,4,i), X0p4=tnb(:,5,i))
    END DO
    CALL dump_arr(TRIM(p)//'X0', tnb)
    DO i = 1, nz
      tnb(1,1,i) = hm%sigma(zl(i))
    END DO
    CALL dump_arr(TRIM(p)//'sigma', tnb(1,1,:))
  END SELECT
  ! auxiliary variables (with and without second derivatives)
  DO d = 0, 1
    CALL hmap_new_auxvar(hm, zl, xv, d.EQ.1)
    CALL pack_aux(xv, auxp)
    IF (d.EQ.0) CALL dump_arr(TRIM(p)//'aux0', auxp)
    IF (d.EQ.1) CALL dump_arr(TRIM(p)//'aux1', auxp)
    DEALLOCATE(xv, auxp)
  END DO
  ! eval_all for dim_zeta = 1, 2, 3
  nd = (/5, 4, 3/)
  ALLOCATE(inp(nd(1),nd(2),nd(3),6), outp(nd(1),nd(2),nd(3),18))
  CALL RANDOM_NUMBER(inp); inp(:,:,:,1:2) = 0.1_wp*inp(:,:,:,1:2)-0.05_wp; inp(:,:,:,3:6) = 0.4_wp*inp(:,:,:,3:6)-0.2_wp
  CALL dump_arr(TRIM(p)//'in_all', inp)
  DO dz = 1, 3
    CALL hmap_new_auxvar(hm, zl(1:nd(dz)), xv, .FALSE.)
    CALL hm%eval_all(nd, dz, xv, inp(:,:,:,1), inp(:,:,:,2), inp(:,:,:,3), inp(:,:,:,4), inp(:,:,:,5), inp(:,:,:,6), &
         outp(:,:,:,1), outp(:,:,:,2), outp(:,:,:,3), outp(:,:,:,4), outp(:,:,:,5), outp(:,:,:,6), outp(:,:,:,7), &
         outp(:,:,:,8), outp(:,:,:,9), outp(:,:,:,10), outp(:,:,:,11), outp(:,:,:,12), outp(:,:,:,13), &
         outp(:,:,:,14), outp(:,:,:,15), outp(:,:,:,16), outp(:,:,:,17), outp(:,:,:,18))
    WRITE(arg,'(A,I0)') TRIM(p)//'all', dz
    CALL dump_arr(TRIM(arg), outp)
    DEALLOCATE(xv)
  END DO
  ! pointwise routines
  DO i = 1, npt
    r3(:,i) = hm%eval(q(:,i))
    rdx(:,1,i) = hm%eval_dxdq(q(:,i), qv(:,i))
    CALL hm%get_dx_dqi(q(:,i), rdx(:,2,i), rdx(:,3,i), rdx(:,4,i))
    CALL hm%get_ddx_dqij(q(:,i), rddx(:,1,i), rddx(:,2,i), rddx(:,3,i), rddx(:,4,i), rddx(:,5,i), rddx(:,6,i))
    rs(i,1) = hm%eval_Jh(q(:,i))
    rs(i,2) = hm%eval_Jh_dq(q(:,i), qv(:,i))
    rs(i,3) = hm%eval_gij(qL(:,i), q(:,i), qR(:,i))
    rs(i,4) = hm%eval_gij_dq(qL(:,i), q(:,i), qR(:,i), qv(:,i))
  END DO
  CALL dump_arr(TRIM(p)//'pw_eval', r3); CALL dump_arr(TRIM(p)//'pw_dx', rdx)
  CALL dump_arr(TRIM(p)//'pw_ddx', rddx); CALL dump_arr(TRIM(p)//'pw_s', rs)
  CALL hmap_new_auxvar(hm, q(3,:), xv2, .TRUE.)
  DO i = 1, npt
    ra3(:,i) = hm%eval_aux(q(1,i), q(2,i), xv2(i))
    radx(:,1,i) = hm%eval_dxdq_aux(q(1,i), q(2,i), qv(1,i), qv(2,i), qv(3,i), xv2(i))
    CALL hm%get_dx_dqi_aux(q(1,i), q(2,i), xv2(i), radx(:,2,i), radx(:,3,i), radx(:,4,i))
    CALL hm%get_ddx_dqij_aux(q(1,i), q(2,i), xv2(i), raddx(:,1,i), raddx(:,2,i), raddx(:,3,i), raddx(:,4,i), &
                             raddx(:,5,i), raddx(:,6,i))
    ras(i,1) = hm%eval_Jh_aux(q(1,i), q(2,i), xv2(i))
    ras(i,2) = hm%eval_Jh_dq_aux(q(1,i), q(2,i), qv(1,i), qv(2,i), qv(3,i), xv2(i))
    ras(i,3) = hm%eval_gij_aux(qL(1,i), qL(2,i), qL(3,i), q(1,i), q(2,i), qR(1,i), qR(2,i), qR(3,i), xv2(i))
    ras(i,4) = hm%eval_gij_dq_aux(qL(1,i), qL(2,i), qL(3,i), q(1,i), q(2,i), qR(1,i), qR(2,i), qR(3,i), &
                                  qv(1,i), qv(2,i), qv(3,i), xv2(i))
  END DO
  CALL dump_arr(TRIM(p)//'pa_eval', ra3); CALL dump_arr(TRIM(p)//'pa_dx', radx)
  CALL dump_arr(TRIM(p)//'pa_ddx', raddx); CALL dump_arr(TRIM(p)//'pa_s', ras)
CONTAINS
  SUBROUTINE pack_aux(x, a)
    CLASS(c_hmap_auxvar), INTENT(IN) :: x(:)
    REAL(wp), ALLOCATABLE, INTENT(OUT) :: a(:,:)
    INTEGER :: j
    REAL(wp), PARAMETER :: z3(3) = (/0.0_wp, 0.0_wp, 0.0_wp/)
    SELECT TYPE(x)
    TYPE IS(t_hmap_axisNB_auxvar)
      ALLOCATE(a(44,SIZE(x)))
      DO j = 1, SIZE(x)
        a(:,j) = (/x(j)%zeta, x(j)%X0, x(j)%T, x(j)%N, x(j)%B, x(j)%Np, x(j)%Bp, x(j)%NxB, x(j)%NpxB, x(j)%NxBp, &
                   x(j)%NN, x(j)%BB, x(j)%NB, x(j)%NpN, x(j)%NpB, x(j)%BpN, x(j)%BpB, &
                   MERGE(x(j)%Tp, z3, x(j)%do_2nd_der), MERGE(x(j)%Npp, z3, x(j)%do_2nd_der), &
                   MERGE(x(j)%Bpp, z3, x(j)%do_2nd_der)/)
      END DO
    TYPE IS(t_hmap_RZ_auxvar)
      ALLOCATE(a(2,SIZE(x)))
      DO j = 1, SIZE(x)
        a(:,j) = (/x(j)%zeta, MERGE(1.0_wp, 0.0_wp, x(j)%do_2nd_der)/)
      END DO
    TYPE IS(t_hmap_frenet_auxvar)
      ALLOCATE(a(20,SIZE(x)))
      DO j = 1, SIZE(x)
        a(:,j) = (/x(j)%zeta, x(j)%lp, x(j)%kappa, x(j)%tau, x(j)%sigma, &
                   MERGE(x(j)%lp_p, 0.0_wp, x(j)%do_2nd_der), MERGE(x(j)%kappa_p, 0.0_wp, x(j)%do_2nd_der), &
                   MERGE(x(j)%tau_p, 0.0_wp, x(j)%do_2nd_der), x(j)%X0, x(j)%T, x(j)%N, x(j)%B/)
      END DO
    END SELECT
  END SUBROUTINE pack_aux
END PROGRAM hmap_f
