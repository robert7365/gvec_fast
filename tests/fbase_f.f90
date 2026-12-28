! Reference driver for the Fourier basis (fbase) and the tensor-product basis (base), GVEC v1.5.1.
! Mirror: fbase_c.c. Run with GVEC_DUMP_DIR set.
PROGRAM fbase_f
  USE MODgvec_Globals, ONLY: wp
  USE MODgvec_fBase,   ONLY: t_fBase, fBase_free
  USE MODgvec_sGrid,   ONLY: t_sgrid
  USE MODgvec_base,    ONLY: t_base, base_new
  USE MODgvec_dump
  IMPLICIT NONE
  INTEGER, PARAMETER :: ncase = 8, npt = 20, nth = 7, nze = 5
  INTEGER :: cmn(2,ncase), cnyq(2,ncase), cnfp(ncase), cexc(ncase)
  CHARACTER(LEN=8) :: csc(ncase)
  CHARACTER(LEN=32) :: p
  INTEGER :: ic, i, k, nm, nip, seedsz, seed(64), ints(8), drv(6) = (/0,2,3,22,23,33/)
  TYPE(t_fBase) :: fb, fb2
  REAL(wp), ALLOCATABLE :: dofs(:,:), yip(:), xn(:,:), th(:), ze(:), r2(:,:), r3(:,:,:), d(:), d2(:,:), d3(:,:)
  REAL(wp) :: sc(2)
  TYPE(t_sgrid) :: grid, grid2
  CLASS(t_base), ALLOCATABLE :: bs, bs2
  REAL(wp), ALLOCATABLE :: bd(:,:), by(:,:), by2(:,:), by3(:,:), bx(:,:), bpt(:,:)
  INTEGER :: dd(2,5)
  cmn(:,1)=(/3,8/);  cnyq(:,1)=(/13,41/); cnfp(1)=2; csc(1)='_sincos_'; cexc(1)=0
  cmn(:,2)=(/6,16/); cnyq(:,2)=(/25,65/); cnfp(2)=2; csc(2)='_sincos_'; cexc(2)=0
  cmn(:,3)=(/6,16/); cnyq(:,3)=(/25,65/); cnfp(3)=2; csc(3)='_sincos_'; cexc(3)=1
  cmn(:,4)=(/4,15/); cnyq(:,4)=(/17,61/); cnfp(4)=7; csc(4)='_cos_';    cexc(4)=0
  cmn(:,5)=(/4,15/); cnyq(:,5)=(/17,61/); cnfp(5)=7; csc(5)='_sin_';    cexc(5)=0
  cmn(:,6)=(/2,0/);  cnyq(:,6)=(/5,3/);   cnfp(6)=1; csc(6)='_cos_';    cexc(6)=0
  cmn(:,7)=(/1,1/);  cnyq(:,7)=(/3,3/);   cnfp(7)=2; csc(7)='_sin_';    cexc(7)=0
  cmn(:,8)=(/0,3/);  cnyq(:,8)=(/1,7/);   cnfp(8)=5; csc(8)='_cos_';    cexc(8)=1
  CALL RANDOM_SEED(SIZE=seedsz); seed = 4711; CALL RANDOM_SEED(PUT=seed(1:seedsz))
  DO ic = 1, ncase
    WRITE(p,'(A,I0,A)') 'f', ic, '_'
    CALL fb%init(cmn(:,ic), cnyq(:,ic), cnfp(ic), csc(ic), cexc(ic).EQ.1)
    nm = fb%modes; nip = fb%mn_IP
    ALLOCATE(dofs(nm,3), yip(nip), xn(2,npt), th(nth), ze(nze))
    CALL RANDOM_NUMBER(dofs); dofs = 2.0_wp*dofs-1.0_wp
    CALL RANDOM_NUMBER(yip);  yip = 2.0_wp*yip-1.0_wp
    CALL RANDOM_NUMBER(xn);   xn = 6.0_wp*xn
    CALL RANDOM_NUMBER(th);   th = 6.0_wp*th
    CALL RANDOM_NUMBER(ze);   ze = 3.0_wp*ze
    CALL dump_arr(TRIM(p)//'in_dofs', dofs); CALL dump_arr(TRIM(p)//'in_yip', yip); CALL dump_arr(TRIM(p)//'in_xn', xn)
    CALL dump_arr(TRIM(p)//'in_th', th); CALL dump_arr(TRIM(p)//'in_ze', ze)
    ints = (/fb%modes, fb%sin_range(1), fb%sin_range(2), fb%cos_range(1), fb%cos_range(2), fb%mn_zero_mode, fb%mTotal1D, fb%mn_IP/)
    CALL dump_arr(TRIM(p)//'ints', ints)
    CALL dump_arr(TRIM(p)//'Xmn', fb%Xmn); CALL dump_arr(TRIM(p)//'zero_odd_even', fb%zero_odd_even)
    CALL dump_arr(TRIM(p)//'snorm_base', fb%snorm_base); CALL dump_arr(TRIM(p)//'x_IP', fb%x_IP)
    CALL dump_arr(TRIM(p)//'thet_IP', fb%thet_IP); CALL dump_arr(TRIM(p)//'zeta_IP', fb%zeta_IP)
    sc = (/fb%d_thet, fb%d_zeta/); CALL dump_arr(TRIM(p)//'d_thet_zeta', sc)
    CALL dump_arr(TRIM(p)//'base_IP', fb%base_IP); CALL dump_arr(TRIM(p)//'base_dthet_IP', fb%base_dthet_IP)
    CALL dump_arr(TRIM(p)//'base_dzeta_IP', fb%base_dzeta_IP)
    CALL dump_arr(TRIM(p)//'base1D_IPthet', fb%base1D_IPthet); CALL dump_arr(TRIM(p)//'base1D_dthet_IPthet', fb%base1D_dthet_IPthet)
    CALL dump_arr(TRIM(p)//'base1D_IPzeta', fb%base1D_IPzeta); CALL dump_arr(TRIM(p)//'base1D_dzeta_IPzeta', fb%base1D_dzeta_IPzeta)
    ! operations
    ALLOCATE(r2(nip,6))
    DO k = 1, 6
      r2(:,k) = fb%evalDOF_IP(drv(k), dofs(:,1))
    END DO
    CALL dump_arr(TRIM(p)//'op_evalDOF_IP', r2); DEALLOCATE(r2)
    ALLOCATE(r2(nm,5))
    CALL fb%projectIPtoDOF(.FALSE., 0.37_wp, 0, yip, r2(:,1))
    r2(:,2) = r2(:,1); CALL fb%projectIPtoDOF(.TRUE., -1.3_wp, 2, yip, r2(:,2))
    r2(:,3) = r2(:,2); CALL fb%projectIPtoDOF(.TRUE., 2.1_wp, 3, yip, r2(:,3))
    r2(:,4) = fb%initDOF(yip)
    r2(:,5) = fb%initDOF(yip, (/0.1_wp,0.2_wp/))
    CALL dump_arr(TRIM(p)//'op_project', r2); DEALLOCATE(r2)
    ALLOCATE(r3(npt,nm,6))
    DO k = 1, 6
      r3(:,:,k) = fb%eval_xn(drv(k), npt, xn)
    END DO
    CALL dump_arr(TRIM(p)//'op_eval_xn', r3); DEALLOCATE(r3)
    ALLOCATE(r2(npt,5))
    DO i = 1, npt
      r2(i,1) = fb%evalDOF_x(xn(:,i), 0, dofs(:,2)); r2(i,2) = fb%evalDOF_x(xn(:,i), 2, dofs(:,2))
      r2(i,3) = fb%evalDOF_x(xn(:,i), 3, dofs(:,2))
    END DO
    r2(:,4) = fb%evalDOF_xn(npt, xn, 0, dofs(:,3)); r2(:,5) = fb%evalDOF_xn(npt, xn, 22, dofs(:,3))
    CALL dump_arr(TRIM(p)//'op_evalDOF_x', r2); DEALLOCATE(r2)
    ALLOCATE(r2(nm,npt))   ! single-point evaluation (np=1 at runtime)
    DO i = 1, npt
      r2(:,i) = fb%eval(0, xn(:,i))
    END DO
    CALL dump_arr(TRIM(p)//'op_eval1', r2); DEALLOCATE(r2)
    ALLOCATE(r2(nth*nze,6))
    DO k = 1, 6
      r2(:,k) = fb%evalDOF_xn_tens(nth, nze, th, ze, drv(k), dofs(:,3))
    END DO
    CALL dump_arr(TRIM(p)//'op_evalDOF_xn_tens', r2); DEALLOCATE(r2)
    ! change of base: larger mn_max (always sin+cos for sin/cos-only bases is allowed)
    CALL fb2%init(cmn(:,ic)+(/1,2/), 2*cmn(:,ic)+(/3,5/), cnfp(ic), '_sincos_', cexc(ic).EQ.1)
    ALLOCATE(d2(fb2%modes,3), d3(3,fb2%modes))
    CALL fb2%change_base(fb, 2, dofs, d2)
    CALL fb2%change_base(fb, 1, TRANSPOSE(dofs), d3)
    CALL dump_arr(TRIM(p)//'op_change_base2', d2); CALL dump_arr(TRIM(p)//'op_change_base1', d3)
    DEALLOCATE(d2, d3); CALL fBase_free(fb2)
    DEALLOCATE(dofs, yip, xn, th, ze)
    CALL fBase_free(fb)
  END DO
  ! tensor-product base
  CALL grid%init(3, 0)
  CALL base_new(bs, 5, 4, grid, 7, (/6,16/), (/25,65/), 2, '_sincos_', .FALSE.)
  ALLOCATE(bd(bs%s%nBase, bs%f%modes), by(bs%f%mn_IP, bs%s%nGP), by2(bs%f%mn_IP, bs%s%nGP), by3(bs%f%mn_IP, bs%s%nGP))
  ALLOCATE(bpt(3,npt), bx(npt,4))
  CALL RANDOM_NUMBER(bd); bd = 2.0_wp*bd-1.0_wp
  CALL RANDOM_NUMBER(bpt); bpt(2:3,:) = 6.0_wp*bpt(2:3,:)
  CALL dump_arr('b_in_dofs', bd); CALL dump_arr('b_in_pt', bpt)
  dd = RESHAPE((/0,0, 1,0, 0,2, 0,3, 1,3/), (/2,5/))
  DO k = 1, 5
    CALL bs%evalDOF(dd(:,k), bd, by)
    WRITE(p,'(A,I0)') 'b_evalDOF', k
    CALL dump_arr(TRIM(p), by)
  END DO
  CALL bs%evalDOF_all(bd, by, by2, by3)
  CALL dump_arr('b_all_y', by); CALL dump_arr('b_all_dt', by2); CALL dump_arr('b_all_dz', by3)
  DO i = 1, npt
    DO k = 1, 4
      bx(i,k) = bs%evalDOF_x(bpt(:,i), dd(:,k), bd)
    END DO
  END DO
  CALL dump_arr('b_evalDOF_x', bx)
  CALL grid2%init(4, 1)
  CALL base_new(bs2, 5, 4, grid2, 7, (/7,17/), (/29,71/), 2, '_sincos_', .FALSE.)
  DEALLOCATE(by); ALLOCATE(by(bs2%s%nBase, bs2%f%modes))
  CALL bs2%change_base(bs, bd, by)
  CALL dump_arr('b_change_base', by)
  WRITE(*,'(A)') 'fbase_f done'
END PROGRAM fbase_f
