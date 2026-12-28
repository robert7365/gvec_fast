! Reference driver: builds GVEC v1.5.1 radial grids/bases for several configurations and dumps tables and the
! results of all sbase operations (GVECDMP1 format, via MODgvec_dump). Mirror: sbase_c.c.
! Run with GVEC_DUMP_DIR set. Inputs (points, DOFs, values) are dumped too and read back by the C driver.
PROGRAM sbase_f
  USE MODgvec_Globals, ONLY: wp
  USE MODgvec_sGrid,   ONLY: t_sgrid
  USE MODgvec_sBase,   ONLY: t_sbase, sbase_new
  USE sll_m_spline_matrix_banded, ONLY: sll_t_spline_matrix_banded
  USE MODgvec_dump
  IMPLICIT NONE
  INTEGER, PARAMETER :: ncase = 8
  INTEGER :: cfg(4,ncase)            ! nElems, grid_type, deg, degGP
  INTEGER :: ic, i, j, k, nx, nB, deg, ia, ie, np, jel, nbc
  TYPE(t_sgrid) :: grid, grid2
  CLASS(t_sbase), ALLOCATABLE :: sb, sb2
  REAL(wp), ALLOCATABLE :: xs(:), dofs(:,:), gIP(:), bx(:,:,:), y(:,:), y3(:,:,:), yGP(:,:), res(:,:), d2(:,:)
  INTEGER,  ALLOCATABLE :: iel(:,:), fe(:), axl(:)
  INTEGER :: edl(6) = (/1,2,3,4,5,6/), seed(64)
  CHARACTER(LEN=8) :: p
  cfg(:,1) = (/2,0,5,7/)    ! production low resolution
  cfg(:,2) = (/5,0,5,7/)    ! production high resolution
  cfg(:,3) = (/7,1,3,5/)    ! sqrt_s grid
  cfg(:,4) = (/4,2,4,6/)    ! s^2 grid, even degree
  cfg(:,5) = (/6,3,5,7/)    ! bump grid
  cfg(:,6) = (/3,4,2,4/)    ! bump_edge grid, degree 2
  cfg(:,7) = (/3,0,1,2/)    ! linear spline
  cfg(:,8) = (/1,0,5,7/)    ! single element
  CALL RANDOM_SEED(SIZE=k)
  seed = 12345
  CALL RANDOM_SEED(PUT=seed(1:k))
  DO ic = 1, ncase
    WRITE(p,'(A,I0,A)') 'c', ic, '_'
    CALL grid%init(cfg(1,ic), cfg(2,ic))
    CALL sbase_new(sb, cfg(3,ic), cfg(3,ic)-1, grid, cfg(4,ic))
    nB = sb%nBase; deg = sb%deg
    ! inputs
    nx = 40 + grid%nElems + 1
    ALLOCATE(xs(nx), dofs(nB,3), gIP(nB))
    CALL RANDOM_NUMBER(xs(1:40)); xs(1) = 0.0_wp; xs(2) = 1.0_wp
    xs(41:nx) = grid%sp(0:grid%nElems)
    CALL RANDOM_NUMBER(dofs); dofs = 2.0_wp*dofs-1.0_wp
    CALL RANDOM_NUMBER(gIP);  gIP = 2.0_wp*gIP-1.0_wp
    CALL dump_arr(TRIM(p)//'in_xs', xs); CALL dump_arr(TRIM(p)//'in_dofs', dofs); CALL dump_arr(TRIM(p)//'in_gIP', gIP)
    ! tables
    CALL dump_arr(TRIM(p)//'sp', grid%sp); CALL dump_arr(TRIM(p)//'ds', grid%ds)
    CALL dump_arr(TRIM(p)//'xi_GP', sb%xi_GP); CALL dump_arr(TRIM(p)//'w_GPloc', sb%w_GPloc)
    CALL dump_arr(TRIM(p)//'w_GP', sb%w_GP); CALL dump_arr(TRIM(p)//'s_GP', sb%s_GP); CALL dump_arr(TRIM(p)//'s_IP', sb%s_IP)
    CALL dump_arr(TRIM(p)//'base_offset', sb%base_offset)
    CALL dump_arr(TRIM(p)//'base_GP', sb%base_GP); CALL dump_arr(TRIM(p)//'base_ds_GP', sb%base_ds_GP)
    CALL dump_arr(TRIM(p)//'base_dsAxis', sb%base_dsAxis); CALL dump_arr(TRIM(p)//'base_dsEdge', sb%base_dsEdge)
    CALL dump_arr(TRIM(p)//'nDOF_BC', sb%nDOF_BC)
    CALL dump_arr(TRIM(p)//'A_Axis', sb%A_Axis); CALL dump_arr(TRIM(p)//'invA_Axis', sb%invA_Axis); CALL dump_arr(TRIM(p)//'R_Axis', sb%R_Axis)
    CALL dump_arr(TRIM(p)//'A_Edge', sb%A_Edge); CALL dump_arr(TRIM(p)//'invA_Edge', sb%invA_Edge); CALL dump_arr(TRIM(p)//'R_Edge', sb%R_Edge)
    CALL dump_arr(TRIM(p)//'AR_Axis_m', sb%AR_Axis(:,:,-(deg+1):0)); CALL dump_arr(TRIM(p)//'AR_Axis_t', sb%AR_Axis(:,:,2:6))
    CALL dump_arr(TRIM(p)//'AR_Edge_t', sb%AR_Edge(:,:,2:6))
    SELECT TYPE(m => sb%mass); TYPE IS(sll_t_spline_matrix_banded)
      CALL dump_arr(TRIM(p)//'mass_q', m%q); CALL dump_arr(TRIM(p)//'mass_ipiv', m%ipiv)
    END SELECT
    ! operations
    ALLOCATE(bx(0:deg,nx,0:deg+1), iel(nx,0:deg+1), y(nx,0:deg), y3(3,nx,0:2), yGP(sb%nGP,2), fe(nx))
    DO k = 0, deg+1
      DO i = 1, nx
        CALL sb%eval(xs(i), k, jel, bx(:,i,k)); iel(i,k) = jel
      END DO
    END DO
    DO k = 0, deg
      DO i = 1, nx
        y(i,k) = sb%evalDOF_s(xs(i), k, dofs(:,1))
      END DO
    END DO
    DO k = 0, MIN(2,deg)
      DO i = 1, nx
        y3(:,i,k) = sb%evalDOF2D_s(xs(i), 3, k, dofs)
      END DO
    END DO
    IF (deg < 2) y3(:,:,deg+1:2) = 0.0_wp
    yGP(:,1) = sb%evalDOF_GP(0, dofs(:,1)); yGP(:,2) = sb%evalDOF_GP(1, dofs(:,1))
    DO i = 1, nx
      fe(i) = grid%find_elem(xs(i))
    END DO
    CALL dump_arr(TRIM(p)//'op_eval', bx); CALL dump_arr(TRIM(p)//'op_eval_iElem', iel); CALL dump_arr(TRIM(p)//'op_evalDOF_s', y)
    CALL dump_arr(TRIM(p)//'op_evalDOF2D_s', y3); CALL dump_arr(TRIM(p)//'op_evalDOF_GP', yGP); CALL dump_arr(TRIM(p)//'op_find_elem', fe)
    CALL dump_arr(TRIM(p)//'op_initDOF', sb%initDOF(gIP))
    ! boundary conditions: all axis types (incl. m-dependent) x all edge types
    nbc = 6 + deg + 2
    ALLOCATE(axl(nbc)); axl(1:6) = (/1,2,3,4,5,6/); axl(7:nbc) = (/(-i, i=0,deg+1)/)
    ALLOCATE(res(nB, nbc*6), d2(nB, nbc*6))
    np = 0
    DO ia = 1, nbc
      DO ie = 1, 6
        np = np+1
        res(:,np) = dofs(:,1)
        CALL sb%applyBCtoDOF(res(:,np), (/axl(ia), edl(ie)/), (/0.3_wp, -0.7_wp/))
        d2(:,np) = dofs(:,2)
        CALL sb%applyBCtoRHS(d2(:,np), (/axl(ia), edl(ie)/))
      END DO
    END DO
    CALL dump_arr(TRIM(p)//'op_applyBCtoDOF', res); CALL dump_arr(TRIM(p)//'op_applyBCtoRHS', d2)
    ! change of base to a grid with one more element (iterDim=2) and back (iterDim=1)
    CALL grid2%init(cfg(1,ic)+1, 0)
    CALL sbase_new(sb2, deg, deg-1, grid2, cfg(4,ic))
    DEALLOCATE(d2); ALLOCATE(d2(sb2%nBase,3))
    CALL sb2%change_base(sb, 2, dofs, d2)
    CALL dump_arr(TRIM(p)//'op_change_base2', d2)
    DEALLOCATE(res); ALLOCATE(res(3,nB))
    CALL sb%change_base(sb2, 1, TRANSPOSE(d2), res)
    CALL dump_arr(TRIM(p)//'op_change_base1', res)
    CALL sb2%free(); DEALLOCATE(sb2); CALL grid2%free()
    DEALLOCATE(xs, dofs, gIP, bx, iel, y, y3, yGP, fe, axl, res, d2)
    CALL sb%free(); DEALLOCATE(sb); CALL grid%free()
  END DO
  WRITE(*,'(A,I0,A)') 'sbase_f: ', ncase, ' configurations dumped'
END PROGRAM sbase_f
