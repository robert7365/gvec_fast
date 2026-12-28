! Reference driver: GVEC v1.5.1 radial profiles (polynomial, bspline, cubic spline interpolation), their derivatives
! with respect to rho2 and rho, and their antiderivatives. Dumps inputs and results (GVECDMP1, MODgvec_dump).
! Mirror: profiles_c.c. Run with GVEC_DUMP_DIR set.
PROGRAM profiles_f
  USE MODgvec_Globals,       ONLY: wp
  USE MODgvec_rProfile_base, ONLY: c_rProfile
  USE MODgvec_rProfile_poly, ONLY: t_rProfile_poly
  USE MODgvec_rProfile_bspl, ONLY: t_rProfile_bspl
  USE MODgvec_cubic_spline,  ONLY: interpolate_cubic_spline
  USE MODgvec_dump
  IMPLICIT NONE
  INTEGER, PARAMETER :: npts = 60, npoly = 5, nbspl = 5, nspl = 7
  INTEGER :: ic, i, k, seed(64), nk, deg
  INTEGER :: polyn(npoly) = (/1, 2, 3, 6, 9/)
  INTEGER :: splbc(2,nspl), splnpts(nspl)
  REAL(wp) :: rho(npts), rho2(npts), bcv(2)
  REAL(wp), ALLOCATABLE :: coefs(:), knots(:), xs(:), fs(:)
  CHARACTER(LEN=16) :: p
  CLASS(c_rProfile), ALLOCATABLE :: prof
  splbc(:,1) = (/0,0/); splbc(:,2) = (/1,0/); splbc(:,3) = (/0,2/); splbc(:,4) = (/1,2/)
  splbc(:,5) = (/2,1/); splbc(:,6) = (/1,1/); splbc(:,7) = (/0,0/)
  splnpts = (/9, 7, 12, 5, 6, 4, 4/)
  CALL RANDOM_SEED(SIZE=k)
  seed = 4711
  CALL RANDOM_SEED(PUT=seed(1:k))
  CALL RANDOM_NUMBER(rho); rho(1) = 0.0_wp; rho(2) = 1.0_wp; rho(3) = SQRT(0.3_wp); rho(4) = SQRT(0.6_wp)
  CALL RANDOM_NUMBER(rho2); rho2(1) = 0.0_wp; rho2(2) = 1.0_wp; rho2(3) = 0.3_wp; rho2(4) = 0.6_wp; rho2(5) = 0.45_wp
  CALL dump_arr('in_rho', rho); CALL dump_arr('in_rho2', rho2)
  ! polynomials
  DO ic = 1, npoly
    WRITE(p,'(A,I0,A)') 'p', ic, '_'
    ALLOCATE(coefs(polyn(ic)))
    CALL RANDOM_NUMBER(coefs); coefs = 4.0_wp*coefs-2.0_wp
    CALL dump_arr(TRIM(p)//'in_coefs', coefs)
    prof = t_rProfile_poly(coefs)
    CALL eval_all(TRIM(p), prof)
    DEALLOCATE(coefs, prof)
  END DO
  ! B-splines (knots in rho2, repeated edge knots)
  DO ic = 1, nbspl
    WRITE(p,'(A,I0,A)') 'b', ic, '_'
    SELECT CASE(ic)
    CASE(1); deg = 3; knots = (/0.0_wp,0.0_wp,0.0_wp,0.0_wp,0.3_wp,0.6_wp,1.0_wp,1.0_wp,1.0_wp,1.0_wp/)
    CASE(2); deg = 2; knots = (/0.0_wp,0.0_wp,0.0_wp,0.1_wp,0.25_wp,0.45_wp,0.7_wp,1.0_wp,1.0_wp,1.0_wp/)
    CASE(3); deg = 1; knots = (/0.0_wp,0.0_wp,0.2_wp,0.5_wp,1.0_wp,1.0_wp/)
    CASE(4); deg = 5; knots = (/0.0_wp,0.0_wp,0.0_wp,0.0_wp,0.0_wp,0.0_wp,0.45_wp,0.45_wp,1.0_wp,1.0_wp,1.0_wp,1.0_wp,1.0_wp,1.0_wp/)
    CASE(5); deg = 3; knots = (/0.0_wp,0.0_wp,0.0_wp,0.0_wp,1.0_wp,1.0_wp,1.0_wp,1.0_wp/)
    END SELECT
    nk = SIZE(knots)
    ALLOCATE(coefs(nk-deg-1))
    CALL RANDOM_NUMBER(coefs); coefs = 4.0_wp*coefs-2.0_wp
    CALL dump_arr(TRIM(p)//'in_coefs', coefs); CALL dump_arr(TRIM(p)//'in_knots', knots)
    prof = t_rProfile_bspl(knots, coefs)
    CALL eval_all(TRIM(p), prof)
    DEALLOCATE(coefs, knots, prof)
  END DO
  ! cubic spline interpolation
  DO ic = 1, nspl
    WRITE(p,'(A,I0,A)') 's', ic, '_'
    nk = splnpts(ic)
    ALLOCATE(xs(nk), fs(nk))
    CALL RANDOM_NUMBER(xs); xs(1) = 0.0_wp; xs(nk) = 1.0_wp
    DO i = 2, nk-1
      xs(i) = (REAL(i-1,wp)+0.6_wp*(xs(i)-0.5_wp))/REAL(nk-1,wp)
    END DO
    CALL RANDOM_NUMBER(fs); fs = 2.0_wp*fs-1.0_wp
    CALL RANDOM_NUMBER(bcv); bcv = 6.0_wp*bcv-3.0_wp
    CALL dump_arr(TRIM(p)//'in_x', xs); CALL dump_arr(TRIM(p)//'in_f', fs); CALL dump_arr(TRIM(p)//'in_bcv', bcv)
    IF (ic.EQ.6) THEN
      CALL interpolate_cubic_spline(xs, fs, coefs, knots, splbc(:,ic))   ! BC_val absent
    ELSE
      CALL interpolate_cubic_spline(xs, fs, coefs, knots, splbc(:,ic), bcv)
    END IF
    CALL dump_arr(TRIM(p)//'coefs', coefs); CALL dump_arr(TRIM(p)//'knots', knots)
    prof = t_rProfile_bspl(knots, coefs)
    CALL eval_all(TRIM(p), prof)
    DEALLOCATE(coefs, knots, xs, fs, prof)
  END DO
CONTAINS
  SUBROUTINE eval_all(pre, pr)
    CHARACTER(LEN=*), INTENT(IN) :: pre
    CLASS(c_rProfile), INTENT(INOUT) :: pr
    CLASS(c_rProfile), ALLOCATABLE :: anti
    CALL eval_one(pre//'e_', pr)
    anti = pr%antiderivative()
    CALL dump_arr(pre//'a_coefs', anti%coefs)
    SELECT TYPE(anti); TYPE IS(t_rProfile_bspl)
      CALL dump_arr(pre//'a_knots', anti%knots)
    END SELECT
    CALL eval_one(pre//'a_', anti)
    DEALLOCATE(anti)
  END SUBROUTINE eval_all
  SUBROUTINE eval_one(pre, pr)
    CHARACTER(LEN=*), INTENT(IN) :: pre
    CLASS(c_rProfile), INTENT(INOUT) :: pr
    REAL(wp) :: y2(npts,0:7), y(npts,0:4)
    INTEGER :: i, d
    DO d = 0, 7
      DO i = 1, npts
        y2(i,d) = pr%eval_at_rho2(rho2(i), deriv=d)
      END DO
    END DO
    DO d = 0, 4
      DO i = 1, npts
        y(i,d) = pr%eval_at_rho(rho(i), deriv=d)
      END DO
    END DO
    DO i = 1, npts
      y(i,0) = pr%eval_at_rho(rho(i))   ! optional argument absent
    END DO
    CALL dump_arr(pre//'rho2', y2); CALL dump_arr(pre//'rho', y)
  END SUBROUTINE eval_one
END PROGRAM profiles_f
