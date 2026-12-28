! Read G-frame netCDF variables with GVEC's Fortran t_ncfile (default transpose) and dump dims + raw memory.
! Mirror: nc_c.c. usage: nc_f <file.nc> <out.bin>
PROGRAM nc_f
  USE MODgvec_Globals, ONLY: wp
  USE MODgvec_io_netcdf
  IMPLICIT NONE
  CLASS(t_ncfile), ALLOCATABLE :: nc
  CHARACTER(LEN=512) :: fn, fo
  INTEGER :: u, i, nfp, d1(1), d2(2)
  REAL(wp), ALLOCATABLE :: a1(:), a2(:,:)
  CHARACTER(LEN=32), PARAMETER :: v1(4) = (/ CHARACTER(LEN=32) :: "boundary/theta(:)", "boundary/zeta(:)", &
                                              "axis/zeta(:)", "axis/zeta(:)" /)
  CHARACTER(LEN=32), PARAMETER :: v2(5) = (/ CHARACTER(LEN=32) :: "boundary/X(::)", "boundary/Y(::)", &
                                              "axis/xyz(::)", "axis/Nxyz(::)", "axis/Bxyz(::)" /)
  CALL GET_COMMAND_ARGUMENT(1, fn); CALL GET_COMMAND_ARGUMENT(2, fo)
  CALL ncfile_init(nc, TRIM(fn), "r")
  OPEN(NEWUNIT=u, FILE=TRIM(fo), ACCESS='STREAM', FORM='UNFORMATTED', STATUS='REPLACE')
  CALL nc%get_scalar("NFP", intout=nfp);                     WRITE(u) INT(nfp,8)
  CALL nc%get_scalar("boundary/ntheta", intout=nfp);         WRITE(u) INT(nfp,8)
  CALL nc%get_scalar("boundary/nzeta", intout=nfp);          WRITE(u) INT(nfp,8)
  WRITE(u) MERGE(1_8, 0_8, nc%var_exists("boundary/m_max")), MERGE(1_8, 0_8, nc%var_exists("boundary/nonexist")), &
           MERGE(1_8, 0_8, nc%var_exists("nogroup/x"))
  DO i = 1, SIZE(v1)
    d1 = nc%get_var_dims(TRIM(v1(i)), 1)
    ALLOCATE(a1(d1(1)))
    CALL nc%get_array(TRIM(v1(i)), realout_1d=a1)
    WRITE(u) INT(d1,8), a1
    DEALLOCATE(a1)
  END DO
  DO i = 1, SIZE(v2)
    d2 = nc%get_var_dims(TRIM(v2(i)), 2)
    ALLOCATE(a2(d2(1), d2(2)))
    CALL nc%get_array(TRIM(v2(i)), realout_2d=a2)
    WRITE(u) INT(d2,8), a2
    DEALLOCATE(a2)
    d2 = nc%get_var_dims(TRIM(v2(i)), 2, transpose_in=.FALSE.)
    ALLOCATE(a2(d2(1), d2(2)))
    CALL nc%get_array(TRIM(v2(i)), transpose_in=.FALSE., realout_2d=a2)
    WRITE(u) INT(d2,8), a2
    DEALLOCATE(a2)
  END DO
  CLOSE(u)
  CALL nc%closefile()
END PROGRAM nc_f
