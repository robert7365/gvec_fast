! Golden output for the C formatter test: writes the test values as raw doubles to fmt_values.bin and,
! for each value, one line per edit descriptor to fmt_golden.txt.
! Build: gfortran -O2 -fdefault-real-8 fmt_golden.f90 -o fmt_golden
PROGRAM fmt_golden
  IMPLICIT NONE
  INTEGER, PARAMETER :: dp = KIND(1.d0), i8 = SELECTED_INT_KIND(18)
  INTEGER, PARAMETER :: nspec = 34, nrand = 20000
  REAL(dp) :: v(nspec+nrand), u
  INTEGER(i8) :: s, bits
  INTEGER :: i, ufmt, ubin
  v(1:nspec) = (/ 0.0_dp, -0.0_dp, 1.0_dp, -1.0_dp, 0.1_dp, 0.5_dp, 0.95_dp, 0.99999999999999995_dp, &
       9.9999999999999995e-1_dp, 1.0e-99_dp, 9.99999999999999e-100_dp, 1.0e99_dp, 9.9999999999999999e98_dp, &
       1.0e100_dp, 1.0e-100_dp, 1.0e300_dp, 1.0e-300_dp, HUGE(1.0_dp), TINY(1.0_dp), 4.9e-324_dp, &
       0.125_dp, 0.0625_dp, 2.5e-5_dp, 1.25e-5_dp, 0.15_dp, 0.25_dp, 0.35_dp, 123456.5_dp, 0.149999999999999994_dp, &
       3.14159265358979_dp, -2.718281828459045_dp, 0.0499999999999999_dp, 99.995_dp, 1.0e-5_dp /)
  ! random doubles: random bit patterns restricted to finite, exponent range 1e-120..1e120 by rejection
  s = 88172645463325252_i8
  i = nspec
  DO WHILE (i < nspec+nrand)
    s = IEOR(s, ISHFT(s, 13)); s = IEOR(s, ISHFT(s, -7)); s = IEOR(s, ISHFT(s, 17))
    bits = s
    u = TRANSFER(bits, u)
    IF (u /= u) CYCLE
    IF (ABS(u) > 1.0e120_dp) CYCLE
    IF (ABS(u) < 1.0e-120_dp .AND. u /= 0.0_dp) CYCLE
    i = i+1
    v(i) = u
  END DO
  ! also some "physics-like" values: random mantissa, exponent -20..5
  DO i = nspec+1, nspec+nrand/2
    v(i) = (MOD(ABS(TRANSFER(TRANSFER(v(i),bits),u)),1.0_dp)) * 10.0_dp**(MOD(i,26)-20)
    IF (MOD(i,3) == 0) v(i) = -v(i)
  END DO
  OPEN(NEWUNIT=ubin, FILE='fmt_values.bin', ACCESS='STREAM', FORM='UNFORMATTED', STATUS='REPLACE')
  WRITE(ubin) v
  CLOSE(ubin)
  OPEN(NEWUNIT=ufmt, FILE='fmt_golden.txt', STATUS='REPLACE')
  DO i = 1, SIZE(v)
    WRITE(ufmt,'(A,E23.15,A)') '[', v(i), ']'
    WRITE(ufmt,'(A,E21.14,A)') '[', v(i), ']'
    WRITE(ufmt,'(A,E22.14,A)') '[', v(i), ']'
    WRITE(ufmt,'(A,E11.4,A)')  '[', v(i), ']'
    WRITE(ufmt,'(A,E12.4,A)')  '[', v(i), ']'
    WRITE(ufmt,'(A,E15.5,A)')  '[', v(i), ']'
    WRITE(ufmt,'(A,E33.5,A)')  '[', v(i), ']'
    WRITE(ufmt,'(A,E8.2,A)')   '[', v(i), ']'
    WRITE(ufmt,'(A,E8.1,A)')   '[', v(i), ']'
    WRITE(ufmt,'(A,F5.2,A)')   '[', v(i), ']'
    WRITE(ufmt,'(A,F24.19,A)') '[', v(i), ']'
  END DO
  CLOSE(ufmt)
END PROGRAM fmt_golden
