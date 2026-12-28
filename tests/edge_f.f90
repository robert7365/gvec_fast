! Edge-case driver for the Fortran ReadInTools (GVEC v1.5.1). Mirror: edge_c.c (same calls, same order).
PROGRAM edge_f
  USE MODgvec_Globals, ONLY: wp
  USE MODgvec_ReadInTools
  IMPLICIT NONE
  INTEGER :: i, ia(3), n
  REAL(wp) :: r, ra(3), ra2(2)
  INTEGER, ALLOCATABLE :: ial(:)
  REAL(wp), ALLOCATABLE :: ral(:)
  LOGICAL :: l
  CHARACTER(LEN=512) :: s
  INTEGER :: ia2(2)
  CALL FillStrings('edge.ini')
  s = GETSTR('ProjectName');            WRITE(*,'(A,A,A)') 'VAL str [', TRIM(s), ']'
  i = GETINT('nfp');                    CALL pi(i)
  s = GETSTR('mixed_case_key');         WRITE(*,'(A,A,A)') 'VAL str [', TRIM(s), ']'
  r = GETREAL('real1');                 CALL pr(r)
  r = GETREAL('real2');                 CALL pr(r)
  r = GETREAL('real3');                 CALL pr(r)
  r = GETREAL('real4');                 CALL pr(r)
  r = GETREAL('real5');                 CALL pr(r)
  l = GETLOGICAL('logi1');              CALL pl(l)
  l = GETLOGICAL('logi2');              CALL pl(l)
  l = GETLOGICAL('logi3');              CALL pl(l)
  ia = GETINTARRAY('intarr',3);         DO i=1,3; CALL pi(ia(i)); END DO
  ra = GETREALARRAY('realarr',3);       DO i=1,3; CALL pr(ra(i)); END DO
  CALL GETINTALLOCARRAY('longarr',ial,n); DO i=1,n; CALL pi(ial(i)); END DO
  CALL GETREALALLOCARRAY('longreal',ral,n); DO i=1,n; CALL pr(ral(i)); END DO
  r = GETREAL('X1_b_cos(1;-15)');       CALL pr(r)
  r = GETREAL('X1_b_cos( 2;3)');        CALL pr(r)
  i = GETINT('dup');                    CALL pi(i)
  i = GETINT('dup');                    CALL pi(i)
  s = GETSTR('str_hash');               WRITE(*,'(A,A,A)') 'VAL str [', TRIM(s), ']'
  i = GETINT('missing_int',7);          CALL pi(i)
  r = GETREAL('missing_real',0.1_wp);   CALL pr(r)
  r = GETREAL('missing_third',1.0_wp/3.0_wp); CALL pr(r)
  r = GETREAL('missing_quiet',2.0e-7_wp,quiet_def_in=.TRUE.); CALL pr(r)
  l = GETLOGICAL('missing_log',.FALSE.); CALL pl(l)
  ia2 = GETINTARRAY('missing_ia',2,(/5,-6/)); DO i=1,2; CALL pi(ia2(i)); END DO
  ra2 = GETREALARRAY('missing_ra',2,(/0.1_wp,1.0_wp/3.0_wp/)); DO i=1,2; CALL pr(ra2(i)); END DO
  s = GETSTR('missing_str','_sincos_'); WRITE(*,'(A,A,A)') 'VAL str [', TRIM(s), ']'
  i = GETINT('ab');                     CALL pi(i)
  ra2 = GETREALARRAY('rep',2);          DO i=1,2; CALL pr(ra2(i)); END DO
  ia = GETINTARRAY('cont',3);           DO i=1,3; CALL pi(ia(i)); END DO
  s = GETSTR('upperval');               WRITE(*,'(A,A,A)') 'VAL str [', TRIM(s), ']'
  i = CNTSTR('unused_key',0);           CALL pi(i)
  i = CNTSTR('not_there',-1);           CALL pi(i)
  CALL IgnoredStrings()
CONTAINS
  SUBROUTINE pr(x)
    REAL(wp), INTENT(IN) :: x
    WRITE(*,'(A,Z16.16)') 'VAL real ', TRANSFER(x, 1_8)
  END SUBROUTINE pr
  SUBROUTINE pi(k)
    INTEGER, INTENT(IN) :: k
    WRITE(*,'(A,I0)') 'VAL int ', k
  END SUBROUTINE pi
  SUBROUTINE pl(b)
    LOGICAL, INTENT(IN) :: b
    WRITE(*,'(A,L1)') 'VAL log ', b
  END SUBROUTINE pl
END PROGRAM edge_f
