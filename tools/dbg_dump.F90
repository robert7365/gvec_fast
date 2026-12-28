!===================================================================================================================================
! Debug dump layer for verifying a port of GVEC routine by routine (NOT part of upstream GVEC).
! Installed as src/globals/dump.F90 in ~/gvec_dbg by tools/build_dbg.sh
!
! Environment:
!   GVEC_DUMP_DIR    directory (must exist) for the dump files; unset/empty => all dump calls are no-ops
!   GVEC_DUMP_ITERS  comma separated list of iteration tags to dump, default "0,1,2,10"; "all" => every iteration
!
! File format (little endian, Fortran stream):
!   8 bytes "GVECDMP1", int64 ndim, int64 dims(ndim), int64 dtype (1=float64, 2=int64), data in Fortran order
! File name: <name>.it<iter:06d>.bin ; if the same name is dumped repeatedly within one iteration tag, the 2nd, 3rd ... call
! are written to <name>_2.it<iter>.bin, <name>_3.it<iter>.bin ... . One line per file "<filename> <tag>" is appended to index.txt.
!===================================================================================================================================
MODULE MODgvec_dump
  IMPLICIT NONE
  PRIVATE
  PUBLIC :: dump_init, dump_set_iter, dump_on, dump_arr

  INTEGER, PARAMETER :: dp = KIND(1.0d0)   ! 8 byte real
  INTEGER, PARAMETER :: i8 = KIND(1_8)     ! 8 byte integer
  INTEGER, PARAMETER :: MAXKEYS = 8192

  LOGICAL                       :: initialized = .FALSE.
  LOGICAL                       :: enabled     = .FALSE.
  LOGICAL                       :: allIters    = .FALSE.
  CHARACTER(LEN=1024)           :: dumpdir     = ''
  INTEGER                       :: cur_iter    = 0
  INTEGER                       :: nIters      = 0
  INTEGER, ALLOCATABLE          :: iterList(:)
  INTEGER                       :: nKeys       = 0
  CHARACTER(LEN=128)            :: keyName(MAXKEYS)
  INTEGER                       :: keyIter(MAXKEYS)
  INTEGER                       :: keyCount(MAXKEYS)

  INTERFACE dump_arr
    MODULE PROCEDURE dump_r0, dump_r1, dump_r2, dump_r3, dump_r4
    MODULE PROCEDURE dump_i0, dump_i1, dump_i2
  END INTERFACE

CONTAINS

!> read the environment, called lazily by dump_on / dump_set_iter
SUBROUTINE dump_init()
  CHARACTER(LEN=1024) :: itersStr
  INTEGER             :: ilen, istat, k, p, ios, v
  IF(initialized) RETURN
  initialized = .TRUE.
  enabled     = .FALSE.
  dumpdir     = ''
  CALL GET_ENVIRONMENT_VARIABLE('GVEC_DUMP_DIR', dumpdir, ilen, istat)
  IF(istat.NE.0) dumpdir = ''
  IF(LEN_TRIM(dumpdir).EQ.0) RETURN
  enabled = .TRUE.
  itersStr = '0,1,2,10'
  CALL GET_ENVIRONMENT_VARIABLE('GVEC_DUMP_ITERS', itersStr, ilen, istat)
  IF((istat.NE.0).OR.(LEN_TRIM(itersStr).EQ.0)) itersStr = '0,1,2,10'
  itersStr = ADJUSTL(itersStr)
  IF(itersStr(1:3).EQ.'all') THEN
    allIters = .TRUE.
    nIters = 0
  ELSE
    nIters = 1
    DO k=1,LEN_TRIM(itersStr)
      IF(itersStr(k:k).EQ.',') nIters = nIters+1
    END DO
    ALLOCATE(iterList(nIters))
    nIters = 0
    k = 1
    DO WHILE(k.LE.LEN_TRIM(itersStr))
      p = INDEX(itersStr(k:),',')
      IF(p.EQ.0) THEN
        p = LEN_TRIM(itersStr)+1
      ELSE
        p = k+p-1
      END IF
      IF(p.GT.k) THEN
        READ(itersStr(k:p-1),*,IOSTAT=ios) v
        IF(ios.EQ.0) THEN
          nIters = nIters+1
          iterList(nIters) = v
        END IF
      END IF
      k = p+1
    END DO
  END IF
  WRITE(*,'(A,A)') 'GVEC DUMP LAYER ENABLED, dir= ', TRIM(dumpdir)
  IF(allIters) THEN
    WRITE(*,'(A)') '   iterations: all'
  ELSE
    WRITE(*,'(A,100(I0,1X))') '   iterations: ', iterList(1:nIters)
  END IF
END SUBROUTINE dump_init

!> set the current iteration tag
SUBROUTINE dump_set_iter(iter)
  INTEGER, INTENT(IN) :: iter
  IF(.NOT.initialized) CALL dump_init()
  cur_iter = iter
END SUBROUTINE dump_set_iter

!> true if dumping is enabled and the current iteration tag is in the list
LOGICAL FUNCTION dump_on()
  IF(.NOT.initialized) CALL dump_init()
  dump_on = .FALSE.
  IF(.NOT.enabled) RETURN
  IF(allIters) THEN
    dump_on = .TRUE.
  ELSE
    dump_on = ANY(iterList(1:nIters).EQ.cur_iter)
  END IF
END FUNCTION dump_on

!> open the dump file, write the header. unit=0 on failure (NEWUNIT units are negative)
SUBROUTINE start_file(name, tag, dims, dtype, u)
  CHARACTER(LEN=*), INTENT(IN)           :: name
  CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: tag
  INTEGER,          INTENT(IN)           :: dims(:), dtype
  INTEGER,          INTENT(OUT)          :: u
  CHARACTER(LEN=300) :: fname, sfx
  CHARACTER(LEN=16)  :: cnum
  CHARACTER(LEN=64)  :: tagStr
  INTEGER            :: k, kk, ios, uidx
  u = 0
  kk = 0
  DO k=1,nKeys
    IF((keyIter(k).EQ.cur_iter).AND.(TRIM(keyName(k)).EQ.TRIM(name))) THEN
      kk = k; EXIT
    END IF
  END DO
  IF(kk.EQ.0) THEN
    IF(nKeys.LT.MAXKEYS) THEN
      nKeys = nKeys+1
      kk = nKeys
      keyName(kk) = name; keyIter(kk) = cur_iter; keyCount(kk) = 0
    END IF
  END IF
  sfx = ''
  IF(kk.GT.0) THEN
    keyCount(kk) = keyCount(kk)+1
    IF(keyCount(kk).GT.1) THEN
      WRITE(cnum,'(I0)') keyCount(kk)
      sfx = '_'//TRIM(cnum)
    END IF
  END IF
  WRITE(cnum,'(I6.6)') cur_iter
  fname = TRIM(name)//TRIM(sfx)//'.it'//TRIM(cnum)//'.bin'
  OPEN(NEWUNIT=u, FILE=TRIM(dumpdir)//'/'//TRIM(fname), ACCESS='STREAM', FORM='UNFORMATTED', &
       STATUS='REPLACE', ACTION='WRITE', CONVERT='LITTLE_ENDIAN', IOSTAT=ios)
  IF(ios.NE.0) THEN
    WRITE(*,'(A,A)') 'GVEC DUMP WARNING: cannot open ', TRIM(dumpdir)//'/'//TRIM(fname)
    u = 0
    RETURN
  END IF
  WRITE(u) 'GVECDMP1'
  WRITE(u) INT(SIZE(dims),i8)
  IF(SIZE(dims).GT.0) WRITE(u) INT(dims,i8)
  WRITE(u) INT(dtype,i8)
  ! index
  tagStr = 'unknown'
  IF(PRESENT(tag)) tagStr = tag
  OPEN(NEWUNIT=uidx, FILE=TRIM(dumpdir)//'/index.txt', FORM='FORMATTED', POSITION='APPEND', STATUS='UNKNOWN', &
       ACTION='WRITE', IOSTAT=ios)
  IF(ios.EQ.0) THEN
    WRITE(uidx,'(A,1X,A)') TRIM(fname), TRIM(tagStr)
    CLOSE(uidx)
  END IF
END SUBROUTINE start_file

SUBROUTINE dump_r0(name, x, tag)
  CHARACTER(LEN=*), INTENT(IN) :: name
  REAL(dp),         INTENT(IN) :: x
  CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: tag
  INTEGER :: u, nodims(0)
  IF(.NOT.dump_on()) RETURN
  CALL start_file(name,tag,nodims,1,u)
  IF(u.EQ.0) RETURN
  WRITE(u) x
  CLOSE(u)
END SUBROUTINE dump_r0

SUBROUTINE dump_r1(name, x, tag)
  CHARACTER(LEN=*), INTENT(IN) :: name
  REAL(dp),         INTENT(IN) :: x(:)
  CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: tag
  INTEGER :: u
  IF(.NOT.dump_on()) RETURN
  CALL start_file(name,tag,SHAPE(x),1,u)
  IF(u.EQ.0) RETURN
  WRITE(u) x
  CLOSE(u)
END SUBROUTINE dump_r1

SUBROUTINE dump_r2(name, x, tag)
  CHARACTER(LEN=*), INTENT(IN) :: name
  REAL(dp),         INTENT(IN) :: x(:,:)
  CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: tag
  INTEGER :: u
  IF(.NOT.dump_on()) RETURN
  CALL start_file(name,tag,SHAPE(x),1,u)
  IF(u.EQ.0) RETURN
  WRITE(u) x
  CLOSE(u)
END SUBROUTINE dump_r2

SUBROUTINE dump_r3(name, x, tag)
  CHARACTER(LEN=*), INTENT(IN) :: name
  REAL(dp),         INTENT(IN) :: x(:,:,:)
  CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: tag
  INTEGER :: u
  IF(.NOT.dump_on()) RETURN
  CALL start_file(name,tag,SHAPE(x),1,u)
  IF(u.EQ.0) RETURN
  WRITE(u) x
  CLOSE(u)
END SUBROUTINE dump_r3

SUBROUTINE dump_r4(name, x, tag)
  CHARACTER(LEN=*), INTENT(IN) :: name
  REAL(dp),         INTENT(IN) :: x(:,:,:,:)
  CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: tag
  INTEGER :: u
  IF(.NOT.dump_on()) RETURN
  CALL start_file(name,tag,SHAPE(x),1,u)
  IF(u.EQ.0) RETURN
  WRITE(u) x
  CLOSE(u)
END SUBROUTINE dump_r4

SUBROUTINE dump_i0(name, x, tag)
  CHARACTER(LEN=*), INTENT(IN) :: name
  INTEGER,          INTENT(IN) :: x
  CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: tag
  INTEGER :: u, nodims(0)
  IF(.NOT.dump_on()) RETURN
  CALL start_file(name,tag,nodims,2,u)
  IF(u.EQ.0) RETURN
  WRITE(u) INT(x,i8)
  CLOSE(u)
END SUBROUTINE dump_i0

SUBROUTINE dump_i1(name, x, tag)
  CHARACTER(LEN=*), INTENT(IN) :: name
  INTEGER,          INTENT(IN) :: x(:)
  CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: tag
  INTEGER :: u
  IF(.NOT.dump_on()) RETURN
  CALL start_file(name,tag,SHAPE(x),2,u)
  IF(u.EQ.0) RETURN
  WRITE(u) INT(x,i8)
  CLOSE(u)
END SUBROUTINE dump_i1

SUBROUTINE dump_i2(name, x, tag)
  CHARACTER(LEN=*), INTENT(IN) :: name
  INTEGER,          INTENT(IN) :: x(:,:)
  CHARACTER(LEN=*), INTENT(IN), OPTIONAL :: tag
  INTEGER :: u
  IF(.NOT.dump_on()) RETURN
  CALL start_file(name,tag,SHAPE(x),2,u)
  IF(u.EQ.0) RETURN
  WRITE(u) INT(x,i8)
  CLOSE(u)
END SUBROUTINE dump_i2

END MODULE MODgvec_dump
