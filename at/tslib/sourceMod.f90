MODULE SourceMod

   ! This module puts large matrices on the stack
   ! Can cause stack overflows (or illegal instructions) if MaxNT, MaxNST are too large

   USE FatalError

   IMPLICIT NONE
   INTEGER, PARAMETER :: STSFIL = 10
   INTEGER, PARAMETER :: MaxNt = 1000000, MaxNST = 1000000
   INTEGER, PRIVATE   :: it_Src = 1   ! used to store the current step into the source time series
   !$OMP THREADPRIVATE( it_Src )

CONTAINS

  SUBROUTINE SOURCE( T, S, Sz, NSz, Ntout, omega, fmin, fmax, Pulse, PulseTitle, IniFlag )

    ! Evaluate the source time series (STS) at the time vector T

    ! stemp is a temporary workspace

    ! IniFlag, used to control filtering, has to be controlled on the outside
    ! since SPARC changes the filtering as a function of wavenumber.

    LOGICAL,   INTENT( INOUT ) :: IniFlag
    INTEGER,   INTENT( IN    ) :: Ntout
    INTEGER,   INTENT( IN    ) :: NSz         ! source depths are set by the caller; a file's depths are checked against them
    REAL,      INTENT( IN    ) :: T( * ), omega, fmin, fmax
    REAL,      INTENT( IN    ) :: Sz( NSz )
    CHARACTER, INTENT( IN    ) :: Pulse*4
    CHARACTER, INTENT( OUT   ) :: PulseTitle*( * )

    INTEGER            :: Nt, it, is
    REAL               :: TF( MaxNt ), stempR( MaxNt ), deltat, TStart
    COMPLEX            :: S( NSz, * ), stemp( MaxNt )
    EQUIVALENCE ( stempR, stemp )
    COMPLEX, ALLOCATABLE :: SF( :, : )

    SAVE TF, SF, Nt
    !$OMP THREADPRIVATE( TF, SF, Nt )   ! each thread tabulates and filters its own copy (SPARC filters per wavenumber)

    ! If first call, tabulate the time series

    IF ( IniFlag ) THEN
       Nt = MaxNST / NSz
       IF ( .NOT. ALLOCATED( SF ) ) ALLOCATE( SF( NSz, Nt ) )

       IF ( Pulse( 1 : 1 ) == 'F' .OR. Pulse( 1 : 1 ) == 'B' ) THEN
          ! From a file

          !$OMP CRITICAL( STSFILE )   ! the file is opened, read and closed on one unit
          CALL ReadSTS( Pulse, PulseTitle, Sz, NSz, TF, stempR, SF, Nt )
          !$OMP END CRITICAL( STSFILE )

          deltat = TF( 2 ) - TF( 1 )
          !!! should check that the time series is evenly sampled, i.e. deltat constant
          !!! affects the filtering
       ELSE
          ! Use one of the canned wavelets (CANS copies the waveform to every source depth)
          deltat = 0.2 / omega
          TStart = -200.0 * deltat
          Nt     = 1024

          DO it = 1, Nt
             TF( it ) = TStart + ( it - 1 ) * deltat
             CALL CANS( TF( it ), omega, Pulse, SF, NSz, it, PulseTitle )
          END DO
       END IF

       ! Filter the time series

       DO is = 1, NSz
          stemp( 1 : Nt ) = SF( is, 1 : Nt ) !  Copy time series into stemp

          IF ( Pulse( 4 : 4 ) /= 'N' ) CALL BandPass( stemp, Nt, deltat, fmin, fmax )   ! Band-pass filter
          IF ( Pulse( 2 : 2 ) == 'H' ) CALL PreEnv(   stemp, Nt )   ! Form the pre-envelope
          IF ( Pulse( 2 : 2 ) == 'Q' ) CALL Hilbert(  stemp, Nt )   ! Hilbert transform

          SF( is, 1 : Nt ) = stemp( 1 : Nt )   ! Copy time series back
       END DO   ! next source depth

       IniFlag = .FALSE.
    END IF

    CALL EvaluateSTS( T, Pulse, TF, SF, NSz, Nt, S, Ntout )

  END SUBROUTINE SOURCE

  !**********************************************************************C

  SUBROUTINE ReadSTS( Pulse, PulseTitle, Sz, NSz, TF, stemp, SF, Nt )

    ! Time series from file
    ! stemp is used to hold a temporary real vector

    INTEGER,   INTENT( IN    ) :: NSz         ! expected number of source depths
    INTEGER,   INTENT( INOUT ) :: Nt
    REAL,      INTENT( IN    ) :: Sz( NSz )   ! expected source depths
    REAL,      INTENT( OUT   ) :: TF( * )
    COMPLEX,   INTENT( OUT   ) :: SF( NSz, * )
    CHARACTER, INTENT( IN    ) :: Pulse*4
    CHARACTER, INTENT( OUT )   :: PulseTitle*( * )

    INTEGER :: it, is, NSzFile
    REAL    :: stemp( NSz ), tempV( NSz ), temp, TMax
    REAL    :: SzFile( NSz )   ! sized by the expected count; only needed if the file agrees

    OPEN( FILE = 'STSFIL', UNIT = STSFIL, STATUS = 'OLD', FORM = 'FORMATTED' )

    READ( STSFIL, * ) PulseTitle
    ! the file's source depths must match the ones the caller has already set up (weights, header, arrays)
    READ( STSFIL, * ) NSzFile, ( SzFile( is ), is = 1, MIN( NSzFile, NSz ) )
    IF ( NSzFile /= NSz ) CALL ERROUT( 'SOURCE:SFILE', 'Number of source depths in STSFIL differs from the caller''s' )
    IF ( ANY( ABS( SzFile - Sz ) > 1.0E-3 * MAX( 1.0, ABS( Sz ) ) ) ) &
       CALL ERROUT( 'SOURCE:SFILE', 'Source depths in STSFIL differ from the caller''s' )

    ! Read in time series data

    Nt = 0
    DO it = 1, MaxNt

       READ( STSFIL, *, END = 2000 ) TF( it ), stemp

       IF ( it > 1 ) THEN
          IF ( TF( it ) < TF( it - 1 ) ) CALL ERROUT( 'SOURCE:SFILE', 'Time series not ordered in time' )
       END IF

       SF( :, it ) = stemp
       Nt = Nt + 1

       IF ( Nt * NSz > MaxNST ) CALL ERROUT( 'SOURCE:SFILE', 'Too many time series points' )
    END DO

    ! normal exit is by EOF in file, not by falling through loop
    CALL ERROUT( 'SOURCE:SFILE', 'Too many time series points' )

    ! Time reversal
    ! note if Nt is odd, middle point doesn't move

2000 IF ( Pulse( 1 : 1 ) == 'B' ) THEN
       TMax = TF( Nt )
       DO it = 1, Nt / 2
          tempV                = REAL( SF( :, it ) )
          SF( :, it )          = SF( :, Nt - it + 1 )
          SF( :, Nt - it + 1 ) = tempV

          temp                  = TMax - TF( it )
          TF( it )              = TMax - TF( Nt - it + 1 )
          TF( Nt - it + 1 )     = temp
       END DO
    END IF

    CLOSE( STSFIL )

  END SUBROUTINE ReadSTS

  !**********************************************************************C

  SUBROUTINE EvaluateSTS( T, Pulse, TF, SF, NSz, Nt, S, Ntout )

    ! Evaluate the source function by linear interpolation between time samples

    INTEGER,   INTENT( IN  ) :: NSz, Nt, Ntout
    REAL,      INTENT( IN  ) :: T( * ), TF( * )
    COMPLEX,   INTENT( IN  ) :: SF( NSz, * )
    COMPLEX,   INTENT( OUT ) :: S( NSz, * )
    CHARACTER, INTENT( IN  ) :: Pulse*4   ! controls a pulse sign-flip

    INTEGER :: itout
    REAL    :: W

    ! it_Src is a saved variable containing the index into the source time series at the current step

    DO itout = 1, Ntout

       ! Necessary to advance time window?

       IF ( T( itout ) < TF( it_Src ) ) it_Src = 1 ! Case of T reset to origin for new march

       !!! It is possible that the following accesses TF( Nt + 1 )
       DO WHILE ( T( itout ) > TF( it_Src + 1 ) .AND. it_Src < Nt - 1 )
          it_Src = it_Src + 1
       END DO

       ! Linear interpolation in time

       S( :, itout ) = 0.0   ! in case T outside time window

       IF ( T( itout ) >= TF( 1  ) .AND. T( itout ) <= TF( Nt ) ) THEN
          W = ( T( itout ) - TF( it_Src ) ) / ( TF( it_Src + 1 ) - TF( it_Src ) )
          S( :, itout ) = SF( :, it_Src ) + W * ( SF( :, it_Src + 1 ) - SF( :, it_Src ) )

          IF ( Pulse( 3 : 3 ) == '-' ) S( :, itout ) = -S( :, itout )
       END IF

    END DO   ! next itout

  END SUBROUTINE EvaluateSTS

END MODULE SourceMod
