PROGRAM ISO

  ! Generates the time series for an isovelocity problem

  USE sourceMod   ! explicit interface for SOURCE, so its arguments are checked
  IMPLICIT NONE
  LOGICAL :: IniFlag = .TRUE.
  INTEGER STKFIL, NRD
  REAL PI
  PARAMETER ( STKFIL = 6, PI = 3.14159265, NRD = 11 )

  INTEGER IRD, IR, IT, NT, NSD
  REAL      RD( NRD ), STACK( NRD, 1001 ), SD( 1 ), TIME, T, TMin, TMax, DELT, SLANTR, C0, FREQ, fmin, fmax, omega, R
  COMPLEX   ST, ST1( 1, 1 )
  CHARACTER Pulse*4, PulseTitle*80

  C0    = 1500.0   ! Reference soundspeed
  Pulse = 'P   '   ! Pulse type
  FREQ  = 50.0
  fmin  =   0.0
  fmax  =  10.0 * FREQ
  omega =   2.0 * PI * FREQ
  R     =  200.0   ! Range in meters

  TMin = 0.0
  TMax = 1.0
  NT   = 512
  DELT = TMax / ( NT - 1 )

  ! Generate the vector of source/receiver depths

  NSD = 1
  SD( 1 ) = 0

  RD = [ ( IRD, IRD = 1, NRD ) ] * 10.0

  ! Construct the time series

  DO IR = 1, NRD
     SLANTR = SQRT( RD( IR ) ** 2 + R ** 2 )
     DO IT = 1, NT
        TIME = TMin + ( IT - 1 ) * DELT
        T = TIME - SLANTR / C0    ! Reduced time

        !  calculate the source time series

        CALL SOURCE( [ T ], ST1, SD, Nsd, 1, omega, fmin, fmax, Pulse, PulseTitle, IniFlag )   ! one time point
        ST = ST1( 1, 1 )

        STACK( IR, IT ) = -ST / SLANTR
     END DO   ! Next TIME
  END DO  ! Next depth

  ! Write out the stack

  WRITE( STKFIL, * ) ''''//'Analytic- '//PulseTitle(1:69)//''''
  WRITE( STKFIL, * ) NRD, ( RD( IR ), IR = 1, NRD )

  DO IT = 1, NT
     TIME = TMin + ( IT - 1 ) * DELT
     WRITE( STKFIL, * ) TIME, ( STACK( IR, IT ), IR = 1, NRD )
  END DO

  STOP
END PROGRAM ISO
