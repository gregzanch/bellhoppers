PROGRAM SPARC

  ! Finite-element, time-domain, wavenumber-integration program

  ! Copyright (C) 2009 Michael B. Porter

  ! This program is free software: you can redistribute it and/or modify
  ! it under the terms of the GNU General Public License as published by
  ! the Free Software Foundation, either version 3 of the License, or
  ! (at your option) any later version.

  ! This program is distributed in the hope that it will be useful,
  ! but WITHOUT ANY WARRANTY; without even the implied warranty of
  ! MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
  ! GNU General Public License for more details.

  ! You should have received a copy of the GNU General Public License
  ! along with this program.  If not, see <http://www.gnu.org/licenses/>.

  ! Initial version developed at the SACLANT Undersea Research Center in 1987.

  USE MathConstants
  USE SourceReceiverPositions
  USE sspMod
  USE RWSHDFile
  USE FatalError

  IMPLICIT NONE

  INTEGER, PARAMETER :: ENVFile = 5, PRTFile = 6, GRNFile = 25, RTSFile = 35, MaxMedium = 500, MaxIt = 1000000
  INTEGER            :: Loc( MaxMedium), N( MaxMedium ), Nk, NTot1, NTout, IAllocStat, NPoints
  REAL               :: CPU_TStart, CPU_TEnd
  REAL               :: h( MaxMedium ), cMin, cLow, cHigh, omega2, deltak, &
                        Deltat, CrossT, cMax, TStart, V, TMult, alpha, beta, FMin, FMax
  REAL      (KIND=8) :: freq
  CHARACTER (LEN=8 ) :: TopOpt, BotOpt
  CHARACTER (LEN=4 ) :: Pulse
  CHARACTER (LEN=80) :: Title, FileRoot
  REAL,          ALLOCATABLE :: c2R( : ), c2I( : ), z( : )
  REAL,          ALLOCATABLE :: Tout( : ), RTSrz( :, : ), RTSrr( :, : )
  REAL (KIND=8), ALLOCATABLE :: k( : ), rho( : )
  COMPLEX,       ALLOCATABLE :: Green( :, :, : )

  CALL CPU_TIME( CPU_TStart )

  ! get the file root for naming all input and output files
  ! should add some checks here ...

  CALL GET_COMMAND_ARGUMENT( 1, FileRoot )

  CALL GetPar

  h( 1 : SSP%NMedia ) = REAL( SSP%Depth( 2 : SSP%NMedia + 1 ) - SSP%Depth( 1 : SSP%NMedia ) ) / REAL( N( 1 : SSP%NMedia ) )
  NPoints             = SUM( N( 1 : SSP%NMedia ) ) + SSP%NMedia                                  ! number of solution points

  IF ( ALLOCATED( c2R ) ) DEALLOCATE( c2R, c2I, rho, z )
  ALLOCATE ( c2R( NPoints ), c2I( NPoints ), rho( NPoints ), z( NPoints ), Stat = IAllocStat )
  IF ( IAllocStat /= 0 ) CALL ERROUT( 'SPARC', 'Insufficient memory to allocate c2R, c2I vectors' )

  CALL Initialize( NPoints )
  CALL WriteHeaderSparc( FileRoot )
  CALL KERNEL

  CALL CPU_TIME( CPU_TEnd )
  WRITE( PRTFile, "( ' CPU TIME: ', G15.5, 's' )" ) CPU_TEnd - CPU_TStart

  CLOSE( PRTFile )

CONTAINS

  !**********************************************************************

  SUBROUTINE GetPar

    ! Read in the ENVFile data

    USE ReadEnvironmentMod
    USE SubTabulate
    USE AttenMod

    INTEGER            :: ik
    REAL               :: zMin, zMax
    REAL      (KIND=8) :: kMin, kMax, RMax, cLowD, cHighD

    Title = 'SPARC-   '
    CALL ReadEnvironment( FileRoot, Title, freq, MaxMedium, TopOpt, N, BotOpt, cLowD, cHighD, RMax, ENVFile, PRTFile )

    IF ( HSBot%BC == 'F' .OR. HSTop%BC == 'F' ) &
       CALL ERROUT( 'SPARC', 'The option to read a file for the reflection loss is not implemented in SPARC' )

    ! output option: anything else would march every wavenumber to MaxIt steps and write nothing
    IF ( INDEX( 'SDR', TopOpt( 5 : 5 ) ) == 0 ) &
       CALL ERROUT( 'SPARC', 'TopOpt( 5 : 5 ) must be S (snapshot), D (vertical array) or R (horizontal array)' )

    cLow  = REAL( cLowD  )   ! converting double to single precision
    cHigh = REAL( cHighD )

    zMin = REAL( SSP%Depth( 1              ) )
    zMax = REAL( SSP%Depth( SSP%NMedia + 1 ) )

    CALL ReadSzRz( zMin, zMax )   ! Read source/receiver depths, Sz, Rz

    omega2 = REAL( ( 2.0 * pi * freq ) ** 2, KIND = 4 )
    CALL UpdateSSPLoss( freq, freq )
    ! update loss in the halfspaces based on the frequency
    ! depth of 1e20 is a large number to ensure bio loss is not included

    IF ( ( HSTop%BC /= 'V' .AND. HSTop%BC /= 'R' ) .OR. &
         ( HSBot%BC /= 'V' .AND. HSBot%BC /= 'R' ) ) THEN
           CALL ERROUT( 'GetPar', 'SPARC only allows Vacuum or Rigid boundary conditions'  )
    END IF

    READ(  ENVFile, * ) Pulse
    READ(  ENVFile, * ) fMin, fMax   ! Upper and lower frequency limits
    WRITE( PRTFile, * ) 'fMin, fMax = ', fMin, fMax

    ! integration parameters
    kMin = 2.0 * pi * fMin / cHigh
    kMax = 2.0 * pi * fMax / cLow

    kMin = MAX( 1D-8, kMin )   ! avoid a zero that would produce a divide check when the phase speed is written

    Nk = INT( 1000.0 * RMax * ( kMax - kMin ) / ( 2.0 * pi ) )

    ! A narrow band, low frequency or short range can give Nk < 2, and deltak = ( kMax - kMin ) / ( Nk - 1 )
    ! below would then divide by zero. The formula above sets the coarsest allowable sampling, so more points are safe.
    IF ( Nk < 2 ) THEN
       WRITE( PRTFile, * ) 'Nk from the sampling criterion = ', Nk, '; increased to 2'
       Nk = 2
    END IF

    WRITE( PRTFile, * ) 'Nk = ', Nk

    ALLOCATE( k( Nk ), Stat = IAllocStat )
    IF ( IAllocStat /= 0 ) CALL ERROUT( 'GetPar', 'Too many points in k-space'  )

    deltak      = REAL( ( kMax - kMin ) / ( Nk - 1 ), KIND = 4 )
    k( 1 : Nk ) = REAL( kMin ) + [ ( ik, ik = 0, Nk - 1 ) ] * deltak

    SELECT CASE ( Pulse( 1 : 1 ) )
    CASE ( 'P' )
       WRITE( PRTFile, * ) 'Pseudo-gaussian pulse'
    CASE ( 'R' )
       WRITE( PRTFile, * ) 'Ricker wavelet'
    CASE ( 'A' )
       WRITE( PRTFile, * ) 'Approximate Ricker wavelet'
    CASE ( 'S' )
       WRITE( PRTFile, * ) 'Single sine source'
    CASE ( 'H' )
       WRITE( PRTFile, * ) 'Hanning weighted four sine pulse'
    CASE ( 'N' )
       WRITE( PRTFile, * ) 'N-wave pulse'
    CASE ( 'M' )
       WRITE( PRTFile, * ) 'Miracle-wave pulse'
    CASE ( 'G' )
       WRITE( PRTFile, * ) 'Gaussian pulse'
    CASE ( 'F' )
       WRITE( PRTFile, * ) 'Source time series from File'
    CASE ( 'B' )
       WRITE( PRTFile, * ) 'Source time series reversed from file'
    CASE DEFAULT
       CALL ERROUT( 'GetPar', 'Unknown source type'  )
    END SELECT

    CALL ReadRcvrRanges ! Read receiver ranges, Rr

    IF ( Pos%Rr( Pos%NRr ) > 1000.0 * Rmax ) THEN
       WRITE( PRTFile, * ) ' Pos%Rr( Pos%NRr ) = ', Pos%Rr( Pos%NRr ) / 1000.0, '   RMax = ', RMax
       CALL ERROUT( 'GetPar', 'Largest receiver range exceeds RMax'  )
    END IF

    ! Read in the output times
    CALL ReadVector( Ntout, tout, 'Output times', 's' )

    ! Integration parameters
    ! alpha = 0.0  lumped     mass matrix,
    !         1.0  consistent mass matrix
    ! beta  = 0.0  standard explicit,
    !         0.25 standard implicit

    WRITE( PRTFile, * )
    READ(  ENVFile, * ) TStart, tMult, alpha, beta, V
    WRITE( PRTFile, * ) 'TStart = ', TStart
    WRITE( PRTFile, * ) 'tMult  = ', tMult
    WRITE( PRTFile, * ) 'alpha  = ', alpha
    WRITE( PRTFile, * ) 'beta   = ', beta
    WRITE( PRTFile, * ) 'V      = ', V

    CLOSE ( ENVFile )

    IF ( ANY( SSP%sigma( 1 : SSP%NMedia + 1 ) /= 0.0 ) ) CALL ERROUT( 'GetPar', 'Rough interfaces not allowed'  )

  END SUBROUTINE GetPar

  !**********************************************************************

  SUBROUTINE Initialize( NPoints )

    ! Initializes arrays defining difference equations

    USE calculateweights
    INTEGER :: ii   ! local loop index

    INTEGER, INTENT( IN ) :: NPoints
    INTEGER               :: J, Medium, N1
    REAL                  :: cpR, crosst1
    COMPLEX               :: cpT
    COMPLEX      (KIND=8) :: cp( NPoints ), cs( NPoints )
    CHARACTER    (LEN=8 ) :: Task

    cMin     =  1.0E6
    cMax     = -1.0E6
    crosst   =  1.0E6
    Loc( 1 ) = 0
    J        = 0

    MediumLoop: DO Medium = 1, SSP%NMedia
       IF ( Medium /= 1 ) Loc( Medium ) = Loc( Medium - 1 ) + N( Medium - 1 ) + 1
       N1 = N( Medium ) + 1

       Task = 'TAB'
       CALL EvaluateSSP( cp, cs, rho( Loc( Medium ) + 1 ), Medium, N1, freq, Task )

       ! the finite-element equations (CONTRIB) are acoustic only
       IF ( ANY( cs( 1 : N1 ) /= ( 0.0D0, 0.0D0 ) ) ) &
          CALL ERROUT( 'SPARC - Initialize', 'Elastic media (shear speed > 0) are not allowed in SPARC' )

       DO ii = 1, N1
          cpR     = REAL( cp( ii ), 4 )
          cMin    = MIN( cpR, cMin )
          cMax    = MAX( cpR, cMax )
          crosst1 = REAL( h( Medium ) / cp( ii ), 4 )
          crosst  = MIN( crosst1, crosst )

          J        = J + 1
          cpT      = REAL(  cp( ii ), 4 ) ! convert to single precision
          c2R( J ) = REAL(  cpT**2 )  ! CHECK THIS
          c2I( J ) = AIMAG( cpT**2 ) / SQRT( omega2 ) / c2R( J )
       END DO

    END DO MediumLoop

    ! Tabulate z-coordinates
    z( 1 ) = REAL( SSP%Depth( 1 ), KIND = 4 )
    J      = 2
    NTot1  = SUM( N( 1:SSP%NMedia ) ) + 1

    DO Medium = 1, SSP%NMedia
       z( J : J + N( Medium ) - 1 ) = REAL( SSP%Depth( Medium ), KIND = 4 ) + [ ( ii * h( Medium ), ii = 1, N( Medium ) ) ]
       J = J + N( Medium )
    END DO

    CALL WEIGHT( z, NTot1, Pos%sz, Pos%NSz, Pos%ws, Pos%isz ) ! Compute weights for source depth interpolation
    CALL WEIGHT( z, NTot1, Pos%rz, Pos%NRz, Pos%wr, Pos%irz ) ! Compute weights for rcvr   depth interpolation

  END SUBROUTINE Initialize

  !**********************************************************************

  SUBROUTINE KERNEL

    ! Solve system for a sequence of k-values

    INTEGER :: ir   ! local loop index
    INTEGER       :: ik, Itout, iG
    REAL          :: x, deltat_k   ! private to each thread in the loop below
    REAL (KIND=8) :: Scale
    ! Allocate and clear matrices for storing time-series
    SELECT CASE ( TopOpt( 5 : 5 ) )
    CASE ( 'D')
       ALLOCATE( RTSrz( Pos%NRz, Ntout ) )
       RTSrz = 0.0
    CASE ( 'R')
       ALLOCATE( RTSrr( Pos%NRr, Ntout ) )
       RTSRR = 0.0
    CASE DEFAULT
       ALLOCATE( Green( Ntout, Pos%NRz, Nk ) )
       Green = 0.0
    END SELECT

    deltat = REAL( tMult / SQRT( 1.0 / crosst**2 + ( 0.5 * cMax * k( Nk ) ) **2 ) ) ! Courant condition to set time step
    WRITE( PRTFile, * ) 'Time step = ', deltat
    WRITE( PRTFile, * ) 'Estimated fl. pt. ops (billions) = ', ( tout( Ntout ) / deltat ) * Nk * NTot1 / 25000000

    ! Wavenumbers are independent, so the loop is parallel. The cost per k grows with k (smaller time step),
    ! hence DYNAMIC scheduling.
    !$OMP PARALLEL DEFAULT( SHARED ) PRIVATE( x, deltat_k )

    !$OMP DO SCHEDULE( DYNAMIC, 1 )
    Wavenumber: DO ik = 1, Nk
       x        = REAL( k( ik ) ** 2 )
       deltat_k = REAL( tMult / SQRT( 1.0 / crosst**2 + ( 0.5 * cMax * k( ik ) ) **2 ) )

       ! IF ( 10*(ik/10) == ik ) WRITE( 6, * ) 'ik, Nk', ik, Nk
       IF ( MOD( ik - 1, max( Nk / 50, 1 ) ) == 0 ) THEN
          !$OMP CRITICAL( PRTOUT )
          WRITE( PRTFile, FMT = "( 'Wavenumber ', I7, ' of ', I7 )" ) ik, Nk
          FLUSH( PRTFile )
          !$OMP END CRITICAL( PRTOUT )
       END IF

       CALL MARCH( x, ik, deltat_k )  ! March that component for all time

    END DO Wavenumber
    !$OMP END DO

    !$OMP END PARALLEL

    ! write out the field
    SELECT CASE ( TopOpt( 5 : 5 ) )
    CASE ( 'S' )   ! snapshot
       ! time is treated like a source depth in terms of the file format
       DO Itout = 1, Ntout
          RcvrDepth: DO ir = 1, Pos%NRz
             iG = ( Itout - 1 ) * Pos%NRz + ir   ! Index of source/rcvr combo
             WRITE( GRNFile, REC = 10 + iG ) Green( Itout, ir, 1 : Nk )
          END DO RcvrDepth
       END DO
       CLOSE( GRNFile )
    CASE ( 'D' )   ! RTS (vertical array)
       Scale = 1.0 / SQRT( pi * Pos%Rr( 1 ) )
       DO Itout = 1, Ntout
          WRITE( RTSFile, '( 12G15.6 )' ) tout( Itout ), Scale * RTSrz( 1 : Pos%NRz, Itout )
       END DO
       CLOSE( RTSFile )
    CASE ( 'R' )   ! RTS (horizontal array)
       DO Itout = 1, Ntout
          WRITE( RTSFile, '( 12G15.6 )' ) tout( Itout ), RTSrr( 1 : Pos%NRr, Itout )
       END DO
       CLOSE( RTSFile )
    END SELECT

  END SUBROUTINE KERNEL

  !**********************************************************************

  SUBROUTINE WriteHeaderSparc( FileRoot )

    ! Writes headers for disk files

    CHARACTER (LEN=80), INTENT( IN ) :: FileRoot
    REAL      (KIND=8), PARAMETER    :: Atten = 0   ! no stabilizing attenuation in a Sparc run
    CHARACTER (LEN=10)               :: PlotType = 'Green'

    SELECT CASE ( TopOpt( 5 : 5 ) )
    CASE ( 'S' )          ! snapshot
       Nfreq   = Ntout
       ALLOCATE( FreqVec( Nfreq ) )
       freqVec = tout     ! time vector goes in place of frequency vector

       DEALLOCATE( Pos%Rr )   ! This vector is not used in a snapshot run
       ALLOCATE( Pos%Rr( Nk ) )
       Pos%Rr  = SQRT( omega2 ) / k   ! phase speed vector goes where r (its conjugate variable) is normally stored in the file
       ! IF ( k( 1 ) == 0.0 ) Pos%Rr( 1 ) = 1e20   ! give infinite phase speed where wavenumber vanishes
       Pos%NRr = Nk

       CALL WriteHeader( TRIM( FileRoot ) // '.grn', Title, freq, Atten, PlotType )
    CASE ( 'R' )          ! Horizontal array
       OPEN ( FILE = TRIM( FileRoot ) // '.rts', UNIT = RTSFile, STATUS = 'UNKNOWN', FORM = 'FORMATTED' )
       WRITE( RTSFile, * ) '''' // Title( 1 : 75 ) // ''''
       WRITE( RTSFile, * ) Pos%NRr, Pos%Rr( 1 : Pos%NRr )
    CASE ( 'D' )          ! Vertical array
       OPEN ( FILE = TRIM( FileRoot ) // '.rts', UNIT = RTSFile, STATUS = 'UNKNOWN', FORM = 'FORMATTED' )
       WRITE( RTSFile, * ) '''' // Title( 1 : 75 ) // ''''
       WRITE( RTSFile, * ) Pos%NRz, Pos%Rz( 1 : Pos%NRz )
    END SELECT

  END SUBROUTINE WriteHeaderSparc

  !**********************************************************************

  SUBROUTINE MARCH( x, ik, deltat )

    ! March a single spectral component forward in time

    USE factor_Mod

    INTEGER, INTENT( IN ) :: ik         ! index of wavenumber
    REAL,    INTENT( IN ) :: x, deltat  ! wavenumber squared
    LOGICAL :: IniFlag
    INTEGER :: Itime, Medium, Node, Itout, L, ii, IAllocStatM
    REAL    :: c2RElt, c2IElt, fLoCut, fHiCut, hElt, rhoElt, rkT, time
    ! Work arrays are local to this call, so each thread has its own copies (heap allocated, freed on return)
    COMPLEX, ALLOCATABLE :: AD2( : ), AE2( : ), AD1( : ), AE1( : ), AD0( : ), AE0( : ), &
                            RV1( : ), RV2( : ), RV4( : ), U0(  : ), U1(  : ), U2(  : )

    ALLOCATE( AD2( NTot1 ), AE2( NTot1 ), AD1( NTot1 ), AE1( NTot1 ), AD0( NTot1 ), AE0( NTot1 ), &
              RV1( NTot1 ), RV2( NTot1 ), RV4( NTot1 ), U0(  NTot1 ), U1(  NTot1 ), U2(  NTot1 ), Stat = IAllocStatM )
    IF ( IAllocStatM /= 0 ) CALL ERROUT( 'SPARC', 'Insufficient memory to allocate AD, AE, RV, U vectors' )

    ! Assemble mass and stiffness matrices
    rkT  = SQRT( x )
    Node = 1
    L    = 1

    AD2( 1 ) = 0.0
    AD1( 1 ) = 0.0
    AD0( 1 ) = 0.0

    ! Medium = 1, ii = 2 generates IEEE underflow
    MediumLoop: DO Medium = 1, SSP%NMedia
       hElt = h( Medium )

       DO ii = 1, N( Medium )
          rhoElt = REAL( ( rho( L ) + rho( L + 1 ) ) / 2.0, KIND = 4 )
          c2RElt =       ( c2R( L ) + c2R( L + 1 ) ) / 2.0
          c2IElt =       ( c2I( L ) + c2I( L + 1 ) ) / 2.0

          CALL CONTRIB( Node, x, rkT, V, rhoElt, c2RElt, c2IElt, hElt, deltat, AD2, AE2, AD1, AE1, AD0, AE0, alpha, beta )

          Node = Node + 1
          L    = L    + 1
       END DO

       L = L + 1
    END DO MediumLoop

    IF ( alpha /= 0.0 .OR. beta /= 0.0 ) THEN
      CALL Factor( NTot1, AD2, AE2, RV1, RV2, RV4 )  ! * Factor A2 *
    END IF

    ! Initialize pressure vectors
    U0 = 0.0
    U1 = 0.0
    U2 = 0.0

    ! Initializate parameters for bandpass filtering of the source time series
    IF ( Pulse( 4 : 4 ) == 'L' .OR. Pulse( 4 : 4 ) == 'B' ) THEN
       fLoCut = rkT * cLow / ( 2.0 * REAL( pi ) )
    ELSE
       fLoCut = 0.0
    END IF

    IF ( Pulse( 4 : 4 ) == 'H' .OR. Pulse( 4 : 4 ) == 'B' ) THEN
       fHiCut = rkT * cHigh / ( 2.0 * REAL( pi ) )
    ELSE
       fHiCut = 10.0 * fMax
    END IF

    time   = 0.0
    IniFlag = .TRUE.   ! need to tell source routine to refilter for each new value of k

    ! Begin forward march
    Itout = 1
    DO Itime = 1, MaxIt
       time = TStart + ( Itime - 1 ) * deltat
       ! Take a step forward in time
       ! AE2 does not need to be passed: if AE2 exists, then STEP uses an implicit solver using RV1, 2, 4
       CALL STEP( AD0, AE0, AD1, AE1, AD2, RV1, RV2, RV4, U0, U1, U2, time, deltat, rkT, fLoCut, fHiCut, IniFlag )
       CALL EXTRACT( U0, U1, ik, time, deltat, Itout, rkT ) ! Extract soln for desired receivers
       IF ( Itout > Ntout ) RETURN
    END DO

    ! reaching here means MaxIt steps did not reach the last output time; the remaining outputs stay zero
    !$OMP CRITICAL( PRTOUT )
    WRITE( PRTFile, * ) 'Warning in SPARC - MARCH : MaxIt time steps reached before the last output time'
    WRITE( PRTFile, * ) '   wavenumber index = ', ik, '   time reached = ', time, '   outputs missing from time = ', tout( Itout )
    !$OMP END CRITICAL( PRTOUT )

  END SUBROUTINE MARCH

  !**********************************************************************

  SUBROUTINE CONTRIB( Node, x, rkT, V, rhoElt, c2RElt, c2IElt, hElt, deltat, AD2, AE2, AD1, AE1, AD0, AE0, alpha, beta )

    ! Computes the contribution for the given element

    COMPLEX, PARAMETER       :: i = ( 0.0, 1.0 )
    INTEGER, INTENT( IN  )   :: Node
    REAL,    INTENT( IN  )   :: x, rkT, V, rhoElt, c2Relt, c2IElt, hElt, deltat, alpha, beta
    COMPLEX, INTENT( INOUT ) :: AD2( NTot1 ), AE2( NTot1 ), AD1( NTot1 ), AE1( NTot1 ), AD0( NTot1 ), AE0( NTot1 )
    REAL                     :: deltat2, rhoh
    COMPLEX                  :: Ke( 2, 2 ), Ce( 2, 2 ), Me( 2, 2 ), y, z

    ! alpha controls lumping and beta controls implicitness

    deltat2 = deltat ** 2
    rhoh    = rhoElt * hElt

    ! * Elemental stiffness matrix ( +k2 term ) *
    y = 1.0 + i * rkT * V * c2IElt
    z = x * ( y - V * V / c2RElt )

    ! Lines above this generate an IEEE underflow
    !write( *, * ) x, y, z
    !stop

    Ke( 1, 1 ) =  y / rhoh + ( 3.0 - alpha ) * hElt * z / rhoElt / 6.0
    Ke( 1, 2 ) = -y / rhoh +         alpha   * hElt * z / rhoElt / 6.0
    Ke( 2, 2 ) =  y / rhoh + ( 3.0 - alpha ) * hElt * z / rhoElt / 6.0

    ! * Elemental damping matrix *
    z = 2.0 * i * rkT * V / c2RElt

    Ce( 1, 1 ) = c2IElt * ( 1.0 / rhoh + ( 3.0 - alpha ) * hElt * x / rhoElt / 6.0) &
         &                             + ( 3.0 - alpha ) * hElt * z / rhoElt / 6.0
    Ce( 1, 2 ) = c2IElt * (-1.0 / rhoh +         alpha   * hElt * x / rhoElt / 6.0) &
         &                             +         alpha   * hElt * z / rhoElt / 6.0
    Ce( 2, 2 ) = c2IElt * ( 1.0 / rhoh + ( 3.0 - alpha ) * hElt * x / rhoElt / 6.0) &
         &                             + ( 3.0 - alpha ) * hElt * z / rhoElt / 6.0

    ! * Elemental mass matrix *
    Me( 1, 1 ) = ( 3.0 - alpha ) * hElt / ( rhoElt * c2RElt ) / 6.0
    Me( 1, 2 ) =         alpha   * hElt / ( rhoElt * c2RElt ) / 6.0
    Me( 2, 2 ) = ( 3.0 - alpha ) * hElt / ( rhoElt * c2RElt ) / 6.0

    ! * A2 matrix *
    AD2( Node   ) = AD2( Node ) + &
         &          Me( 1, 1 ) + 0.5 * deltat * Ce( 1, 1 ) + beta * deltat2 * Ke( 1, 1 )
    AE2( Node+1 ) = Me( 1, 2 ) + 0.5 * deltat * Ce( 1, 2 ) + beta * deltat2 * Ke( 1, 2 )
    AD2( Node+1 ) = Me( 2, 2 ) + 0.5 * deltat * Ce( 2, 2 ) + beta * deltat2 * Ke( 2, 2 )

    ! * A1 matrix *
    AD1( Node   ) = AD1( Node ) + &
         &          2.0 * Me( 1, 1 ) - ( 1.0 - 2.0 * beta ) * deltat2 * Ke( 1, 1 )
    AE1( Node+1 ) = 2.0 * Me( 1, 2 ) - ( 1.0 - 2.0 * beta ) * deltat2 * Ke( 1, 2 )
    AD1( Node+1 ) = 2.0 * Me( 2, 2 ) - ( 1.0 - 2.0 * beta ) * deltat2 * Ke( 2, 2 )

    ! * A0 matrix *
    AD0( Node   ) = AD0( Node ) &
         &          -Me( 1, 1 ) + 0.5 * deltat * Ce( 1, 1 ) - beta * deltat2 * Ke( 1, 1 )
    AE0( Node+1 ) = -Me( 1, 2 ) + 0.5 * deltat * Ce( 1, 2 ) - beta * deltat2 * Ke( 1, 2 )
    AD0( Node+1 ) = -Me( 2, 2 ) + 0.5 * deltat * Ce( 2, 2 ) - beta * deltat2 * Ke( 2, 2 )

  END SUBROUTINE CONTRIB

  !**********************************************************************

  SUBROUTINE STEP( AD0, AE0, AD1, AE1, AD2, RV1, RV2, RV4, U0, U1, U2, time, deltat, rkT, fLoCut, fHiCut, IniFlag )

    !     Take a time step

    !     This is the inner loop.
    !     A significant speed-up can be obtained by using real arithmetic and eliminating the
    !     tridiagonal solver if the Hilbert transform is bypassed and the
    !     explicit solver is used.

    USE factor_Mod
    USE backsub_Mod
    USE sourceMod

    LOGICAL :: IniFlag
    REAL,    INTENT( IN   ) :: time, deltat, rkT, fLoCut, fHiCut
    COMPLEX, INTENT( IN   ) :: AD2( NTot1 ), AD1( NTot1 ), AE1( NTot1 ), AD0( NTot1 ), &
                               AE0( NTot1 ), RV1( NTot1 ), RV2( NTot1 ), RV4( NTot1 )
    COMPLEX, INTENT( INOUT) :: U0( NTot1 ), U1( NTot1 ), U2( NTot1 )
    INTEGER                 :: is, J, js, L, Ntpts
    REAL                    :: timeV( 1 ), deltat2, omega
    COMPLEX                 :: ST( Pos%NSz )
    CHARACTER (LEN=60)      :: PulseTitle

    omega   = SQRT( omega2 )
    deltat2 = deltat ** 2

    ! Form U2TEMP = A1 * U1 + A0 * U0 + S

    ! Surface point
    J = 1
    U2( J ) = AD1( J ) * U1( J ) + AE1( J + 1 ) * U1( J + 1 ) + AD0( J ) * U0( J ) + AE0( J + 1 ) * U0( J + 1 )

    ! Interior points
    L = NTot1 - 1
    U2( 2 : L ) = AD1( 2 : L ) * U1( 2 : L ) + AE1( 2 : L ) * U1( 1 : L - 1 ) + AE1( 3 : L + 1 ) * U1( 3 : L + 1 ) &
                + AD0( 2 : L ) * U0( 2 : L ) + AE0( 2 : L ) * U0( 1 : L - 1 ) + AE0( 3 : L + 1 ) * U0( 3 : L + 1 )

    ! Bottom point
    J = NTot1
    U2( J ) = AD1( J ) * U1( J ) + AE1( J ) * U1( J - 1 ) + AD0( J ) * U0( J ) + AE0( J ) * U0( J - 1 )

    ! Source terms
    Ntpts      = 1
    timeV( 1 ) = time   ! source expects a vector, not a scalar
    CALL SOURCE( timeV, ST, Pos%Sz, Pos%NSz, Ntpts, omega, fLoCut, fHiCut, Pulse, PulseTitle, IniFlag )

    ST = CMPLX( deltat2 * ST * EXP( -ci * rkT * V * time ) )

    SourceDepth: DO iS = 1, Pos%NSz
       js = Pos%iSz( iS )   ! z and U share the same node numbering (one node per interface), so no medium offset

       U2( js     ) = U2( js     ) + ( 1.0 - Pos%ws( iS ) ) * ST( iS )
       U2( js + 1 ) = U2( js + 1 ) +         Pos%ws( iS )   * ST( iS )
    END DO SourceDepth

    ! Solve A2 * U2 = U2Temp

    ! Implicit or explicit solver?
    IF ( alpha == 0.0 .AND. beta == 0.0 ) THEN
       U2 = U2 / AD2
    ELSE
       CALL BackSub( NTot1, RV1, RV2, RV4, U2 )
    END IF

    ! Do a roll
    U0 = U1
    U1 = U2

    ! * Boundary conditions (natural is natural) *
    IF ( TopOpt( 2 : 2 ) == 'V' ) U1( 1 )     = 0.0
    IF ( BotOpt( 1 : 1 ) == 'V' ) U1( NTot1 ) = 0.0

  END SUBROUTINE STEP

  !**********************************************************************

  SUBROUTINE EXTRACT( U0, U1, ik, time, deltat, Itout, rkT )

    ! Extract solution (snapshot, vertical or horizontal array)

    INTEGER, INTENT( IN    ) :: ik                 ! index of wavenumber
    REAL,    INTENT( IN    ) :: time, deltat, rkT          ! Extract solution a time, wavenumber
    COMPLEX, INTENT( IN    ) :: U0( NTot1 ), U1( NTot1 )   ! Solution at two successive time steps
    INTEGER, INTENT( INOUT ) :: Itout
    INTEGER :: ii, ir
    REAL    :: T, wt
    COMPLEX :: UT1, UT2, U, const

    ! Three cases: snapshot, vertical time series, horizontal time series

    DO WHILE ( Itout <= Ntout .AND. time + deltat >= tout( Itout ) )
       ! note above could access tout( ntout + 1 ) which is outside array dimension
       ! but result is irrelevant
       ! exit statement below added to prevent that

       wt = ( tout( Itout ) - time ) / deltat  ! Weight for temporal interpolation:

       SELECT CASE ( TopOpt( 5 : 5 ) )
       CASE ( 'S' ) ! Case of a snapshot
          const = CMPLX( EXP( ci * rkT * V * tout( Itout ) ) )

          DO ir = 1, Pos%NRz
             ! Linear interpolation in depth
             ii  = Pos%irz( ir )
             UT1 = U0( ii ) + Pos%wr( ir ) * ( U0( ii + 1 ) - U0( ii ) )
             UT2 = U1( ii ) + Pos%wr( ir ) * ( U1( ii + 1 ) - U1( ii ) )

             ! Linear interpolation in time
             Green( Itout, ir, ik ) = const * ( UT1 + wt * ( UT2 - UT1 ) )
          END DO

       CASE ( 'D' ) ! Case of an RTS (vertical array)
          ! const = -SQRT( 2.0 ) * deltak * SQRT( rkT ) *  COS(      rkT * r( 1 ) - pi / 4.0 )
          const = CMPLX( SQRT( 2.0 ) * deltak * SQRT( rkT ) * &
                  EXP( ci * ( rkT * ( V * tout( Itout ) - Pos%Rr( 1 ) ) + REAL( pi, KIND = 4 ) / 4.0 ) ) )

          !$OMP CRITICAL( ACCUM )   ! RTSrz is summed over all wavenumbers
          DO ir = 1, Pos%NRz
             ! Linear interpolation in depth
             ii  = Pos%irz( ir )
             UT1 = U0( ii ) + Pos%wr( ir ) * ( U0( ii + 1 ) - U0( ii ) )
             UT2 = U1( ii ) + Pos%wr( ir ) * ( U1( ii + 1 ) - U1( ii ) )

             ! Linear interpolation in time
             U = UT1 + wt * ( UT2 - UT1 )
             RTSrz( ir, Itout ) = RTSrz( ir, Itout ) + REAL( const * U )
          END DO
          !$OMP END CRITICAL( ACCUM )

       CASE ( 'R' ) ! Case of an RTS (horizontal array)
          ! skip only output times before the current step (wt < 0 would extrapolate);
          ! testing time >= tout( 1 ) instead dropped the first output time
          IF ( tout( Itout ) >= time ) THEN
             ! Linear interpolation in depth
             ii  = Pos%irz( 1 )
             T   = ( Pos%rz( 1 ) - z( ii ) ) / ( z( ii + 1 ) - z( ii ) )

             UT1 = U0( ii ) + T * ( U0( ii + 1 ) - U0( ii ) )
             UT2 = U1( ii ) + T * ( U1( ii + 1 ) - U1( ii ) )

             ! Linear interpolation in time
             U = UT1 + wt * ( UT2 - UT1 )
             const = CMPLX( SQRT( 2.0 ) * EXP( ci * rkT * V * tout( Itout ) ) )   ! at the output time, as for 'S' and 'D'

             !$OMP CRITICAL( ACCUM )   ! RTSrr is summed over all wavenumbers
             RTSrr( 1 : Pos%NRr, Itout ) = REAL( RTSrr( 1 : Pos%NRr, Itout ) + REAL( deltak * U *  &
                  const * EXP( ci * ( -rkT * Pos%Rr( 1 : Pos%NRr ) + REAL( pi, KIND = 4 ) / 4.0 ) ) ) &
                  * SQRT( rkT / Pos%Rr( 1 : Pos%NRr ) ), KIND = 4 )
             !$OMP END CRITICAL( ACCUM )

          END IF
       END SELECT
       Itout = Itout + 1
       IF ( Itout == Ntout + 1 ) EXIT   ! did last time point, so exit the do loop
    END DO

  END SUBROUTINE EXTRACT

END PROGRAM SPARC
