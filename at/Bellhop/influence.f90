MODULE Influence

  ! Compute the beam influence, i.e. the contribution of a single beam to the complex pressure
  ! mbp 12/2018, based on much older subroutines

  USE bellhopMod
  USE SourceReceiverPositions
  USE ArrMod
  USE sspModBell   ! used to construct image beams in the paraxial (Cerveny style) beam routines
  USE WriteRay

  IMPLICIT NONE
  REAL    (KIND=8), PRIVATE :: Ratio1 = 1.0D0   ! scale factor for a line source
  REAL    (KIND=8), PRIVATE :: W, s, n, Amp, phase, const, phaseInt, q0, q, qold, RcvrDeclAngle, rA, rB
  COMPLEX (KIND=8), PRIVATE :: delay

CONTAINS
  SUBROUTINE InfluenceCervenyRayCen( U, eps, alpha, iBeamWindow2, RadiusMax )

    ! Paraxial (Cerveny-style) beams in ray-centered coordinates

    INTEGER :: iz, ir, is   ! local loop indexes
    INTEGER,          INTENT( IN    ) :: IBeamWindow2
    REAL    (KIND=8), INTENT( IN    ) :: alpha, RadiusMax             ! take-off angle
    COMPLEX,          INTENT( INOUT ) :: U( NRz_per_range, Pos%NRr )  ! complex pressure field
    COMPLEX (KIND=8), INTENT( IN    ) :: eps
    ! INTEGER          :: ir1, ir2, KMAHV( MaxN ), KMAH, image
    INTEGER          :: ir1, ir2, KMAHV( Beam%Nsteps ), KMAH, image
    REAL    (KIND=8) :: nA, nB, nSq, c, zr, rnT
    REAL    (KIND=8) :: znV( Beam%Nsteps ), rnV( Beam%Nsteps )   ! ray normal
    ! COMPLEX (KIND=8) :: pVB( MaxN ), qVB( MaxN ), q, epsV( MaxN ), contri, gammaV( MaxN ), gamma, P_n, P_s
    COMPLEX (KIND=8) :: pVB( Beam%Nsteps ), qVB( Beam%Nsteps ), p, q, epsV( Beam%Nsteps ), contri, gammaV( Beam%Nsteps )
    COMPLEX (KIND=8) :: gamma, P_n, P_s, tau

!!! need to add logic related to NRz_per_range

   IF ( Pos%Delta_r == 0.0 ) THEN
      CALL ERROUT( 'InfluenceCervenyRayCen', 'Number of ranges must be > 1' )
   END IF

    ! During reflection imag( q ) is constant and adjacent normals cannot bracket a segment of the TL
    ! line, so no special treatment is necessary

    IF ( Beam%Type( 2 : 2 ) == 'C' ) THEN
       epsV( 1 : Beam%Nsteps ) = ci * ABS( ray2D( 1 : Beam%Nsteps )%q( 1 ) / ray2D( 1 : Beam%Nsteps )%q( 2 ) )
    ELSE
       epsV( 1 : Beam%Nsteps ) = eps
    END IF

    pVB(    1 : Beam%Nsteps ) = ray2D( 1 : Beam%Nsteps )%p( 1 ) + epsV( 1 : Beam%Nsteps ) * ray2D( 1 : Beam%Nsteps )%p( 2 )
    qVB(    1 : Beam%Nsteps ) = ray2D( 1 : Beam%Nsteps )%q( 1 ) + epsV( 1 : Beam%Nsteps ) * ray2D( 1 : Beam%Nsteps )%q( 2 )
    gammaV( 1 : Beam%Nsteps ) = pVB(   1 : Beam%Nsteps ) / qVB( 1 : Beam%Nsteps )

    ! pre-calculate ray normal based on tangent with c(s) scaling
    znV = -ray2D( 1 : Beam%Nsteps )%t( 1 ) * ray2D( 1 : Beam%Nsteps )%c
    rnV =  ray2D( 1 : Beam%Nsteps )%t( 2 ) * ray2D( 1 : Beam%Nsteps )%c

    IF ( Beam%RunType( 4 : 4 ) == 'R' ) Ratio1 = SQRT( ABS( COS( alpha ) ) )  ! point source

    ! compute KMAH index
    ! Following is incorrect for 'Cerveny'-style beamwidth (narrow as possible)
    KMAHV(  1 ) = 1

    DO is = 2, Beam%Nsteps
       KMAHV(  is ) = KMAHV( is - 1 )
       CALL BranchCut( qVB( is - 1 ), qVB( is ), Beam%Type, KMAHV( is ) )
    END DO

    RcvrDepths: DO iz = 1, NRz_per_range
       zR = Pos%Rz( iz )

       Images: DO image = 1, Beam%Nimage

          !!! This logic means that the first step along the ray is skipped
          !!! which is a problem if deltas is very large, e.g. isospeed problems
          !!! I fixed this in InfluenceGeoHatRayCen
          ir1 = HUGE( ir1 )

          Stepping: DO is = 2, Beam%Nsteps

             ! Compute ray-centered coordinates, (znV, rnV)

             IF ( ABS( znV( is ) ) < EPSILON( znV( is ) ) ) CYCLE Stepping ! If normal parallel to TL-line, skip to next step on ray

             SELECT CASE ( image )     ! Images of beams
             CASE ( 1 )                ! True beam
                rnT = rnV( is )
                nB  = ( zR -                             ray2D( is )%x( 2 )   ) / znV( is )
             CASE ( 2 )                ! Surface-reflected beam
                rnT = -rnV( is )
                nB  = ( zR - ( 2.0 * Bdry%Top%HS%Depth - ray2D( is )%x( 2 ) ) ) / znV( is )
             CASE ( 3 )                ! Bottom-reflected beam
                rnT = -rnV( is )
                nB  = ( zR - ( 2.0 * Bdry%Bot%HS%Depth - ray2D( is )%x( 2 ) ) ) / znV( is )
             END SELECT
             rB  = ray2D( is )%x( 1 ) + nB * rnT

             !!! following assumes uniform space in Pos%r
             ir2 = MAX( MIN( FLOOR( ( rB - Pos%Rr( 1 ) ) / Pos%Delta_r ) + 1, Pos%NRr ), 1 ) ! index of receiver

             ! detect and skip duplicate points (happens at boundary reflection)
             IF ( ir1 >= ir2 .OR. ABS( ray2D( is )%x( 1 ) - ray2D( is - 1 )%x( 1 ) ) < 1.0D3 * SPACING( ray2D( is )%x( 1 ) ) ) THEN
                rA  = rB
                nA  = nB
                ir1 = ir2
                CYCLE Stepping
             END IF

             RcvrRanges: DO ir = ir1 + 1, ir2    ! Compute influence for each rcvr
                W     = ( Pos%Rr( ir ) - rA ) / ( rB - rA )
                p     = pVB( is - 1 ) + W * (    pVB( is ) -    pVB( is - 1 ) )
                q     = qVB( is - 1 ) + W * (    qVB( is ) -    qVB( is - 1 ) )
                gamma = p / q
                ! gamma = gammaV( is - 1 ) + W * ( gammaV( is ) - gammaV( is - 1 ) )
                n     = nA + W * ( nB - nA )
                nSq   = n * n

                IF ( AIMAG( gamma ) > 0 ) THEN
                   WRITE( PRTFile, * ) 'Unbounded beam'
                   CYCLE RcvrRanges
                END IF

                IF ( -0.5 * omega * AIMAG( gamma ) * nSq < iBeamWindow2 ) THEN   ! Within beam window?
                   c      = ray2D( is - 1 )%c
                   tau    = ray2D( is - 1 )%tau + W * ( ray2D( is )%tau - ray2D( is - 1 )%tau )
                   contri = ratio1 * ray2D( is )%Amp * SQRT( c * ABS( epsV( is ) ) / q ) * &
                        EXP( -ci * ( omega * ( tau + 0.5 * gamma * nSq ) - ray2D( is )%phase ) )

                   SELECT CASE ( Beam%Component )
                   CASE ( 'P' )   ! pressure
                   CASE ( 'V' )   ! vertical component
                      P_n    = -ci * omega * gamma * n * contri
                      P_s    = -ci * omega / c         * contri
                      contri = c * DOT_PRODUCT( [ P_n, P_s ], ray2D( is )%t )
                   CASE ( 'H' )   ! horizontal component
                      P_n    = -ci * omega * gamma * n * contri
                      P_s    = -ci * omega / c         * contri
                      contri = c * ( -P_n * ray2D( is )%t( 2 ) + P_s * ray2D( is )%t( 1 ) )
                   END SELECT

                   KMAH = KMAHV( is - 1 )
                   CALL BranchCut( qVB( is - 1 ), q, Beam%Type, KMAH ) ! Get correct branch of SQRT

                   IF ( KMAH  < 0  ) contri = -contri
                   IF ( image == 2 ) contri = -contri

                   SELECT CASE ( Beam%RunType( 1 : 1 ) )
                   CASE ( 'I', 'S' )   ! Incoherent or Semi-coherent TL
                      contri = ABS( contri ) ** 2
                   END SELECT

                   U( iz, ir ) = U( iz, ir ) + CMPLX( Hermite( n, RadiusMax, 2 * RadiusMax ) * contri )
                END IF
             END DO RcvrRanges
             rA  = rB
             nA  = nB
             ir1 = ir2
          END DO Stepping
       END DO Images
    END DO RcvrDepths

  END SUBROUTINE InfluenceCervenyRayCen

  ! **********************************************************************!

  SUBROUTINE InfluenceCervenyCart( U, eps, alpha, iBeamWindow2, RadiusMax )

    ! Paraxial (Cerveny-style) beams in Cartesian coordinates

    INTEGER :: iz, ir, is   ! local loop indexes
    INTEGER,          INTENT( IN    ) :: IBeamWindow2
    REAL    (KIND=8), INTENT( IN    ) :: alpha, RadiusMax             ! take-off angle
    COMPLEX,          INTENT( INOUT ) :: U( NRz_per_range, Pos%NRr )  ! complex pressure field
    COMPLEX (KIND=8), INTENT( IN    ) :: eps
    INTEGER          :: KMAHV( Beam%Nsteps ), KMAH, irA, irB, Image
    REAL    (KIND=8) :: x( 2 ), rayt( 2 ), rayn( 2 ), Tr, Tz, zr, Polarity = 1, &
         c, cimag, cs, cn, csq, gradc( 2 ), crr, crz, czz, rho, deltaz
    COMPLEX (KIND=8) :: pVB( Beam%Nsteps ), qVB( Beam%Nsteps ), p, q, epsV( Beam%Nsteps ), contri, gammaV( Beam%Nsteps )
    COMPLEX (KIND=8) :: gamma, const, tau

    ! need to add logic related to NRz_per_range
    IF ( Pos%Delta_r == 0.0 ) THEN
       CALL ERROUT( 'InfluenceCervenyCart', 'Number of ranges must be > 1' )
    END IF

    ! During reflection imag( q ) is constant and adjacent normals cannot bracket a segment of the TL
    ! line, so no special treatment is necessary

    IF ( Beam%Type( 2 : 2 ) == 'C' ) THEN
       epsV( 1 : Beam%Nsteps ) = ci * ABS( ray2D( 1 : Beam%Nsteps )%q( 1 ) / ray2D( 1 : Beam%Nsteps )%q( 2 ) )
    ELSE
       epsV( 1 : Beam%Nsteps ) = eps
    END IF

    pVB( 1 : Beam%Nsteps ) = ray2D( 1 : Beam%Nsteps )%p( 1 ) + epsV( 1 : Beam%Nsteps ) * ray2D( 1 : Beam%Nsteps )%p( 2 )
    qVB( 1 : Beam%Nsteps ) = ray2D( 1 : Beam%Nsteps )%q( 1 ) + epsV( 1 : Beam%Nsteps ) * ray2D( 1 : Beam%Nsteps )%q( 2 )

    IF ( Beam%RunType( 4 : 4 ) == 'R' ) Ratio1 = SQRT( ABS( COS( alpha ) ) )  ! point source

    ! Form gamma and KMAH index
    ! Treatment of KMAH index is incorrect for 'Cerveny' style beam width BeamType

    Stepping0: DO is = 1, Beam%Nsteps

       rayt = ray2D( is )%c * ray2D( is )%t   ! unit tangent
       rayn = [ rayt( 2 ), -rayt( 1 ) ]       ! unit normal

       CALL EvaluateSSP( ray2D( is )%x, c, cimag, gradc, crr, crz, czz, rho, Freq, 'TAB' )

       csq = c * c
       cS  = DOT_PRODUCT( gradc, rayt )
       cN  = DOT_PRODUCT( gradc, rayn )

       Tr  = rayt(  1 )
       Tz  = rayt(  2 )

       gammaV( is ) = 0.0
       IF ( qVB( is ) /= 0.0 ) gammaV( is ) = 0.5 * ( pVB( is ) / qVB( is ) * Tr**2 + 2.0 * cN / csq * Tz * Tr - cS / csq * Tz**2 )

       IF ( is == 1 ) THEN
          KMAHV( 1 ) = 1
       ELSE
          KMAHV( is ) = KMAHV( is - 1 )
          CALL BranchCut( qVB( is - 1 ), qVB( is ), Beam%Type, KMAHV( is ) )
       END IF
    END DO Stepping0

    Stepping: DO is = 3, Beam%Nsteps
       IF ( ray2D( is     )%x( 1 ) > Pos%Rr( Pos%NRr ) ) RETURN
       rA = ray2D( is - 1 )%x( 1 )
       rB = ray2D( is     )%x( 1 )
       IF ( ABS( rB - rA ) < 1.0D3 * SPACING( rB ) ) CYCLE Stepping   ! don't process duplicate points

       ! Compute upper index on rcvr line
       !!! Assumes r is a vector of equally spaced points
       irA = MAX( MIN( FLOOR( ( rA - Pos%Rr( 1 ) ) / Pos%Delta_r ) + 1, Pos%NRr ), 0 )
       irB = MAX( MIN( FLOOR( ( rB - Pos%Rr( 1 ) ) / Pos%Delta_r ) + 1, Pos%NRr ), 1 )

       IF ( irA >= irB ) CYCLE Stepping

       RcvrRanges: DO ir = irA + 1, irB

          W     = ( Pos%Rr( ir ) - rA ) / ( rB - rA )

          x     = ray2D(  is - 1 )%x    + W * ( ray2D(  is )%x   -  ray2D(  is - 1 )%x   )
          rayt  = ray2D(  is - 1 )%t    + W * ( ray2D(  is )%t   -  ray2D(  is - 1 )%t   )
          c     = ray2D(  is - 1 )%c    + W * ( ray2D(  is )%c   -  ray2D(  is - 1 )%c   )
        ! p     = pVB(    is - 1 )      + W * ( pVB(    is )     -  pVB(    is - 1 )     )
          q     = qVB(    is - 1 )      + W * ( qVB(    is )     -  qVB(    is - 1 )     )
          tau   = ray2D(  is - 1 )%tau  + W * ( ray2D(  is )%tau -  ray2D(  is - 1 )%tau )
          ! gamma = p / q
          gamma = gammaV( is - 1 )      + W * ( gammaV( is )     -  gammaV( is - 1 )     )   ! needed because gammaV changed in line 217

          IF ( AIMAG( gamma ) > 0 ) THEN
             WRITE( PRTFile, * ) 'Unbounded beam'
             WRITE( PRTFile, * ) gammaV( is - 1 ), gammaV( is ), gamma
             CYCLE RcvrRanges
          END IF

          const = Ratio1 * SQRT( c * ABS( epsV( is - 1 ) ) / q )

          ! Get correct branch of SQRT
          KMAH = KMAHV( is - 1 )
          CALL BranchCut( qVB( is - 1 ), q, Beam%Type, KMAH )
          IF ( KMAH < 0 ) const = -const

          RcvrDepths: DO iz = 1, NRz_per_range
             zR = Pos%Rz( iz )

             contri = 0.0
             ImageLoop: DO Image = 1, Beam%Nimage
                SELECT CASE ( Image )
                CASE ( 1 )   ! True beam
                   deltaz = zR - x( 2 )
                   Polarity = +1.0D0
                CASE ( 2 )   ! Surface reflected beam
                   deltaz = -zR + 2.0 * Bdry%Top%HS%Depth - x( 2 )
                   Polarity = -1.0D0
                CASE ( 3 )   ! Bottom  reflected beam
                   deltaz = -zR + 2.0 * Bdry%Bot%HS%Depth - x( 2 )
                   Polarity = +1.0D0   ! assumes rigid bottom
                END SELECT

                !!! this window differs by 0.5 from that used in the ray-centered version above
                ! iBeamWindow2 is important for efficiency; beam evaluation is expensive
                IF ( -omega * AIMAG( gamma ) * deltaz ** 2 < iBeamWindow2 ) &
                     contri =  contri + Polarity * ray2D( is )%Amp * Hermite( deltaz, RadiusMax, 2.0 * RadiusMax ) * &
                     EXP( -ci * ( omega * ( tau + rayt( 2 ) * deltaz + gamma * deltaz**2 ) - ray2D( is )%Phase ) )
             END DO ImageLoop

             ! contribution to field
             SELECT CASE( Beam%RunType( 1 : 1 ) )
             CASE ( 'C' )        ! coherent
                contri = const * contri
             CASE ( 'I', 'S' )   ! incoherent or semi-coherent
                contri = ABS( const * contri ) ** 2
             END SELECT
             U( iz, ir ) = U( iz, ir ) + CMPLX( contri )
          END DO RcvrDepths
       END DO RcvrRanges
    END DO Stepping

  END SUBROUTINE InfluenceCervenyCart

  ! **********************************************************************!

  SUBROUTINE InfluenceGeoHatRayCen( U, alpha, dalpha )

    ! Geometrically-spreading beams with a hat-shaped beam in ray-centered coordinates

    INTEGER :: iz, ir, is   ! local loop indexes
    REAL (KIND=8), INTENT( IN    ) :: alpha, dalpha                 ! take-off angle
    COMPLEX,       INTENT( INOUT ) :: U( NRz_per_range, Pos%NRr )   ! complex pressure field
    INTEGER          :: irA, irB, II
    REAL    (KIND=8) :: nA, nB, zr, L, dq( Beam%Nsteps - 1 ), KMAHphase( Beam%Nsteps )
    REAL    (KIND=8) :: znV( Beam%Nsteps ), rnV( Beam%Nsteps ),  RcvrDeclAngleV ( Beam%Nsteps )
    COMPLEX (KIND=8) :: dtau( Beam%Nsteps - 1 )

    !!! need to add logic related to NRz_per_range

    ! phase shifts at caustics (rotations of q)
    KMAHphase( 1 ) = 0
    DO is = 2, Beam%Nsteps
       KMAHphase( is ) = KMAHphase( is - 1 )
       IF ( ray2D( is )%q( 1 ) <= 0.0d0 .AND. ray2D( is - 1 )%q( 1 ) > 0.0d0 .OR. &
            ray2D( is )%q( 1 ) >= 0.0d0 .AND. ray2D( is - 1 )%q( 1 ) < 0.0d0 ) KMAHphase( is ) = KMAHphase( is - 1 ) + pi / 2.
    END DO

    q0           = ray2D( 1 )%c / Dalpha   ! Reference for J = q0 / q
    SrcDeclAngle = RadDeg * alpha          ! take-off angle in degrees

    dq   = ray2D( 2 : Beam%Nsteps )%q( 1 ) - ray2D( 1 : Beam%Nsteps - 1 )%q( 1 )
    dtau = ray2D( 2 : Beam%Nsteps )%tau    - ray2D( 1 : Beam%Nsteps - 1 )%tau

    ! pre-calculate ray normal based on tangent with c(s) scaling
    znV = -ray2D( 1 : Beam%Nsteps )%t( 1 ) * ray2D( 1 : Beam%Nsteps )%c
    rnV =  ray2D( 1 : Beam%Nsteps )%t( 2 ) * ray2D( 1 : Beam%Nsteps )%c

    RcvrDeclAngleV( 1 : Beam%Nsteps ) = RadDeg * ATAN2( ray2D( 1 : Beam%Nsteps )%t( 2 ), ray2D( 1 : Beam%Nsteps )%t( 1 ) )

    ! During reflection imag(q) is constant and adjacent normals cannot bracket a segment of the TL
    ! line, so no special treatment is necessary

    IF ( Beam%RunType( 4 : 4 ) == 'R' ) Ratio1 = SQRT( ABS( COS( alpha ) ) )  ! point source

    ray2D( 1 : Beam%Nsteps )%Amp = Ratio1 * SQRT( ray2D( 1 : Beam%Nsteps )%c ) * ray2D( 1 : Beam%Nsteps )%Amp   ! pre-apply some scaling

    RcvrDepths: DO iz = 1, NRz_per_range
       zR = Pos%Rz( iz )

       IF ( ABS( znV( 1 ) ) < 1D-6 ) THEN   ! normal parallel to horizontal receiver line
          nA  = 1D10
          rA  = 1D10
          irA = 1
       ELSE
          nA  = ( zR - ray2D( 1 )%x( 2 )   ) / znV( 1 )
          rA  = ray2D( 1 )%x( 1 ) + nA * rnV( 1 )

          IF ( Pos%Delta_r == 0.0 ) THEN   ! case of just a single receiver
             irA = 0
             IF ( rA > Pos%Rr( 1 ) ) irA = 1
          ELSE
             !!! following assumes uniform spacing in Pos%r
             irA = MAX( MIN( FLOOR( ( rA - Pos%Rr( 1 ) ) / Pos%Delta_r ) + 1, Pos%NRr ), 0 ) ! index of receiver
          END IF
       END IF

       Stepping: DO is = 2, Beam%Nsteps

          ! Compute ray-centered coordinates, (znV, rnV)

          IF ( ABS( znV( is ) ) < 1D-10 ) CYCLE Stepping   ! If normal parallel to TL-line, skip to next step on ray
          nB  = ( zR - ray2D( is )%x( 2 )   ) / znV( is )
          rB  = ray2D( is )%x( 1 ) + nB * rnV( is )

          IF ( Pos%Delta_r == 0.0 ) THEN   ! case of just a single receiver
             irB = 0
             IF ( rB > Pos%Rr( 1 ) ) irB = 1
          ELSE
             !!! following assumes uniform spacing in Pos%r
             irB = MAX( MIN( FLOOR( ( rB - Pos%Rr( 1 ) ) / Pos%Delta_r ) + 1, Pos%NRr ), 0 ) ! index of receiver
          END IF

          ! detect and skip duplicate points (happens at boundary reflection)
          IF ( ABS( ray2D( is )%x( 1 ) - ray2D( is - 1 )%x( 1 ) ) < 1.0D3 * SPACING( ray2D( is )%x( 1 ) ) .OR. irA == irB ) THEN
             rA  = rB
             nA  = nB
             irA = irB
             CYCLE Stepping
          END IF

          qOld  = ray2D( is - 1 )%q( 1 )       ! used to track KMAH index

          RcvrDeclAngle = RcvrDeclAngleV( is )

          ! *** Compute contributions to bracketed receivers ***

          II = 0
          IF ( irB <= irA ) II = 1   ! going backwards in range

          RcvrRanges: DO ir = irA + 1 - II, irB + II, SIGN( 1, irB - irA )  ! Compute influence for each rcvr
             W = ( Pos%Rr( ir ) - rA ) / ( rB - rA )
             n = ABS( nA                + W * ( nB - nA ) )
             q = ray2D( is - 1 )%q( 1 ) + W * dq( is - 1 )     ! interpolated amplitude
             L = ABS( q ) / q0   ! beam radius

             IF ( n < L ) THEN   ! in beamwindow?
                delay    = ray2D( is - 1 )%tau + W * dtau( is - 1 )   ! interpolated delay
                const    = ray2D( is )%Amp / SQRT( ABS( q ) )
                W        = ( L - n ) / L   ! hat function: 1 on center, 0 on edge
                Amp      = const * W
                ! phase shift at caustics
                phaseInt = ray2D( is - 1 )%Phase + KMAHphase( is - 1 )
                IF ( q <= 0.0d0 .AND. qold > 0.0d0 .OR. &
                     q >= 0.0d0 .AND. qold < 0.0d0 ) phaseInt = phaseInt + pi / 2.

                CALL ApplyContribution( U( iz, ir ), is, iz, ir )
             END IF
          END DO RcvrRanges
          rA  = rB
          nA  = nB
          irA = irB
       END DO Stepping
    END DO RcvrDepths

  END SUBROUTINE InfluenceGeoHatRayCen

  ! **********************************************************************!

  SUBROUTINE InfluenceGeoHatCart( U, alpha, Dalpha )

    ! Geometric, hat-shaped beams in Cartesisan coordinates

    INTEGER :: iz, ir, is   ! local loop indexes
    REAL (KIND=8), INTENT( IN    ) :: alpha, dalpha                 ! take-off angle, angular spacing
    COMPLEX,       INTENT( INOUT ) :: U( NRz_per_range, Pos%NRr )   ! complex pressure field
    INTEGER          :: irTT
    REAL    (KIND=8) :: x_ray( 2 ), rayt( 2 ), rayn( 2 ), x_rcvr( 2, NRz_per_range ), rLen, RadiusMax, zMin, zMax, dqds
    COMPLEX (KIND=8) :: dtauds

    q0           = ray2D( 1 )%c / Dalpha   ! Reference for J = q0 / q
    SrcDeclAngle = RadDeg * alpha          ! take-off angle in degrees
    phase        = 0.0
    qOld         = ray2D( 1 )%q( 1 )       ! used to track KMAH index
    rA           = ray2D( 1 )%x( 1 )       ! range at start of ray

    ! index of the starting receiver range (assumes Pos%Rr is sorted ascending, as the bump logic below does)
    ! clamping to [ 1, NRr ] is safe: the bracketing test below rejects a receiver outside the segment and
    ! the bump logic exits at once, while a ray that later turns back still walks through the receivers
    ir = COUNT( Pos%Rr( 1 : Pos%NRr ) < rA )          ! number of receivers strictly left of rA
    IF ( ray2D( 1 )%t( 1 ) >= 0.0D0 ) ir = ir + 1     ! right-going: first receiver at or right of rA
    ir = MAX( 1, MIN( ir, Pos%NRr ) )                 ! clamp to a valid index

    IF ( Beam%RunType( 4 : 4 ) == 'R' ) Ratio1 = SQRT( ABS( COS( alpha ) ) )  ! point source

    Stepping: DO is = 2, Beam%Nsteps
       rB     = ray2D( is     )%x( 1 )
       x_ray  = ray2D( is - 1 )%x

       ! compute normalized tangent (compute it because we need to measure the step length)
       rayt = ray2D( is )%x - ray2D( is - 1 )%x
       rlen = NORM2( rayt )
       IF ( rlen < 1.0D3 * SPACING( ray2D( is )%x( 1 ) ) ) CYCLE Stepping  ! if duplicate point in ray, skip to next step along the ray
       rayt = rayt / rlen                    ! unit tangent to ray
       rayn = [ -rayt( 2 ), rayt( 1 ) ]      ! unit normal  to ray

       IF ( Beam%RunType( 1 : 1 ) == 'A' .OR. Beam%RunType( 1 : 1 ) == 'a' ) RcvrDeclAngle = RadDeg * ATAN2( rayt( 2 ), rayt( 1 ) )

       dqds   = ray2D( is )%q( 1 ) - ray2D( is - 1 )%q( 1 )
       dtauds = ray2D( is )%tau    - ray2D( is - 1 )%tau

       q  = ray2D( is - 1 )%q( 1 )
       IF ( q <= 0.0d0 .AND. qOld > 0.0d0 .OR. q >= 0.0d0 .AND. qOld < 0.0d0 ) phase = phase + pi / 2.     ! phase shifts at caustics
       qold = q

       RadiusMax = MAX( ABS( ray2D( is - 1 )%q( 1 ) ), ABS( ray2D( is )%q( 1 ) ) ) / q0 / ABS( rayt( 1 ) ) ! beam radius projected onto vertical line

       ! depth limits of beam
       IF ( ABS( rayt( 1 ) ) > 0.5 ) THEN   ! shallow angle ray
          zmin   = min( ray2D( is - 1 )%x( 2 ), ray2D( is )%x( 2 ) ) - RadiusMax
          zmax   = max( ray2D( is - 1 )%x( 2 ), ray2D( is )%x( 2 ) ) + RadiusMax
       ELSE                                 ! steep angle ray
          zmin = -HUGE( zmin )
          zmax = +HUGE( zmax )
       END IF

       ! compute beam influence for this segment of the ray
       RcvrRanges: DO
          ! is Rr( ir ) contained in [ rA, rB )? Then compute beam influence
          IF ( Pos%Rr( ir ) >= MIN( rA, rB ) .AND. Pos%Rr( ir ) < MAX( rA, rB ) ) THEN

             x_rcvr( 1, 1 : NRz_per_range ) = Pos%Rr( ir )
             IF ( Beam%RunType( 5 : 5 ) == 'I' ) THEN
                x_rcvr( 2, 1 ) = Pos%Rz( ir )                  ! irregular   grid
             ELSE
                x_rcvr( 2, 1 : NRz_per_range ) = Pos%Rz( 1 : NRz_per_range )   ! rectilinear grid
             END IF

             RcvrDepths: DO iz = 1, NRz_per_range
                IF ( x_rcvr( 2, iz ) < zmin .OR. x_rcvr( 2, iz ) > zmax ) CYCLE RcvrDepths

                ! note s can be outside [0, 1] when beam is extrapolated outside the ray segment
                s         =      DOT_PRODUCT( x_rcvr( :, iz ) - x_ray, rayt ) / rlen ! proportional distance along ray
                n         = ABS( DOT_PRODUCT( x_rcvr( :, iz ) - x_ray, rayn ) )      ! normal distance to ray
                q         = ray2D( is - 1 )%q( 1 ) + s * dqds               ! interpolated amplitude
                RadiusMax = ABS( q / q0 )                                   ! beam radius

                IF ( n < RadiusMax ) THEN
                   ! delay    = ray2D( is - 1 )%tau + s * dtauds              ! interpolated delay
                   ! travel time (real part) extrapolated, absorption (imaginary part) only interpolated within the segment
                   delay    = ray2D( is - 1 )%tau + CMPLX( s * REAL( dtauds ), &
                              MIN( MAX( s, 0.0D0 ), 1.0D0 ) * AIMAG( dtauds ), KIND=8 )
                   const    = Ratio1 * SQRT( ray2D( is )%c / ABS( q ) ) * ray2D( is )%Amp
                   W        = ( RadiusMax - n ) / RadiusMax   ! hat function: 1 on center, 0 on edge
                   Amp      = const * W
                   phaseInt = ray2D( is - 1 )%Phase + phase
                   IF ( q <= 0.0d0 .AND. qOld > 0.0d0 .OR. q >= 0.0d0 .AND. qOld < 0.0d0 ) phaseInt = phaseInt + pi / 2.   ! phase shifts at caustics
                   CALL ApplyContribution( U( iz, ir ), is, iz, ir )
                END IF
             END DO RcvrDepths
          END IF

          ! bump receiver index, ir, towards rB
          IF ( Pos%Rr( ir ) < rB ) THEN
             IF ( ir >= Pos%NRr        ) EXIT  ! go to next step on ray
             irTT = ir + 1                     ! bump right
             IF ( Pos%Rr( irTT ) >= rB ) EXIT
          ELSE
             IF ( ir <= 1              ) EXIT  ! go to next step on ray
             irTT = ir - 1                     ! bump left
             IF ( Pos%Rr( irTT ) <= rB ) EXIT
          END IF
          ir = irTT
       END DO RcvrRanges

       rA = rB
    END DO Stepping

  END SUBROUTINE InfluenceGeoHatCart

  ! **********************************************************************!

  SUBROUTINE InfluenceGeoGaussianCart( U, alpha, Dalpha )

    ! Geometric, Gaussian beams in Cartesian coordintes

    INTEGER :: iz, ir, is   ! local loop indexes
    INTEGER,       PARAMETER       :: BeamWindow = 4               ! beam window: kills beams outside e**(-0.5 * ibwin**2 )
    REAL (KIND=8), INTENT( IN    ) :: alpha, dalpha                ! take-off angle, angular spacing
    COMPLEX,       INTENT( INOUT ) :: U( NRz_per_range, Pos%NRr )  ! complex pressure field
    INTEGER          :: irTT
    REAL    (KIND=8) :: x_ray( 2 ), rayt( 2 ), rayn( 2 ), x_rcvr( 2 ), rLen, RadiusMax, zMin, zMax, sigma, lambda, A, dqds, sigma1
    COMPLEX (KIND=8) :: dtauds

    q0           = ray2D( 1 )%c / Dalpha   ! Reference for J = q0 / q
    SrcDeclAngle = RadDeg * alpha          ! take-off angle in degrees
    phase        = 0
    qOld         = ray2D( 1 )%q( 1 )       ! used to track KMAH index
    rA           = ray2D( 1 )%x( 1 )       ! range at start of ray

    ! index of the starting receiver range (assumes Pos%Rr is sorted ascending, as the bump logic below does)
    ! clamping to [ 1, NRr ] is safe: the bracketing test below rejects a receiver outside the segment and
    ! the bump logic exits at once, while a ray that later turns back still walks through the receivers
    ir = COUNT( Pos%Rr( 1 : Pos%NRr ) < rA )          ! number of receivers strictly left of rA
    IF ( ray2D( 1 )%t( 1 ) >= 0.0D0 ) ir = ir + 1     ! right-going: first receiver at or right of rA
    ir = MAX( 1, MIN( ir, Pos%NRr ) )                 ! clamp to a valid index

    ! sqrt( 2 * pi ) represents a sum of Gaussians in free space
    IF ( Beam%RunType( 4 : 4 ) == 'R' ) THEN
       Ratio1 = SQRT( ABS( COS( alpha ) ) ) / SQRT( 2. * pi )   ! point source
    ELSE
       Ratio1 = 1 / SQRT( 2. * pi )                             ! line  source
    END IF

    Stepping: DO is = 2, Beam%Nsteps
       rB    = ray2D( is     )%x( 1 )
       x_ray = ray2D( is - 1 )%x

       ! compute normalized tangent (compute it because we need to measure the step length)
       rayt = ray2D( is )%x - ray2D( is - 1 )%x
       rlen = NORM2( rayt )
       IF ( rlen < 1.0D3 * SPACING( ray2D( is )%x( 1 ) ) ) CYCLE Stepping  ! if duplicate point in ray, skip to next step along the ray
       rayt = rayt / rlen
       rayn = [ -rayt( 2 ), rayt( 1 ) ]      ! unit normal to ray

       IF ( Beam%RunType( 1 : 1 ) == 'A' .OR. Beam%RunType( 1 : 1 ) == 'a' ) RcvrDeclAngle = RadDeg * ATAN2( rayt( 2 ), rayt( 1 ) )

       dqds   = ray2D( is )%q( 1 ) - ray2D( is - 1 )%q( 1 )
       dtauds = ray2D( is )%tau    - ray2D( is - 1 )%tau

       q  = ray2D( is - 1 )%q( 1 )
       IF ( q <= 0.0 .AND. qOld > 0.0 .OR. q >= 0.0 .AND. qOld < 0.0 ) phase = phase + pi / 2.   ! phase shifts at caustics
       qold = q

       ! calculate beam width
       lambda = ray2D( is - 1 )%c / freq
       sigma  = MAX( ABS( ray2D( is - 1 )%q( 1 ) ), ABS( ray2D( is )%q( 1 ) ) ) / q0            ! beam radius (normal to ray)
       sigma  = MAX( sigma, MIN( REAL( 0.01 * ray2D( is )%tau ) * ray2D( is )%c, lambda ) )  ! min lambda, unless near
       sigma  = sigma / ABS( rayt( 1 ) )   ! projected onto vertical line (after the stent, so the stented width is projected too)

       RadiusMax = BeamWindow * sigma

       ! depth limits of beam
       IF ( ABS( rayt( 1 ) ) > 0.5 ) THEN   ! shallow angle ray
          zmin   = min( ray2D( is - 1 )%x( 2 ), ray2D( is )%x( 2 ) ) - RadiusMax
          zmax   = max( ray2D( is - 1 )%x( 2 ), ray2D( is )%x( 2 ) ) + RadiusMax
       ELSE                                 ! steep angle ray
          zmin = -HUGE( zmin )
          zmax = +HUGE( zmax )
       END IF

       ! compute beam influence for this segment of the ray
       RcvrRanges: DO
          ! is Rr( ir ) contained in [ rA, rB )? Then compute beam influence
          IF ( Pos%Rr( ir ) >= MIN( rA, rB ) .AND. Pos%Rr( ir ) < MAX( rA, rB ) ) THEN

             RcvrDepths: DO iz = 1, NRz_per_range
                IF ( Beam%RunType( 5 : 5 ) == 'I' ) THEN
                   x_rcvr = [ Pos%Rr( ir ), DBLE( Pos%Rz( ir ) ) ]   ! irregular   grid
                ELSE
                   x_rcvr = [ Pos%Rr( ir ), DBLE( Pos%Rz( iz ) ) ]   ! rectilinear grid
                END IF
                IF ( x_rcvr( 2 ) < zmin .OR. x_rcvr( 2 ) > zmax ) CYCLE RcvrDepths

                s       =      DOT_PRODUCT( x_rcvr - x_ray, rayt ) / rlen  ! proportional distance along ray
                n       = ABS( DOT_PRODUCT( x_rcvr - x_ray, rayn ) )       ! normal distance to ray
                q       = ray2D( is - 1 )%q( 1 ) + s * dqds                ! interpolated amplitude
                sigma   = ABS( q / q0 )                                    ! beam radius
                sigma1  = MAX( sigma, MIN( REAL( 0.01 * ray2D( is )%tau ) * ray2D( is )%c, lambda ) )  ! min lambda, unless near
 
                IF ( n < BeamWindow * sigma1 ) THEN   ! Within beam window?
                   ! delay    = ray2D( is - 1 )%tau + s * dtauds     ! interpolated delay
                   ! travel time (real part) extrapolated, absorption (imaginary part) only interpolated within the segment
                   delay    = ray2D( is - 1 )%tau + CMPLX( s * REAL( dtauds ), &
                              MIN( MAX( s, 0.0D0 ), 1.0D0 ) * AIMAG( dtauds ), KIND=8 )

                   ! ApplyContribution uses const * W (coherent, arrivals) and const**2 * W (incoherent, semicoherent).
                   ! With beams spaced sigma apart, this split makes both sums independent of the stent width sigma1.
                   ! (const ~ 1 / SQRT( sigma1 ), W ~ SQRT( sigma / sigma1 ) is right coherently but biases intensity
                   ! low by SQRT( sigma / sigma1 ).) The floor on sigma avoids Inf * 0 exactly on a caustic (q = 0).
                   sigma    = MAX( sigma, 1.0D-10 * sigma1 )
                   const    = Ratio1 * SQRT( ray2D( is )%c / ( q0 * sigma ) ) * ray2D( is )%Amp
                   W        = ( sigma / sigma1 ) * EXP( -0.5 * ( n / sigma1 ) ** 2 )   ! Gaussian decay

                   !A        = ABS( q0 / q )
                   !const    = Ratio1 * SQRT( ray2D( is )%c / ABS( q ) ) * ray2D( is )%Amp
                   !W        = EXP( -0.5 * ( n / sigma ) ** 2 ) / ( sigma * A )   ! Gaussian decay

                   Amp      = const * W
                   phaseInt = ray2D( is - 1 )%Phase + phase
                   IF ( q <= 0.0d0 .AND. qOld > 0.0d0 .OR. q >= 0.0d0 .AND. qOld < 0.0d0 ) phaseInt = phaseInt + pi / 2.  ! phase shifts at caustics

                   CALL ApplyContribution( U( iz, ir ), is, iz, ir )
                END IF
             END DO RcvrDepths
          END IF

          ! receiver not bracketed; bump receiver index, ir, towards rB
          IF ( rB > Pos%Rr( ir ) ) THEN
             IF ( ir >= Pos%NRr        ) EXIT   ! go to next step on ray
             irTT = ir + 1                      ! bump right
             IF ( Pos%Rr( irTT ) >= rB ) EXIT   ! go to next step on ray
          ELSE
             IF ( ir <= 1              ) EXIT   ! go to next step on ray
             irTT = ir - 1                      ! bump left
             IF ( Pos%Rr( irTT ) <= rB ) EXIT   ! go to next step on ray
          END IF
          ir = irTT

       END DO RcvrRanges

       rA = rB
    END DO Stepping

  END SUBROUTINE InfluenceGeoGaussianCart

  ! **********************************************************************!

  SUBROUTINE ApplyContribution( U, is, iz, ir )
    COMPLEX, INTENT( INOUT ) :: U
    INTEGER, INTENT( IN    ) :: is, iz, ir   ! indices of the ray step and of the receiver depth and range
    SELECT CASE( Beam%RunType( 1 : 1 ) )
    CASE ( 'E' )                ! eigenrays
       IF ( ThreeD ) THEN   ! BELLHOP3D run
          CALL WriteRay3D( DegRad * SrcDeclAngle, DegRad * SrcAzimAngle, is )
       ELSE                                         ! BELLHOP3D run
          CALL WriteRay2D( SrcDeclAngle, is )
       END IF
    CASE ( 'A', 'a' )           ! arrivals
       CALL AddArr( omega, iz, ir, Amp, phaseInt, delay, SrcDeclAngle, RcvrDeclAngle, ray2D( is )%NumTopBnc, ray2D( is )%NumBotBnc )
    CASE ( 'C' )                ! coherent TL
       U = U + CMPLX( Amp * EXP( -ci * ( omega * delay - phaseInt ) ) )
       ! omega * n * n / ( 2 * ray2d( is )%c**2 * delay ) ) ) )   ! curvature correction
    CASE DEFAULT                ! incoherent/semicoherent TL
       IF ( Beam%Type( 1 : 1 ) == 'B' .OR. Beam%Type( 1 : 1 ) == 'b' ) THEN   ! Gaussian beam
          U = U + REAL( SQRT( 2. * pi ) * ( const * EXP( AIMAG( omega * delay ) ) ) ** 2 * W, KIND = 4 )
       ELSE
          U = U + REAL(                   ( const * EXP( AIMAG( omega * delay ) ) ) ** 2 * W, KIND = 4 )
       END IF
    END SELECT
  END SUBROUTINE ApplyContribution

  ! **********************************************************************!

  SUBROUTINE InfluenceSGB( U, alpha, Dalpha )

    ! Bucker's Simple Gaussian Beams in Cartesian coordinates

    INTEGER :: iz, ir, is   ! local loop indexes
    REAL (KIND=8), INTENT( IN    ) :: alpha, dalpha                 ! take-off angle, angular spacing
    COMPLEX,       INTENT( INOUT ) :: U( NRz_per_range, Pos%NRr )   ! complex pressure field
    REAL    (KIND=8)  :: x( 2 ), rayt( 2 ), A, beta, cn, CPA, deltaz, DS, sint, SX1, thet
    COMPLEX (KIND=8)  :: contri, tau

    Ratio1 = SQRT( ABS( COS( alpha ) ) )
    phase  = 0
    qOld   = 1.0
    beta   = 0.98  ! Beam Factor
    A      = -4.0 * LOG( BETA ) / Dalpha**2
    CN     = Dalpha * SQRT( A / pi )
    rA     = ray2D( 1 )%x( 1 )
    ir     = 1

    Stepping: DO is = 2, Beam%Nsteps

       rB = ray2D( is )%x( 1 )

       ! phase shifts at caustics
       q  = ray2D( is - 1 )%q( 1 )
       IF ( q < 0.0d0 .AND. qOld >= 0.0d0 .OR. q > 0.0d0 .AND. qOld <= 0.0d0 ) phase = phase + pi / 2.
       qold = q

       RcvrRanges: DO WHILE ( ABS( rB - rA ) > 1.0D3 * SPACING( rA ) .AND. rB > Pos%Rr( ir ) )   ! Loop over bracketed receiver ranges

          W     = ( Pos%Rr( ir ) - rA ) / ( rB - rA )
          x     = ray2D( is - 1 )%x      + W * ( ray2D( is )%x      - ray2D( is - 1 )%x )
          rayt  = ray2D( is - 1 )%t      + W * ( ray2D( is )%t      - ray2D( is - 1 )%t )
          q     = ray2D( is - 1 )%q( 1 ) + W * ( ray2D( is )%q( 1 ) - ray2D( is - 1 )%q( 1 ) )
          tau   = ray2D( is - 1 )%tau    + W * ( ray2D( is )%tau    - ray2D( is - 1 )%tau )

          ! following is incorrect because ray doesn't always use a step of deltas
          SINT  = ( is - 1 ) * Beam%deltas + W * Beam%deltas

          IF ( q < 0.0d0 .AND. qOld >= 0.0d0 .OR. q > 0.0d0 .AND. qOld <= 0.0d0 ) phase = phase + pi / 2. ! phase shifts at caustics

          RcvrDepths: DO iz = 1, NRz_per_range
             deltaz =  Pos%Rz( iz ) - x( 2 )   ! ray to rcvr distance
             ! Adeltaz    = ABS( deltaz )
             ! IF ( Adeltaz < RadiusMax ) THEN
             SELECT CASE( Beam%RunType( 1 : 1 ) )
             CASE ( 'E' )         ! eigenrays
                SrcDeclAngle = RadDeg * alpha   ! take-off angle in degrees
                CALL WriteRay2D( SrcDeclAngle, iS )
             CASE DEFAULT         ! coherent TL
                CPA    = ABS( deltaz * ( rB - rA ) ) / SQRT( ( rB - rA )**2 + ( ray2D( is )%x( 2 ) - ray2D( is - 1 )%x( 2 ) )**2  )
                DS     = SQRT( deltaz **2 - CPA **2 )   ! what if argument is negative?
                SX1    = SINT + DS
                thet   = ATAN( CPA / SX1 )
                delay  = tau + rayt( 2 ) * deltaz
                contri = Ratio1 * CN * ray2D( is )%Amp * EXP( -A * thet ** 2 - &
                     ci * ( omega * delay - ray2D( is )%Phase - phase ) ) / SQRT( SX1 )
                U( iz, ir ) = U( iz, ir ) + CMPLX( contri )
             END SELECT
             ! END IF
          END DO RcvrDepths

          qOld = q
          ir   = ir + 1
          IF ( ir > Pos%NRr ) RETURN
       END DO RcvrRanges

       rA = rB
    END DO Stepping

  END SUBROUTINE InfluenceSGB

  ! **********************************************************************!

  SUBROUTINE BranchCut( q1C, q2C, BeamType, KMAH )

    ! Checks for a branch cut crossing and updates KMAH accordingly

    COMPLEX  (KIND=8), INTENT( IN )    :: q1C, q2C
    CHARACTER (LEN=4), INTENT( IN )    :: BeamType
    INTEGER,           INTENT( INOUT ) :: KMAH
    REAL     (KIND=8)                  :: q1, q2

    SELECT CASE ( BeamType( 2 : 2 ) )
    CASE ( 'W' )   ! WKBeams
       q1 = REAL( q1C )
       q2 = REAL( q2C )
       IF ( ( q1 < 0.0 .AND. q2 >= 0.0 ) .OR. &
            ( q1 > 0.0 .AND. q2 <= 0.0 ) ) KMAH = -KMAH
    CASE DEFAULT
       IF ( REAL( q2C ) < 0.0 ) THEN
          q1 = AIMAG( q1C )
          q2 = AIMAG( q2C )
          IF ( ( q1 < 0.0 .AND. q2 >= 0.0 ) .OR. &
               ( q1 > 0.0 .AND. q2 <= 0.0 ) ) KMAH = -KMAH
       END IF
    END SELECT

  END SUBROUTINE BranchCut

  ! **********************************************************************!

  SUBROUTINE ScalePressure( Dalpha, c, r, U, NRz, Nr, RunType, freq )

    ! Scale the pressure field

    INTEGER :: ir   ! local loop index
    INTEGER,           INTENT( IN    ) :: NRz, Nr
    REAL     (KIND=8), INTENT( IN    ) :: r( Nr )         ! ranges
    REAL     (KIND=8), INTENT( IN    ) :: Dalpha, freq, c ! angular spacing between rays, source frequency, nominal sound speed
    COMPLEX,           INTENT( INOUT ) :: U( NRz, Nr )    ! Pressure field
    CHARACTER (LEN=5), INTENT( IN    ) :: RunType
    REAL     (KIND=8)                  :: const, factor

    ! Compute scale factor for field
    SELECT CASE ( RunType( 2 : 2 ) )
    CASE ( 'C', 'R' )   ! Cerveny Gaussian beams in Cartesian or Ray-centered coordinates
       IF ( RunType( 1 : 1 ) == 'C' ) THEN
          ! coherent: the sum of beam pressures times Dalpha approximates an integral over angle
          const = -Dalpha * SQRT( freq ) / c
       ELSE
          ! incoherent/semi-coherent: U holds a sum of beam intensities, which is what needs the
          ! factor Dalpha. U becomes SQRT( U ) below, so the pressure takes SQRT( Dalpha ).
          ! (Dalpha here made the level fall 3 dB each time the number of beams doubled.)
          const = -SQRT( Dalpha ) * SQRT( freq ) / c
       END IF
    CASE DEFAULT
       const = -1.0
    END SELECT

    IF ( RunType( 1 : 1 ) /= 'C' ) U = SQRT( REAL( U ) ) ! For incoherent run, convert intensity to pressure

    ! scale and/or incorporate cylindrical spreading
    Ranges: DO ir = 1, Nr
       IF ( RunType( 4 : 4 ) == 'X' ) THEN   ! line source
          factor = -4.0 * SQRT( pi ) * const
       ELSE                                  ! point source
          IF ( r ( ir ) == 0 ) THEN
             factor = 0.0D0                  ! avoid /0 at origin, return pressure = 0
          ELSE
             factor = const / SQRT( ABS( r( ir ) ) )
          END IF
       END IF
       U( :, ir ) = REAL( factor, KIND = 4 ) * U( :, ir )
    END DO Ranges

  END SUBROUTINE ScalePressure

  ! **********************************************************************!

  REAL (KIND=8 ) FUNCTION Hermite( x, x1, x2 )

    ! Calculates a smoothing function based on the h0 hermite cubic
    ! abs( x ) is the point where the function is to be evaluated
    ! returns:
    ! [  0, x1  ] = 1
    ! [ x1, x2  ] = cubic taper from 1 to 0
    ! [ x2, inf ] = 0

    REAL (KIND=8 ), INTENT( IN  ) :: x, x1, x2
    REAL (KIND=8 )                :: Ax, u

    Ax  = ABS( x  )

    IF ( Ax <= x1 ) THEN
       Hermite = 1.0d0
    ELSE IF ( Ax >= x2 ) THEN
       Hermite = 0.0d0
    ELSE
       u       = ( Ax - x1 ) / ( x2 - x1 )
       Hermite = ( 1.0d0 + 2.0d0 * u ) * ( 1.0d0 - u ) ** 2
    END IF

  END FUNCTION Hermite

END MODULE Influence
