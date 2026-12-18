MODULE monotonicMod

! tests whether an input vector is monotonically increasing
! Not in the 'strict' sense: vector can have duplicate adjacent values
!
! mbp February 2014

  IMPLICIT NONE

  INTERFACE monotonic
     MODULE PROCEDURE monotonic_sngl, monotonic_dble
  END INTERFACE monotonic

CONTAINS
  FUNCTION monotonic_sngl( x, N )
    LOGICAL :: monotonic_sngl
    INTEGER,                       INTENT( IN ) :: N
    REAL (KIND=4), DIMENSION( N ), INTENT( IN ) :: x

    monotonic_sngl = .TRUE.
    IF ( N == 1 ) RETURN
    IF ( ANY( x( 2 : N ) < x( 1 : N - 1 ) ) ) monotonic_sngl = .FALSE.

  END FUNCTION monotonic_sngl

  FUNCTION monotonic_dble( x, N )
    LOGICAL :: monotonic_dble
    INTEGER,                       INTENT( IN ) :: N
    REAL (KIND=8), DIMENSION( N ), INTENT( IN ) :: x

    monotonic_dble = .TRUE.
    IF ( N == 1 ) RETURN
    IF ( ANY( x( 2 : N ) < x( 1 : N - 1 ) ) ) monotonic_dble = .FALSE.

  END FUNCTION monotonic_dble

  FUNCTION equallySpaced( x, N )
    ! .TRUE. if x( 1 : N ) is equally spaced, to within a tolerance that allows for
    ! round-off from SubTab, unit conversion (km -> m, deg -> rad), and decimal input
    LOGICAL :: equallySpaced
    INTEGER,                       INTENT( IN ) :: N
    REAL (KIND=8), DIMENSION( N ), INTENT( IN ) :: x
    REAL (KIND=8) :: dx, tol

    equallySpaced = .TRUE.
    IF ( N <= 2 ) RETURN

    dx  = ( x( N ) - x( 1 ) ) / ( N - 1 )
    tol = 1.0D-3 * ABS( dx ) + 100.0D0 * SPACING( MAXVAL( ABS( x ) ) )
    IF ( ANY( ABS( ( x( 2 : N ) - x( 1 : N - 1 ) ) - dx ) > tol ) ) equallySpaced = .FALSE.

  END FUNCTION equallySpaced
END MODULE monotonicMod
