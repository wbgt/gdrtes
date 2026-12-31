! Module to test HSHMv4 with a set of standard problems in DISORT

module Disotest_vars

  use Mod_Gdrtes, only: Kreal, Kreal2, Kint

  implicit none 

  LOGICAL :: DOPROB(17) = .true.
  !DATA DOPROB / 17*.TRUE. /
  LOGICAL  USRANG, USRTAU, ONLYFL, PRNT(5), &
           PLANK, LAMBER, DELTAMPLUS, DO_PSEUDO_SPHERE
  data PRNT / .TRUE., .FALSE., .FALSE., .FALSE., .TRUE. /
  INTEGER(Kint)::  IBCND, NMOM, NLYR, NUMU, NSTR, NPHI, NTAU
  INTEGER(Kint)::  NUMU_O
  LOGICAL::  DEBUG
  real(Kreal) :: ACCUR, ALBEDO, BTEMP, FBEAM, FISOT, &
                  PHI0, TEMIS, TTEMP, WVNMLO, WVNMHI, UMU0 
  real(Kreal),parameter :: EARTH_RADIUS = 6371.0     

  INTEGER(Kint)::       BRDF_TYPE
  REAL(Kreal)::         BRDF_ARG(4)
  LOGICAL::             DO_SHADOW
  REAL(Kreal)::         WIND_SPD, REFRAC_INDEX
  REAL(Kreal)::         B0, HH, W
  REAL(Kreal)::         K_VOL, K_ISO, K_GEO
  REAL(Kreal)::         RHO_0, KAPPA, G, H0
  REAL(Kreal)::         FLUX_UP, DFDTAU
  INTEGER(Kint)::       NMUG
  REAL(Kreal), external::         BDREF

  real(Kreal),dimension(:),allocatable:: DTAUC, PHI, SSALB, TEMPER, UMU, UTAU
  real(Kreal),dimension(:,:),allocatable   :: PMOM
  real(Kreal),dimension(:,:,:),allocatable :: RHOQ, RHOU 
  real(Kreal),dimension(:),allocatable     :: EMUST, BEMST
  real(Kreal),dimension(:,:),allocatable   :: RHO_ACCURATE
  real(Kreal),dimension(:),allocatable:: RFLDIR, RFLDN, FLUP, DFDT, UAVG, &
                                       & ALBMED, TRNMED
  real(Kreal),dimension(:,:,:),allocatable :: UU
  real(Kreal),dimension(:),allocatable     :: H_LYR

contains

!-------------------------------------------------------------------------------

subroutine allocate_disort_allocatable_arrays(NLYR, NMOM, NSTR, NUMU, NPHI, NTAU)
implicit none
integer,intent(in) :: NLYR, NMOM, NSTR, NUMU, NPHI, NTAU 

allocate( DTAUC(NLYR), SSALB(NLYR), PMOM(0:NMOM, NLYR), TEMPER(0:NLYR), &
&         UTAU(NTAU), UMU(NUMU), PHI(NPHI), H_LYR(0:NLYR) )  
allocate( RHOQ(NSTR/2, 0:NSTR/2, 0:(NSTR-1)), &
&         RHOU(NUMU, 0:NSTR/2, 0:(NSTR-1)), &
&         EMUST(NUMU), BEMST(NSTR/2), RHO_ACCURATE(NUMU, NPHI) )
allocate( RFLDIR(NTAU), RFLDN(NTAU), FLUP(NTAU), DFDT(NTAU), UAVG(NTAU), &
&         ALBMED(NUMU), TRNMED(NUMU), UU(NUMU, NTAU, NPHI) )

DTAUC = 0.0; SSALB = 0.0; PMOM = 0.0; TEMPER = 0.0; 
UTAU = 0.0; UMU = 0.0; PHI = 0.0;

H_LYR = 0.0; RHOQ = 0.0; RHOU = 0.0; EMUST = 0.0; BEMST = 0.0; 
RHO_ACCURATE = 0.0;

RFLDIR = 0.0; RFLDN = 0.0; FLUP = 0.0; DFDT = 0.0; UAVG = 0.0; UU = 0.0;
ALBMED = 0.0; TRNMED = 0.0; 

end subroutine allocate_disort_allocatable_arrays

!-------------------------------------------------------------------------------

subroutine deallocate_disort_allocatable_arrays()

deallocate( DTAUC, SSALB, PMOM, TEMPER, UTAU, UMU, PHI, H_LYR )  
deallocate( RHOQ, RHOU, EMUST, BEMST, RHO_ACCURATE )                
deallocate( RFLDIR, RFLDN, FLUP, DFDT, UAVG, ALBMED, TRNMED, UU )  

end subroutine deallocate_disort_allocatable_arrays

!-------------------------------------------------------------------------------

end module Disotest_vars

!===============================================================================
module Disotestaux
  use Mod_Gdrtes, only: Kreal, Kint

  integer, parameter:: MAXCLY = 13, MAXMOM = 999, MAXPHI = 5, MAXULV = 5, &
     &            MAXCMU = 48, MAXUMU = 90
  integer, parameter:: MXPROB = 16, MXCASE = 8, MXTAU = MAXULV, &
     &            MXMU = MAXUMU, MXPHI = MAXPHI
!     ..
!     .. Local Scalars ..

!  INTEGER::   I, J, K
!     ..
!     .. Common blocks ..

  REAL::        TSTDFD( MXTAU, MXCASE, MXPROB ), &
     &          TSTFDN( MXTAU, MXCASE, MXPROB ), &
     &          TSTFIR( MXTAU, MXCASE, MXPROB ), &
     &          TSTFUP( MXTAU, MXCASE, MXPROB ), &
     &          TSTUU( MXTAU, MXMU, MXPHI, MXCASE, MXPROB )
! ********************* Test Case 1A *********************************
      DATA (TSTFIR(I,1,1), I = 1, 2) / 3.14159E+00, 2.29844E+00 /
      DATA (TSTFDN(I,1,1), I = 1, 2) / 0.0, 7.94108E-02 /
      DATA (TSTFUP(I,1,1), I = 1, 2) / 7.99451E-02, 0.0 /
      DATA (TSTDFD(I,1,1), I = 1, 2) / 2.54067E+01, 1.86531E+01 /
      DATA ((TSTUU(I,J,1,1,1), J = 1, 6), I = 1, 2) &
     &  / 3*0.0, 1.17771E-01, 2.64170E-02, 1.34041E-02, &
     &    1.33826E-02, 2.63324E-02, 1.15898E-01, 3*0.0 /

! ********************* Test Case 1B *********************************

      DATA (TSTFIR(I,2,1), I = 1, 2) / 3.14159E+00, 2.29844E+00 /
      DATA (TSTFDN(I,2,1), I = 1, 2) / 0.0, 4.20233E-01 /
      DATA (TSTFUP(I,2,1), I = 1, 2) / 4.22922E-01, 0.0 /
      DATA (TSTDFD(I,2,1), I = 1, 2) / 2*0.0 /
      DATA ((TSTUU(I,J,1,2,1), J = 1, 6), I = 1, 2) &
     &  / 3*0.0, 6.22884E-01, 1.39763E-01, 7.09192E-02, &
     &    7.08109E-02, 1.39337E-01, 6.13458E-01, 3*0.0 /

! ********************* Test Case 1C *********************************

      DATA (TSTFIR(I,3,1), I = 1, 2) / 2*0.0 /
      DATA (TSTFDN(I,3,1), I = 1, 2) / 3.14159E+00, 3.04897E+00 /
      DATA (TSTFUP(I,3,1), I = 1, 2) / 9.06556E-02, 0.0 /
      DATA (TSTDFD(I,3,1), I = 1, 2) / 6.66870E-02, 5.88936E-02 /
      DATA ((TSTUU(I,J,1,3,1), J = 1, 6), I = 1, 2) &
     &  / 3*1.0, 1.33177E-01, 2.99879E-02, 1.52233E-02, &
     &    9.84447E-01, 9.69363E-01, 8.63946E-01, 3*0.0 /


  contains


!-------------------------------------------------------------------------------
subroutine Getmom(Iphas, GG, Nmom, Pmom)
  implicit none
  integer(Kint), intent(in) :: Iphas, Nmom
  real(Kreal), intent(in) :: GG
  real(Kreal), intent(out) :: Pmom(0:Nmom)

  if (Iphas == 1) then
    Pmom(0) = 1.0
    Pmom(1:) = 0.0
  endif

end subroutine Getmom
!-------------------------------------------------------------------------------
! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
! $Rev: 55 $ $Date: 2014-12-31 12:16:59 -0500 (Wed, 31 Dec 2014) $
! FORTRAN 77
! ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
      SUBROUTINE  ErrMsg( MESSAG, FATAL )

!        Print out a warning or error message;  abort if error

      LOGICAL       FATAL, MsgLim
      CHARACTER*(*) MESSAG
      INTEGER       MaxMsg, NumMsg
      SAVE          MaxMsg, NumMsg, MsgLim
      DATA NumMsg / 0 /,  MaxMsg / 100 /,  MsgLim / .FALSE. /


      IF ( FATAL )  THEN
         WRITE ( *, '(/,2A,/)' )  ' ******* ERROR >>>>>>  ', MESSAG
         STOP
      END IF

      NumMsg = NumMsg + 1
      IF( MsgLim )  RETURN

      IF ( NumMsg.LE.MaxMsg )  THEN
         WRITE ( *, '(/,2A,/)' )  ' ******* WARNING >>>>>>  ', MESSAG
      ELSE
         WRITE ( *,99 )
         MsgLim = .True.
      ENDIF

      RETURN

   99 FORMAT( //,' >>>>>>  TOO MANY WARNING MESSAGES --  ', &
     &   'They will no longer be printed  <<<<<<<', // )
      ENDsubroutine ErrMsg

! ---------------------------------------------------------------------
      REAL FUNCTION RATIO( A, B )

!        Calculate ratio  A/B  with over- and under-flow protection
!        (thanks to Prof. Jeff Dozier for some suggestions here).
!        Since this routine takes two logs, it is no speed demon,
!        but it is invaluable for comparing results from two runs
!        of a program under development.
!
!        NOTE:  In Fortran90, built-in functions TINY and HUGE
!               can replace the R1MACH calls.
!
!   Called by- DISORT
!   Calls- R1MACH
! +-------------------------------------------------------------------+

!     .. Scalar Arguments ..

      REAL      A, B
!     ..
!     .. Local Scalars ..

      LOGICAL   PASS1
      REAL      ABSA, ABSB, HUGE0, POWA, POWB, POWMAX, POWMIN, TINY0
!     ..
!     .. External Functions ..

      !REAL      R1MACH
      !EXTERNAL  R1MACH
!     ..
!     .. Intrinsic Functions ..

      INTRINSIC ABS, LOG10, SIGN, TINY, HUGE
!     ..
!     .. Save statement ..

      SAVE      PASS1, TINY0, HUGE0, POWMAX, POWMIN
!     ..
!     .. Data statements ..

      DATA      PASS1 / .TRUE. /
!     ..


      IF( PASS1 ) THEN

         TINY0   = TINY(1.0) != R1MACH( 1 )
         HUGE0   = HUGE(1.0) != R1MACH( 2 )
         POWMAX = LOG10( HUGE0 )
         POWMIN = LOG10( TINY0 )
         PASS1  = .FALSE.

      END IF


      IF( A.EQ.0.0 ) THEN

         IF( B.EQ.0.0 ) THEN

            RATIO  = 1.0

         ELSE

            RATIO  = 0.0

         END IF


      ELSE IF( B.EQ.0.0 ) THEN

         RATIO  = SIGN( HUGE0, A )

      ELSE

         ABSA   = ABS( A )
         ABSB   = ABS( B )
         POWA   = LOG10( ABSA )
         POWB   = LOG10( ABSB )

         IF( ABSA.LT.TINY0 .AND. ABSB.LT.TINY0 ) THEN

            RATIO  = 1.0

         ELSE IF( POWA - POWB.GE.POWMAX ) THEN

            RATIO  = HUGE0

         ELSE IF( POWA - POWB.LE.POWMIN ) THEN

            RATIO  = TINY0

         ELSE

            RATIO  = ABSA / ABSB

         END IF
!                      ** DONT use old trick of determining sign
!                      ** from A*B because A*B may (over/under)flow

         IF( ( A.GT.0.0 .AND. B.LT.0.0 ) .OR. &
     &       ( A.LT.0.0 .AND. B.GT.0.0 ) ) RATIO = -RATIO

      END IF


      RETURN
    ENDfunction RATIO
! - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - - -

!-------------------------------------------------------------------------------

      SUBROUTINE  PRTFIN( UTAU, NTAU, UMU, NUMU, PHI, NPHI, MAXULV, &
     &                    MAXUMU, ONLYFL, RFLDIR, RFLDN, FLUP, DFDT, &
     &                    UU, TSTFIR, TSTFDN, TSTFUP, TSTDFD, TSTUU, &
     &                    MXTAU, MXMU, MXPHI, NTEST, NPASS )

!        Print DISORT results and, directly beneath them, their
!        ratios to the correct answers;  print number of non-unit
!        ratios that occur but try to count just the cases where
!        there is a real disagreement and not those where flux or
!        intensity are down at their noise level (defined as 10^(-6)
!        times their maximum value).  d(flux)/d(tau) is treated the
!        same as fluxes in this noise estimation even though it
!        is a different type of quantity (although with flux units).

!     INPUT :   TSTFIR  correct direct flux
!               TSTFDN  correct diffuse down flux
!               TSTFUP  correct diffuse up flux
!               TSTDFD  correct d(flux)/d(optical depth)
!               TSTUU   correct intensity
!               (remaining input = DISORT I/O variables)

! --------------------------------------------------------------------

!     .. Parameters ..

      INTEGER, parameter:: MAXRAT=90
!     ..
!     .. Scalar Arguments ..

      LOGICAL   ONLYFL
      INTEGER   MXPHI, MXMU, MXTAU, MAXULV, MAXUMU, NPHI, NTAU, NUMU
!     ..
!     .. Array Arguments ..

      REAL      DFDT( MXTAU ), FLUP( MXTAU ), PHI( MXPHI ), &
     &          RFLDIR( MXTAU ), RFLDN( MXTAU ), &
     &          TSTDFD( MXTAU ), TSTFDN( MXTAU ), &
     &          TSTFIR( MXTAU ), TSTFUP( MXTAU ), &
     &          TSTUU( MXTAU, MXMU, MXPHI ), UMU( MXMU ), UTAU( MXTAU ), &
     &          UU( MAXUMU, MAXULV, * )
!     ..
!     .. Local Scalars ..

      INTEGER  IU, J, LU, NUMBAD
      REAL     FLXMAX, FNOISE, RAT, RAT1, RAT2, RAT3, RAT4, UMAX, UNOISE
!     ..
!     .. Local Arrays ..

      REAL      RATV( NPHI )
!     ..
!     .. External Functions ..

      !REAL      RATIO
      !EXTERNAL  RATIO
!     ..
!     .. External Subroutines ..

      !EXTERNAL  ERRMSG
!     ..
!     .. Statement Functions ..

      LOGICAL   BADRAT
!     ..
!     .. Statement Function definitions ..

      BADRAT( RAT ) = (RAT.LT.0.99) .OR. (RAT.GT.1.01)
!     ..

      IF ( NTAU.GT.MXTAU .OR. NUMU.GT.MXMU .OR. NPHI.GT.MXPHI )  CALL &
     &   ERRMSG( 'PRTFIN--out of bounds in comparator arrays', .TRUE.)

      FLXMAX = 0.0
      DO 5  LU = 1, NTAU
         FLXMAX = MAX( FLXMAX, TSTFIR(LU), TSTFDN(LU), TSTFUP(LU) )
 5    CONTINUE
      FNOISE = 1.E-6 * FLXMAX
      IF( FLXMAX.LE.0.0 ) &
     &    CALL ERRMSG( 'PRTFIN--all fluxes zero or negative', .FALSE.)
      IF( FNOISE.LE.0.0 ) &
     &    CALL ERRMSG( 'PRTFIN--all fluxes near underflowing', .FALSE.) 

      NUMBAD = 0

      WRITE(*,'(//,A,/,A,/,A)') &
     &  '                  <-------------- FLUXES -------------->', &
     &  '    Optical       Downward       Downward         Upward'// &
     &  '    d(Net Flux)', &
     &  '      Depth         Direct        Diffuse        Diffuse'// &
     &  '    / d(Op Dep)'

      DO 10  LU = 1, NTAU

!         WRITE( *,'(0P,F11.4,1P,4E15.4)')  UTAU(LU), RFLDIR(LU),
         WRITE( *,'(0P,F11.5,1P,4E15.5)')  UTAU(LU), RFLDIR(LU), &
     &          RFLDN(LU), FLUP(LU), DFDT(LU)
         RAT1 = RATIO( RFLDIR(LU), TSTFIR(LU) )
         RAT2 = RATIO( RFLDN(LU),  TSTFDN(LU) )
         RAT3 = RATIO(  FLUP(LU),  TSTFUP(LU) )
         RAT4 = RATIO(  DFDT(LU),  TSTDFD(LU) )
!         WRITE( *,'(11X,4( ''    ('',F9.4,'')''))')
!         WRITE( *,'(11X,4( ''   ('',G11.5,'')''))')
         WRITE( *,'(11X,4(''  ('',F11.5,'')''))') &
     &          RAT1, RAT2, RAT3, RAT4

         IF( BADRAT(RAT1) .AND. ABS(RFLDIR(LU)).GT.FNOISE &
     &      .AND. TSTFIR(LU) .NE. 0. ) &
     &        NUMBAD = NUMBAD+1
         IF( BADRAT(RAT2) .AND. ABS(RFLDN(LU)).GT.FNOISE &
     &      .AND. TSTFDN(LU) .NE. 0. ) &
     &        NUMBAD = NUMBAD+1
         IF( BADRAT(RAT3) .AND. ABS(FLUP(LU)).GT.FNOISE &
     &      .AND. TSTFUP(LU) .NE. 0. ) &
     &        NUMBAD = NUMBAD+1
         IF( BADRAT(RAT4) .AND. ABS(DFDT(LU)).GT.FNOISE &
     &      .AND. TSTDFD(LU) .NE. 0. ) &
     &        NUMBAD = NUMBAD+1


10    CONTINUE


      IF ( ONLYFL )  GO TO 100


!                                       ** Print intensities

      IF ( NPHI.GT.8 ) CALL ERRMSG &
     &      ( 'PRTFIN--intensity FORMATs inadequate',.FALSE.)

      UMAX = 0.0
      DO 36  LU = 1, NTAU
         DO 35  IU = 1, NUMU
            DO 34  J = 1, NPHI
               UMAX = MAX( UMAX, TSTUU(LU,IU,J) )
 34         CONTINUE
 35      CONTINUE
 36   CONTINUE
      UNOISE = 1.E-6 * UMAX
      IF( UMAX.LE.0.0 )  CALL ERRMSG &
     &     ( 'PRTFIN--all intensities zero or negative',.FALSE.)
      IF( UNOISE.LE.0.0 ) CALL ERRMSG &
     &     ( 'PRTFIN--all intensities near underflowing',.FALSE.)

      WRITE( *,'(//,A,//,A,/,A,/,A,8(F10.1,4X))' ) &
     &            ' ********  I N T E N S I T I E S  *********', &
     &            '             Polar   Azimuthal Angles (Degrees)', &
     &            '   Optical   Angle', &
     &            '     Depth  Cosine', ( PHI(J), J = 1, NPHI )

      DO 60  LU = 1, NTAU

         DO 50  IU = 1, NUMU

!            IF( IU.EQ.1 ) WRITE( *,'(/,0P,F10.3,F8.3,1P,8E14.4)')
            IF( IU.EQ.1 ) WRITE( *,'(/,0P,F10.3,F8.3,1P,8E16.5)') &
     &          UTAU(LU), UMU(IU), ( UU( IU,LU,J ), J = 1, NPHI )

!            IF( IU.GT.1 ) WRITE( *,'(10X,0P,F8.3, 1P,8E14.4)')
            IF( IU.GT.1 ) WRITE( *,'(10X,0P,F8.3, 1P,8E16.5)') &
     &                    UMU(IU), ( UU( IU,LU,J ), J = 1, NPHI )

            DO 40  J = 1, NPHI
               RATV(J) = RATIO( UU(IU,LU,J), TSTUU(LU,IU,J) )
               IF( BADRAT(RATV(J)) .AND. ABS(UU(IU,LU,J)).GT.UNOISE ) &
     &                  NUMBAD = NUMBAD + 1
   40       CONTINUE

!            WRITE( *,'(18X, 8(:,''   ('',F9.4,'')''))')
            WRITE( *,'(18X, 8(:,''   ('',F11.5,'')''))') &
     &           ( RATV(J), J = 1, NPHI )

   50    CONTINUE
   60 CONTINUE

  100 CONTINUE
      IF( NUMBAD.GT.0 ) THEN
          WRITE( *,300)  ' ====  ', NUMBAD, &
     &    '  SERIOUSLY NON-UNIT RATIOS    ===='
      ELSE
          NPASS = NPASS+1
      ENDIF
      NTEST = NTEST+1
      RETURN

300   FORMAT( //,1X,45('='),/,A,I4,A,/,1X,45('=') )
      ENDsubroutine PRTFIN


end module Disotestaux  
!===============================================================================

program Hshmtest

  use Disotest_vars
  use Mod_Gdrtes, only: Kreal, Kint
  use Mod_Hshm, only: Nm, Ng, Nh, Lup, Ldn, Numu1=>Numu, Nphi1=>Nphi, Umu1=>Umu, Phi1=>Phi, &
    Hshminit, Hshmfin, Hshm
  use Disotestaux, only: Getmom, PRTFIN, TSTFIR, TSTFDN, TSTFUP, TSTDFD, TSTUU, Mxmu, Mxphi, Mxtau

  implicit none 

  !logical::  DOPROB(17)
  integer(Kint):: ICAS, NTEST, NPASS, NPROB, Lev
  real(Kreal),parameter :: PI = 2.*ASIN(1.0)
  real(Kreal):: Cpu, Gs(0:0)

  real(Kreal), allocatable:: Rad(:,:,:)

  ACCUR = 0.0

  if (DOPROB(1)) then

  !c **********************************************************************
  !c ****  Test Problem 1:  Isotropic Scattering                       ****
  !c ****  (Compare to Ref. VH1, Table 12)                             ****
  !c **********************************************************************

    USRTAU    = .TRUE.
    USRANG    = .TRUE.
    LAMBER    = .TRUE.
    PLANK     = .FALSE.
    ONLYFL    = .FALSE.
    DO_PSEUDO_SPHERE = .FALSE.
    DELTAMPLUS = .FALSE.

    NSTR = 128; IF(MOD(NSTR,2).NE.0) NSTR = NSTR+1;
    NLYR = 1
    NMOM = NSTR 
    NTAU      = 2; IF(.NOT.USRTAU) NTAU = NLYR + 1
    NUMU      = 6; IF(.NOT.USRANG) NUMU = NSTR
    NPHI      = 1; 
    IBCND     = 0

    ! Initialize HSHM parameters
    Nm = NSTR
    Ng = NMOM
    Nh = 1
    Lup = -Nstr/2
    Ldn = -Nstr/2
    !Numu = NUMU
    !Nphi = NPHI
    !Umu = UMU
    !Phi = PHI


    do ICAS = 1, 3

      if (ICAS.eq.1) then
  
        call allocate_disort_allocatable_arrays(NLYR, NMOM, NSTR, NUMU, NPHI, NTAU)

        UMU0      = 0.1;  PHI0      = 0.0
        UMU( 1 )  = -1.0; UMU( 2 )  = -0.5; UMU( 3 )  = -0.1
        UMU( 4 )  =  0.1; UMU( 5 )  =  0.5; UMU( 6 )  =  1.0
        PHI( 1 )  = 0.0
        ALBEDO    = 0.0; Gs(0)     = ALBEdO/PI
        UTAU( 1 ) = 0.0; UTAU( 2 )  = 0.03125
        CALL  GETMOM( 1, 0.0, NMOM, PMOM )
        DTAUC( 1 ) = UTAU( 2 ); SSALB( 1 ) = 0.2
        FBEAM      = PI / UMU0; FISOT      = 0.0

      ELSE IF ( ICAS.EQ.2 ) THEN

        call allocate_disort_allocatable_arrays( NLYR, NMOM, NSTR, NUMU, NPHI, NTAU )

        UMU0      = 0.1;  PHI0      = 0.0
        UMU( 1 )  = -1.0; UMU( 2 )  = -0.5; UMU( 3 )  = -0.1
        UMU( 4 )  =  0.1; UMU( 5 )  =  0.5; UMU( 6 )  =  1.0
        PHI( 1 )  = 0.0
        ALBEDO    = 0.0
        UTAU( 1 ) = 0.0; UTAU( 2 )  = 0.03125
        CALL  GETMOM( 1, 0.0, NMOM, PMOM )
        DTAUC( 1 ) = UTAU( 2 ); SSALB( 1 ) = 1.0
        FBEAM      = PI / UMU0; FISOT      = 0.0

      ELSE IF ( ICAS.EQ.3 ) THEN

        call allocate_disort_allocatable_arrays( NLYR, NMOM, NSTR, NUMU, NPHI, NTAU )
  
        UMU0      = 0.1;  PHI0      = 0.0
        UMU( 1 )  = -1.0; UMU( 2 )  = -0.5; UMU( 3 )  = -0.1
        UMU( 4 )  =  0.1; UMU( 5 )  =  0.5; UMU( 6 )  =  1.0
        PHI( 1 )  = 0.0
        ALBEDO    = 0.0
        UTAU( 1 ) = 0.0; UTAU( 2 )  = 0.03125
        CALL  GETMOM( 1, 0.0, NMOM, PMOM )
        DTAUC( 1 ) = UTAU( 2 ); SSALB( 1 ) = 0.99
        FBEAM      = 0.0;       FISOT      = 1.0

      endif

      Numu1 = NUMU
      Nphi1 = NPHI
      Umu1 = UMU
      Phi1 = PHI
      call Hshminit(.true.)

      allocate(Rad(Numu1,Nphi1,0:Nlyr))

      call Hshm(Nlyr=NLYR, Od0=DTAUC, Ssa0=SSALB, Pf=PMOM, &
      & I0=FBEAM, Mu0=UMU0, T=TEMPER, Tsurf=0.0, GS=Gs, &
      & Thermal=PLANK, Deltam=.false., Wnumlo=0.0, Wnumhi=0.0, &
      & Beam=RFLDIR, Fisot=FISOT, Rad=Rad, Fup=FLUP, Fdn=RFLDN, Act=UAVG, Crt=ACCUR, Cpu=Cpu) 
      ! //TODO:  conversion may be needed for some of the arguments, e.g., I0, GS, Beam, Fdn, Act.
      RFLDIR = RFLDIR * UMU0
      do Lev = 0, Nlyr
        UU(1:Numu1,Lev+1,1:Nphi1) = Rad(1:Numu1,1:Nphi1,Lev)
      enddo
      !DFDT = UAVG / (SSAlB(1) * 2 * PI)
      DFDT = UAVG * (1.0 - SSALB(1))

      NPROB = 1
      CALL PRTFIN( UTAU, NTAU, UMU, NUMU, PHI, NPHI, NTAU,            &
                 NUMU, ONLYFL, RFLDIR, RFLDN, FLUP, DFDT, UU,       &
                 TSTFIR(1,ICAS,NPROB), TSTFDN(1,ICAS,NPROB),        &
                 TSTFUP(1,ICAS,NPROB), TSTDFD(1,ICAS,NPROB),        &
                 TSTUU(1,1,1,ICAS,NPROB), MXTAU, MXMU, MXPHI,       &
                 NTEST, NPASS )

      deallocate(Rad)
      call Hshmfin()
      call deallocate_disort_allocatable_arrays()
    
    enddo

  endif

end program Hshmtest