MODULE diahth
   !!======================================================================
   !!                       ***  MODULE  diahth  ***
   !! Ocean diagnostics: thermocline and 20 degree depth
   !!======================================================================
   !! History :  OPA  !  1994-09  (J.-P. Boulanger)  Original code
   !!                 !  1996-11  (E. Guilyardi)  OPA8 
   !!                 !  1997-08  (G. Madec)  optimization
   !!                 !  1999-07  (E. Guilyardi)  hd28 + heat content 
   !!   NEMO     1.0  !  2002-06  (G. Madec)  F90: Free form and module
   !!            3.2  !  2009-07  (S. Masson) hc300 bugfix + cleaning + add new diag
   !!   NEMO     3.4.1|  2023-10  (D. Yang) Add new variables: hd14,hd17,t300,s300
   !!----------------------------------------------------------------------
   !!   dia_hth      : Compute varius diagnostics associated with the mixed layer
   !!----------------------------------------------------------------------
   USE oce             ! ocean dynamics and tracers
   USE dom_oce         ! ocean space and time domain
   USE phycst          ! physical constants
   !
   USE in_out_manager  ! I/O manager
   USE lib_mpp         ! MPP library
   USE iom             ! I/O library
   USE timing          ! preformance summary
   !
   USE eosbn2, ONLY: eos_pt_from_ct, ln_teos10


   IMPLICIT NONE
   PRIVATE

   PUBLIC   dia_hth       ! routine called by step.F90
   !PUBLIC   dia_hth_alloc ! routine called by nemogcm.F90

   LOGICAL, SAVE  ::   l_hth     !: thermocline-20d depths flag

   !! * Substitutions
#  include "do_loop_substitute.h90"
#  include "domzgr_substitute.h90"
#  include "single_precision_substitute.h90"
   !!----------------------------------------------------------------------
   !! NEMO/OCE 4.0 , NEMO Consortium (2018)
   !! $Id: diahth.F90 15234 2021-09-08 14:07:02Z clem $ 
   !! Software governed by the CeCILL license (see ./LICENSE)
   !!----------------------------------------------------------------------
CONTAINS

   !FUNCTION dia_hth_alloc()
   !   !!---------------------------------------------------------------------
   !   INTEGER :: dia_hth_alloc
   !   !!---------------------------------------------------------------------
   !
   !   ! rjs000: not needed anymore.
   !   !ALLOCATE( hth(jpi,jpj), STAT=dia_hth_alloc )
   !
   !   CALL mpp_sum ( 'diahth', dia_hth_alloc )
   !   IF(dia_hth_alloc /= 0)   CALL ctl_stop( 'STOP', 'dia_hth_alloc: failed to allocate arrays.' )
   !
   !END FUNCTION dia_hth_alloc


   SUBROUTINE dia_hth( kt, Kmm )
      !!---------------------------------------------------------------------
      !!                  ***  ROUTINE dia_hth  ***
      !!
      !! ** Purpose : Computes
      !!      the mixing layer depth (turbocline): avt = 5.e-4
      !!      the depth of strongest vertical temperature gradient
      !!      the mixed layer depth with density     criteria: rho = rho(10m or surf) + 0.03(or 0.01)
      !!      the mixed layer depth with temperature criteria: abs( tn - tn(10m) ) = 0.2       
      !!      the top of the thermochine: tn = tn(10m) - ztem2 
      !!      the pycnocline depth with density criteria equivalent to a temperature variation 
      !!                rho = rho10m + (dr/dT)(T,S,10m)*(-0.2 degC) 
      !!      the barrier layer thickness
      !!      the maximal verical inversion of temperature and its depth max( 0, max of tn - tn(10m) )
      !!      the depth of the 20 degree isotherm (linear interpolation)
      !!      the depth of the 28 degree isotherm (linear interpolation)
      !!      the heat content of first 300 m
      !!
      !! ** Method : 
      !!-------------------------------------------------------------------
      INTEGER, INTENT( in ) ::   kt      ! ocean time-step index
      INTEGER, INTENT( in ) ::   Kmm     ! ocean time level index
      !!
      INTEGER                      ::   ji, jj, jk            ! dummy loop arguments
      REAL(wp)                     ::   zrho3 = 0.03_wp       ! density     criterion for mixed layer depth
      REAL(wp)                     ::   zrho1 = 0.01_wp       ! density     criterion for mixed layer depth
      REAL(wp)                     ::   ztem2 = 0.2_wp        ! temperature criterion for mixed layer depth
      REAL(wp)                     ::   zztmp, zzdep          ! temporary scalars inside do loop
      REAL(wp)                     ::   zu, zv, zw, zut, zvt  ! temporary workspace
      REAL(wp), DIMENSION(jpi,jpj) ::   zabs2      ! MLD: abs( tn - tn(10m) ) = ztem2 
      REAL(wp), DIMENSION(jpi,jpj) ::   ztm2       ! Top of thermocline: tn = tn(10m) - ztem2     
      REAL(wp), DIMENSION(jpi,jpj) ::   zrho10_3   ! MLD: rho = rho10m + zrho3      
      REAL(wp), DIMENSION(jpi,jpj) ::   zpycn      ! pycnocline: rho = rho10m + (dr/dT)(T,S,10m)*(-0.2 degC)
      REAL(wp), DIMENSION(jpi,jpj) ::   ztinv      ! max of temperature inversion
      REAL(wp), DIMENSION(jpi,jpj) ::   zdepinv    ! depth of temperature inversion
      REAL(wp), DIMENSION(jpi,jpj) ::   zrho0_3    ! MLD rho = rho(surf) = 0.03
      REAL(wp), DIMENSION(jpi,jpj) ::   zrho0_1    ! MLD rho = rho(surf) = 0.01
      REAL(wp), DIMENSION(jpi,jpj) ::   zmaxdzT    ! max of dT/dz
      REAL(wp), DIMENSION(jpi,jpj) ::   zdelr      ! delta rho equivalent to deltaT = 0.2
      REAL(wp), DIMENSION(jpi,jpj) ::   zr1_wch    ! inverse of water column height [m-1]
      REAL(wp), DIMENSION(jpi,jpj,jpk) :: ztpot    ! potential temperature
      REAL(wp), DIMENSION(jpi,jpj) ::   zvar       ! temporary 2d variable
      REAL(wp), DIMENSION(jpi,jpj,4) :: zvar4      ! temporary 3d variable with 4 vertical levels
      REAL(wp), DIMENSION(jpi,jpj) ::   hth        ! depth of the max vertical temperature gradient [m]
      CHARACTER(len=20)            ::   zname      ! name of diagnostic for prognostic ts variables
      !!----------------------------------------------------------------------
      IF( ln_timing )   CALL timing_start('dia_hth')

      IF( kt == nit000 ) THEN
         !
         l_hth = iom_use( 'mlddzt'   ) .OR. iom_use( 'mldr0_3'  ) .OR. iom_use( 'mldr0_1'  )    .OR.  & 
            &    iom_use( 'mld_dt02' ) .OR. iom_use( 'topthdep' ) .OR. iom_use( 'mldr10_3' )    .OR.  &    
            &    iom_use( '20d'      ) .OR. iom_use( '26d'      ) .OR. iom_use( '28d'      )    .OR.  &    
            &    iom_use( '14d'      ) .OR. iom_use( '17d'      ) .OR. iom_use( 't300'     )    .OR. iom_use( 's300' ) .OR.  &    
            &    iom_use( '17d_pot'  ) .OR. iom_use( '20d_pot'  )                               .OR.  & 
            &    iom_use( 'tAt200_pot').OR. iom_use( 'tAt200'   )                               .OR.  &
            &    iom_use( 'chcint'   ) .OR. iom_use( 'pfscint'  ) .OR. iom_use( 'phcint'   )    .OR. iom_use( 'scint' )      .OR. & 
            &    iom_use( 't300_pot' ) .OR. iom_use( 't700_pot' ) .OR. iom_use( 't2000_pot' )   .OR. iom_use( 'tall_pot' )   .OR. &
            &    iom_use( 'hc300'    ) .OR. iom_use( 'hc700'    ) .OR. iom_use( 'hc2000'   )    .OR.  &    
            &    iom_use( 'pycndep'  ) .OR. iom_use( 'tinv'     ) .OR. iom_use( 'depti'    )
         !
         !                                      ! allocate dia_hth array
         IF( l_hth ) THEN 
            !IF( dia_hth_alloc() /= 0 )   CALL ctl_stop( 'STOP', 'dia_hth : unable to allocate standard arrays' )
            IF(lwp) WRITE(numout,*)
            IF(lwp) WRITE(numout,*) 'dia_hth : diagnostics of the thermocline depth'
            IF(lwp) WRITE(numout,*) '~~~~~~~ '
            IF(lwp) WRITE(numout,*)
         ENDIF
      ENDIF

      IF( l_hth ) THEN
         !
         ! initialization
         ztinv  (:,:) = 0._wp  
         zdepinv(:,:) = 0._wp  
         zmaxdzT(:,:) = 0._wp  
         zr1_wch(:,:) = 0._wp
         ztpot(:,:,:)  = 0._wp
         IF( iom_use( 'mlddzt' ) .OR. iom_use( 'mld_dt02' ) .OR. iom_use( 'topthdep' )   &
            &                    .OR. iom_use( 'mldr10_3' ) .OR. iom_use( 'pycndep'  ) ) THEN
            DO_2D( 1, 1, 1, 1 )
               zztmp = gdepw(ji,jj,mbkt(ji,jj)+1,Kmm) 
               hth     (ji,jj) = zztmp
               zabs2   (ji,jj) = zztmp
               ztm2    (ji,jj) = zztmp
               zrho10_3(ji,jj) = zztmp
               zpycn   (ji,jj) = zztmp
            END_2D
         ENDIF
         IF( iom_use( 'mldr0_3' ) .OR. iom_use( 'mldr0_1' ) ) THEN
            IF( nla10 > 1 ) THEN 
               DO_2D( 1, 1, 1, 1 )
                  zztmp = gdepw(ji,jj,mbkt(ji,jj)+1,Kmm) 
                  zrho0_3(ji,jj) = zztmp
                  zrho0_1(ji,jj) = zztmp
               END_2D
            ENDIF
         ENDIF
     
         IF( iom_use( 'mlddzt' ) .OR. iom_use( 'mldr0_3' ) .OR. iom_use( 'mldr0_1' ) ) THEN
            ! ------------------------------------------------------------- !
            ! thermocline depth: strongest vertical gradient of temperature !
            ! turbocline depth (mixing layer depth): avt = zavt5            !
            ! MLD: rho = rho(1) + zrho3                                     !
            ! MLD: rho = rho(1) + zrho1                                     !
            ! ------------------------------------------------------------- !
            DO_3DS( 1, 1, 1, 1, jpkm1, 2, -1 )   ! loop from bottom to 2
               !
               zzdep = gdepw(ji,jj,jk,Kmm)
               zztmp = ( ts(ji,jj,jk-1,jp_tem,Kmm) - ts(ji,jj,jk,jp_tem,Kmm) ) &
                      & / zzdep * tmask(ji,jj,jk)   ! vertical gradient of temperature (dT/dz)
               zzdep = zzdep * tmask(ji,jj,1)

               IF( zztmp > zmaxdzT(ji,jj) ) THEN                        
                   zmaxdzT(ji,jj) = zztmp   
                   hth    (ji,jj) = zzdep                ! max and depth of dT/dz
               ENDIF
         
               IF( nla10 > 1 ) THEN 
                  zztmp = rhop(ji,jj,jk) - rhop(ji,jj,1)                       ! delta rho(1)
                  IF( zztmp > zrho3 )   zrho0_3(ji,jj) = zzdep                ! > 0.03
                  IF( zztmp > zrho1 )   zrho0_1(ji,jj) = zzdep                ! > 0.01
               ENDIF
            END_3D
         
            CALL iom_put( 'mlddzt', hth )            ! depth of the thermocline
            IF( nla10 > 1 ) THEN 
               CALL iom_put( 'mldr0_3', zrho0_3 )   ! MLD delta rho(surf) = 0.03
               CALL iom_put( 'mldr0_1', zrho0_1 )   ! MLD delta rho(surf) = 0.01
            ENDIF
            !
         ENDIF
         !
         IF(  iom_use( 'mld_dt02' ) .OR. iom_use( 'topthdep' ) .OR. iom_use( 'mldr10_3' ) .OR.  &    
            &  iom_use( 'pycndep' ) .OR. iom_use( 'tinv'     ) .OR. iom_use( 'depti'    )  ) THEN
            !
            ! Preliminary computation
            ! computation of zdelr = (dr/dT)(T,S,10m)*(-0.2 degC)
            DO_2D( 1, 1, 1, 1 )
               IF( tmask(ji,jj,nla10) == 1. ) THEN
                  zu  =  1779.50 + 11.250 * ts(ji,jj,nla10,jp_tem,Kmm) - 3.80   * ts(ji,jj,nla10,jp_sal,Kmm)  &
                     &           - 0.0745 * ts(ji,jj,nla10,jp_tem,Kmm) * ts(ji,jj,nla10,jp_tem,Kmm)   &
                     &           - 0.0100 * ts(ji,jj,nla10,jp_tem,Kmm) * ts(ji,jj,nla10,jp_sal,Kmm)
                  zv  =  5891.00 + 38.000 * ts(ji,jj,nla10,jp_tem,Kmm) + 3.00   * ts(ji,jj,nla10,jp_sal,Kmm)  &
                     &           - 0.3750 * ts(ji,jj,nla10,jp_tem,Kmm) * ts(ji,jj,nla10,jp_tem,Kmm)
                  zut =    11.25 -  0.149 * ts(ji,jj,nla10,jp_tem,Kmm) - 0.01   * ts(ji,jj,nla10,jp_sal,Kmm)
                  zvt =    38.00 -  0.750 * ts(ji,jj,nla10,jp_tem,Kmm)
                  zw  = (zu + 0.698*zv) * (zu + 0.698*zv)
                  zdelr(ji,jj) = ztem2 * (1000.*(zut*zv - zvt*zu)/zw)
               ELSE
                  zdelr(ji,jj) = 0._wp
               ENDIF
            END_2D
            !
            ! ------------------------------------------------------------- !
            ! MLD: abs( tn - tn(10m) ) = ztem2                              !
            ! Top of thermocline: tn = tn(10m) - ztem2                      !
            ! MLD: rho = rho10m + zrho3                                     !
            ! pycnocline: rho = rho10m + (dr/dT)(T,S,10m)*(-0.2 degC)       !
            ! temperature inversion: max( 0, max of tn - tn(10m) )          !
            ! depth of temperature inversion                                !
            ! ------------------------------------------------------------- !
            DO_3DS( 1, 1, 1, 1, jpkm1, nlb10, -1 )   ! loop from bottom to nlb10
               !
               zzdep = gdepw(ji,jj,jk,Kmm) * tmask(ji,jj,1)
               !
               zztmp = ts(ji,jj,nla10,jp_tem,Kmm) - ts(ji,jj,jk,jp_tem,Kmm)  ! - delta T(10m)
               IF( ABS(zztmp) > ztem2 )      zabs2   (ji,jj) = zzdep   ! abs > 0.2
               IF(     zztmp  > ztem2 )      ztm2    (ji,jj) = zzdep   ! > 0.2
               zztmp = -zztmp                                          ! delta T(10m)
               IF( zztmp >  ztinv(ji,jj) ) THEN                        ! temperature inversion
                  ztinv(ji,jj) = zztmp   
                  zdepinv (ji,jj) = zzdep   ! max value and depth
               ENDIF

               zztmp = rhop(ji,jj,jk) - rhop(ji,jj,nla10)              ! delta rho(10m)
               IF( zztmp > zrho3        )    zrho10_3(ji,jj) = zzdep   ! > 0.03
               IF( zztmp > zdelr(ji,jj) )    zpycn   (ji,jj) = zzdep   ! > equi. delta T(10m) - 0.2
               !
            END_3D

            CALL iom_put( 'mld_dt02', zabs2    )   ! MLD abs(delta t) - 0.2
            CALL iom_put( 'topthdep', ztm2     )   ! T(10) - 0.2
            CALL iom_put( 'mldr10_3', zrho10_3 )   ! MLD delta rho(10m) = 0.03
            CALL iom_put( 'pycndep' , zpycn    )   ! MLD delta rho equi. delta T(10m) = 0.2
            CALL iom_put( 'tinv'    , ztinv    )   ! max. temp. inv. (t10 ref) 
            CALL iom_put( 'depti'   , zdepinv  )   ! depth of max. temp. inv. (t10 ref) 
            !
         ENDIF

         ! ---------------------- !
         !  Potential temperature !
         ! ---------------------- !
         IF( ln_teos10 ) THEN        ! ! potential temperature (TEOS-10 case)
            IF(  iom_use( '17d_pot') .OR. iom_use( '20d_pot')  .OR.   &
               & iom_use( 't300_pot') .OR. iom_use( 't700_pot' ) .OR. iom_use( 't2000_pot' ) .OR. iom_use( 'tall_pot' ) .OR. &
               & iom_use( 'tAt200_pot') .OR. iom_use( 'phcint' ) ) THEN 
               DO jk = 1, jpkm1
                  ztpot(:,:,jk) = eos_pt_from_ct( CASTSP(ts(:,:,jk,jp_tem,Kmm)), CASTSP(ts(:,:,jk,jp_sal,Kmm)) )
               END DO
            ENDIF
         ENDIF

 
         ! ------------------------------- !
         !  Depth of 20C/26C/28C isotherm  !
         ! ------------------------------- !
         ! potential or conservative depending on ln_teos10
         IF( iom_use ('20d') ) THEN  ! depth of the 20 isotherm
            ztem2 = 20.
            CALL dia_hth_dep( Kmm, ztem2, ts(:,:,:,jp_tem,Kmm), zvar )
            CALL iom_put( '20d', zvar )
         ENDIF
         !
         IF( iom_use ('26d') ) THEN  ! depth of the 26 isotherm
            ztem2 = 26.
            CALL dia_hth_dep( Kmm, ztem2, ts(:,:,:,jp_tem,Kmm), zvar )
            CALL iom_put( '26d', zvar )
         ENDIF
         !
         IF( iom_use ('28d') ) THEN  ! depth of the 28 isotherm
            ztem2 = 28.
            CALL dia_hth_dep( Kmm, ztem2, ts(:,:,:,jp_tem,Kmm), zvar )
            CALL iom_put( '28d', zvar )
         ENDIF
         !
         IF( iom_use ('14d') ) THEN  ! depth of the 14 isotherm
            ztem2 = 14.
            CALL dia_hth_dep( Kmm, ztem2, ts(:,:,:,jp_tem,Kmm), zvar )
            CALL iom_put( '14d', zvar )
         ENDIF
         !
         IF( iom_use ('17d') ) THEN  ! depth of the 17 isotherm
            ztem2 = 17.
            CALL dia_hth_dep( Kmm, ztem2, ts(:,:,:,jp_tem,Kmm), zvar )
            CALL iom_put( '17d', zvar )
         ENDIF
         !
         ! potential temperature (TEOS-10 case)
         IF( ln_teos10 ) THEN
            IF( iom_use ('17d_pot') ) THEN  ! depth of the 17 isotherm (potential)
               ztem2 = 17.
               CALL dia_hth_dep( Kmm, ztem2, ztpot(:,:,:), zvar )
               CALL iom_put( '17d_pot', zvar )
            ENDIF
            IF( iom_use ('20d_pot') ) THEN  ! depth of the 20 isotherm (potential)
               ztem2 = 20.
               CALL dia_hth_dep( Kmm, ztem2, ztpot(:,:,:), zvar )
               CALL iom_put( '20d_pot', zvar )
            ENDIF
 
         ENDIF
         !

         ! --------------------------------------------- !
         ! Temperature at 200m                           !
         ! --------------------------------------------- !
         IF( iom_use ('tAt200') ) THEN
            zzdep = 200.
            zvar(:,:) = 1.e+20_wp  ! GS could delete this line
            CALL dia_hth_tem( Kmm, zzdep, ts(:,:,:,jp_tem,Kmm), zvar )
            CALL iom_put( 'tAt200', zvar )
         ENDIF
         !
         ! --------------------------------------------- !
         ! Potential temperature at 200m                 !
         ! --------------------------------------------- !
         IF( iom_use ('tAt200_pot') ) THEN
            zzdep = 200.
            zvar(:,:) = 1.e+20_wp  ! GS could delete this line
            CALL dia_hth_tem( Kmm, zzdep, ztpot(:,:,:), zvar )
            CALL iom_put( 'tAt200_pot', zvar )
         ENDIF
         ! ------------------------------------ !
         !  Average temperature of first 300 m  !
         ! ------------------------------------ !
         IF( iom_use ('t300') ) THEN
            zzdep = 300.
            CALL dia_hth_htc( Kmm, zzdep, ts(:,:,:,jp_tem,Kmm), zvar, zr1_wch )
            CALL iom_put( 't300', zvar * zr1_wch )  ! vertically integrated temperature divided by depth
         ENDIF
         !
         ! ---------------------------------------------- !
         !  Average potential temperature of first 300 m  !
         ! ---------------------------------------------- !
         IF( iom_use ('t300_pot') ) THEN
            zzdep = 300.
            CALL dia_hth_htc( Kmm, zzdep, ztpot(:,:,:), zvar, zr1_wch )
            CALL iom_put( 't300_pot', zvar * zr1_wch )  ! vertically integrated temperature divided by depth
         ENDIF
         !
         ! ------------------------------------ !
         !  Average salinity of first 300 m     !
         ! ------------------------------------ !
         IF( iom_use ('s300') ) THEN
            zzdep = 300.
            CALL dia_hth_htc( Kmm, zzdep, ts(:,:,:,jp_sal,Kmm), zvar, zr1_wch )
            CALL iom_put( 's300', zvar * zr1_wch )  ! vertically integrated salinity divided by depth
         ENDIF
         !
         ! ----------------------------- !
         !  Heat content of first 300 m  !
         ! ----------------------------- !
         IF( iom_use ('hc300') ) THEN  
            zzdep = 300.
            CALL dia_hth_htc( Kmm, zzdep, ts(:,:,:,jp_tem,Kmm), zvar, zr1_wch )
            CALL iom_put( 'hc300', rho0_rcp * zvar )  ! vertically integrated heat content (J/m2)
         ENDIF
         !
         ! ---------------------------------------------- !
         !  Average potential temperature of first 700 m  !
         ! ---------------------------------------------- !
         IF( iom_use ('t700_pot') ) THEN
            zzdep = 700.
            CALL dia_hth_htc( Kmm, zzdep, ztpot(:,:,:), zvar, zr1_wch )
            CALL iom_put( 't700_pot', zvar * zr1_wch )  ! vertically integrated temperature divided by depth
         ENDIF
         !
         ! ----------------------------- !
         !  Heat content of first 700 m  !
         ! ----------------------------- !
         IF( iom_use ('hc700') ) THEN  
            zzdep = 700.
            CALL dia_hth_htc( Kmm, zzdep, ts(:,:,:,jp_tem,Kmm), zvar, zr1_wch )
            CALL iom_put( 'hc700', rho0_rcp * zvar )  ! vertically integrated heat content (J/m2)
         ENDIF
         !
         ! ---------------------------------------------- !
         !  Average potential temperature of first 2000 m !
         ! ---------------------------------------------- !
         IF( iom_use ('t2000_pot') ) THEN
            zzdep = 2000.
            CALL dia_hth_htc( Kmm, zzdep, ztpot(:,:,:), zvar, zr1_wch )
            CALL iom_put( 't2000_pot', zvar * zr1_wch )  ! vertically integrated temperature divided by depth
         ENDIF
         ! -------------------------------------------------------------------- !
         !  Vertically averaged potential temperature over the full water column!
         ! -------------------------------------------------------------------- !
         IF( iom_use ('tall_pot') ) THEN
            zzdep = 9999999. ! target depth exceeds deepest (known) ocean point
            CALL dia_hth_htc( Kmm, zzdep, ztpot(:,:,:), zvar, zr1_wch )
            CALL iom_put( 'tall_pot', zvar * zr1_wch )  ! vertically integrated temperature divided by depth
         ENDIF
         !
         ! ----------------------------- !
         !  Heat content of first 2000 m !
         ! ----------------------------- !
         IF( iom_use ('hc2000') ) THEN  
            zzdep = 2000.
            CALL dia_hth_htc( Kmm, zzdep, ts(:,:,:,jp_tem,Kmm), zvar, zr1_wch )
            CALL iom_put( 'hc2000', rho0_rcp * zvar )  ! vertically integrated heat content (J/m2)
         ENDIF
         !
         ! ------------------- !
         !  oplayer4 variables !
         ! ------------------- !
         IF( iom_use('chcint') .OR. iom_use('pfscint') .OR. iom_use('phcint') .OR. iom_use('scint') ) THEN
            IF( ln_teos10 ) THEN
               zname = 'chcint'
            ELSE
               zname = 'phcint'
            ENDIF
            IF( iom_use(zname) ) THEN
               zzdep = 303.0_wp * grav * rho0 * 1.0e-4_wp  ! depth of integration for oplayer4 variables (303 dbar) converted to pressure (m)
               CALL dia_hth_htc( Kmm, zzdep, ts(:,:,:,jp_tem,Kmm), zvar4(:,:,1), zr1_wch )
               zzdep = 707.0_wp * grav * rho0 * 1.0e-4_wp
               CALL dia_hth_htc( Kmm, zzdep, ts(:,:,:,jp_tem,Kmm), zvar4(:,:,2), zr1_wch )
               zzdep = 2025.0_wp * grav * rho0 * 1.0e-4_wp
               CALL dia_hth_htc( Kmm, zzdep, ts(:,:,:,jp_tem,Kmm), zvar4(:,:,3), zr1_wch )
               zzdep = 10000.0_wp * grav * rho0 * 1.0e-4_wp
               CALL dia_hth_htc( Kmm, zzdep, ts(:,:,:,jp_tem,Kmm), zvar4(:,:,4), zr1_wch )
               zvar4(:,:,4) = zvar4(:,:,4) - zvar4(:,:,3)  ! Integral between 2025 and bottom
               zvar4(:,:,3) = zvar4(:,:,3) - zvar4(:,:,2)  ! Integral between 707 and 2025 dbar
               zvar4(:,:,2) = zvar4(:,:,2) - zvar4(:,:,1)  ! Integral between 303 and 707 dbar
               CALL iom_put( zname, rho0_rcp * zvar4 )  ! heat content of four layers [J/m2]
            ENDIF

            IF( ln_teos10 ) THEN
               zname = 'pfscint'
            ELSE
               zname = 'scint'
            ENDIF
            IF( iom_use(zname) ) THEN
               zzdep = 303.0_wp * grav * rho0 * 1.0e-4_wp  ! depth of integration for oplayer4 variables (303 dbar) converted to pressure (m)
               CALL dia_hth_htc( Kmm, zzdep, ts(:,:,:,jp_sal,Kmm), zvar4(:,:,1), zr1_wch )
               zzdep = 707.0_wp * grav * rho0 * 1.0e-4_wp
               CALL dia_hth_htc( Kmm, zzdep, ts(:,:,:,jp_sal,Kmm), zvar4(:,:,2), zr1_wch )
               zzdep = 2025.0_wp * grav * rho0 * 1.0e-4_wp
               CALL dia_hth_htc( Kmm, zzdep, ts(:,:,:,jp_sal,Kmm), zvar4(:,:,3), zr1_wch )
               zzdep = 10000.0_wp * grav * rho0 * 1.0e-4_wp
               CALL dia_hth_htc( Kmm, zzdep, ts(:,:,:,jp_sal,Kmm), zvar4(:,:,4), zr1_wch )
               zvar4(:,:,4) = zvar4(:,:,4) - zvar4(:,:,3)  ! Integral between 2025 and bottom
               zvar4(:,:,3) = zvar4(:,:,3) - zvar4(:,:,2)  ! Integral between 707 and 2025 dbar
               zvar4(:,:,2) = zvar4(:,:,2) - zvar4(:,:,1)  ! Integral between 303 and 707 dbar
               CALL iom_put( zname, rho0 * 1.0e-3_wp * zvar4 )  ! Preformed or Practical Salinity of four layers [kg/m2]
            ENDIF
            
            IF( ln_teos10 .AND. iom_use('phcint') ) THEN
               zzdep = 303.0_wp * grav * rho0 * 1.0e-4_wp  ! depth of integration for oplayer4 variables (303 dbar) converted to pressure (m)
               CALL dia_hth_htc( Kmm, zzdep, ztpot, zvar4(:,:,1), zr1_wch )
               zzdep = 707.0_wp * grav * rho0 * 1.0e-4_wp
               CALL dia_hth_htc( Kmm, zzdep, ztpot, zvar4(:,:,2), zr1_wch )
               zzdep = 2025.0_wp * grav * rho0 * 1.0e-4_wp
               CALL dia_hth_htc( Kmm, zzdep, ztpot, zvar4(:,:,3), zr1_wch )
               zzdep = 10000.0_wp * grav * rho0 * 1.0e-4_wp
               CALL dia_hth_htc( Kmm, zzdep, ztpot, zvar4(:,:,4), zr1_wch )
               zvar4(:,:,4) = zvar4(:,:,4) - zvar4(:,:,3)  ! Integral between 2025 and bottom
               zvar4(:,:,3) = zvar4(:,:,3) - zvar4(:,:,2)  ! Integral between 707 and 2025 dbar
               zvar4(:,:,2) = zvar4(:,:,2) - zvar4(:,:,1)  ! Integral between 303 and 707 dbar
               CALL iom_put( 'phcint', rho0_rcp * zvar4 )  ! potential heat content of four layers [J/m2]
            ENDIF

         ENDIF
      ENDIF
      !
      IF( ln_timing )   CALL timing_stop('dia_hth')
      !
   END SUBROUTINE dia_hth

   SUBROUTINE dia_hth_dep( Kmm, ptem, pt, pdept )
      !
      INTEGER , INTENT(in) :: Kmm      ! ocean time level index
      REAL(wp), INTENT(in) :: ptem
      REAL(dp), DIMENSION(jpi,jpj,jpk), INTENT(in)  :: pt       ! potential or conservative temperature
      REAL(wp), DIMENSION(jpi,jpj),     INTENT(out) :: pdept
      !
      INTEGER  :: ji, jj, jk, iid
      REAL(wp) :: zztmp, zzdep
      INTEGER, DIMENSION(jpi,jpj) :: iktem
      
      ! --------------------------------------- !
      ! search deepest level above ptem         !
      ! --------------------------------------- !
      iktem(:,:) = 1
      DO_3D( 1, 1, 1, 1, 1, jpkm1 )   ! beware temperature is not always decreasing with depth => loop from top to bottom
         zztmp = ts(ji,jj,jk,jp_tem,Kmm)
         IF( zztmp >= ptem )   iktem(ji,jj) = jk
      END_3D

      ! ------------------------------- !
      !  Depth of ptem isotherm         !
      ! ------------------------------- !
      DO_2D( 1, 1, 1, 1 )
         !
         zzdep = gdepw(ji,jj,mbkt(ji,jj)+1,Kmm)       ! depth of the ocean bottom
         !
         iid = iktem(ji,jj)
         IF( iid /= 1 ) THEN 
             zztmp =     gdept(ji,jj,iid  ,Kmm)                             &       ! linear interpolation
               &  + (    gdept(ji,jj,iid+1,Kmm) - gdept(ji,jj,iid,Kmm) )    &
               &  * ( ptem * tmask(ji,jj,iid+1)  - pt(ji,jj,iid) )          &
               &  / ( pt(ji,jj,iid+1) - pt(ji,jj,iid) + (1.-tmask(ji,jj,1)) )
            pdept(ji,jj) = MIN( zztmp , zzdep) * tmask(ji,jj,1)                    ! bound by the ocean depth
         ELSE 
            pdept(ji,jj) = 0._wp
         ENDIF
      END_2D
      !
   END SUBROUTINE dia_hth_dep

   SUBROUTINE dia_hth_tem( Kmm, pdep, pt, ptemt )
      !
      ! Ocean temperature at pdept
      !
      INTEGER , INTENT(in) :: Kmm      ! ocean time level index
      REAL(wp), INTENT(in) :: pdep     ! depth
      REAL(dp), DIMENSION(jpi,jpj,jpk), INTENT(in)  :: pt       ! potential or conservative temperature
      REAL(wp), DIMENSION(jpi,jpj),     INTENT(out) :: ptemt    ! interpolated temperature at pdep
      !
      INTEGER  :: ji, jj, jk, iid
      REAL(wp) :: zztmp
      INTEGER, DIMENSION(jpi,jpj)                   :: ikdep

      ! ------------------------------------------- !
      ! search vertical level shallower than pdep   !
      ! ------------------------------------------- !
      ikdep(:,:) = 1
      DO_3D( 1, 1, 1, 1, 1, jpkm1 )
         zztmp = gdept(ji,jj,jk,Kmm)
         IF ( zztmp <= pdep )   ikdep(ji,jj) = jk
      END_3D

      ! ------------------- !
      ! temperature at pdep !
      ! ------------------- !
      DO_2D( 1, 1, 1, 1 )
         iid = ikdep(ji,jj)
         !
         ! linear interpolation of ptempt at zdep
         zztmp =   pt(ji,jj,iid  )                                          &       ! linear interpolation
            &  + ( pt(ji,jj,iid+1) - pt(ji,jj,iid) )                        &
            &  * ( pdep                   - gdept(ji,jj,iid,Kmm) )          &
            &  / ( gdept(ji,jj,iid+1,Kmm) - gdept(ji,jj,iid,Kmm) + (1.0_wp - tmask(ji,jj,iid)) )
         ptemt(ji,jj) = zztmp * tmask(ji,jj,iid) + (1.0_wp - tmask(ji,jj,iid)) * 1.e+20_wp
      END_2D
      !
   END SUBROUTINE dia_hth_tem

   SUBROUTINE dia_hth_htc( Kmm, pdep, pt, phtc, pthick )
      ! Integrate a tracer pt from the sea surface over a depth range of pdep (when ln_linssh = FALSE)
      ! or from the sea surface down to a depth of pdep (when ln_linssh = TRUE).
      !
      INTEGER , INTENT(in) ::   Kmm      ! ocean time level index
      REAL(wp), INTENT(in) ::   pdep     ! depth range of integration
      REAL(dp), DIMENSION(jpi,jpj,jpk), INTENT(in   ) :: pt
      REAL(wp), DIMENSION(jpi,jpj),     INTENT(inout) :: phtc  
      REAL(wp), DIMENSION(jpi,jpj),     INTENT(  out) :: pthick
      !
      INTEGER  ::   ji, jj, jk, ik
      INTEGER , DIMENSION(jpi,jpj) ::   ilevel
      REAL(wp) :: ztmp


      ! surface boundary condition
      
      IF( .NOT. ln_linssh ) THEN
         pthick(:,:) = 0._wp
         phtc(:,:) = 0._wp                                   
      ELSE
         pthick(:,:) = ssh(:,:,Kmm)
         phtc(:,:) = pt(:,:,1) * ssh(:,:,Kmm) * tmask(:,:,1)   
      ENDIF
      !
      ilevel(:,:) = 1
      DO_3D( 1, 1, 1, 1, 1, jpkm1 )
         IF( ( gdepw(ji,jj,jk+1,Kmm) < pdep ) .AND. ( tmask(ji,jj,jk) == 1 ) ) THEN
            ilevel(ji,jj) = jk+1
            pthick(ji,jj) = pthick(ji,jj) + e3t(ji,jj,jk,Kmm)
            phtc  (ji,jj) = phtc  (ji,jj) + e3t(ji,jj,jk,Kmm) * pt(ji,jj,jk)
         ENDIF
      END_3D
      !
      DO_2D( 1, 1, 1, 1 )
         ik = ilevel(ji,jj)
         IF( tmask(ji,jj,ik) == 1 ) THEN
            ztmp = MIN ( gdepw(ji,jj,ik+1,Kmm), pdep ) - pthick(ji,jj)   ! remaining thickness to reach depth pdep
            phtc(ji,jj)   = phtc(ji,jj) + pt(ji,jj,ik) * ztmp
            pthick(ji,jj) = pthick(ji,jj) + ztmp   ! total thickness
         ENDIF
         ! Store the inverse of the total water column height
         pthick(ji,jj) = ssmask(ji,jj) / ( pthick(ji,jj) + 1._wp - ssmask(ji,jj) )
      END_2D
      !
   END SUBROUTINE dia_hth_htc

   !!======================================================================
END MODULE diahth
