MODULE diaar5
   !!======================================================================
   !!                       ***  MODULE  diaar5  ***
   !! AR5 diagnostics
   !!======================================================================
   !! History :  3.2  !  2009-11  (S. Masson)  Original code
   !!            3.3  !  2010-10  (C. Ethe, G. Madec) reorganisation of initialisation phase + merge TRC-TRA
   !!            4.2  !  2025-11  (D. Yang) Revision of total ocean volume and thermosteric sea level change
   !!            4.2  !  2025-12  (G. Stanley) Correction of bottom pressure, reorganisation
   !!            4.2  !  2026-05  (G. Stanley) Correction of tnpeo
   !!----------------------------------------------------------------------
   !!   dia_ar5       : AR5 diagnostics
   !!   dia_ar5_init  : initialisation of AR5 diagnostics
   !!----------------------------------------------------------------------
   USE oce            ! ocean dynamics and active tracers
   USE dom_oce        ! ocean space and time domain
   USE eosbn2         ! equation of state                (eos_bn2 routine)
   USE phycst         ! physical constant
   USE in_out_manager  ! I/O manager
   USE zdfddm
   USE zdf_oce
   !
   USE lib_mpp        ! distribued memory computing library
   USE iom            ! I/O manager library
   USE fldread        ! type FLD_N
   USE timing         ! preformance summary

   IMPLICIT NONE
   PRIVATE

   PUBLIC   dia_ar5        ! routine called in step.F90 module
   PUBLIC   dia_ar5_alloc  ! routine called in nemogcm.F90 module
   PUBLIC   dia_ar5_hst    ! heat/salt transport

   REAL(wp)                         ::   vol0         ! ocean volume (interior domain)
   REAL(wp)                         ::   area_tot     ! total ocean surface (interior domain)
   REAL(wp), ALLOCATABLE, SAVE, DIMENSION(:,:  ) ::   thick        ! ocean thickness (if ln_linssh, then just interior domain)
   REAL(wp), ALLOCATABLE, SAVE, DIMENSION(:,:,:,:) :: tsn0         ! initial temperature & salinity

   LOGICAL  :: l_ar5

   !! * Substitutions
#  include "do_loop_substitute.h90"
#  include "single_precision_substitute.h90"
#  include "domzgr_substitute.h90"
   !!----------------------------------------------------------------------
   !! NEMO/OCE 4.0 , NEMO Consortium (2018)
   !! $Id: diaar5.F90 14834 2021-05-11 09:24:44Z hadcv $
   !! Software governed by the CeCILL license (see ./LICENSE)
   !!----------------------------------------------------------------------
CONTAINS

   FUNCTION dia_ar5_alloc()
      !!----------------------------------------------------------------------
      !!                    ***  ROUTINE dia_ar5_alloc  ***
      !!----------------------------------------------------------------------
      INTEGER :: dia_ar5_alloc
      !!----------------------------------------------------------------------
      !
      ALLOCATE( thick(jpi,jpj), tsn0(jpi,jpj,jpk,jpts), STAT=dia_ar5_alloc )
      !
      CALL mpp_sum ( 'diaar5', dia_ar5_alloc )
      IF( dia_ar5_alloc /= 0 )   CALL ctl_stop( 'STOP', 'dia_ar5_alloc: failed to allocate arrays' )
      !
   END FUNCTION dia_ar5_alloc


   SUBROUTINE dia_ar5( kt, Kmm )
      !!----------------------------------------------------------------------
      !!                    ***  ROUTINE dia_ar5  ***
      !!
      !! ** Purpose :   compute and output some AR5 diagnostics
      !!----------------------------------------------------------------------
      !
      INTEGER, INTENT( in ) ::   kt   ! ocean time-step index
      INTEGER, INTENT( in ) ::   Kmm  ! ocean time level index
      !
      INTEGER  ::   ji, jj, jk, iks, ikb                      ! dummy loop arguments
      REAL(wp) ::   zvolssh, zvol, zssh_steric, zztmp, zarho, ztemp, zsal, zmass, zsst, zsss, zarhon0
      REAL(wp) ::   zaw, zbw, zrw
      !
      REAL(wp), ALLOCATABLE, DIMENSION(:,:)     :: zarea_ssh, zbotpres, vol, zbotpresn0   ! 2D workspace
      REAL(wp), ALLOCATABLE, DIMENSION(:,:)     :: z2d, zpe                               ! 2D workspace
      REAL(wp), ALLOCATABLE, DIMENSION(:,:,:)   :: z3d, zrhd, ztpot, zgdept, zrhdn0       ! 3D workspace (zgdept: needed to use the substitute)
      REAL(wp), ALLOCATABLE, DIMENSION(:,:,:,:) :: ztsn                                   ! 4D workspace
      !!--------------------------------------------------------------------
      IF( ln_timing )   CALL timing_start('dia_ar5')

      IF( kt == nit000 )     CALL dia_ar5_init

      IF( l_ar5 ) THEN
         ALLOCATE( zarea_ssh(jpi,jpj), zbotpres(jpi,jpj), z2d(jpi,jpj) )
         ALLOCATE( zrhd(jpi,jpj,jpk), z3d(jpi,jpj,jpk) )
         ALLOCATE( ztsn(jpi,jpj,jpk,jpts) )
         zarea_ssh(:,:) = e1e2t(:,:) * ssh(:,:,Kmm)
      ENDIF
      !
      CALL iom_put( 'e1t'      , e1t  (:,:) )
      CALL iom_put( 'e2t'      , e2t  (:,:) )
      CALL iom_put( 'e1u'      , e1u  (:,:) )
      CALL iom_put( 'e2u'      , e2u  (:,:) )
      CALL iom_put( 'e1v'      , e1v  (:,:) )
      CALL iom_put( 'e2v'      , e2v  (:,:) )
      CALL iom_put( 'areacello', e1e2t(:,:) )
      CALL iom_put( 'sftof'    , tmask_i(:,:)*100. )
      CALL iom_put( 'bathy'    , bathy )
      !

      IF( iom_use( 'voltot' ) .OR. iom_use( 'masstot' ) .OR. iom_use( 'sshthster' ) .OR. &
          iom_use( 'temptot' ) .OR. iom_use( 'saltot' ) .OR. iom_use( 'temptot_pot' ) ) THEN
         zvol = 1._wp  ! zvol == voltot is needed
      ELSE
         zvol = 0._wp  ! zvol == voltot not needed
      ENDIF

      ! Compute sshtot & sshdyn
      IF( iom_use('sshtot') .OR. iom_use('sshdyn') .OR. (ln_linssh .AND. zvol == 1._wp ) ) THEN
         zvolssh = glob_sum( 'diaar5', CASTDP(zarea_ssh(:,:)) )
         CALL iom_put( 'sshtot', zvolssh / area_tot )
         CALL iom_put( 'sshdyn', ssh(:,:,Kmm) - (zvolssh / area_tot) )
      ENDIF

      ! Compute total thickness and total volume
      IF( ln_linssh ) THEN     ! linear free surface
         IF( zvol == 1._wp ) THEN
            zvol = vol0 + zvolssh
         ENDIF
      ELSEIF( zvol == 1._wp .OR. iom_use( 'botpres' ) ) THEN
         thick(:,:) = 0._wp         ! total ocean thickness
         DO jk = 1, jpkm1
            thick(:,:) = thick(:,:) + e3t(:,:,jk,Kmm) * tmask(:,:,jk)
         END DO
         IF( zvol == 1._wp ) THEN
            ! total volume of liquid seawater
            zvol = glob_sum( 'diaar5', CASTDP(e1e2t(:,:) * thick(:,:)) )
         ENDIF
      ENDIF
      CALL iom_put( 'voltot', zvol )

      IF( iom_use( 'masscello' ) ) THEN
         z3d(:,:,jpk) = 0._wp        ! ocean mass per unit area
         DO jk = 1, jpkm1
            z3d(:,:,jk) = rho0 * e3t(:,:,jk,Kmm) * tmask(:,:,jk)
         END DO
         CALL iom_put( 'masscello' , z3d(:,:,:) )   ! ocean mass per unit area
      ENDIF

      IF( iom_use( 'volcello' ) ) THEN
         z3d(:,:,jpk) = 0._wp        ! ocean volume
         DO jk = 1, jpkm1
            z3d(:,:,jk) = e1e2t(:,:) * e3t(:,:,jk,Kmm) * tmask(:,:,jk)
         END DO
         CALL iom_put( 'volcello'  , z3d(:,:,:)  )  ! WARNING not consistent with CMIP DR where volcello is at ca. 2000. GJS: seems consistent with CMIP7 DR.
      ENDIF   
      
      IF( iom_use( 'e3tb' ) )  THEN    ! bottom layer thickness
         DO_2D( 1, 1, 1, 1 )
            ikb = mbkt(ji,jj)
            z2d(ji,jj) = e3t(ji,jj,ikb,Kmm)
         END_2D
         CALL iom_put( 'e3tb', z2d )
      ENDIF
      !

      IF( iom_use( 'sshthster' ) ) THEN
         !
         ! thermosteric sea level change (zostoga), reformulated as
         ! -(V/A)(sum((zrhd-zrhd0)*dV)/(sum(zrhd0*dV)+V)
         ! following Griffies et al (2016).
         ! V: total ocean volume; A: total ocean surface area
         ! zrhd: in situ density anomaly with reference salinity and depth
         ! zrhd0: in situ reference density anomaly
         ALLOCATE( zgdept(jpi,jpj,jpk), zrhdn0(jpi,jpj,jpk) )
         ALLOCATE( zbotpresn0(jpi,jpj) )
         ztsn(:,:,:,jp_tem) = ts(:,:,:,jp_tem,Kmm)                    
         ztsn(:,:,:,jp_sal) = tsn0(:,:,:,jp_sal)
         DO jk = 1, jpk
            zgdept(:,:,jk) = gdept(:,:,jk,Kmm)
         END DO
         CALL eos( CASTDP(ztsn), zrhd, zgdept)                       
         CALL eos( CASTDP(tsn0), zrhdn0, zgdept)  ! GJS: Should use reference state's depth, but we ignore that
         !
         zbotpres(:,:) = 0._wp                        ! no atmospheric surface pressure, levitating sea-ice
         zbotpresn0(:,:) = 0._wp

         DO jk = 1, jpkm1
            zbotpres(:,:) = zbotpres(:,:) + e3t(:,:,jk,Kmm) * ( zrhd(:,:,jk) - zrhdn0(:,:,jk) )  ! sum((zrhd-zrhd0)*dz)
            zbotpresn0(:,:) = zbotpresn0(:,:) + e3t(:,:,jk,Kmm)  * zrhdn0(:,:,jk)                ! sum(zrhd0*dz)
         END DO
         ! linear free surface case
         ! GJS & DY: Please verify correctness when ln_linssh & ln_isfcav are activated.
         IF( ln_linssh ) THEN                         
            IF( ln_isfcav ) THEN
               DO_2D( nn_hls, nn_hls, nn_hls, nn_hls )
                  iks = mikt(ji,jj)
                  zbotpres(ji,jj) = zbotpres(ji,jj) + ssh(ji,jj,Kmm) * ( zrhd(ji,jj,iks) - zrhdn0(ji,jj,iks) )
                  zbotpresn0(ji,jj) = zbotpresn0(ji,jj) + ssh(ji,jj,Kmm) * zrhdn0(ji,jj,iks)
               END_2D
            ELSE
               zbotpres(:,:) = zbotpres(:,:) + ssh(:,:,Kmm) * ( zrhd(:,:,1) - zrhdn0(:,:,1) )
               zbotpresn0(:,:) = zbotpresn0(:,:) + ssh(:,:,Kmm) * zrhdn0(:,:,1)       
            END IF
!!gm
!!gm   riceload should be added in both ln_linssh=T or F, no?
!!gm
         END IF
         !
         zarho = glob_sum( 'diaar5', e1e2t(:,:) * zbotpres(:,:) )                     !sum((zrhd-zrhd0)*dV)
         zarhon0 = glob_sum( 'diaar5', e1e2t(:,:) * zbotpresn0(:,:) )                 !sum(zrhd0*dV)
         zssh_steric = - zarho * zvol / (zarhon0 + zvol) / area_tot
         CALL iom_put( 'sshthster', zssh_steric )
         DEALLOCATE( zgdept, zrhdn0, zbotpresn0 )
      ENDIF

      IF( iom_use( 'botpres' ) .OR. iom_use( 'sshsteric' ) ) THEN
         !                                         ! steric sea surface height
         zbotpres(:,:) = 0._wp                        ! no atmospheric surface pressure, levitating sea-ice
         DO jk = 1, jpkm1
            zbotpres(:,:) = zbotpres(:,:) + e3t(:,:,jk,Kmm) * rhd(:,:,jk)
         END DO
         ! The following with ln_linssh or ln_isfcav may be incorrect. Verify when these options are activated.
         IF( ln_linssh ) THEN
            IF ( ln_isfcav ) THEN
               DO ji = 1,jpi
                  DO jj = 1,jpj
                     iks = mikt(ji,jj)
                     zbotpres(ji,jj) = zbotpres(ji,jj) + ssh(ji,jj,Kmm) * rhd(ji,jj,iks) + riceload(ji,jj)
                  END DO
               END DO
            ELSE
               zbotpres(:,:) = zbotpres(:,:) + ssh(:,:,Kmm) * rhd(:,:,1)
            END IF
         ELSEIF( ln_isfcav ) THEN
            zbotpres(:,:) = zbotpres(:,:) + riceload(:,:)
         END IF
         !
         IF( iom_use( 'sshsteric' ) ) THEN
           ! GJS: sshsteric is computed differently than sshthster, which was updated to follow Griffies et al. (2016)
           ! sshsteric is (-1/A) int((rho^n - rho0) / rho0) dV), and it does not use a reference state, or rather,
           ! it's reference state is a globally uniform density of rho0, the Boussinesq reference density.
           zarho = glob_sum( 'diaar5', e1e2t(:,:) * zbotpres(:,:) )  ! sum((rho^n - rho0) / rho0) dV)
           zssh_steric = - zarho / area_tot
           CALL iom_put( 'sshsteric', zssh_steric )
         ENDIF

         IF( iom_use( 'botpres' ) ) THEN
            !                                         ! ocean bottom pressure
            zztmp = rho0 * grav               ! recover pressure from pressure anomaly. Units are Pa.
            IF( ln_linssh ) THEN
               zbotpres(:,:) = zztmp * ( zbotpres(:,:) + thick(:,:) + ssh(:,:,Kmm) )
            ELSE
               zbotpres(:,:) = zztmp * ( zbotpres(:,:) + thick(:,:) )
            ENDIF
            CALL iom_put( 'botpres', zbotpres )
         ENDIF
      ENDIF

      IF( iom_use( 'masstot' ) ) THEN
         ! GJS: Following CMIP7, 'masstot' = 'masso' is the Boussinesq reference density times the total ocean volume.
         !      If the actual total ocean mass is desired, use     zmass = rho0 * ( zarho + zvol )    where zarho
         !      is computed for 'sshsteric'.
         zmass = rho0 * zvol
         CALL iom_put( 'masstot', zmass )
      ENDIF

      IF( iom_use( 'temptot' ) .OR. iom_use( 'saltot' ) ) THEN
         !                                         ! Mean density anomaly, temperature and salinity
         ztsn(:,:,:,:) = 0._wp                    ! ztsn(:,:,1,jp_tem/sal) is used here as 2D Workspace for temperature & salinity
         DO_3D( 1, 1, 1, 1, 1, jpkm1 )
            zztmp = e1e2t(ji,jj) * e3t(ji,jj,jk,Kmm)
            ztsn(ji,jj,1,jp_tem) = ztsn(ji,jj,1,jp_tem) + zztmp * ts(ji,jj,jk,jp_tem,Kmm)
            ztsn(ji,jj,1,jp_sal) = ztsn(ji,jj,1,jp_sal) + zztmp * ts(ji,jj,jk,jp_sal,Kmm)
         END_3D

         IF( ln_linssh ) THEN
            IF( ln_isfcav ) THEN
               DO ji = 1, jpi
                  DO jj = 1, jpj
                     iks = mikt(ji,jj)
                     ztsn(ji,jj,1,jp_tem) = ztsn(ji,jj,1,jp_tem) + zarea_ssh(ji,jj) * ts(ji,jj,iks,jp_tem,Kmm)
                     ztsn(ji,jj,1,jp_sal) = ztsn(ji,jj,1,jp_sal) + zarea_ssh(ji,jj) * ts(ji,jj,iks,jp_sal,Kmm)
                  END DO
               END DO
            ELSE
               ztsn(:,:,1,jp_tem) = ztsn(:,:,1,jp_tem) + zarea_ssh(:,:) * ts(:,:,1,jp_tem,Kmm)
               ztsn(:,:,1,jp_sal) = ztsn(:,:,1,jp_sal) + zarea_ssh(:,:) * ts(:,:,1,jp_sal,Kmm)
            END IF
         ENDIF
         !
         ztemp = glob_sum( 'diaar5', CASTDP(ztsn(:,:,1,jp_tem)) )
         zsal  = glob_sum( 'diaar5', CASTDP(ztsn(:,:,1,jp_sal)) )
         CALL iom_put( 'temptot', ztemp / zvol )
         CALL iom_put( 'saltot' , zsal  / zvol )
         !
      ENDIF

      IF( ln_teos10 ) THEN        ! ! potential temperature (TEOS-10 case)
         IF( iom_use( 'toce_pot') .OR. iom_use( 'temptot_pot' ) .OR. iom_use( 'sst_pot' )  &
               .OR. iom_use( 'sbt_pot' ) .OR. iom_use( 'ssttot' ) .OR. iom_use( 'tosmint_pot' ) ) THEN
            !
            ALLOCATE( ztpot(jpi,jpj,jpk) )
            ztpot(:,:,jpk) = 0._wp
            DO jk = 1, jpkm1
               ztpot(:,:,jk) =eos_pt_from_ct( CASTSP(ts(:,:,jk,jp_tem,Kmm)), CASTSP(ts(:,:,jk,jp_sal,Kmm)) )
            END DO
            !
            CALL iom_put( 'toce_pot', ztpot(:,:,:) )  ! potential temperature (TEOS-10 case)
            CALL iom_put( 'sst_pot' , ztpot(:,:,1) )  ! surface temperature
            !
            IF ( iom_use("sbt_pot") ) THEN
               DO_2D( 0, 0, 0, 0 )
                  ikb = mbkt(ji,jj)
                  z2d(ji,jj) = ztpot(ji,jj,ikb)
               END_2D
               CALL iom_put( "sbt_pot", z2d )         ! bottom potential temperature
            ENDIF
            !
            IF( iom_use( 'temptot_pot' ) ) THEN   ! Output potential temperature in case we use TEOS-10
               z2d(:,:) = 0._wp
               DO jk = 1, jpkm1
                 z2d(:,:) = z2d(:,:) + e1e2t(:,:) * e3t(:,:,jk,Kmm) * ztpot(:,:,jk)
               END DO
               ztemp = glob_sum( 'diaar5', CASTDP(z2d(:,:))  )
               CALL iom_put( 'temptot_pot', ztemp / zvol )
             ENDIF
             !
             IF( iom_use( 'ssttot' ) ) THEN   ! Output potential temperature in case we use TEOS-10
               zsst = glob_sum( 'diaar5', e1e2t(:,:) * ztpot(:,:,1)  )
               CALL iom_put( 'ssttot', zsst / area_tot )
             ENDIF
             ! Vertical integral of temperature
             IF( iom_use( 'tosmint_pot') ) THEN
               z2d(:,:) = 0._wp
               DO_3D( 1, 1, 1, 1, 1, jpkm1 )
                  z2d(ji,jj) = z2d(ji,jj) + rho0 * e3t(ji,jj,jk,Kmm) * ztpot(ji,jj,jk)
               END_3D
               CALL iom_put( 'tosmint_pot', z2d )
            ENDIF
            DEALLOCATE( ztpot )
        ENDIF
      ELSE
         ! GJS: if EOS-80 is used, need to change xml files to use "sst" for "tos" and "toce" for "thetao".
         IF( iom_use('ssttot') ) THEN   ! Output sst in case we use EOS-80
            zsst = glob_sum( 'diaar5', e1e2t(:,:) * ts(:,:,1,jp_tem,Kmm) )
            CALL iom_put('ssttot', zsst / area_tot )
         ENDIF
      ENDIF

      IF( iom_use('ssstot') ) THEN   ! Output sss average
         zsss  = glob_sum( 'diaar5', e1e2t(:,:) * ts(:,:,1,jp_sal,Kmm) )
         CALL iom_put('ssstot', zsss / area_tot )
      ENDIF

      IF( iom_use( 'tnpeo' )) THEN
        ! Work done against stratification by vertical mixing
        ! Exclude points where rn2 is negative as convection kicks in here and
        ! work is not being done against stratification
         ALLOCATE( zpe(jpi,jpj) )
         zpe(:,:) = 0._wp
         IF( ln_zdfddm ) THEN
            DO_3D( 1, 1, 1, 1, 2, jpk )
               IF( rn2(ji,jj,jk) > 0._wp ) THEN
                  ! Calculate alpha, beta at W points exactly as in eosbn2.F90, subroutine bn2_t
                  zrw =   ( gdepw(ji,jj,jk  ,Kmm) - gdept(ji,jj,jk,Kmm) )   &
                     &  / ( gdept(ji,jj,jk-1,Kmm) - gdept(ji,jj,jk,Kmm) )
                     !
                  zaw = rab_n(ji,jj,jk,jp_tem) * (1. - zrw) + rab_n(ji,jj,jk-1,jp_tem) * zrw
                  zbw = rab_n(ji,jj,jk,jp_sal) * (1. - zrw) + rab_n(ji,jj,jk-1,jp_sal) * zrw
                  !
                  zpe(ji, jj) = zpe(ji,jj)   &
                     & +  grav * rho0 * (  avt(ji,jj,jk) * zaw * (ts(ji,jj,jk-1,jp_tem,Kmm) - ts(ji,jj,jk,jp_tem,Kmm) )  &
                     &                   - avs(ji,jj,jk) * zbw * (ts(ji,jj,jk-1,jp_sal,Kmm) - ts(ji,jj,jk,jp_sal,Kmm) ) )
               ENDIF
            END_3D
          ELSE
            DO_3D( 1, 1, 1, 1, 1, jpk )
               zpe(ji,jj) = zpe(ji,jj) + avt(ji,jj,jk) * MAX(0._wp,rn2(ji,jj,jk)) * rho0 * e3w(ji,jj,jk,Kmm)
            END_3D
         ENDIF
          CALL iom_put( 'tnpeo', zpe )
          DEALLOCATE( zpe )
      ENDIF

      IF( l_ar5 ) THEN
        DEALLOCATE( zarea_ssh, zbotpres, z2d )
        DEALLOCATE( z3d, zrhd )
        DEALLOCATE( ztsn )
      ENDIF
      !
      IF( ln_timing )   CALL timing_stop('dia_ar5')
      !
   END SUBROUTINE dia_ar5


   SUBROUTINE dia_ar5_hst( ktra, cptr, puflx, pvflx )
      !!----------------------------------------------------------------------
      !!                    ***  ROUTINE dia_ar5_htr ***
      !!----------------------------------------------------------------------
      !! Wrapper for heat transport calculations
      !! Called from all advection and/or diffusion routines
      !!----------------------------------------------------------------------
      INTEGER                         , INTENT(in )  :: ktra  ! tracer index
      CHARACTER(len=3)                , INTENT(in)   :: cptr  ! transport type  'adv'/'ldf'
      REAL(wp), DIMENSION(A2D(nn_hls),jpk)    , INTENT(in)   :: puflx  ! u-flux of advection/diffusion
      REAL(wp), DIMENSION(A2D(nn_hls),jpk)    , INTENT(in)   :: pvflx  ! v-flux of advection/diffusion
      !
      INTEGER    ::  ji, jj, jk
      REAL(wp), DIMENSION(A2D(nn_hls))  :: z2d
      !!----------------------------------------------------------------------

      z2d(:,:) = 0._wp
      DO_3D( 0, 0, 0, 0, 1, jpkm1 )
         z2d(ji,jj) = z2d(ji,jj) + puflx(ji,jj,jk)
      END_3D

      IF( cptr == 'adv' ) THEN
         ! Note, these advective transports include EIV and MLE effects (see traadv.F90)
         IF( ktra == jp_tem ) THEN
            CALL iom_put( 'uadv_heattr'    , rho0_rcp * z2d(:,:) )      ! advective heat transport in i-direction, vertically integrated
            CALL iom_put( 'uadv_heattr_3d' , rho0_rcp * puflx(:,:,:) )  ! advective heat transport in i-direction, 3d
         ENDIF
         IF( ktra == jp_sal ) THEN
            CALL iom_put( 'uadv_salttr'    , rho0 * 1.0e-3_wp * z2d(:,:) )      ! advective salt transport in i-direction, vertically integrated
            CALL iom_put( 'uadv_salttr_3d' , rho0 * 1.0e-3_wp * puflx(:,:,:) )  ! advective salt transport in i-direction, 3d
         ENDIF
      ELSE IF( cptr == 'ldf' ) THEN
         IF( ktra == jp_tem ) THEN
            CALL iom_put( 'udiff_heattr'    , rho0_rcp * z2d(:,:) )     ! diffusive heat transport in i-direction, vertically integrated
            CALL iom_put( 'udiff_heattr_3d' , rho0_rcp * puflx(:,:,:) ) ! diffusive heat transport in i-direction, 3d
         ENDIF
         IF( ktra == jp_sal ) THEN
            CALL iom_put( 'udiff_salttr'    , rho0 * 1.0e-3_wp * z2d(:,:) )     ! diffusive salt transport in i-direction, vertically integrated
            CALL iom_put( 'udiff_salttr_3d' , rho0 * 1.0e-3_wp * puflx(:,:,:) ) ! diffusive salt transport in i-direction, 3d
         ENDIF
      ENDIF
      !
      z2d(:,:) = 0._wp
      DO_3D( 0, 0, 0, 0, 1, jpkm1 )
         z2d(ji,jj) = z2d(ji,jj) + pvflx(ji,jj,jk)
      END_3D

      IF( cptr == 'adv' ) THEN
         ! Note, these advective transports include EIV and MLE effects (see traadv.F90)
         IF( ktra == jp_tem ) THEN
            CALL iom_put( 'vadv_heattr'    , rho0_rcp * z2d(:,:) )      ! advective heat transport in j-direction, vertically integrated
            CALL iom_put( 'vadv_heattr_3d' , rho0_rcp * pvflx(:,:,:) )  ! advective heat transport in j-direction, 3d
         ENDIF
         IF( ktra == jp_sal ) THEN
            CALL iom_put( 'vadv_salttr'    , rho0 * 1.0e-3_wp * z2d(:,:) )      ! advective salt transport in j-direction, vertically integrated
            CALL iom_put( 'vadv_salttr_3d' , rho0 * 1.0e-3_wp * pvflx(:,:,:) )  ! advective salt transport in j-direction, 3d
         ENDIF
      ELSE IF( cptr == 'ldf' ) THEN
         IF( ktra == jp_tem ) THEN
            CALL iom_put( 'vdiff_heattr'    , rho0_rcp * z2d(:,:) )     ! diffusive heat transport in j-direction, vertically integrated
            CALL iom_put( 'vdiff_heattr_3d' , rho0_rcp * pvflx(:,:,:) ) ! diffusive heat transport in j-direction, 3d
         ENDIF
         IF( ktra == jp_sal ) THEN
            CALL iom_put( 'vdiff_salttr'    , rho0 * 1.0e-3_wp * z2d(:,:) )     ! diffusive salt transport in j-direction, vertically integrated
            CALL iom_put( 'vdiff_salttr_3d' , rho0 * 1.0e-3_wp * pvflx(:,:,:) ) ! diffusive salt transport in j-direction, 3d
         ENDIF
      ENDIF

   END SUBROUTINE dia_ar5_hst


   SUBROUTINE dia_ar5_init
      !!----------------------------------------------------------------------
      !!                  ***  ROUTINE dia_ar5_init  ***
      !!
      !! ** Purpose :   initialization for AR5 diagnostic computation
      !!----------------------------------------------------------------------
      INTEGER  ::   inum
      INTEGER  ::   ik
      INTEGER  ::   ji, jj, jk, jn  ! dummy loop indices
      REAL(wp) ::   zztmp
      REAL(wp), ALLOCATABLE, DIMENSION(:,:)     ::   zvol0
      !
      !!----------------------------------------------------------------------
      !
      l_ar5 = .FALSE.
      IF(   iom_use( 'voltot'  ) .OR. iom_use( 'sshtot'    )  .OR. iom_use( 'sshdyn' )  .OR.  &
         &  iom_use( 'masstot' ) .OR. iom_use( 'temptot'   )  .OR. iom_use( 'saltot' ) .OR.  &
         &  iom_use( 'botpres' ) .OR. iom_use( 'sshthster' )  .OR. iom_use( 'sshsteric' ) .OR. &
         &  iom_use( 'uadv_heattr' ) .OR. iom_use( 'udiff_heattr' ) .OR. &
         &  iom_use( 'uadv_salttr' ) .OR. iom_use( 'udiff_salttr' ) .OR. &
         &  iom_use( 'vadv_heattr' ) .OR. iom_use( 'vdiff_heattr' ) .OR. &
         &  iom_use( 'vadv_salttr' ) .OR. iom_use( 'vdiff_salttr' ) .OR. &
         &  iom_use( 'rhop' )  ) l_ar5 = .TRUE.

      IF( l_ar5 ) THEN
         !
         !                                      ! allocate dia_ar5 arrays
         IF( dia_ar5_alloc() /= 0 )   CALL ctl_stop( 'STOP', 'dia_ar5_init : unable to allocate arrays' )

         area_tot  = glob_sum( 'diaar5', e1e2t(:,:) )

         IF( ln_linssh ) THEN
            ALLOCATE( zvol0(jpi,jpj) )
            zvol0 (:,:) = 0._wp
            thick(:,:) = 0._wp
            DO_3D( 1, 1, 1, 1, 1, jpkm1 )
               zztmp = tmask(ji,jj,jk) * e3t_0(ji,jj,jk)
               zvol0 (ji,jj) = zvol0 (ji,jj) + zztmp * e1e2t(ji,jj)
               thick(ji,jj) = thick(ji,jj) + zztmp
            END_3D
            vol0 = glob_sum( 'diaar5', CASTDP(zvol0) )
            DEALLOCATE( zvol0 )
         ENDIF

         IF( iom_use( 'sshthster' ) ) THEN
            CALL iom_open ( 'tsrefdata.nc', inum )
            CALL iom_get  ( inum, jpdom_global, 'bigthetao' , tsn0(:,:,:,jp_tem)  )
            CALL iom_get  ( inum, jpdom_global, 'so' , tsn0(:,:,:,jp_sal)  )
            CALL iom_close( inum )
           
            DO jn = 1, jpts
              tsn0(:,:,:,jn) = tsn0(:,:,:,jn) * tmask(:,:,:)
            END DO

            IF( ln_zps ) THEN               ! z-coord. partial steps
               DO_2D( 1, 1, 1, 1 )          ! interpolation of salinity at the last ocean level (i.e. the partial step)
                  ik = mbkt(ji,jj)
                  IF( ik > 1 ) THEN
                     zztmp = ( gdept_1d(ik) - gdept_0(ji,jj,ik) ) / ( gdept_1d(ik) - gdept_1d(ik-1) )
                     tsn0(ji,jj,ik,:) = ( 1._wp - zztmp ) * tsn0(ji,jj,ik,:) + zztmp * tsn0(ji,jj,ik-1,:)
                  ENDIF
               END_2D
            ENDIF
            !
         ENDIF
         !
      ENDIF
      !
   END SUBROUTINE dia_ar5_init

   !!======================================================================
END MODULE diaar5
