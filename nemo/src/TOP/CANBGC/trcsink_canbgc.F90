MODULE trcsink_canbgc
   !!======================================================================
   !!                         ***  MODULE cmocsink  ***
   !! TOP :  CANBGC  vertical flux of particulate matter due to gravitational sinking
   !!======================================================================
   !! History :   1.0  !  2004     (O. Aumont) Original code
   !!             2.0  !  2007-12  (C. Ethe, G. Madec)  F90
   !!             3.4  !  2011-06  (O. Aumont, C. Ethe) Change aggregation formula
   !!           CMOC1  !  2013-15  (O. Riche) POC sinking, Oct 28th 2015 simplified sink scheme according to Jim's own modifications for CMOC2
   !!           CMOC1  !  2016-02  (N. Swart) Adds calcite sinking.
   !!           CMOC2  !  2022-23  NEMO4 implementation
   !!----------------------------------------------------------------------
   !!   cmoc_sink       :  Compute vertical flux of particulate matter due to gravitational sinking
   !!   cmoc_sink_init  :  Unitialisation of sinking speed parameters
   !!   cmoc_sink_alloc :  Allocate sinking speed variables
   !!----------------------------------------------------------------------
   USE oce_trc         !  shared variables between ocean and passive tracers
   USE trc             !  passive tracers common variables 
   
   USE prtctl      !  print control for debugging
   USE iom             !  I/O manager
   USE lib_fortran     ! Fortran utilities (allows no signed zero when 'key_nosignedzero' defined)

   USE in_out_manager  ! I/O manager
   USE dom_oce         ! ocean space and time domain 
   USE timing          ! Timing
   USE lib_mpp         ! distribued memory computing library
   USE lbclnk          ! ocean lateral boundary conditions (or mpp link)

   USE sms_top_canbgc
   USE sms_cmoc
   USE sms_canoe
   USE trc_closea_canbgc ! tmask_bgc_closea
   USE trcche_canbgc

   IMPLICIT NONE
   PRIVATE

   PUBLIC cmoc_sink         ! called in trcsms_cmoc.F90
   PUBLIC cmoc_sink_init    ! called in trcsms_cmoc.F90
   PUBLIC cmoc_sink_alloc

   PUBLIC canoe_sink         ! called in trcsms_canoe.F90
   PUBLIC canoe_sink_init    ! called in trcsms_canoe.F90
   PUBLIC canoe_sink_alloc

   ! Common CanBGC arrays
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:) :: wsbio3   !: POC sinking speed 
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:) :: sinking  !: POC sinking fluxes
   ! CMOC specific array(s)
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:  ) :: xrcico   !: rain ratio
   ! CanOE specific arrays
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:) :: wsbio4   !: GOC sinking speed
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:) :: wscal    !: Calcite sinking speed
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:) :: sinking2 !: POC sinking fluxes 
   REAL(wp), PUBLIC, ALLOCATABLE, SAVE, DIMENSION(:,:,:) :: sinkcal  !: CaCO3 sinking flux

   !!* Substitution
!#  include "top_substitute.h90"
!#  include "vectopt_loop_substitute.h90"
#  include "domzgr_substitute.h90"

   !!----------------------------------------------------------------------
   !! NEMO/TOP 3.3 , NEMO Consortium (2010)
   !! $Id: cmocsink.F90 3685 2012-11-27 15:39:02Z cetlod $ 
   !! Software governed by the CeCILL licence     (NEMOGCM/NEMO_CeCILL.txt)
   !!----------------------------------------------------------------------

CONTAINS
      !!----------------------------------------------------------------------
    
      !!!!!!!!!! CMOC subroutines
      !!----------------------------------------------------------------------
      !
  SUBROUTINE trc_sink0( kt, pwsink, psinkflx, Kbb, Kmm, jp_tra )
      !!---------------------------------------------------------------------
      !!                     ***  ROUTINE trc_sink0  ***
      !!
      !! ** Purpose :   Compute the sedimentation terms for the various sinking
      !!     particles. The scheme used to compute the trends is based
      !!     on MUSCL.
      !!
      !! ** Method  : - this ROUTINE compute not exactly the advection but the
      !!      transport term, i.e.  div(u*tra).
      !!---------------------------------------------------------------------
      !
      INTEGER , INTENT(in   )                         ::   jp_tra    ! tracer index index      
      REAL(wp), INTENT(in   ), DIMENSION(jpi,jpj,jpk) ::   pwsink    ! sinking speed
      INTEGER, INTENT(in) ::   kt, Kbb, Kmm  ! time level indices
      REAL(wp), INTENT(inout), DIMENSION(jpi,jpj,jpk) ::   psinkflx  ! sinking fluxe
      !!
      INTEGER  ::   ji, jj, jk, jn
      REAL(wp) ::   zew, zign, zflx
      REAL(wp), ALLOCATABLE, DIMENSION(:,:,:) :: zwsink2, ztrb 
      !!---------------------------------------------------------------------
      !
      IF( ln_timing )  CALL timing_start('trc_sink0')
      !
      IF( lwp .AND. kt == nittrc000 ) THEN       
        WRITE(numout,*)
        WRITE(numout,*) 'trc_sink0:'
        WRITE(numout,*) 'on tracer ', TRIM( ctrcnm(jp_tra) )
        WRITE(numout,*) '~~~~~~~~~~'
        WRITE(numout,*)
      ENDIF
      !
      ! Allocate temporary workspace
      ALLOCATE( zwsink2(jpi, jpj, jpk), ztrb(jpi, jpj, jpk) )
      !
      ztrb (:,:,:) = tr(:,:,:,jp_tra, Kbb)
      !
      DO jk = 1, jpkm1
         zwsink2(:,:,jk+1) = pwsink(:,:,jk) / rday * tmask_bgc_closea(:,:,jk+1) 
      END DO
      zwsink2(:,:,1) = 0.e0
      !
      ! vertical advective flux
      DO jk = 1, jpkm1
        DO jj = 1, jpj      
           DO ji = 1, jpi    
              zew   = zwsink2(ji,jj,jk+1)
              psinkflx(ji,jj,jk+1) = zew * tr(ji,jj,jk,jp_tra, Kbb) * qfact2
           END DO
        END DO
      END DO
      !
      ! Boundary conditions
      psinkflx(:,:,1  ) = 0.e0
      psinkflx(:,:,jpk) = 0.e0
      !
      DO jk=1,jpkm1
         DO jj = 1,jpj
            DO ji = 1, jpi
               zflx = ( psinkflx(ji,jj,jk) - psinkflx(ji,jj,jk+1) ) / e3t(ji,jj,jk,Kmm)
               ztrb(ji,jj,jk) = ztrb(ji,jj,jk) + zflx
            END DO
         END DO
      END DO
      !
      tr(:,:,:,jp_tra, Kbb) = ztrb(:,:,:)
      !
      DEALLOCATE( zwsink2, ztrb )
      !
      IF( ln_timing )  CALL timing_stop('trc_sink0')
      !
      !
  END SUBROUTINE trc_sink0
      !
      !!----------------------------------------------------------------------
      !!!!!!!!!! CMOC subroutines
      !!----------------------------------------------------------------------
  SUBROUTINE cmoc_sink( kt , jnt, Kbb, Kmm, Krhs )
      !!---------------------------------------------------------------------
      !!                     ***  ROUTINE cmoc_sink  ***
      !!
      !! ** Purpose :   Compute vertical flux of particulate matter due to 
      !!                gravitational sinking
      !!
      !! ** Method  : - NEED TO BE DETAILED FOR ONCE
      !!---------------------------------------------------------------------
      !
      INTEGER, INTENT(in) :: kt, jnt
      INTEGER, INTENT(in) ::   Kbb, Kmm, Krhs  ! time level indices
      INTEGER  ::   ji, jj, jk
      REAL(wp) ::   zwsmax, zmax
      REAL(wp) ::   zrfact2
      !
      REAL(wp), ALLOCATABLE, DIMENSION(:,:  ) ::   zfpon, zgpon  ! Calcite export flx at 100, 1000 m
      REAL(wp), ALLOCATABLE, DIMENSION(:,:  ) ::   cf100oc, cf1000oc, cf100ic, cf1000ic
      REAL(wp), ALLOCATABLE, DIMENSION(:,:  ) ::   zcalbotflx    ! Calcite flux to sediments
      REAL(wp), ALLOCATABLE, DIMENSION(:,:,:) ::   zcalflxexp    ! exponential decay of calcite flux with depth
      REAL(wp) ::   zcaldiv                                      ! divergence of the calcite flux
      !
      REAL(wp) ::   globvol, globtal                             ! TAL conservation diagnostics
      REAL(wp) ::   ztaleuz, ztalapz, ztalflxsum,ztalapb         ! TAL conservation diagnostics
      !
      REAL(wp), ALLOCATABLE, DIMENSION(:) :: zdepw               ! computation of depths between t-grid cells.
      REAL(wp) ::   r_dci_cmoc                                   ! inverse length of calcite dissolution.
      REAL(wp) ::   zdeup, zideup                                ! Euphotic zone depth, inverse depth
      INTEGER  ::   jk_eud_cmoc_p1                               ! level below the euphotic zone
      INTEGER  ::   ikt_p1, ikt                                  ! bottom index / plus 1
      !
      INTEGER  ::   ik1, ik2
      CHARACTER (len=25) :: charout
      !!---------------------------------------------------------------------
      !
      IF( ln_timing )  CALL timing_start('cmoc_sink')
      !
      ALLOCATE( zfpon( jpi, jpj ), zgpon( jpi, jpj ), zcalbotflx( jpi, jpj ))
      ALLOCATE( cf100oc( jpi, jpj ), cf100ic( jpi, jpj ), cf1000oc( jpi, jpj ), cf1000ic( jpi, jpj ))
      ALLOCATE( zcalflxexp ( jpi, jpj, jpk ) )
      ALLOCATE( zdepw( jpk ) )
      !
      !    Sinking speeds of detritus is increased with depth as shown
      !    by data and from the coagulation theory
      !    -----------------------------------------------------------
      ! limit the values of the sinking speeds to avoid numerical instabilities
      wsbio3(:,:,:) = ws_cmoc  ! = wsbio   ! OR Nov 18th 2022 ! Was wsbio declared?
      !
      DO jk = 1,jpkm1
         DO jj = 1, jpj
            DO ji = 1, jpi
               zwsmax = 0.8_wp * e3t(ji,jj,jk,Kmm) / xstepb           
               ! 0.8 is a factor (no unit)
               ! e3t the vertical mesh size
               ! xstepb the size of a day in a time step
               ! zwsmax the fastest speed allowed
               wsbio3(ji,jj,jk) = MIN( wsbio3(ji,jj,jk), zwsmax )
            END DO
         END DO
      END DO
      !
      !  Initialization to zero all the sinking arrays 
      !   -----------------------------------------
      !
      sinking (:,:,:) = 0._wp
      zfpon   (:,:  ) = 0._wp
      zgpon   (:,:  ) = 0._wp
      cf100oc   (:,:  ) = 0._wp
      cf100ic   (:,:  ) = 0._wp
      cf1000oc   (:,:  ) = 0._wp
      cf1000ic   (:,:  ) = 0._wp
      !
      !   Compute the sedimentation term using cmocsink2 for POC
      !   -----------------------------------------------------
      !
      CALL trc_sink0( kt, wsbio3, sinking, Kbb, Kmm , jqpoc )
      !
      !     Calcite sinking flux
      !     --------------------------------------------------------------------
      !
      ! The euphotic zone depth and inverse depth, used for computing averages.
      jk_eud_cmoc_p1 = jk_eud_cmoc+1  ! t-grid index below the mixed layer 
      !
      DO jj = 1, jpj
         DO ji = 1,jpi
            !  Rain ratio at level jk_eud_cmoc - bottom of the euphotic zone:
            !  Temperature is however taken from the 1st layer (confirmed with RJC, 16/02/2016)
            xrcico(ji,jj) = rmcico_cmoc * exp(aci_cmoc * ( ts(ji,jj,1,jp_tem,Kmm)  - trcico_cmoc ) )                  &
            &                         / (1.0_wp + exp(aci_cmoc *( ts(ji,jj,1,jp_tem,Kmm) - trcico_cmoc ) + rtrn ) )
            !
            ! PIC export at the bottom of the euphotic zone based on Zahariev et al 2008 p.59
            ! Time stepping is included with xstepb, so units are in mol/m2/step
           zfpon(ji,jj) = xrcico(ji,jj) * wsbio3(ji,jj,jk_eud_cmoc_p1) * xstepb                                & 
           &                        * tr(ji,jj,jk_eud_cmoc,jqpoc, Kbb)                                          &
           &                        * tmask_bgc_closea(ji,jj,jk_eud_cmoc) * oomask(ji,jj)
           !
         ENDDO
      ENDDO
      ! Exponential decay of calcite flux with depth, at w-points.
      !
      r_dci_cmoc = 1.0_wp / dci_cmoc
      zcalflxexp(:,:,:) = 0.0_wp
      DO jk = jk_eud_cmoc_p1, jpk                                                         
         DO jj = 1, jpj
            DO ji = 1,jpi
               zcalflxexp(ji,jj,jk) = zfpon(ji,jj) * exp(-1.0_wp*(gdepw(ji,jj,jk,Kmm)-gdepw(ji,jj,jk_eud_cmoc_p1,Kmm)) * r_dci_cmoc)      &
               &                                   * tmask_bgc_closea(ji,jj,jk-1)                ! Mask at jk-1 ensures bottom flux
            ENDDO                                                                                ! is included.
         ENDDO
      ENDDO
      !          
      ! Bottom PIC flux into sediments, which is removed from the deepest layer and
      ! added back to the surface (below).
      DO jj = 1, jpj
         DO ji = 1,jpi
           ikt_p1 = mbkt(ji,jj)+1
           zcalbotflx(ji,jj) = zcalflxexp(ji,jj,ikt_p1)
           !
           ! Set the bottom boundary condition on the calcite flux to zero (no flux to sediment),
           ! and deal with the sediment flux separately from the sinking in the sections below.
           zcalflxexp(ji,jj,ikt_p1) = 0.0_wp
           ! calculate flux across layer nearest to 1000 m (CMIP7 diagnostic)
           zgpon(ji,jj) = zcalflxexp(ji,jj,jk1000_cmoc+1)
         ENDDO
      ENDDO
      !
      ! Over the levels of the euphotic zone, remove the euphotic-zone averaged
      ! PIC flux (mol/m3) from each level. 
      !ztaleuz = 0._wp
      !
      DO jk =1, jk_eud_cmoc
         DO jj = 1, jpj
            DO ji = 1,jpi
               zdeup = gdepw(ji,jj,jk_eud_cmoc_p1,Kmm) ! w-grid depth at jk_eud_cmoc_p1 defines bottom
                                                     ! boundary of the mixed layer.                           
               zideup = 1.0_wp / zdeup    
               !
               tr(ji,jj,jk,jqdic, Kbb) = tr(ji,jj,jk,jqdic, Kbb) -                                   &
               &                              zfpon(ji,jj) * zideup 
               ! tr(ji,jj,jk,jqdnt, Krhs) = tr(ji,jj,jk,jqdnt, Krhs) -                                   &
               ! &                              zfpon(ji,jj) * zideup 
               !
               tr(ji,jj,jk,jqtal, Kbb) = tr(ji,jj,jk,jqtal, Kbb) -                                   &
               &                      2.0_wp * zfpon(ji,jj) * zideup 
               !
            ENDDO
         ENDDO
      END DO
      !
      ! Below the euphotic zone:
      ! Compute the divergence of the calcite flux and distribute it over the t-cell. 
      !
      DO jk = jk_eud_cmoc_p1, jpkm1
         DO jj = 1, jpj
            DO ji = 1,jpi
               zcaldiv =  ( zcalflxexp(ji,jj,jk) - zcalflxexp(ji,jj,jk+1) ) / e3t(ji,jj,jk,Kmm) * tmask_bgc_closea(ji,jj,jk)
               !
               tr(ji,jj,jk,jqdic, Kbb) = tr(ji,jj,jk,jqdic, Kbb) +          zcaldiv 
               ! tr(ji,jj,jk,jqdnt) = tr(ji,jj,jk,jqdnt, Krhs) +          zcaldiv 
               tr(ji,jj,jk,jqtal, Kbb) = tr(ji,jj,jk,jqtal, Kbb) + 2.0_wp * zcaldiv                      
               !
            ENDDO
         ENDDO
      ENDDO
      !
      ! Do the bottom sedimentation of calcite. The sedimenting flux is added back
      ! to the surface layer (psuedo "river flux") for conservation.
      !
      DO jj = 1, jpj
         DO ji = 1,jpi
            ikt = mbkt(ji,jj)
            tr(ji,jj,ikt,jqdic, Kbb) = tr(ji,jj,ikt,jqdic, Kbb) - zcalbotflx(ji,jj)          / e3t(ji,jj, ikt,Kmm)
            tr(ji,jj,1,jqdic, Kbb)   = tr(ji,jj,1,jqdic, Kbb)   + zcalbotflx(ji,jj)          / e3t(ji,jj, 1,Kmm) 
            ! tr(ji,jj,ikt,jqdnt, Krhs) = tr(ji,jj,ikt,jqdnt, Krhs) - zcalbotflx(ji,jj)          / e3t(ji,jj, ikt,Kmm)
            ! tr(ji,jj,1,jqdnt, Krhs)   = tr(ji,jj,1,jqdnt, Krhs)   + zcalbotflx(ji,jj)          / e3t(ji,jj, 1,Kmm) 
            tr(ji,jj,ikt,jqtal, Kbb) = tr(ji,jj,ikt,jqtal, Kbb) - 2.0_wp * zcalbotflx(ji,jj) / e3t(ji,jj,ikt,Kmm)
            tr(ji,jj,1,jqtal, Kbb)   = tr(ji,jj,1,jqtal, Kbb)   + 2.0_wp * zcalbotflx(ji,jj) / e3t(ji,jj, 1,Kmm) 
         ENDDO
      ENDDO
      !
      ! factors to calculate particle fluxes at exactly 100/1000 m from the flux at the nearest w grid point
      ! assumes e-folding length scale of 300 m for organic carbon and 2700 m for CaCO3
      DO jj = 1, jpj
         DO ji = 1,jpi
            cf100oc(ji,jj)=exp(-0.0033333*(100.-gdepw(ji,jj,jk_eud_cmoc_p1,Kmm)))
            cf100ic(ji,jj)=exp(-3.7037e-4*(100.-gdepw(ji,jj,jk_eud_cmoc_p1,Kmm)))
            cf1000oc(ji,jj)=exp(-0.0033333*(1000.-gdepw(ji,jj,jk1000_cmoc+1,Kmm)))
            cf1000ic(ji,jj)=exp(-3.7037e-4*(1000.-gdepw(ji,jj,jk1000_cmoc+1,Kmm)))
         ENDDO
      ENDDO
      !
      ! Diagnostics
      !
      zrfact2 = 1.e3 * qfact2r
      ik1  = jk_eud_cmoc + 1
      ik2  = jk1000_cmoc + 1
      IF( lk_iomput ) THEN
       IF( jnt == qnrdttrc ) THEN
          CALL iom_put( "oomask", oomask(:,:))
          CALL iom_put( "EPC100", sinking(:,:,ik1) * zrfact2 * cf100oc * tmask_bgc_closea(:,:,1) )
          CALL iom_put( "EPCALC100",    zfpon(:,:) * zrfact2 * cf100ic * tmask_bgc_closea(:,:,1) ) !
          CALL iom_put( "EPC1000", sinking(:,:,ik2) * zrfact2 * cf1000oc * tmask_bgc_closea(:,:,1) )
          CALL iom_put( "EPCALC1000",    zgpon(:,:) * zrfact2 * cf1000ic * tmask_bgc_closea(:,:,1) ) !
          CALL iom_put( "EPCz",     sinking(:,:,:) * zrfact2 * tmask_bgc_closea(:,:,:) ) !
       ENDIF
      ENDIF
      !
      IF( sn_cfctl%l_prttrc )   THEN  ! print mean trends (used for debugging)
         WRITE(charout, FMT="('cmocsink')")
         CALL prt_ctl_info(charout, cdcomp = 'top')
         CALL prt_ctl(tab4d_1=tr(:,:,:,:, Krhs), mask1=tmask_bgc_closea, clinfo=ctrcnm)
      ENDIF
      !
      !
      DEALLOCATE( zfpon, zgpon, zcalbotflx, zcalflxexp, zdepw, cf100oc, cf100ic, cf1000oc, cf1000ic )
      !
      IF( ln_timing )  CALL timing_stop('cmoc_sink')
      ! 
  END SUBROUTINE cmoc_sink


  SUBROUTINE cmoc_sink_init
      !
      INTEGER :: ji, jj, ikt, ios     !: working integers for loops and I/O
      !
      NAMELIST/namcmoccal/ rmcico_cmoc, trcico_cmoc, aci_cmoc, dci_cmoc
      !
      REWIND( numnatp_refb )              ! Namelist namcmoccal in reference namelist : Passive tracer variables
      READ  ( numnatp_refb, namcmoccal, IOSTAT = ios, ERR = 901)
901   IF( ios /= 0 )   CALL ctl_nam ( ios , 'namcmoccal in reference namelist_cmoc' )
      REWIND( numnatp_cfgb )              ! Namelist namcmoccal in configuration namelist : Passive tracer variables
      READ  ( numnatp_cfgb, namcmoccal, IOSTAT = ios, ERR = 902 )
902   IF( ios >  0 )   CALL ctl_nam ( ios , 'namcmoccal in configuration namelist_cmoc' )

      IF(lwm) WRITE( numonpb, namcmoccal )

      !
      IF( lwp ) THEN
        WRITE(numout,*) ' Namelist parameters for calcite export  , namcmoccal'
        WRITE(numout,*) ' ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~'
        WRITE(numout,*) '    Maximum rain ratio                      rmcico_cmoc =', rmcico_cmoc
        WRITE(numout,*) '    Rain ratio half-point temperature       trcico_cmoc =', trcico_cmoc
        WRITE(numout,*) '    Rain ratio scaling factor                  aci_cmoc =',    aci_cmoc
        WRITE(numout,*) '    CaCO3 redissolution depth scale            dci_cmoc =',    dci_cmoc
        WRITE(numout,*) ' '      
      END IF
      !
      ! Define an open ocean mask, based on where mbkt > nk_bal_cmoc == 28 (or as define in namelist_cmoc_ref)
      ! Move to here instead of cmoc_sink2 in the original CanESM5/CMOC code, since this only needs to be defined
      ! once
      !
      ALLOCATE( oomask(jpi, jpj) )
      oomask(:,:) = 0.0_wp
      !
      DO jj = 1, jpj
         DO ji = 1,jpi
            ikt = mbkt(ji,jj)
            IF ( ikt > nk_bal_cmoc ) THEN
               oomask(ji, jj) = 1.0_wp
            ENDIF
         ENDDO                                                               
      ENDDO
      !
      !
  END SUBROUTINE cmoc_sink_init
  
  
  INTEGER FUNCTION cmoc_sink_alloc()
    !!----------------------------------------------------------------------
    !!                     ***  ROUTINE cmoc_sink_alloc  ***
    !!----------------------------------------------------------------------
    !
    ALLOCATE( wsbio3 (jpi,jpj,jpk) ,        &
       &      sinking(jpi,jpj,jpk) ,        &
       &      xrcico (jpi,jpj)     ,  STAT=cmoc_sink_alloc )
       !
    IF( cmoc_sink_alloc /= 0 ) CALL ctl_warn('cmoc_sink_alloc : failed to allocate arrays.')
    !
  END FUNCTION cmoc_sink_alloc
      !!----------------------------------------------------------------------
      !!!!!!!!!! CanOE subroutines
      !!----------------------------------------------------------------------
  SUBROUTINE canoe_sink ( kt, jnt, Kbb, Kmm, Krhs )
      !!---------------------------------------------------------------------
      !!                     ***  ROUTINE canoe_sink  ***
      !!
      !! ** Purpose :   Compute vertical flux of particulate matter due to 
      !!                gravitational sinking
      !!
      !! ** Method  : - Need to be described
      !!---------------------------------------------------------------------
      USE par_canoe, ONLY : jrgoc, jrcal   ! indices declaration needed.
      INTEGER, INTENT(in) :: kt, jnt
      INTEGER, INTENT(in) ::   Kbb, Kmm, Krhs  ! time level indices
      INTEGER  ::   ji, jj, jk
      REAL(wp) ::   zfact, zwsmax, zmax, zstep, zcalbotflx, zfactcal
      REAL(wp) ::   zrfact2, zwsbio3, zwsbio4
      REAL(wp), ALLOCATABLE, DIMENSION(:,:  ) ::   cf100oc, cf1000oc, cf100ic, cf1000ic
      INTEGER  ::   ik1, ik2, ikt
      CHARACTER (len=25) :: charout
      !!---------------------------------------------------------------------
      !
      IF( ln_timing )  CALL timing_start('canoe_sink')
      !
      ALLOCATE( cf100oc( jpi, jpj ), cf100ic( jpi, jpj ), cf1000oc( jpi, jpj ), cf1000ic( jpi, jpj ))
      !
      !  Initialize to zero all the sinking arrays 
      !   -----------------------------------------
      !

      sinking (:,:,:) = 0.e0
      sinking2(:,:,:) = 0.e0
      sinkcal (:,:,:) = 0.e0
      cf100oc (:,:  ) = 0._wp
      cf100ic (:,:  ) = 0._wp
      cf1000oc(:,:  ) = 0._wp
      cf1000ic(:,:  ) = 0._wp
      !
      !   Compute the sedimentation term using canoesink2 for all the sinking particles
      !   -----------------------------------------------------
      !
      CALL trc_sink0( kt, wsbio3, sinking, Kbb, Kmm , jrpoc )
      CALL trc_sink0( kt, wsbio4, sinking2, Kbb, Kmm, jrgoc )
      CALL trc_sink0( kt, wscal , sinkcal, Kbb, Kmm , jrcal )
      !
      ! Bottom sedimentation of calcite. Dissolution IFF Omega_C<1
      !
      DO jj = 1, jpj
         DO ji = 1,jpi
            ikt = mbkt(ji,jj)
            zcalbotflx = tr(ji,jj,ikt,jrcal,Kbb) * wscal(ji,jj,ikt) * xstepb
            zfactcal = FLOAT(FLOOR(MIN( qomegac(ji,jj,ikt), 1.5 )))       ! set burial fraction to 1 if Omega>1 and 0 otherwise
            tr(ji,jj,ikt,jrcal, Krhs) = tr(ji,jj,ikt,jrcal, Krhs) - zcalbotflx / e3t(ji,jj,ikt, Kmm)
            ! add DIC/TA to bottom layer if dissolution and to surface layer if burial
            tr(ji,jj,ikt,jqdic, Krhs) = tr(ji,jj,ikt,jqdic, Krhs) + zcalbotflx * (1.-zfactcal) * 1.E-6 / e3t(ji,jj,ikt, Kmm)
            tr(ji,jj,1,jqdic, Krhs) = tr(ji,jj,1,jqdic, Krhs) + zcalbotflx * zfactcal * 1.E-6 / e3t(ji,jj,1, Kmm)
            tr(ji,jj,ikt,jqtal, Krhs) = tr(ji,jj,ikt,jqtal, Krhs) + zcalbotflx * (1.-zfactcal) * 2.E-6 / e3t(ji,jj,ikt, Kmm)
            tr(ji,jj,1,jqtal, Krhs) = tr(ji,jj,1,jqtal, Krhs) + zcalbotflx * zfactcal * 2.E-6 / e3t(ji,jj,1, Kmm)
         ENDDO
      ENDDO

      ! Bottom remineralization of GOC/POC
      DO jj = 1, jpj
         DO ji = 1, jpi
            ikt  = mbkt(ji,jj)
            zwsbio4 = wsbio4(ji,jj,ikt) * xstepb / e3t(ji,jj,ikt,Kmm)
            zwsbio3 = wsbio3(ji,jj,ikt) * xstepb / e3t(ji,jj,ikt,Kmm)
! all deposition of POC is returned to bottom layer as inorganic nutrients
            tr(ji,jj,ikt,jqdic,Krhs) = tr(ji,jj,ikt,jqdic,Krhs) + (tr(ji,jj,ikt,jrgoc,Kbb) * zwsbio4 + tr(ji,jj,ikt,jrpoc,Kbb) * zwsbio3) * 1.E-6
            tr(ji,jj,ikt,jqoxy,Krhs) = tr(ji,jj,ikt,jqoxy,Krhs) - (tr(ji,jj,ikt,jrgoc,Kbb) * zwsbio4 + tr(ji,jj,ikt,jrpoc,Kbb) * zwsbio3)
            tr(ji,jj,ikt,jrnh4,Krhs) = tr(ji,jj,ikt,jrnh4,Krhs) + (tr(ji,jj,ikt,jrgoc,Kbb) * zwsbio4 + tr(ji,jj,ikt,jrpoc,Kbb) * zwsbio3) * rr_n2c
            tr(ji,jj,ikt,jrfer,Krhs) = tr(ji,jj,ikt,jrfer,Krhs) + (tr(ji,jj,ikt,jrgoc,Kbb) * zwsbio4 + tr(ji,jj,ikt,jrpoc,Kbb) * zwsbio3) * rr_fe2c
            tr(ji,jj,ikt,jqtal,Krhs) = tr(ji,jj,ikt,jqtal,Krhs) + (tr(ji,jj,ikt,jrgoc,Kbb) * zwsbio4 + tr(ji,jj,ikt,jrpoc,Kbb) * zwsbio3) * rr_n2c * 1.E-6
            tr(ji,jj,ikt,jrgoc,Krhs) = tr(ji,jj,ikt,jrgoc,Krhs) - tr(ji,jj,ikt,jrgoc,Kbb) * zwsbio4
            tr(ji,jj,ikt,jrpoc,Krhs) = tr(ji,jj,ikt,jrpoc,Krhs) - tr(ji,jj,ikt,jrpoc,Kbb) * zwsbio3
            !zocdep(ji,jj) = trn(ji,jj,ikt,jqpoc) * wsbio3(ji,jj,ikt) + trn(ji,jj,ikt,jqgoc) * wsbio4(ji,jj,ikt)      ! deposition in mmol m^-2 s^-1
         END DO
      END DO
      !
      ! factors to calculate particle fluxes at exactly 100/1000 m from the flux at the nearest w grid point
      ! assumes e-folding length scale of 300 m for organic carbon and 2700 m for CaCO3
      ik1  = jk100_canoe + 1
      ik2  = jk1000_canoe + 1
      DO jj = 1, jpj
         DO ji = 1,jpi
            cf100oc(ji,jj)=exp(-0.0033333*(100.-gdepw(ji,jj,ik1,Kmm)))
            cf100ic(ji,jj)=exp(-3.7037e-4*(100.-gdepw(ji,jj,ik1,Kmm)))
            cf1000oc(ji,jj)=exp(-0.0033333*(1000.-gdepw(ji,jj,ik2,Kmm)))
            cf1000ic(ji,jj)=exp(-3.7037e-4*(1000.-gdepw(ji,jj,ik2,Kmm)))
         ENDDO
      ENDDO
      !
      zrfact2 = 1.e-3 * qfact2r
      IF( lk_iomput ) THEN
       IF( jnt == qnrdttrc ) THEN
        CALL iom_put( "EPC100"  , ( sinking(:,:,ik1) + sinking2(:,:,ik1) ) * zrfact2 * cf100oc * tmask_bgc_closea(:,:,1) ) ! Export of carbon at 100 m
        CALL iom_put( "EPCALC100",  sinkcal(:,:,ik1)                       * zrfact2 * cf100ic * tmask_bgc_closea(:,:,1) ) ! Export of calcite at 100 m
        CALL iom_put( "EPC1000"  , ( sinking(:,:,ik2) + sinking2(:,:,ik2) ) * zrfact2 * cf1000oc * tmask_bgc_closea(:,:,1) ) ! Export of carbon at 1000 m
        CALL iom_put( "EPCALC1000",  sinkcal(:,:,ik2)                       * zrfact2 * cf1000ic * tmask_bgc_closea(:,:,1) ) ! Export of calcite at 1000 m
       ENDIF
      ENDIF
      !
      !
      IF( sn_cfctl%l_prttrc )   THEN  ! print mean trends (used for debugging)
         WRITE(charout, FMT="('sink')")
         write(*,*) 'shapes tr=',shape(tr)
         write(*,*) 'shapes ctrcnm=',shape(ctrcnm)
         CALL prt_ctl_info(charout, cdcomp = 'top')
         CALL prt_ctl(tab4d_1=tr(:,:,:,:, Krhs), mask1=tmask_bgc_closea, clinfo=ctrcnm)
      ENDIF
      !
      DEALLOCATE( cf100oc, cf100ic, cf1000oc, cf1000ic )
      !
      IF( ln_timing )  CALL timing_stop('canoe_sink')
      !
  END SUBROUTINE canoe_sink


  SUBROUTINE canoe_sink_init
 
      !!----------------------------------------------------------------------
      !!                  ***  ROUTINE p4z_sink_init  ***
      !!----------------------------------------------------------------------
      !
      INTEGER  ::   ji, jj, jk
      REAL(wp) ::   zfact
      !
      wsbio3(:,:,:) = ws_canoe
      wsbio4(:,:,:) = ws_canoe2
      wscal(:,:,:)  = ws_canoec
      qomegac(:,:,:)  = 1.       ! initialize Omega_C as 1 (used once in canoe_sink before C chem is called)
      !
  END SUBROUTINE canoe_sink_init
   
   
  INTEGER FUNCTION canoe_sink_alloc()
    !!----------------------------------------------------------------------
    !!                     ***  ROUTINE cmoc_sink_alloc  ***
    !!----------------------------------------------------------------------
    !
    ALLOCATE( wsbio3(jpi,jpj,jpk), wsbio4(jpi,jpj,jpk), wscal(jpi,jpj,jpk), &
       &    sinking(jpi,jpj,jpk), sinking2(jpi,jpj,jpk), sinkcal(jpi,jpj,jpk), &
       &       STAT=canoe_sink_alloc )
       !
    IF( canoe_sink_alloc /= 0 ) CALL ctl_warn('canoe_sink_alloc : failed to allocate arrays.')
    !
  END FUNCTION canoe_sink_alloc
   

END MODULE trcsink_canbgc
