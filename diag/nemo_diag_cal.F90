MODULE nemo_diag_cal

   !!===============================================================
   !!                ***   MODULE nemo_diag_cal   ***
   !!                 nemo diagnostics calculations
   !!===============================================================
   !! 2018-08 (D. Yang):   Original code
   !! 2026-04 (G Stanley): Delete cmip6_tstend   : T & S tendencies (opottemptend / ocontemptend & osalttend)
   !! 2026-06 (J Sterlin, G Stanley): Overhaul transport through straits calculation, using the f grid
   !!---------------------------------------------------------------
   !!
   !!---------------------------------------------------------------
   !! cmip6_oce_transport      : transports through ocean sections (mfo, hfacrossline, sfacrossline)
   !! cmip6_ice_transport      : transports through sea ice sections (simassacrossline, siareaacrossline, snmassacrossline)
   !! cmip6_msftbarot          : quasi-barotropic streamfunction (msftbarot)
   !!---------------------------------------------------------------
   USE nemo_diag_glovars

   IMPLICIT NONE
   PRIVATE
   PUBLIC cmip6_oce_transport         ! Called by nemo_diag.F90
   PUBLIC cmip6_ice_transport         ! Called by nemo_diag.F90
   PUBLIC cmip6_msftbarot             ! Called by nemo_diag.F90

   PRIVATE initialize_sections_ocean  ! Called by cmip6_oce_transport
   PRIVATE initialize_sections_seaice ! Called by cmip6_ice_transport

CONTAINS


   SUBROUTINE cmip6_oce_transport( utrp, vtrp, transport )
      !!
      !!-------------------------------------------------------------
      !! Purpose:   Compute transport of heat, salt or water mass through sections (e.g., mfo, hfacrossline, sfacrossline)
      !! Reference: Griffies et al, 2016: OMIP contribution to CMIP6:
      !!            experimental and diagnostic protocol for the
      !!            physical component of the Ocean Model Intercomparison
      !!            Project, p3269-3270.
      !! grid points along the section are defined on the f grid
      !!            transport(1, :) -  barents_opening
      !!            transport(2, :) -  bering_strait
      !!            transport(3, :) -  caribbean_windward_passage
      !!            transport(4, :) -  davis_strait
      !!            transport(5, :) -  denmark_strait
      !!            transport(6, :) -  drake_passage
      !!            transport(7, :) -  english_channel
      !!            transport(8, :) -  faroe_scotland_channel
      !!            transport(9, :) -  florida_bahamas_strait
      !!            transport(10, :) - fram_strait
      !!            transport(11, :) - gibraltar_strait
      !!            transport(12, :) - iceland_faroe_channel
      !!            transport(13, :) - indonesian_throughflow
      !!            transport(14, :) - mozambique_channel
      !!            transport(15, :) - pacific_equatorial_undercurrent
      !!            transport(16, :) - taiwan_luzon_straits
      !! Input fields:
      !!            3D: utrp, vtrp = total flux (eg of mass, salt, or heat) in u and v directions.
      !! Output:    1D: transport(16) = total flux (eg of mass, salt, or heat) across 16 prescribed transects.
      !!-------------------------------------------------------------
      REAL, DIMENSION(imt,jmt,km,lm), INTENT(IN)    ::  utrp ! 3D Ocean transport at U-point of seawater mass, salt mass or heat
      REAL, DIMENSION(imt,jmt,km,lm), INTENT(IN)    ::  vtrp ! 3D Ocean transport at V-point of seawater mass, salt mass or heat
      REAL, DIMENSION(nline,lm),      INTENT(OUT)   ::  transport

      !INTEGER                       :: s, i, j, k, l, i0   ! dummy loop indices
      INTEGER                       :: l, k              ! dummy loop indices
      INTEGER                       :: ic, jc, ip, jp    ! dummy loop indices

      TYPE(SECTION), DIMENSION(nline)  :: secs             ! ocean sections
      INTEGER                          :: jsec, jpoint     ! dummy loop indice for sections and grid points


      !!------------------
      !! Initialize arrays
      !!------------------
      transport(:,:) = 0.

      !!-------------------------------------------------------------
      !! Sequence of ocean transects
      !!-------------------------------------------------------------
      if (jmt.eq.331) then ! eORCA1 grid
         CALL initialize_sections_ocean( "eORCA1", secs )
      elseif (jmt .eq. 1206) then ! eORCA025 grid
         CALL initialize_sections_ocean( "eORCA025", secs )
      else
        print*, "WARNING: eORCA mesh cannot be inferred from the 'y' dimension of the input array."  // &
                "Vertical dimension should be either 331 for eORCA1 or 1206 for eORCA025 (no halo)." // &
                "Here, vertical dimension of input array is ", jmt
        return
      endif

      !!-----------------------------------------
      !! Compute mass transports through sections
      !!-----------------------------------------
      WRITE(*,*) 'transport: nber of time indices: lm=', lm
      WRITE(*,*) 'transport: nber of sections: nline=', nline

      ! Transports are calculated along segments connecting the F-points of the Arakawa C-grid


      DO l=1,lm ! loop over time indices
         DO jsec=1,nline ! transect loop
            DO jpoint=2,secs(jsec)%nber_points ! F-grid points loop
               ! current grid point on the transect
               ic = secs(jsec)%ni(jpoint)
               jc = secs(jsec)%nj(jpoint)

               ! previous grid point on the transect
               ip = secs(jsec)%ni(jpoint - 1)
               jp = secs(jsec)%nj(jpoint - 1)

               ! Accumulate flux along transect, following a right-hand rule in which
               ! positive flux is to the right of the transect moving from start to end.
               IF ( ic .eq. ip ) THEN
                  ! Pacific equatorial under-current is 0-350m and eastward only
                  IF ( jc .eq. jp + 1 ) THEN
                     ! Previous F-point at (ic, jc-1), so add +U from the current grid cell (ic,jc)
                     DO k=1,km-1   ! loop over vertical levels
                        ! Pacific equatorial under-current is 0-350m and eastward only;
                        ! its indices start are all at constant i, and start in the south (low j) 
                        ! and end in the north (high j)
                        IF ( ( secs(jsec)%section_name /= 'pacific_equatorial_undercurrent' ) .or. &
                           & ( umo(ic,jc,k,l) > 0 .and. depthw(k+1) <= 350 ) ) THEN
                           transport(jsec,l) = transport(jsec,l) + utrp(ic,jc,k,l) * umask(ic,jc,k) * umaskutil(ic,jc)
                        ENDIF
                     ENDDO
                  ELSEIF ( jc .eq. jp - 1 ) THEN
                     ! Previous F-point at (ic, jc+1), so add -U from the previous grid cell (ip,jp)
                     DO k=1,km-1   ! loop over vertical levels
                        transport(jsec,l) = transport(jsec,l) - utrp(ip,jp,k,l) * umask(ip,jp,k) * umaskutil(ip,jp)
                     ENDDO
                  ENDIF
               ELSEIF ( jc .eq. jp ) THEN
                  IF ( ic .eq. ip - 1 ) THEN
                     ! Previous F-point at (ic+1, jc), so add +V from the previous grid cell (ip,jp)
                     DO k=1,km-1   ! loop over vertical levels
                        transport(jsec,l) = transport(jsec,l) + vtrp(ip,jp,k,l) * vmask(ip,jp,k) * vmaskutil(ip,jp)
                     ENDDO
                  ELSEIF ( ic .eq. ip + 1 ) THEN
                     ! Previous F-point at (ic-1, jc), so add -V from the current grid cell (ic,jc)
                     DO k=1,km-1   ! loop over vertical levels
                        transport(jsec,l) = transport(jsec,l) - vtrp(ic,jc,k,l) * vmask(ic,jc,k) * vmaskutil(ic,jc)
                     ENDDO
                  ENDIF
               ENDIF
            ENDDO
         ENDDO
      ENDDO

   END SUBROUTINE cmip6_oce_transport


   SUBROUTINE cmip6_ice_transport( utrp, vtrp, transport )
      !!
      !!-------------------------------------------------------------
      !! Purpose:   Compute sea ice area (siareaacrossline), sea ice mass (simassacrossline) and snow mass () transport throug sections (mfo_ice)
      !! Reference: Notz et al. 2016: The CMIP6 Sea-Ice Model Intercomparison
      !!            Project (SIMIP): understanding sea ice through climate-model
      !!            simulations.  doi.org/10.5194/gmd-9-3427-2016
      !!            transport(1) - Fram Strait
      !!            transport(2) - Canadian Arctic Archipelago
      !!            transport(3) - Barents Sea Opening
      !!            transport(4) - Bering Strait
      !! Input fields:
      !!            2D: utrp,vtrp = flux (of sea ice mass, sea ice area, snow mass) in u and v directions
      !! Output:    1D: transport(4) = total flux across prescribed transects
      !!-------------------------------------------------------------
      REAL, DIMENSION(imt,jmt,lm), INTENT(IN)    ::  utrp ! 2D sea ice transport at U-point of ice area, ice mass or snow mass
      REAL, DIMENSION(imt,jmt,lm), INTENT(IN)    ::  vtrp ! 2D sea ice transport at V-point of ice area, ice mass or snow mass
      REAL, DIMENSION(nline_ice,lm), INTENT(OUT) ::  transport

      INTEGER                       :: l                ! dummy loop indices
      INTEGER                       :: ic, jc, ip, jp   ! dummy loop indices

      TYPE(SECTION), DIMENSION(nline)  :: secs             ! ocean sections
      INTEGER                          :: jsec, jpoint     ! dummy loop indice for sections and grid points


      !!------------------
      !! Initialize arrays
      !!------------------
      transport(:,:) = 0.

      !!-------------------------------------------------------------
      !! Sequence of sea ice transects
      !!-------------------------------------------------------------
      if (jmt.eq.331) then ! eORCA1 grid
         CALL initialize_sections_seaice( "eORCA1", secs )
      elseif (jmt .eq. 1206) then ! eORCA025 grid
         CALL initialize_sections_seaice( "eORCA025", secs )
      else
        print*, "WARNING: eORCA mesh cannot be inferred from the 'y' dimension of the input array."  // &
                "Vertical dimension should be either 331 for eORCA1 or 1206 for eORCA025 (no halo)." // &
                "Here, vertical dimension of input array is ", jmt
        return
      endif

      !!-----------------------------------------
      !! Compute mass transports through sections
      !!-----------------------------------------
      WRITE(*,*) 'transport: nber of time indices: lm=', lm
      WRITE(*,*) 'transport: nber of sections: nline_ice=', nline_ice

      ! Transports are calculated along segments connecting the F-points of the Arakawa C-grid

      DO l=1,lm ! loop over time indices
         DO jsec=1,nline_ice ! transect loop
            DO jpoint=2,secs(jsec)%nber_points ! F-grid points loop
               ! current grid point on the transect
               ic = secs(jsec)%ni(jpoint)
               jc = secs(jsec)%nj(jpoint)

               ! previous grid point on the transect
               ip = secs(jsec)%ni(jpoint - 1)
               jp = secs(jsec)%nj(jpoint - 1)

               ! Accumulate flux along transect, following a right-hand rule in which
               ! positive flux is to the right of the transect moving from start to end.
               IF ( ic .eq. ip ) THEN
                  IF ( jc .eq. jp + 1 ) THEN
                     ! Previous F-point at (ic, jc-1), so add +U from the current grid cell (ic,jc)
                     transport(jsec,l) = transport(jsec,l) + utrp(ic,jc,l) * umask(ic,jc,1) * umaskutil(ic,jc)
                  ELSEIF ( jc .eq. jp - 1 ) THEN
                     ! Previous F-point at (ic, jc+1), so add -U from the previous grid cell (ip,jp)
                     transport(jsec,l) = transport(jsec,l) - utrp(ip,jp,l) * umask(ip,jp,1) * umaskutil(ip,jp)
                  ENDIF
               ELSEIF ( jc .eq. jp ) THEN
                  IF ( ic .eq. ip - 1 ) THEN
                     ! Previous F-point at (ic+1, jc), so add +V from the previous grid cell (ip,jp)
                     transport(jsec,l) = transport(jsec,l) + vtrp(ip,jp,l) * vmask(ip,jp,1) * vmaskutil(ip,jp)
                  ELSEIF ( ic .eq. ip + 1 ) THEN
                     ! Previous F-point at (ic-1, jc), so add -V from the current grid cell (ic,jc)
                     transport(jsec,l) = transport(jsec,l) - vtrp(ic,jc,l) * vmask(ic,jc,1) * vmaskutil(ic,jc)
                  ENDIF
               ENDIF
            ENDDO
         ENDDO
      ENDDO

   END SUBROUTINE cmip6_ice_transport


   SUBROUTINE cmip6_msftbarot
      !!
      !!-------------------------------------------------------------
      !! Purpose:   Compute quasi-barotropic (mass) streamfunction
      !! Reference: Griffies et al, 2016: OMIP contribution to CMIP6:
      !!            experimental and diagnostic protocol for the
      !!            physical component of the Ocean Model Intercomparison
      !!            Project, p3263-3264, equ.(H46).
      !! Input fields:
      !!            2D: e2u, ssh
      !!            3D: u, e3u, umask
      !! Output:    msftbarot in kg/s
      !! Comment:   Compute on u grid
      !!-------------------------------------------------------------
      INTEGER                       :: i, j, k, l       ! dummy loop indices
      INTEGER, DIMENSION (1)        :: ierr             ! local variable
      REAL                          :: ztmp             ! local scalar
      REAL, DIMENSION(imt,jmt)      :: uzint            ! local array
      !!----------------
      !! Allocate arrays
      !!----------------
      ALLOCATE( msftbarot(imt,jmt,lm), STAT=ierr(1) )

      IF (MAXVAL(ierr) /=0) THEN
         STOP 'Memory allocation error in msftbarot_cmip6'
      ENDIF

      msftbarot(:,:,:) = 0.

      !!--------------------------------------------
      !! meridional integral of u_masstr_vint (kg/s)
      !!--------------------------------------------
      ! northward cumulative sum of u_masstr_vint along j-direction
      DO l=1,lm
         DO i=1,imt
            DO j=2,jmt
               msftbarot(i,j,l) = msftbarot(i,j-1,l)-u_masstr_vint(i,j,l)*umask(i,j,1)
            ENDDO
         ENDDO
      ENDDO

   END SUBROUTINE cmip6_msftbarot



   SUBROUTINE initialize_sections_ocean( grid_name, secs_oce )
      !!
      !!-------------------------------------------------------------
      !! Purpose:   Initialize the ocean transects or sections for  mfo, hfacrossline, sfacrossline)
      !! Input fields:
      !!            grid_name = either "eORCA1" or "eORCA025"
      !! Output:
      !!            SECTION(nline) = ocean sections
      !!-------------------------------------------------------------

      CHARACTER(*),                    INTENT(IN)  :: grid_name         ! ocean mesh name (eORCA1 or eORCA025)
      TYPE(SECTION), DIMENSION(nline), INTENT(OUT) :: secs_oce          ! ocean sections
      INTEGER                                      :: jsec              ! dummy loop indice for sections

      IF ( nline /= 16 ) THEN
         STOP 'Number of ocean sections defined globally (nline) is different in SUBROUTINE initialize_sections_ocean.'
      ENDIF

      IF ( grid_name == 'eORCA1' ) THEN ! Ocean sections - eORCA1
         jsec = 1  ! barents_opening
         secs_oce(jsec)%section_name = "barents_opening"
         secs_oce(jsec)%official_coords(1, :) = (/ 19.2, 70.2 /)
         secs_oce(jsec)%official_coords(2, :) = (/ 16.8, 76.5 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ 19.1, 69.6 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ 16.4, 77.3 /)
         secs_oce(jsec)%nber_points = 22
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 291,291,290,290,289,289,288,288,287,287,286,286,285,285,284,284,283,283,282,282,281,281 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 298,299,299,300,300,301,301,302,302,303,303,304,304,305,305,306,306,307,307,308,308,309 /)

         jsec = 2  ! bering_strait
         secs_oce(jsec)%section_name = "bering_strait"
         secs_oce(jsec)%official_coords(1, :) = (/ -166.0, 65.0 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -171.0, 66.2 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -167.5, 65.6 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -171.0, 66.0 /)
         secs_oce(jsec)%nber_points = 4
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 115,114,113,112 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 285,285,285,285 /)

         jsec = 3  ! windward_passage
         secs_oce(jsec)%section_name = "caribbean_windward_passage"
         secs_oce(jsec)%official_coords(1, :) = (/ -72.6, 19.7 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -75.0, 20.2 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -72.6, 19.7 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -75.0, 20.2 /)
         secs_oce(jsec)%nber_points = 3
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 214,213,212 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 222,222,222 /)

         jsec = 4  ! davis_strait
         secs_oce(jsec)%section_name = "davis_strait"
         secs_oce(jsec)%official_coords(1, :) = (/ -50.0, 65.0 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -65.0, 65.0 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -50.0, 65.0 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -65.0, 65.0 /)
         secs_oce(jsec)%nber_points = 17
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 242,241,240,240,239,238,237,237,236,235,234,234,233,232,231,231,230 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 285,285,285,286,286,286,286,287,287,287,287,288,288,288,288,289,289 /)

         jsec = 5  ! denmark_strait
         secs_oce(jsec)%section_name = "denmark_strait"
         secs_oce(jsec)%official_coords(1, :) = (/ -22.5, 66.0 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -37.0, 66.1 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -22.5, 66.0 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -37.0, 66.1 /)
         secs_oce(jsec)%nber_points = 14
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 264,263,262,261,260,259,259,258,257,256,255,254,253,252 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 284,284,284,284,284,284,285,285,285,285,285,285,285,285 /)

         jsec = 6  ! drake_passage
         secs_oce(jsec)%section_name = "drake_passage"
         secs_oce(jsec)%official_coords(1, :) = (/ -60.0, -64.7 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -68.0, -54.0 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -60.0, -64.7 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -68.0, -54.0 /)
         secs_oce(jsec)%nber_points = 30
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 227,227,226,226,226,225,225,225,225,224,224,224,223,223,223,223,222,222,222,222,221,221,221,220,220,220,220,219,219,219 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/  86, 87, 87, 88, 89, 89, 90, 91, 92, 92, 93, 94, 94, 95, 96, 97, 97, 98, 99,100,100,101,102,102,103,104,105,105,106,107 /)

         jsec = 7  ! english_channel
         secs_oce(jsec)%section_name = "english_channel"
         secs_oce(jsec)%official_coords(1, :) = (/ 1.7, 51.0 /)
         secs_oce(jsec)%official_coords(2, :) = (/ 1.5, 51.1 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ 1.4, 50.5 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ 0.2, 50.8 /)
         secs_oce(jsec)%nber_points = 2
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 287,286 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 261,261 /)

         jsec = 8  ! faroe_scotland_channel
         secs_oce(jsec)%section_name = "faroe_scotland_channel"
         secs_oce(jsec)%official_coords(1, :) = (/ -5.0, 58.7 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -6.9, 62.0 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -5.0, 58.7 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -6.9, 62.0 /)
         secs_oce(jsec)%nber_points = 8
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 279,279,278,278,278,278,277,277 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 273,274,274,275,276,277,277,278 /)

         jsec = 9  ! florida_bahamas_strait
         secs_oce(jsec)%section_name = "florida_bahamas_strait"
         secs_oce(jsec)%official_coords(1, :) = (/ -78.5, 26.0 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -80.5, 27.0 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -78.5, 26.0 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -80.5, 27.0 /)
         secs_oce(jsec)%nber_points = 5
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 209,209,208,208,207 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 228,229,229,230,230 /)

         jsec = 10 ! fram_strait
         secs_oce(jsec)%section_name = "fram_strait"
         secs_oce(jsec)%official_coords(1, :) = (/ 11.0, 79.0 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -20.0, 79.0 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ 12.0, 79.0 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -20.0, 79.0 /)
         secs_oce(jsec)%nber_points = 16
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 277,276,276,275,274,273,273,272,271,270,270,269,268,267,266,265 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 311,311,310,310,310,310,309,309,309,309,308,308,308,308,308,308 /)

         jsec = 11 ! gibraltar_strait
         secs_oce(jsec)%section_name = "gibraltar_strait"
         secs_oce(jsec)%official_coords(1, :) = (/ -5.6, 35.8 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -5.6, 36.0 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -5.6, 35.5 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -5.6, 36.5 /)
         secs_oce(jsec)%nber_points = 2
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 281,281 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 240,241 /)

         jsec = 12 ! iceland_faroe_channel
         secs_oce(jsec)%section_name = "iceland_faroe_channel"
         secs_oce(jsec)%official_coords(1, :) = (/ -7.4, 62.2 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -13.6, 64.9 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -7.4, 62.2 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -14.4, 65.2 /)
         secs_oce(jsec)%nber_points = 11
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 276,275,275,274,274,273,272,272,271,271,270 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 279,279,280,280,281,281,281,282,282,283,283 /)

         jsec = 13 ! indonesian_throughflow
         secs_oce(jsec)%section_name = "indonesian_throughflow"
         secs_oce(jsec)%official_coords(1, :) = (/ 140.0, -6.0 /)
         secs_oce(jsec)%official_coords(2, :) = (/ 100.0, -6.0 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ 143.0, -11.38 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ 143.0, -8.2 /)
         secs_oce(jsec)%nber_points = 79
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 70,70,70,70,70,69,68,67,66,65,64,63,62,61,60,59,58,57,56,55,54,53,52,51,50,49,48,47,46,45,44,43,42,41,40,39,39,38,38,37,36,36,35,34,34,33,33,33,32,32,32,32,32,32,31,31,31,31,31,30,30,30,30,30,29,29,29,29,29,29,28,28,28,28,28,27,27,27,28 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 161,162,163,164,165,165,165,165,165,165,165,165,165,165,165,165,165,165,165,165,165,165,165,165,165,165,165,165,165,165,165,165,165,165,165,165,166,166,167,167,167,168,168,168,169,169,170,171,171,172,173,174,175,176,176,177,178,179,180,180,181,182,183,184,184,185,186,187,188,189,189,190,191,192,193,193,194,195,195 /)

         jsec = 14 ! mozambique_channel
         secs_oce(jsec)%section_name = "mozambique_channel"
         secs_oce(jsec)%official_coords(1, :) = (/ 45.0, -18.0 /)
         secs_oce(jsec)%official_coords(2, :) = (/ 39.0, -16.0 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ 45.0, -18.0 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ 39.0, -16.0 /)
         secs_oce(jsec)%nber_points = 9
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 332,331,330,330,329,328,328,327,326 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 153,153,153,154,154,154,155,155,155 /)

         jsec = 15 ! pacific_equatorial_undercurrent
         secs_oce(jsec)%section_name = "pacific_equatorial_undercurrent"
         secs_oce(jsec)%official_coords(1, :) = (/ -155.0, -2.0 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -155.0, 2.0 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -155.0, -2.0 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -155.0, 2.0 /)
         secs_oce(jsec)%nber_points = 12
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 132,132,132,132,132,132,132,132,132,132,132,132 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 181,182,183,184,185,186,187,188,189,190,191,192 /)

         jsec = 16 ! taiwan_luzon_straits
         secs_oce(jsec)%section_name = "taiwan_and_luzon_straits"
         secs_oce(jsec)%official_coords(1, :) = (/ 121.8, 18.3 /)
         secs_oce(jsec)%official_coords(2, :) = (/ 121.8, 22.3 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ 121.8, 18.3 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ 121.8, 24.5 /)
         secs_oce(jsec)%nber_points = 11
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 49,49,49,49,49,49,49,49,48,48,47 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 220,221,222,223,224,225,226,227,227,228,228 /)

      ELSEIF ( grid_name == 'eORCA025' ) THEN ! Ocean sections - eORCA025
         jsec = 1  ! barents_opening
         secs_oce(jsec)%section_name = "barents_opening"
         secs_oce(jsec)%official_coords(1, :) = (/ 19.2, 70.2 /)
         secs_oce(jsec)%official_coords(2, :) = (/ 16.8, 76.5 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ 19.1, 69.6 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ 16.4, 77.3 /)
         secs_oce(jsec)%nber_points = 87
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 1164,1164,1163,1163,1162,1162,1161,1161,1160,1160,1160,1159,1159,1158,1158,1157,1157,1156,1156,1156,1155,1155,1154,1154,1153,1153,1152,1152,1151,1151,1151,1150,1150,1149,1149,1148,1148,1147,1147,1146,1146,1145,1145,1145,1144,1144,1143,1143,1142,1142,1141,1141,1140,1140,1139,1139,1138,1138,1137,1137,1137,1136,1136,1135,1135,1134,1134,1133,1133,1132,1132,1131,1131,1130,1130,1129,1129,1128,1128,1127,1127,1126,1126,1125,1125,1124,1124 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 1070,1071,1071,1072,1072,1073,1073,1074,1074,1075,1076,1076,1077,1077,1078,1078,1079,1079,1080,1081,1081,1082,1082,1083,1083,1084,1084,1085,1085,1086,1087,1087,1088,1088,1089,1089,1090,1090,1091,1091,1092,1092,1093,1094,1094,1095,1095,1096,1096,1097,1097,1098,1098,1099,1099,1100,1100,1101,1101,1102,1103,1103,1104,1104,1105,1105,1106,1106,1107,1107,1108,1108,1109,1109,1110,1110,1111,1111,1112,1112,1113,1113,1114,1114,1115,1115,1116 /)

         jsec = 2  ! bering_strait
         secs_oce(jsec)%section_name = "bering_strait"
         secs_oce(jsec)%official_coords(1, :) = (/ -166.0, 65.0 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -171.0, 66.2 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -167.8, 65.8 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -169.9, 66.0 /)
         secs_oce(jsec)%nber_points = 8
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/  460, 459, 458, 457, 456, 455, 454, 453 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 1021,1021,1021,1021,1021,1021,1021,1021 /)

         jsec = 3  ! windward_passage
         secs_oce(jsec)%section_name = "caribbean_windward_passage"
         secs_oce(jsec)%official_coords(1, :) = (/ -72.6, 19.7 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -75.0, 20.2 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -72.6, 19.7 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -75.0, 20.2 /)
         secs_oce(jsec)%nber_points = 13
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 858,857,856,855,855,854,853,852,851,851,850,849,848 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 765,765,765,765,766,766,766,766,766,767,767,767,767 /)

         jsec = 4  ! davis_strait
         secs_oce(jsec)%section_name = "davis_strait"
         secs_oce(jsec)%official_coords(1, :) = (/ -50.0, 65.0 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -65.0, 65.0 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -50.0, 65.0 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -63.5, 65.0 /)
         secs_oce(jsec)%nber_points = 58
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/  967, 966, 965, 964, 963, 963, 962, 961, 960, 959, 959, 958, 957, 956, 956, 955, 954, 953, 952, 952, 951, 950, 949, 949, 948, 947, 946, 946, 945, 944, 943, 942, 942, 941, 940, 939, 939, 938, 937, 936, 936, 935, 934, 934, 933, 932, 931, 931, 930, 929, 928, 928, 927, 926, 925, 925, 924, 923 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 1018,1018,1018,1018,1018,1019,1019,1019,1019,1019,1020,1020,1020,1020,1021,1021,1021,1021,1021,1022,1022,1022,1022,1023,1023,1023,1023,1024,1024,1024,1024,1024,1025,1025,1025,1025,1026,1026,1026,1026,1027,1027,1027,1028,1028,1028,1028,1029,1029,1029,1029,1030,1030,1030,1030,1031,1031,1031 /)

         jsec = 5  ! denmark_strait
         secs_oce(jsec)%section_name = "denmark_strait"
         secs_oce(jsec)%official_coords(1, :) = (/ -22.5, 66.0 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -37.0, 66.1 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -22.5, 66.0 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -37.0, 66.1 /)
         secs_oce(jsec)%nber_points = 49
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 1055,1054,1053,1052,1051,1050,1050,1049,1048,1047,1046,1045,1044,1043,1042,1041,1040,1039,1038,1038,1037,1036,1035,1034,1033,1032,1031,1030,1029,1028,1027,1026,1025,1024,1023,1023,1022,1021,1020,1019,1018,1017,1016,1015,1014,1013,1012,1011,1010 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 1015,1015,1015,1015,1015,1015,1016,1016,1016,1016,1016,1016,1016,1016,1016,1016,1016,1016,1016,1017,1017,1017,1017,1017,1017,1017,1017,1017,1017,1017,1017,1017,1017,1017,1017,1018,1018,1018,1018,1018,1018,1018,1018,1018,1018,1018,1018,1018,1018 /)

         jsec = 6  ! drake_passage
         secs_oce(jsec)%section_name = "drake_passage"
         secs_oce(jsec)%official_coords(1, :) = (/ -60.0, -64.7 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -68.0, -54.0 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -60.2, -64.5 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -68.0, -54.0 /)
         secs_oce(jsec)%nber_points = 115
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 908,908,907,907,907,906,906,906,906,905,905,905,904,904,904,903,903,903,903,902,902,902,901,901,901,901,900,900,900,899,899,899,898,898,898,898,897,897,897,896,896,896,896,895,895,895,895,894,894,894,893,893,893,893,892,892,892,891,891,891,891,890,890,890,890,889,889,889,889,888,888,888,887,887,887,887,886,886,886,886,885,885,885,885,884,884,884,884,883,883,883,883,882,882,882,882,881,881,881,881,880,880,880,880,879,879,879,879,878,878,878,878,877,877,877 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 344,345,345,346,347,347,348,349,350,350,351,352,352,353,354,354,355,356,357,357,358,359,359,360,361,362,362,363,364,364,365,366,366,367,368,369,369,370,371,371,372,373,374,374,375,376,377,377,378,379,379,380,381,382,382,383,384,384,385,386,387,387,388,389,390,390,391,392,393,393,394,395,395,396,397,398,398,399,400,401,401,402,403,404,404,405,406,407,407,408,409,410,410,411,412,413,413,414,415,416,416,417,418,419,419,420,421,422,422,423,424,425,425,426,427 /)

         jsec = 7  ! english_channel
         secs_oce(jsec)%section_name = "english_channel"
         secs_oce(jsec)%official_coords(1, :) = (/ 1.7, 51.0 /)
         secs_oce(jsec)%official_coords(2, :) = (/ 1.5, 51.1 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ 1.8, 51.0 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ 1.25, 51.1 /)
         secs_oce(jsec)%nber_points = 3
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 1150,1149,1148 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 926,926,926 /)

         jsec = 8  ! faroe_scotland_channel
         secs_oce(jsec)%section_name = "faroe_scotland_channel"
         secs_oce(jsec)%official_coords(1, :) = (/ -5.0, 58.7 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -6.9, 62.0 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -5.0, 58.6 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -6.9, 62.0 /)
         secs_oce(jsec)%nber_points = 33
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 1118,1118,1117,1117,1117,1117,1116,1116,1116,1115,1115,1115,1114,1114,1114,1113,1113,1113,1112,1112,1112,1112,1111,1111,1111,1110,1110,1110,1109,1109,1109,1108,1108 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/  971, 972, 972, 973, 974, 975, 975, 976, 977, 977, 978, 979, 979, 980, 981, 981, 982, 983, 983, 984, 985, 986, 986, 987, 988, 988, 989, 990, 990, 991, 992, 992, 993 /)

         jsec = 9  ! florida_bahamas_strait
         secs_oce(jsec)%section_name = "florida_bahamas_strait"
         secs_oce(jsec)%official_coords(1, :) = (/ -78.5, 26.0 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -80.5, 27.0 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -78.5, 26.0 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -80.5, 27.0 /)
         secs_oce(jsec)%nber_points = 14
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 835,834,834,833,833,832,831,831,830,829,829,828,828,827 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 792,792,793,793,794,794,794,795,795,795,796,796,797,797 /)

         jsec = 10 ! fram_strait
         secs_oce(jsec)%section_name = "fram_strait"
         secs_oce(jsec)%official_coords(1, :) = (/ 11.0, 79.0 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -20.0, 79.0 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ 12.0, 79.0 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -20.0, 79.0 /)
         secs_oce(jsec)%nber_points = 64
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 1109,1109,1108,1107,1107,1106,1105,1105,1104,1103,1102,1102,1101,1100,1100,1099,1098,1097,1097,1096,1095,1095,1094,1093,1092,1091,1091,1090,1089,1088,1088,1087,1086,1085,1084,1084,1083,1082,1081,1080,1080,1079,1078,1077,1076,1075,1074,1074,1073,1072,1071,1070,1069,1068,1067,1066,1065,1064,1064,1063,1062,1061,1060,1059 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 1124,1123,1123,1123,1122,1122,1122,1121,1121,1121,1121,1120,1120,1120,1119,1119,1119,1119,1118,1118,1118,1117,1117,1117,1117,1117,1116,1116,1116,1116,1115,1115,1115,1115,1115,1114,1114,1114,1114,1114,1113,1113,1113,1113,1113,1113,1113,1112,1112,1112,1112,1112,1112,1112,1112,1112,1112,1112,1111,1111,1111,1111,1111,1111 /)

         jsec = 11 ! gibraltar_strait
         secs_oce(jsec)%section_name = "gibraltar_strait"
         secs_oce(jsec)%official_coords(1, :) = (/ -5.6, 35.8 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -5.6, 36.0 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -5.6, 35.5 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -5.6, 36.5 /)
         secs_oce(jsec)%nber_points = 6
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 1126,1126,1126,1126,1126,1126 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/  837, 838, 839, 840, 841, 842 /)

         jsec = 12 ! iceland_faroe_channel
         secs_oce(jsec)%section_name = "iceland_faroe_channel"
         secs_oce(jsec)%official_coords(1, :) = (/ -7.4, 62.2 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -13.6, 64.9 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -7.4, 62.2 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -14.4, 65.2 /)
         secs_oce(jsec)%nber_points = 43
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 1106,1105,1105,1104,1104,1103,1103,1102,1101,1101,1100,1100,1099,1098,1098,1097,1097,1096,1095,1095,1094,1094,1093,1092,1092,1091,1091,1090,1089,1089,1088,1088,1087,1086,1086,1085,1085,1084,1083,1083,1082,1082,1081 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/  994, 994, 995, 995, 996, 996, 997, 997, 997, 998, 998, 999, 999, 999,1000,1000,1001,1001,1001,1002,1002,1003,1003,1003,1004,1004,1005,1005,1005,1006,1006,1007,1007,1007,1008,1008,1009,1009,1009,1010,1010,1011,1011 /)

         jsec = 13 ! indonesian_throughflow
         secs_oce(jsec)%section_name = "indonesian_throughflow"
         secs_oce(jsec)%official_coords(1, :) = (/ 140.0, -6.0 /)
         secs_oce(jsec)%official_coords(2, :) = (/ 100.0, -6.0 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ 142.3, -11.38 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ 142.3, -8.2 /)
         secs_oce(jsec)%nber_points = 127
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 278,278,278,278,278,278,278,278,278,278,278,278,278,278,277,276,275,274,273,273,272,271,270,269,268,267,266,265,265,264,263,262,261,260,259,258,257,256,255,254,253,252,251,250,249,248,247,246,245,244,243,242,241,240,239,238,237,236,235,234,233,232,231,230,229,228,227,226,225,224,223,222,221,220,219,218,217,216,215,214,213,212,212,211,211,210,209,208,207,207,206,206,205,204,203,202,201,200,199,198,197,196,195,194,193,192,191,190,189,188,187,186,185,184,183,182,181,180,179,178,177,176,175,174,173,172,171 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 639,640,641,642,643,644,645,646,647,648,649,650,651,652,652,652,652,652,652,653,653,653,653,653,653,653,653,653,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,654,653,653,652,652,652,652,652,651,651,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650,650 /)

         jsec = 14 ! mozambique_channel
         secs_oce(jsec)%section_name = "mozambique_channel"
         secs_oce(jsec)%official_coords(1, :) = (/ 45.0, -18.0 /)
         secs_oce(jsec)%official_coords(2, :) = (/ 39.0, -16.0 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ 45.0, -18.0 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ 39.0, -16.0 /)
         secs_oce(jsec)%nber_points = 34
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 1329,1328,1327,1327,1326,1325,1325,1324,1323,1322,1322,1321,1320,1319,1319,1318,1317,1317,1316,1315,1314,1314,1313,1312,1311,1311,1310,1309,1309,1308,1307,1307,1306,1305 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/  611, 611, 611, 612, 612, 612, 613, 613, 613, 613, 614, 614, 614, 614, 615, 615, 615, 616, 616, 616, 616, 617, 617, 617, 617, 618, 618, 618, 619, 619, 619, 620, 620, 620 /)

         jsec = 15 ! pacific_equatorial_undercurrent
         secs_oce(jsec)%section_name = "pacific_equatorial_undercurrent"
         secs_oce(jsec)%official_coords(1, :) = (/ -155.0, -2.0 /)
         secs_oce(jsec)%official_coords(2, :) = (/ -155.0, 2.0 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ -155.0, -2.0 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ -155.0, 2.0 /)
         secs_oce(jsec)%nber_points = 18
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 529,529,529,529,529,529,529,529,529,529,529,529,529,529,529,529,529,529 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 676,677,678,679,680,681,682,683,684,685,686,687,688,689,690,691,692,693 /)

         jsec = 16 ! taiwan_luzon_straits
         secs_oce(jsec)%section_name = "taiwan_and_luzon_straits"
         secs_oce(jsec)%official_coords(1, :) = (/ 121.8, 18.3 /)
         secs_oce(jsec)%official_coords(2, :) = (/ 121.8, 22.3 /)
         secs_oce(jsec)%refined_coords(1, :) = (/ 121.8, 18.3 /)
         secs_oce(jsec)%refined_coords(2, :) = (/ 121.8, 24.5 /)
         secs_oce(jsec)%nber_points = 41
         secs_oce(jsec)%ni(1:secs_oce(jsec)%nber_points) =  (/ 196,196,196,196,196,196,196,196,196,196,196,196,196,196,196,196,196,196,196,196,196,196,196,196,196,196,196,196,195,195,194,193,193,192,191,191,190,189,188,188,187 /)
         secs_oce(jsec)%nj(1:secs_oce(jsec)%nber_points) =  (/ 759,760,761,762,763,764,765,766,767,768,769,770,771,772,773,774,775,776,777,778,779,780,781,782,783,784,785,786,786,787,787,787,788,788,788,789,789,789,789,790,790 /)
      ELSE
         STOP 'Ocean grid not recognizd by initialize_sections_ocean; should be either eORCA1 or eORCA025'
      ENDIF

   END SUBROUTINE initialize_sections_ocean


   SUBROUTINE initialize_sections_seaice( grid_name, secs_ice )
      !!
      !!-------------------------------------------------------------
      !! Purpose:   Initialize the sea ice  transects or sections for simassacrossline and sisnmassacrossline
      !! Input fields:
      !!            grid_name = either "eORCA1" or "eORCA025"
      !! Output:
      !!            SECTION(nline_ice) = sea ice sections
      !!-------------------------------------------------------------

      CHARACTER(*),                    INTENT(IN)  :: grid_name         ! ocean mesh name (eORCA1 or eORCA025)
      TYPE(SECTION), DIMENSION(nline), INTENT(OUT) :: secs_ice          ! ocean sections
      INTEGER                                      :: jsec              ! dummy loop indice for sections

      IF ( nline_ice /= 4 ) THEN
         STOP 'Number of sea ice sections defined globally (nline_ice) is different in SUBROUTINE initialize_sections_seaice.'
      ENDIF

      IF ( grid_name == 'eORCA1' ) THEN ! Ocean sections - eORCA1         
         jsec = 1 ! fram_strait
         secs_ice(jsec)%section_name = "fram_strait"
         secs_ice(jsec)%official_coords(1, :) = (/ 11.0, 79.0 /)
         secs_ice(jsec)%official_coords(2, :) = (/ -20.0, 79.0 /)
         secs_ice(jsec)%refined_coords(1, :) = (/ 12.0, 79.0 /)
         secs_ice(jsec)%refined_coords(2, :) = (/ -20.0, 79.0 /)
         secs_ice(jsec)%nber_points = 16
         secs_ice(jsec)%ni(1:secs_ice(jsec)%nber_points) =  (/ 277,276,276,275,274,273,273,272,271,270,270,269,268,267,266,265 /)
         secs_ice(jsec)%nj(1:secs_ice(jsec)%nber_points) =  (/ 311,311,310,310,310,310,309,309,309,309,308,308,308,308,308,308 /)

         jsec = 2 ! canadian_arctic_archipelago
         secs_ice(jsec)%section_name = "canadian_arctic_archipelago"
         secs_ice(jsec)%official_coords(1, :) = (/ -59.3, 82.1 /)
         secs_ice(jsec)%official_coords(2, :) = (/ -128.2, 70.6 /)
         secs_ice(jsec)%refined_coords(1, :) = (/ -52.5, 82.0 /)
         secs_ice(jsec)%refined_coords(2, :) = (/ -129.6, 69.5 /)
         secs_ice(jsec)%nber_points = 76
         secs_ice(jsec)%ni(1:secs_ice(jsec)%nber_points) =  (/  255,254,254,253,253,252,252,251,250,250,249,249,248,248,247,247,246,246,245,244,244,243,243,242,242,241,241,240,240,239,239,239,238,121,122,122,123,123,124,124,125,125,126,126,127,127,127,128,128,129,129,130,130,131,131,131,132,132,133,133,133,134,134,135,135,135,136,136,137,137,137,138,138,138,139,139 /)
         secs_ice(jsec)%nj(1:secs_ice(jsec)%nber_points) =  (/  316,316,317,317,318,318,319,319,319,320,320,321,321,322,322,323,323,324,324,324,325,325,326,326,327,327,328,328,329,329,330,331,331,331,331,330,330,329,329,328,328,327,327,326,326,325,324,324,323,323,322,322,321,321,320,319,319,318,318,317,316,316,315,315,314,313,313,312,312,311,310,310,309,308,308,307 /)

         jsec = 3 ! barents_opening
         secs_ice(jsec)%section_name = "barents_opening"
         secs_ice(jsec)%official_coords(1, :) = (/ 19.2, 70.2 /)
         secs_ice(jsec)%official_coords(2, :) = (/ 16.8, 76.5 /)
         secs_ice(jsec)%refined_coords(1, :) = (/ 19.1, 69.6 /)
         secs_ice(jsec)%refined_coords(2, :) = (/ 16.4, 77.3 /)
         secs_ice(jsec)%nber_points = 22
         secs_ice(jsec)%ni(1:secs_ice(jsec)%nber_points) =  (/ 291,291,290,290,289,289,288,288,287,287,286,286,285,285,284,284,283,283,282,282,281,281 /)
         secs_ice(jsec)%nj(1:secs_ice(jsec)%nber_points) =  (/ 298,299,299,300,300,301,301,302,302,303,303,304,304,305,305,306,306,307,307,308,308,309 /)

         jsec = 4 ! bering_strait
         secs_ice(jsec)%section_name = "bering_strait"
         secs_ice(jsec)%official_coords(1, :) = (/ -166.0, 65.0 /)
         secs_ice(jsec)%official_coords(2, :) = (/ -171.0, 66.2 /)
         secs_ice(jsec)%refined_coords(1, :) = (/ -167.5, 65.6 /)
         secs_ice(jsec)%refined_coords(2, :) = (/ -171.0, 66.0 /)
         secs_ice(jsec)%nber_points = 4
         secs_ice(jsec)%ni(1:secs_ice(jsec)%nber_points) =  (/ 115,114,113,112 /)
         secs_ice(jsec)%nj(1:secs_ice(jsec)%nber_points) =  (/ 285,285,285,285 /)

      ELSEIF ( grid_name == 'eORCA025' ) THEN ! Ocean sections - eORCA025
         jsec = 1 ! fram_strait
         secs_ice(jsec)%section_name = "fram_strait"
         secs_ice(jsec)%official_coords(1, :) = (/ 11.0, 79.0 /)
         secs_ice(jsec)%official_coords(2, :) = (/ -20.0, 79.0 /)
         secs_ice(jsec)%refined_coords(1, :) = (/ 12.0, 79.0 /)
         secs_ice(jsec)%refined_coords(2, :) = (/ -20.0, 79.0 /)
         secs_ice(jsec)%nber_points = 64
         secs_ice(jsec)%ni(1:secs_ice(jsec)%nber_points) =  (/ 1109,1109,1108,1107,1107,1106,1105,1105,1104,1103,1102,1102,1101,1100,1100,1099,1098,1097,1097,1096,1095,1095,1094,1093,1092,1091,1091,1090,1089,1088,1088,1087,1086,1085,1084,1084,1083,1082,1081,1080,1080,1079,1078,1077,1076,1075,1074,1074,1073,1072,1071,1070,1069,1068,1067,1066,1065,1064,1064,1063,1062,1061,1060,1059 /)
         secs_ice(jsec)%nj(1:secs_ice(jsec)%nber_points) =  (/ 1124,1123,1123,1123,1122,1122,1122,1121,1121,1121,1121,1120,1120,1120,1119,1119,1119,1119,1118,1118,1118,1117,1117,1117,1117,1117,1116,1116,1116,1116,1115,1115,1115,1115,1115,1114,1114,1114,1114,1114,1113,1113,1113,1113,1113,1113,1113,1112,1112,1112,1112,1112,1112,1112,1112,1112,1112,1112,1111,1111,1111,1111,1111,1111 /)

         jsec = 2 ! canadian_arctic_archipelago
         secs_ice(jsec)%section_name = "canadian_arctic_archipelago"
         secs_ice(jsec)%official_coords(1, :) = (/ -59.3, 82.1 /)
         secs_ice(jsec)%official_coords(2, :) = (/ -128.2, 70.6 /)
         secs_ice(jsec)%refined_coords(1, :) = (/ -58.0, 82.0 /)
         secs_ice(jsec)%refined_coords(2, :) = (/ -128.2, 70.5 /)
         secs_ice(jsec)%nber_points = 274
         secs_ice(jsec)%ni(1:secs_ice(jsec)%nber_points) =  (/ 1013,1012,1012,1011,1011,1010,1010,1009,1009,1008,1007,1007,1006,1006,1005,1005,1004,1004,1003,1002,1002,1001,1001,1000,1000, 999, 999, 998, 997, 997, 996, 996, 995, 995, 994, 994, 993, 993, 992, 991, 991, 990, 990, 989, 989, 988, 988, 987, 987, 986, 986, 985, 984, 984, 983, 983, 982, 982, 981, 981, 980, 980, 979, 979, 978, 978, 977, 977, 976, 976, 975, 975, 974, 974, 973, 972, 972, 971, 971, 970, 970, 969, 969, 968, 968, 967, 967, 966, 966, 965, 965, 964, 964, 963, 963, 962, 962, 962, 961, 961, 960, 960, 959, 959, 958, 958, 957, 957, 956, 956, 955, 955, 954, 954, 953, 953, 953, 952, 952, 951, 951, 950, 489, 490, 490, 491, 491, 492, 492, 493, 493, 493, 494, 494, 495, 495, 496, 496, 497, 497, 498, 498, 498, 499, 499, 500, 500, 501, 501, 502, 502, 502, 503, 503, 504, 504, 505, 505, 506, 506, 506, 507, 507, 508, 508, 509, 509, 510, 510, 510, 511, 511, 512, 512, 513, 513, 514, 514, 514, 515, 515, 516, 516, 517, 517, 517, 518, 518, 519, 519, 520, 520, 520, 521, 521, 522, 522, 523, 523, 523, 524, 524, 525, 525, 526, 526, 526, 527, 527, 528, 528, 529, 529, 529, 530, 530, 531, 531, 531, 532, 532, 533, 533, 533, 534, 534, 535, 535, 535, 536, 536, 537, 537, 537, 538, 538, 539, 539, 539, 540, 540, 540, 541, 541, 542, 542, 542, 543, 543, 543, 544, 544, 545, 545, 545, 546, 546, 546, 547, 547, 548, 548, 548, 549, 549, 549, 550, 550, 550, 551, 551, 551, 552, 552 /)
         secs_ice(jsec)%nj(1:secs_ice(jsec)%nber_points) =  (/ 1148,1148,1149,1149,1150,1150,1151,1151,1152,1152,1152,1153,1153,1154,1154,1155,1155,1156,1156,1156,1157,1157,1158,1158,1159,1159,1160,1160,1160,1161,1161,1162,1162,1163,1163,1164,1164,1165,1165,1165,1166,1166,1167,1167,1168,1168,1169,1169,1170,1170,1171,1171,1171,1172,1172,1173,1173,1174,1174,1175,1175,1176,1176,1177,1177,1178,1178,1179,1179,1180,1180,1181,1181,1182,1182,1182,1183,1183,1184,1184,1185,1185,1186,1186,1187,1187,1188,1188,1189,1189,1190,1190,1191,1191,1192,1192,1193,1194,1194,1195,1195,1196,1196,1197,1197,1198,1198,1199,1199,1200,1200,1201,1201,1202,1202,1203,1204,1204,1205,1205,1206,1206,1206,1206,1205,1205,1204,1204,1203,1203,1202,1201,1201,1200,1200,1199,1199,1198,1198,1197,1197,1196,1195,1195,1194,1194,1193,1193,1192,1192,1191,1190,1190,1189,1189,1188,1188,1187,1187,1186,1185,1185,1184,1184,1183,1183,1182,1182,1181,1180,1180,1179,1179,1178,1178,1177,1177,1176,1175,1175,1174,1174,1173,1173,1172,1171,1171,1170,1170,1169,1169,1168,1167,1167,1166,1166,1165,1165,1164,1163,1163,1162,1162,1161,1161,1160,1159,1159,1158,1158,1157,1157,1156,1155,1155,1154,1154,1153,1152,1152,1151,1151,1150,1149,1149,1148,1148,1147,1146,1146,1145,1145,1144,1143,1143,1142,1142,1141,1140,1140,1139,1138,1138,1137,1137,1136,1135,1135,1134,1133,1133,1132,1132,1131,1130,1130,1129,1128,1128,1127,1127,1126,1125,1125,1124,1123,1123,1122,1121,1121,1120,1119,1119,1118 /)

         jsec = 3 ! barents_opening
         secs_ice(jsec)%section_name = "barents_opening"
         secs_ice(jsec)%official_coords(1, :) = (/ 19.2, 70.2 /)
         secs_ice(jsec)%official_coords(2, :) = (/ 16.8, 76.5 /)
         secs_ice(jsec)%refined_coords(1, :) = (/ 19.1, 69.6 /)
         secs_ice(jsec)%refined_coords(2, :) = (/ 16.4, 77.3 /)
         secs_ice(jsec)%nber_points = 87
         secs_ice(jsec)%ni(1:secs_ice(jsec)%nber_points) =  (/ 1164,1164,1163,1163,1162,1162,1161,1161,1160,1160,1160,1159,1159,1158,1158,1157,1157,1156,1156,1156,1155,1155,1154,1154,1153,1153,1152,1152,1151,1151,1151,1150,1150,1149,1149,1148,1148,1147,1147,1146,1146,1145,1145,1145,1144,1144,1143,1143,1142,1142,1141,1141,1140,1140,1139,1139,1138,1138,1137,1137,1137,1136,1136,1135,1135,1134,1134,1133,1133,1132,1132,1131,1131,1130,1130,1129,1129,1128,1128,1127,1127,1126,1126,1125,1125,1124,1124 /)
         secs_ice(jsec)%nj(1:secs_ice(jsec)%nber_points) =  (/ 1070,1071,1071,1072,1072,1073,1073,1074,1074,1075,1076,1076,1077,1077,1078,1078,1079,1079,1080,1081,1081,1082,1082,1083,1083,1084,1084,1085,1085,1086,1087,1087,1088,1088,1089,1089,1090,1090,1091,1091,1092,1092,1093,1094,1094,1095,1095,1096,1096,1097,1097,1098,1098,1099,1099,1100,1100,1101,1101,1102,1103,1103,1104,1104,1105,1105,1106,1106,1107,1107,1108,1108,1109,1109,1110,1110,1111,1111,1112,1112,1113,1113,1114,1114,1115,1115,1116 /)

         jsec = 4 ! bering_strait
         secs_ice(jsec)%section_name = "bering_strait"
         secs_ice(jsec)%official_coords(1, :) = (/ -166.0, 65.0 /)
         secs_ice(jsec)%official_coords(2, :) = (/ -171.0, 66.2 /)
         secs_ice(jsec)%refined_coords(1, :) = (/ -167.8, 65.8 /)
         secs_ice(jsec)%refined_coords(2, :) = (/ -169.9, 66.0 /)
         secs_ice(jsec)%nber_points = 8
         secs_ice(jsec)%ni(1:secs_ice(jsec)%nber_points) =  (/  460, 459, 458, 457, 456, 455, 454, 453 /)
         secs_ice(jsec)%nj(1:secs_ice(jsec)%nber_points) =  (/ 1021,1021,1021,1021,1021,1021,1021,1021 /)

      ELSE
         STOP 'Ocean grid not recognizd by initialize_sections_seaice; should be either eORCA1 or eORCA025'
      ENDIF

   END SUBROUTINE initialize_sections_seaice


END MODULE nemo_diag_cal
