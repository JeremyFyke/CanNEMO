MODULE nemo_diag_cal

   !!===============================================================
   !!                ***   MODULE nemo_diag_cal   ***
   !!                 nemo diagnostics calculations
   !!===============================================================
   !! 2018-08 (D. Yang):   Original code 
   !!---------------------------------------------------------------
   !!
   !!---------------------------------------------------------------
   !! cmip6_mfo      : mass transports through sections (mfo)   
   !! cmip6_msftbarot: quasi-barotropic streamfunction (msftbarot)
   !! cmip6_tstend   : T & S tendencies (opottemptend & osalttend)
   !!---------------------------------------------------------------
   USE nemo_diag_glovars

   IMPLICIT NONE
   PRIVATE      
   PUBLIC cmip6_oce_transport         ! Called by nemo_diag.F90
   PUBLIC cmip6_ice_transport         ! Called by nemo_diag.F90
   PUBLIC cmip6_msftbarot             ! Called by nemo_diag.F90
   PUBLIC cmip6_tstend                ! Called by nemo_diag.F90


CONTAINS

   SUBROUTINE cmip6_oce_transport( utrp, vtrp, transport )
      !!
      !!-------------------------------------------------------------
      !! Purpose:   Compute transport of heat, salt or water mass through sectionss (e.g., mfo)
      !! Reference: Griffies et al, 2016: OMIP contribution to CMIP6:
      !!            experimental and diagnostic protocol for the
      !!            physical component of the Ocean Model Intercomparison
      !!            Project, p3269-3270.
      !! Section mask file (mfo_line_mask): Provided by O. Saenko
      !!            transport(1) - "1" - barents_opening
      !!            transport(2) - "2" - bering_strait
      !!            transport(3) - "3" - windward_passage
      !!            transport(4) - "4" - davis_strait
      !!            transport(5) - "5" - denmark_strait
      !!            transport(6) - "6" - drake_passage
      !!            transport(7) - "7" - english_channel
      !!            transport(8) - "8" - faroe_scotland_channel
      !!            transport(9) - "9" - florida_bahamas_strait
      !!            transport(10) - "a" - fram_strait
      !!            transport(11) - "b" - gibraltar_strait
      !!            transport(12) - "c" - iceland_faroe_channel
      !!            transport(13) - "d" - indonesian_throughflow
      !!            transport(14) - "e" - mozambique_channel
      !!            transport(15) - "f" - pacific_equatorial_undercurrent
      !!            transport(16) - "g" - taiwan_luzon_straits
      !!            (*) negative means net inflow to South China Sea
      !! Input fields:
      !!            3D: utrp, vtrp, umask, vmask, u, e3u
      !! Output:    transport(15)
      !!-------------------------------------------------------------
      REAL, DIMENSION(imt,jmt,km,lm), INTENT(IN)    ::  utrp ! 3D Ocean transport at U-point of water mass, salt mass or heat
      REAL, DIMENSION(imt,jmt,km,lm), INTENT(IN)    ::  vtrp ! 3D Ocean transport at V-point of water mass, salt mass or heat
      REAL, DIMENSION(nline,lm),      INTENT(OUT)   ::  transport

      INTEGER                       :: s, i, j, k, l, i0   ! dummy loop indices
      CHARACTER, DIMENSION(imt,jmt) :: secmask          ! section mask for transports
      CHARACTER(len=nline)          :: sec_chars        ! sequence of characters found in mfo_line_mask
      CHARACTER(len=1)              :: zchar            ! temporary placeholder for transect character
      REAL                          :: zmask            ! dummy mask
      REAL                          :: zdepth_distance  ! nearest neighbour interpolation
      !!----------------
      !! Initialize arrays
      !!----------------
      transport(:,:) = 0.

      ! Sequence of transect characeters defining the order of the transports.
      ! "f" is booked for the Pacific Equatorial Undercurrent
      sec_chars(1:nline) = '123456789abcdefg'

      !!-------------------------------------------------------------
      !! Read in ASCII mfo_line_mask file which defines the sections
      !!-------------------------------------------------------------
      OPEN (10, file='mfo_line_mask', status='unknown')
      if (jmt.eq.292) then
        i0=1
      elseif (jmt.eq.331) then
        i0=41
      else
        Print*, 'WARNING: mfo_line_mask made for ORCA1 and eORCA1 only for now. "transport" is empty.'
        return
      endif
      secmask='#'
      DO j=jmt,i0,-1
        READ(10,'(362A1)')(secmask(i,j),i=1,imt)
      ENDDO
      CLOSE(10)
      !!-----------------------------------------
      !! Compute mass transports through sections
      !!-----------------------------------------
      WRITE(*,*) 'transport: nber of time indices: lm=', lm
      WRITE(*,*) 'transport: nber of sections: nline=', nline

      ! Transports are calculated along segments connecting the F-points of the Arakawa C-grid

      ! For each transect character, we walk along the i and j points of secmask (mfo_line_mask) to find the position of the transect
      ! segment end-points (F-points). When a transect character is found, we evaluate the preceding adjacent F-points along the i- and
      ! j-directions. Finding another identical transect character at either or both of these adjacent points tell the direction of
      ! the transect segments. Using these directions, we add the zonal or/and meridional tranports to the transects. No identical adjacent
      ! transect characters means no transport contribution

      DO s=1,nline ! loop over transect characters
         DO l=1,lm ! loop over time indices
            DO j=2,jmt
               DO i=2,imt
                  zchar = trim(sec_chars(s:s))
                  zdepth_distance = 99999.

                  ! Check if the character in mfo_line_mask corresponds to a known transect
                  IF ( secmask(i,j) .eq. zchar ) THEN
                     DO k=1,km ! Loop over the vertical indices
                        zmask = 1.

                        ! Pacific equatorial under-current is 0-350m and eastward only
                        IF ( zchar .eq. 'f' ) THEN
                           IF ( u(i,j,k,l) < 0 ) zmask = 0.

                           ! nearest-neighbour interpolation targeting 350m
                           IF ( ABS(deptht(k) - 350) > zdepth_distance ) zmask = 0
                           zdepth_distance = abs(deptht(k) - 350)
                        ENDIF

                        ! Adjacent F-point along the i-direction is crossing a V-point
                        IF (secmask(i-1,j) .eq. zchar ) THEN
                           transport(s,l) = transport(s,l) + vtrp(i,j,k,l) * zmask * vmask(i,j,k)
                        ENDIF

                        ! Adjacent F-point along the j-direction is crossing a U-point
                        IF ( secmask(i,j-1) .eq. zchar ) THEN
                           transport(s,l) = transport(s,l) + utrp(i,j,k,l) * zmask * umask(i,j,k)
                        ENDIF
                     ENDDO
                  ENDIF
               ENDDO
            ENDDO
         ENDDO
      ENDDO
      !
   END SUBROUTINE cmip6_oce_transport

   SUBROUTINE cmip6_ice_transport( utrp, vtrp, transport )
      !!
      !!-------------------------------------------------------------
      !! Purpose:   Compute sea ice area (siareaacrossline), sea ice mass (simassacrossline) and snow mass () transport throug sections (mfo_ice)
      !! Reference: Notz et al. 2016: The CMIP6 Sea-Ice Model Intercomparison
      !!            Project (SIMIP): understanding sea ice through climate-model
      !!            simulations.  doi.org/10.5194/gmd-9-3427-2016
      !! Section mask file (mfo_line_mask): Provided by O. Saenko
      !!            transport(1) - "a" - Fram Strait
      !!            transport(2) - "4" - Canadian Archipelago
      !!            transport(3) - "1" - Barents Opening
      !!            transport(4) - "2" - Bering Strait
      !!        ** used the file mfo_line_mask for now, but it needs to
      !!        ** be separate from the physics in the future
      !! Input fields:
      !!            2D: ymtrpice,ymtrpsnw,yatrp
      !! Output:    simassacrossline,snmassacrossline,siareaacrossline
      !!-------------------------------------------------------------
      REAL, DIMENSION(imt,jmt,lm), INTENT(IN)    ::  utrp ! 2D sea ice transport at U-point of ice area, ice mass or snow mass
      REAL, DIMENSION(imt,jmt,lm), INTENT(IN)    ::  vtrp ! 2D sea ice transport at V-point of ice area, ice mass or snow mass
      REAL, DIMENSION(nline_ice,lm), INTENT(OUT) ::  transport

      INTEGER                       :: s, i, j, k, l, i0    ! dummy loop indices
      CHARACTER(len=nline_ice)      :: sec_chars            ! sequence of characters found in mfo_line_mask
      CHARACTER(len=1)              :: zchar                ! temporary placeholder for transect character
      CHARACTER, DIMENSION(imt,jmt) :: secmask              ! section mask for transports
      !!----------------
      !! Allocate Arrays
      !!----------------

      transport(:,:) = 0.

      ! Sequence of transect characeters defining the order of the transports.
      sec_chars(1:nline_ice) = 'a412'

      !!-------------------------------------------------------------
      !! Read in ASCII mfo_line_mask file which defines the sections
      !!-------------------------------------------------------------
      OPEN (10, file='mfo_line_mask', status='unknown')
      if (jmt.eq.292) then
        i0=1
      elseif (jmt.eq.331) then
        i0=41
      else
        Print*, 'WARNING: mfo_line_mask made for ORCA1 and eORCA1 only for now. mfo is empty.'
        return
      endif
      secmask='#'
      DO j=jmt,i0,-1
         READ(10,'(362A1)')(secmask(i,j),i=1,imt)
      ENDDO
      CLOSE(10)
      !!-----------------------------------------
      !! Compute mass transports through sections
      !!-----------------------------------------

      WRITE(*,*) 'transport: nber of ice sections: nline_ice=', nline_ice

      ! Transports are calculated along segments connecting the F-points of the Arakawa C-grid

      ! For each transect character, we walk along the i and j points of secmask (mfo_line_mask) to find the position of the transect
      ! segment end-points (F-points). When a transect character is found, we evaluate the preceding adjacent F-points along the i- and
      ! j-directions. Finding another identical transect character at either or both of these adjacent points tell the direction of
      ! the transect segments. Using these directions, we add the zonal or/and meridional tranports to the transects. No identical adjacent
      ! transect characters means no transport contribution

      DO s=1,nline_ice ! loop over transect characters
         DO l=1,lm ! loop over time indices
            DO j=2,jmt
               DO i=2,imt
                  zchar = trim(sec_chars(s:s))

                  ! Check if the character in mfo_line_mask corresponds to a known transect
                  IF ( secmask(i,j) .eq. zchar ) THEN

                     ! Adjacent F-point along the i-direction is crossing a V-point
                     IF (secmask(i-1,j) .eq. zchar ) THEN
                        transport(s,l) = transport(s,l) + vtrp(i,j,l) * vmask(i,j,1)
                     ENDIF

                     ! Adjacent F-point along the j-direction is crossing a U-point
                     IF ( secmask(i,j-1) .eq. zchar ) THEN
                        transport(s,l) = transport(s,l) + utrp(i,j,l) * umask(i,j,1)
                     ENDIF
                  ENDIF
               ENDDO
            ENDDO
         ENDDO
      ENDDO
      !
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

   SUBROUTINE cmip6_tstend ( l )
      !!
      !!-------------------------------------------------------------
      !! Purpose: Compute T & S tendencies (opottemptend & osalttend)
      !! Reference: Griffies et al, 2016: OMIP contribution to CMIP6: 
      !!            experimental and diagnostic protocol for the 
      !!            physical component of the Ocean Model Intercomparison 
      !!            Project, p3282.
      !! Input fields:
      !!            3D: tnp, tnc, snp, snc, e3t, tmask
      !! Output:    opottemptend in W m-2 & osalttend in kg m-2 s-1
      !!-------------------------------------------------------------
      INTEGER                 :: l                      ! time index
      INTEGER, DIMENSION (1)  :: ierr                   ! local variable
      REAL                    :: coeft, coefs           ! coefficients
      !!----------------
      !! Allocate Arrays
      !!----------------
      ALLOCATE( opottemptend(imt,jmt,km,ly), osalttend(imt,jmt,km,ly), STAT=ierr(1) )

      IF (MAXVAL(ierr) /=0) THEN
         STOP 'Memory allocation error in cmip6_tstend'
      ENDIF
      !!-------------------------
      !! Compute T & S tendencies
      !!-------------------------
      ! rhozero=1026 kg/m3; cpocean=3991.86795711963 J/(kgC)
      ! coeft=1035*4000/(365*24*3600)=0.13127854    ! LIM2
      coeft=rho0*3991.86795711963/(365*24*3600)
      ! coefs=1035/(1000*365*24*3600)=3.3*e-8       ! LIM2
      coefs=rho0/(1000*365*24*3600)
      !WRITE(*,*) 'tnp & tnc & snp & snc & e3t, tmask'
      !WRITE(*,*) tnp(144,45,1), tnc(144,45,1), snp(144,45,1), snc(144,45,1), e3t(144,45,1), tmask(144,45,1)
      opottemptend(:,:,:,l) = ( tnc(:,:,:) - tnp(:,:,:) ) * e3t(:,:,:,l*12) * tmask(:,:,:) * coeft
      osalttend(:,:,:,l) = ( snc(:,:,:) - snp(:,:,:) ) * e3t(:,:,:,l*12) * tmask(:,:,:) * coefs
      !WRITE(*,*) 'opottemptend'
      !opottemptend(144,45,1,l)=1.756493546 [ Wm-2 ]
      !WRITE(*,*) opottemptend(144,45,1,l)
      !WRITE(*,*) 'osalttend'
      !osalttend(144,45,1,l)=1.8e-8 [ kg m-2 s-1 ]
      !WRITE(*,*) osalttend(144,45,1,l)

   END SUBROUTINE cmip6_tstend

END MODULE nemo_diag_cal
