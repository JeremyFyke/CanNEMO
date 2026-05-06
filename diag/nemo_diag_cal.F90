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
      !!            transport(1) - Barents Opening            (pseudo-north)
      !!            transport(2) - Bering Strait              (pseudo-north)
      !!            transport(3) - Canadian Archipelago       (pseudo-south)
      !!            transport(4) - Caribbean Windward Passage (pseudo-north)
      !!            transport(5) - Denmark Strait             (pseudo-south)
      !!            transport(6) - Drake Passage              (east)
      !!            transport(7) - English Channel            (pseudo-north)
      !!            transport(8) - Faroe-Scotland Channel     (pseudo-east)
      !!            transport(9) - Florida-Bahamas Strait     (pseudo-east)
      !!            transport(10)- Fram Strait                (pseudo-south)
      !!            transport(11)- Iceland Faroe Channel      (pseudo-north)
      !!            transport(12)- Indonesian Throughflow     (south)
      !!            transport(13)- Mozambique Channel         (south)
      !!            transport(14)- Pacific Eq. Undercurrent   (east)
      !!            transport(15)- Taiwan-Luzon Straits       (*)
      !!            (*) negative means net inflow to South China Sea
      !! Input fields: 
      !!            2D: e1v, e2u
      !!            3D: utrp, vtrp, umask, vmask, e3u, e3v
      !! Output:    transport(15)
      !!-------------------------------------------------------------
      REAL, DIMENSION(imt,jmt,km,lm), INTENT(IN)    ::  utrp ! 3D Ocean transport at U-point of water mass, salt mass or heat
      REAL, DIMENSION(imt,jmt,km,lm), INTENT(IN)    ::  vtrp ! 3D Ocean transport at V-point of water mass, salt mass or heat
      REAL, DIMENSION(nline,lm),      INTENT(OUT)   ::  transport

      INTEGER                       :: i, j, k, l, i0   ! dummy loop indices
      INTEGER, DIMENSION (1)        :: ierr             ! local variable
      CHARACTER, DIMENSION(imt,jmt) :: secmask          ! section mask for transports
      !!----------------
      !! Initialize arrays
      !!----------------
      transport(:,:) = 0. 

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
      DO l=1,lm
         DO j=1,jmt
            DO i=1,imt
               DO k=1,km
                  IF (secmask(i,j).eq.'1') THEN !  Barents opening
                     transport(1,l) = transport(1,l)+vtrp(i,j,k,l)*e1v(i,j)*e3v(i,j,k,l)*vmask(i,j,k)
                  ENDIF
                  IF (secmask(i,j).eq.'2') THEN !  Bering Strait
                     transport(2,l) = transport(2,l)+vtrp(i,j,k,l)*e1v(i,j)*e3v(i,j,k,l)*vmask(i,j,k)
                  ENDIF
                  IF (secmask(i,j).eq.'3') THEN !  Canadian Archipelago
                     transport(3,l) = transport(3,l)+vtrp(i,j,k,l)*e1v(i,j)*e3v(i,j,k,l)*vmask(i,j,k)
                  ENDIF
                  IF (secmask(i,j).eq.'4') THEN ! Caribbean Windward Passage
                     transport(4,l) = transport(4,l)+vtrp(i,j,k,l)*e1v(i,j)*e3v(i,j,k,l)*vmask(i,j,k)
                  ENDIF
                  IF (secmask(i,j).eq.'5') THEN ! Denmark Strait
                     transport(5,l) = transport(5,l)+vtrp(i,j,k,l)*e1v(i,j)*e3v(i,j,k,l)*vmask(i,j,k)
                  ENDIF
                  IF (secmask(i,j).eq.'6') THEN ! Drake Passage
                     transport(6,l) = transport(6,l)+utrp(i,j,k,l)*e2u(i,j)*e3u(i,j,k,l)*umask(i,j,k)
                  ENDIF
                  IF (secmask(i,j).eq.'7') THEN ! English Channel
                     transport(7,l) = transport(7,l)+vtrp(i,j,k,l)*e1v(i,j)*e3v(i,j,k,l)*vmask(i,j,k)
                  ENDIF
                  IF (secmask(i,j).eq.'8') THEN ! Faroe-Scotland Channel
                     transport(8,l) = transport(8,l)+utrp(i,j,k,l)*e2u(i,j)*e3u(i,j,k,l)*umask(i,j,k)
                  ENDIF
                  IF (secmask(i,j).eq.'9') THEN !  Florida-Bahamas Strait
                     transport(9,l) = transport(9,l)+utrp(i,j,k,l)*e2u(i,j)*e3u(i,j,k,l)*umask(i,j,k)
                  ENDIF
                  IF (secmask(i,j).eq.'a') THEN ! Fram Strait
                     transport(10,l)= transport(10,l)+vtrp(i,j,k,l)*e1v(i,j)*e3v(i,j,k,l)*vmask(i,j,k)
                  ENDIF
                  IF (secmask(i,j).eq.'b') THEN ! Iceland Faroe Channel
                     transport(11,l)= transport(11,l)+vtrp(i,j,k,l)*e1v(i,j)*e3v(i,j,k,l)*vmask(i,j,k)
                  ENDIF
                  IF (secmask(i,j).eq.'c') THEN ! Indonesian Throughflow
                     transport(12,l)= transport(12,l)+vtrp(i,j,k,l)*e1v(i,j)*e3v(i,j,k,l)*vmask(i,j,k)
                  ENDIF
                  IF (secmask(i,j).eq.'d') THEN ! Mozambique Channel
                     transport(13,l)= transport(13,l)+vtrp(i,j,k,l)*e1v(i,j)*e3v(i,j,k,l)*vmask(i,j,k)
                  ENDIF
                  IF (secmask(i,j).eq.'e'.and.k.le.16) THEN ! Pacific Eq. Undercurrent
                     IF (u(i,j,k,l).gt.0.) THEN ! only eastward transport
                        transport(14,l)= transport(14,l)+utrp(i,j,k,l)*e2u(i,j)*e3u(i,j,k,l)*umask(i,j,k)
                     ENDIF
                  ENDIF
                  IF (secmask(i,j).eq.'f'.or.secmask(i,j).eq.'g') THEN
                     IF (secmask(i,j).eq.'f') THEN ! Taiwan Strait
                        transport(15,l)= transport(15,l)+vtrp(i,j,k,l)*e1v(i,j)*e3v(i,j,k,l)*vmask(i,j,k)
                     ELSE                      ! Luzon Strait
                        transport(15,l)= transport(15,l)+utrp(i,j,k,l)*e2u(i,j)*e3u(i,j,k,l)*umask(i,j,k)
                     ENDIF
                  ENDIF
               ENDDO
            ENDDO
         ENDDO
         WRITE(*,*) '-----',l
         WRITE(*,'(15f10.2)')(transport(i,l), i=1,15)   !  kg/s or W
      ENDDO
      ! 
   END SUBROUTINE cmip6_oce_transport

   SUBROUTINE cmip6_ice_transport
      !!
      !!-------------------------------------------------------------
      !! Purpose:   Compute sea ice area (siareaacrossline), sea ice mass (simassacrossline) and snow mass () transport throug sections (mfo_ice)
      !! Reference: Notz et al. 2016: The CMIP6 Sea-Ice Model Intercomparison 
      !!            Project (SIMIP): understanding sea ice through climate-model 
      !!            simulations.  doi.org/10.5194/gmd-9-3427-2016
      !! Section mask file (mfo_line_mask): Provided by O. Saenko
      !!            mfo(10)- Fram Strait                (pseudo-south)  
      !!            mfo(3) - Canadian Archipelago       (pseudo-south)
      !!            mfo(1) - Barents Opening            (pseudo-north) 
      !!            mfo(2) - Bering Strait              (pseudo-north)
      !!        ** used the file mfo_line_mask for now, but it needs to
      !!        ** be separate from the physics in the future
      !! Input fields: 
      !!            2D: ymtrpice,ymtrpsnw,yatrp
      !! Output:    simassacrossline,snmassacrossline,siareaacrossline
      !!-------------------------------------------------------------
      INTEGER                       :: i, j, k, l, i0   ! dummy loop indices
      INTEGER, DIMENSION (1)        :: ierr             ! local variable
      CHARACTER, DIMENSION(imt,jmt) :: secmask          ! section mask for transports
      !!----------------
      !! Allocate Arrays
      !!----------------
      ALLOCATE( simassacrossline(nline_ice,lm),snmassacrossline(nline_ice,lm),siareaacrossline(nline_ice,lm), STAT=ierr(1) )

      siareaacrossline(:,:) =0.
      simassacrossline(:,:) =0.
      snmassacrossline(:,:) =0.

      IF (MAXVAL(ierr) /=0) THEN
         STOP 'Memory allocation error in cmip6_mfo'
      ENDIF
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
      DO j=jmt,41,-1 
         READ(10,'(362A1)')(secmask(i,j),i=1,imt)
      ENDDO
      CLOSE(10)
      !!-----------------------------------------
      !! Compute mass transports through sections
      !!-----------------------------------------

      DO l=1,lm
         DO j=1,jmt
            DO i=1,imt
                  IF (secmask(i,j).eq.'1') THEN !  Barents opening 
                     siareaacrossline(3,l) = siareaacrossline(3,l)+yatrp(i,j,l)
                     simassacrossline(3,l) = simassacrossline(3,l)+ymtrpice(i,j,l)
                     snmassacrossline(3,l) = snmassacrossline(3,l)+ymtrpsnw(i,j,l)
                  ENDIF 
                  IF (secmask(i,j).eq.'2') THEN !  Bering Strait  
                     siareaacrossline(4,l) = siareaacrossline(4,l)+yatrp(i,j,l)
                     simassacrossline(4,l) = simassacrossline(4,l)+ymtrpice(i,j,l)
                     snmassacrossline(4,l) = snmassacrossline(4,l)+ymtrpsnw(i,j,l)
                  ENDIF 
                  IF (secmask(i,j).eq.'3') THEN !  Canadian Archipelago  
                     siareaacrossline(2,l) = siareaacrossline(2,l)+yatrp(i,j,l)
                     simassacrossline(2,l) = simassacrossline(2,l)+ymtrpice(i,j,l)
                     snmassacrossline(2,l) = snmassacrossline(2,l)+ymtrpsnw(i,j,l)
                  ENDIF 
                  IF (secmask(i,j).eq.'a') THEN ! Fram Strait  
                     siareaacrossline(1,l) = siareaacrossline(1,l)+yatrp(i,j,l)
                     simassacrossline(1,l) = simassacrossline(1,l)+ymtrpice(i,j,l)
                     snmassacrossline(1,l) = snmassacrossline(1,l)+ymtrpsnw(i,j,l)
                  ENDIF 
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
