MODULE nemo_diag_glovars

   !!========================================================
   !!          ***   MODULE nemo_diag_glovars   ***          
   !!          declarations of all global variables         
   !!========================================================
   !! 2018-04 (D. Yang): Original code
   !!--------------------------------------------------------

      INTEGER            :: imt, jmt, km, lm, ly            ! i, j, k and time dimensions
                                                            ! for monthly and yearly
      INTEGER, PARAMETER :: nline = 16                      ! number of sections
      INTEGER, PARAMETER :: nline_ice = 4                   ! number of ice-sections

      REAL,    PARAMETER :: rho0 = 1026.                    ! SI3 (1035. if LIM2)

      REAL, DIMENSION(:), ALLOCATABLE         :: deptht
      REAL, DIMENSION(:,:), ALLOCATABLE       :: e2u, e1v
      REAL, DIMENSION(:,:), ALLOCATABLE       :: umaskutil, vmaskutil ! u- and v-mask at the surface with duplicated point at the north fold masked
      REAL, DIMENSION(:), ALLOCATABLE         :: depthw
      REAL, DIMENSION(:,:,:,:), ALLOCATABLE   :: e3u, e3v
      REAL, DIMENSION(:,:,:), ALLOCATABLE     :: umask, vmask
      !REAL, DIMENSION(:,:,:,:), ALLOCATABLE   :: uo                  ! x-component of the ocean velocity
      REAL, DIMENSION(:,:,:,:), ALLOCATABLE   :: umo, vmo            ! X and Y-ward mass transport from residual mean (resolved plus parameterized) advective transport (kg/s)
      REAL, DIMENSION(:,:,:,:), ALLOCATABLE   :: sfx, sfy            ! 3D Ocean Salt Mass X- and Y-Transport (kg/s)
      REAL, DIMENSION(:,:,:,:), ALLOCATABLE   :: hfx, hfy            ! 3D Ocean Heat X- and Y-Transport (W)
      REAL, DIMENSION(:,:,:), ALLOCATABLE     :: u_masstr_vint       ! vertically integrated mass transport along the i-direction  (m)
      REAL, DIMENSION(:,:,:), ALLOCATABLE     :: tnc, tnp, snc, snp  ! tn & sn at previous 
                                                                     ! and current time steps
      REAL, DIMENSION(:,:), ALLOCATABLE       :: mfo                 ! Ocean mass transport through transects
      REAL, DIMENSION(:,:), ALLOCATABLE       :: sfacrossline        ! Ocean Salt Mass Transport across Lines
      REAL, DIMENSION(:,:), ALLOCATABLE       :: hfacrossline        ! Ocean Heat Transport across Lines
      REAL, DIMENSION(:,:,:), ALLOCATABLE     :: msftbarot           ! quasi-barotropic streamfuction
      ! ice transport
      REAL, DIMENSION(:,:,:), ALLOCATABLE     :: xmtrpice,xmtrpsnw,xatrp ! i-direction inputs
      REAL, DIMENSION(:,:,:), ALLOCATABLE     :: ymtrpice,ymtrpsnw,yatrp ! j-direction inputs
      REAL, DIMENSION(:,:), ALLOCATABLE       :: simassacrossline, sisnmassacrossline, siareaacrossline  ! transport through ice-transects

      ! Strutures for ocean and sea ice transects
      TYPE COORD_SECTION
         REAL :: lon,lat
      END TYPE COORD_SECTION

      TYPE SECTION
         CHARACTER(len=60)                    :: section_name        ! name of the sec
         REAL, DIMENSION(2, 2)                :: official_coords     ! longitude and latitude of the extremities of the section as per CMIP protocole
         REAL, DIMENSION(2, 2)                :: refined_coords      ! longitude and latitude of the extremities of the section refined for our ORCA grids
         INTEGER                              :: nber_points         ! number of F-grid points composing the transect
         INTEGER, DIMENSION(5e3)              :: ni                  ! list of i-indices of F-points along the section : len(ni) == nber_points
         INTEGER, DIMENSION(5e3)              :: nj                  ! list of j-indices of F-points along the section : len(nj) == nber_points
      END TYPE SECTION


END MODULE nemo_diag_glovars





