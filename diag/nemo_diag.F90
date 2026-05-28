PROGRAM nemo_diag
   
   !!===============================================================
   !!                 ***    PROGRAM nemo_diag    ***              
   !!                  CMIP6 nemo offline diagnostics
   !!===============================================================
   !! 2018-04 (D. Yang): Original code
   !! 2020-02 (D. Yang): Revise tbnds to bnds in defdim to avoid crash
   !!                    when later "cdo mergetime" in canesm_nemo_diag.sh
   !!                    makes the unwanted change from tbnds to bnds.
   !! 2020-03 (D. Yang): Add getdimnm to accommodate both tbnds & bnds
   !! 2024-04 (G Stanley): Remove T and S trends (not valid with VVL)
   !!---------------------------------------------------------------
   !!
   !!---------------------------------------------------------------
   !! INPUT FIELDS
   !! 1D: gdepw_1d
   !! 2D: e2u, e1v
   !! 2D: u_masstr_vint
   !! 3D: e3u, e3v, umask, vmask
   !! 3D: xmtrpice, xmtrpsnw, xatrp, ymtrpice, ymtrpsnw, yatrp
   !! 4D: umo, vmo, sfx, sfy, hfx, hfy, 
   !! 
   !! OUTPUT FIELDS
   !! 2D: mfo, sfacrossline, hfacrossline, siareaacrossline, simassacrossline, snmassacrossline
   !! 3D: msftbarot
   !!
   !! INPUT FILES
   !! orca_mesh_mask
   !! grid_u
   !! grid_v
   !! grid_t -- Note, grid_t is not currently used, but some code is left in here to possibly help with future work
   !!
   !! OUTPUT FILES
   !! mfo.nc
   !! msftbarot.nc
   !!---------------------------------------------------------------
   USE nemo_diag_glovars     ! global variable declarations
   USE nemo_diag_cal         ! diagnostics calculations
 
   IMPLICIT NONE

   CHARACTER(len=100) :: fname01, fname02, fname03, fname04
   CHARACTER(len=100) :: fname05, fname06, fname07, fname08
   CHARACTER(len=100) :: axis, standard_name, units, calendar
   CHARACTER(len=100) :: long_name, time_origin, bounds
   CHARACTER(len=100) :: dimnm
   INTEGER   :: iou, iou1, iou2, iou3, iou4, iou5, iou6, iou7, iou8
   INTEGER   :: ntrec, id_time, id_tbnds, id_li,id_l, id_s, id_x, id_y, id_z
   INTEGER   :: ntbnds, ndim, ntdim
   INTEGER   :: i, l
   LOGICAL   :: exists
   !INTEGER   :: strlen
   INTEGER, DIMENSION(13)            :: ierr
   REAL, DIMENSION(:), ALLOCATABLE   :: time
   REAL, DIMENSION(:), ALLOCATABLE   :: ytime
   REAL, DIMENSION(nline)            :: line
   REAL, DIMENSION(nline_ice)            :: line_ice
   REAL, DIMENSION(:,:), ALLOCATABLE :: nav_lon_u, nav_lat_u
   REAL, DIMENSION(:,:), ALLOCATABLE :: nav_lon_t, nav_lat_t
   REAL, DIMENSION(:,:), ALLOCATABLE :: time_bnds
   !!-------------------------------------
   !! Establish grid size from input files.
   !!-------------------------------------
   ! number of total dimensions (x, y, deptht, time_counter & tbnds or bnds)
   ntdim = 5
   CALL openfile  ("grid_t", iou)
   CALL getdimlen ('x', iou, imt)
   CALL getdimlen ('y', iou, jmt)
   call getdimlen ('deptht', iou, km)
   CALL getdimlen ('time_counter', iou, lm)      
   ! get grid size for tbnds/bnds
   Do i = 1, ntdim
      CALL getdimnm  (dimnm, iou, i, ndim)
      print*, 'DIM',i,':',dimnm, 'length:', ndim
      IF (dimnm .eq. 'axis_nbounds' .or. dimnm .eq. 'bnds') ntbnds = ndim
   END DO

   !!----------------
   !! Allocate Arrays
   !!----------------
   ALLOCATE( e2u(imt,jmt), e1v(imt,jmt), STAT=ierr(1) )
   ALLOCATE( e3u(imt,jmt,km,lm), e3v(imt,jmt,km,lm), e3t(imt,jmt,km,lm),    &
             umask(imt,jmt,km), vmask(imt,jmt,km), tmask(imt,jmt,km), STAT=ierr(2) )
   ALLOCATE( time(lm), STAT=ierr(3) )
   ALLOCATE( nav_lon_u(imt,jmt), nav_lat_u(imt,jmt), STAT=ierr(4) )
   ALLOCATE( nav_lon_t(imt,jmt), nav_lat_t(imt,jmt), STAT=ierr(5) )
   ALLOCATE( ssh(imt,jmt,lm), u_masstr_vint(imt,jmt,lm), STAT=ierr(6) )
   ALLOCATE( u(imt,jmt,km,lm), v(imt,jmt,km,lm), STAT=ierr(7) )
   ALLOCATE( time_bnds(ntbnds,lm), STAT=ierr(10) )
   ALLOCATE( xmtrpice(imt,jmt,lm), xmtrpsnw(imt,jmt,lm), xatrp(imt,jmt,lm)  )
   ALLOCATE( ymtrpice(imt,jmt,lm), ymtrpsnw(imt,jmt,lm), yatrp(imt,jmt,lm), STAT=ierr(11)  )
   ALLOCATE( umo(imt,jmt,km,lm), vmo(imt,jmt,km,lm),  &
     &       sfx(imt,jmt,km,lm), sfy(imt,jmt,km,lm),  &
     &       hfx(imt,jmt,km,lm), hfy(imt,jmt,km,lm), STAT=ierr(12) )
   ALLOCATE( depthw(km), STAT=ierr(13) )

   IF (MAXVAL(ierr) /=0) THEN
      STOP 'Memory allocation error in cmip6_nemo_offl'
   ENDIF
      
   iou1 =0
   iou2 =0
   iou3 =0
   iou4 =0
   iou5 =0
   iou6 =0
   iou7 =0
   iou8 =0

   !!--------------------
   !! Define NetCDF files   
   !!--------------------
   print*,'Reading data on NEMO grid...'
   fname01='orca_mesh_mask'
   fname02='grid_u'
   fname03='grid_v'
   fname04='grid_t'
   
   !!------------------------------
   !! Open the defined NetCDF files   
   !!------------------------------
   ! mask/grid info
   CALL openfile (fname01,iou1)
   ! ocean physical variables
   CALL openfile (fname02,iou2)
   CALL openfile (fname03,iou3)
   CALL openfile (fname04,iou4)
     
    

   !!-------------------
   !! Get grid/mask data   
   !!-------------------
   CALL getvara ('e2u', iou1, imt*jmt, (/1,1,1/), (/imt,jmt,1/),e2u , 1., 0.)
   CALL getvara ('e1v', iou1, imt*jmt, (/1,1,1/), (/imt,jmt,1/),e1v , 1., 0.)
   CALL getvara ('thkcelluo', iou2, imt*jmt*km*lm, (/1,1,1,1/), (/imt,jmt,km,lm/),e3u , 1., 0.)
   CALL getvara ('thkcellvo', iou3, imt*jmt*km*lm, (/1,1,1,1/), (/imt,jmt,km,lm/),e3v , 1., 0.)
   CALL getvara ('thkcello', iou4, imt*jmt*km*lm, (/1,1,1,1/), (/imt,jmt,km,lm/),e3t , 1., 0.)
   CALL getvara ('umask', iou1, imt*jmt*km, (/1,1,1,1/), (/imt,jmt,km,1/),umask , 1., 0.)
   CALL getvara ('vmask', iou1, imt*jmt*km, (/1,1,1,1/), (/imt,jmt,km,1/),vmask , 1., 0.)
   CALL getvara ('tmask', iou1, imt*jmt*km, (/1,1,1,1/), (/imt,jmt,km,1/),tmask , 1., 0.)
   CALL getvara ('gdepw_1d', iou1, km, (/1,1/), (/km,1/), depthw , 1., 0.)

   !!-------------------------------------
   !! Read in the monthly data from NetCDF
   !!-------------------------------------
   ! time_counter
   CALL getvara ('time_counter', iou2, lm, (/1/), (/lm/), time, 1., 0.)
   ! time_counter attribute
   CALL getatttext (iou2, 'time_counter', 'axis', axis)
   CALL getatttext (iou2, 'time_counter', 'standard_name', standard_name)
   CALL getatttext (iou2, 'time_counter', 'units', units)
   CALL getatttext (iou2, 'time_counter', 'calendar', calendar)
   CALL getatttext (iou2, 'time_counter', 'long_name', long_name)
   CALL getatttext (iou2, 'time_counter', 'time_origin', time_origin)
   CALL getatttext (iou2, 'time_counter', 'bounds', bounds)
   ! time_counter_bounds
   CALL getvara ('time_counter_bounds', iou2, ntbnds*lm, (/1,1/), (/ntbnds,lm/), time_bnds, 1., 0.)
   ! nav_lon on grid_U
   CALL getvara ('nav_lon', iou2, imt*jmt, (/1,1/), (/imt,jmt/), nav_lon_u, 1., 0.)
   ! nav_lat on grid_U
   CALL getvara ('nav_lat', iou2, imt*jmt, (/1,1/), (/imt,jmt/), nav_lat_u, 1., 0.)
   ! u-velocity
   CALL getvara ('uo', iou2, imt*jmt*km*lm, (/1,1,1,1/), (/imt,jmt,km,lm/), u, 1., 0.)
   ! i-direction ocean transport
   CALL getvara ('umo', iou2, imt*jmt*km*lm, (/1,1,1,1/), (/imt,jmt,km,lm/), umo, 1., 0.)
   CALL getvara ('sfx', iou2, imt*jmt*km*lm, (/1,1,1,1/), (/imt,jmt,km,lm/), sfx, 1., 0.)
   CALL getvara ('hfx', iou2, imt*jmt*km*lm, (/1,1,1,1/), (/imt,jmt,km,lm/), hfx, 1., 0.)
   ! vertically integrated mass transport along i-direction (kg/s)
   CALL getvara ('u_masstr_vint', iou2, imt*jmt*lm, (/1,1,1/), (/imt,jmt,lm/), u_masstr_vint, 1., 0.)
   ! i-direction ice transport (not needed for our ice-section)
   CALL getvara ('xmtrpice', iou2, imt*jmt*lm, (/1,1,1/), (/imt,jmt,lm/), xmtrpice, 1., 0.)
   CALL getvara ('xmtrpsnw', iou2, imt*jmt*lm, (/1,1,1/), (/imt,jmt,lm/), xmtrpsnw, 1., 0.)
   CALL getvara ('xatrp', iou2, imt*jmt*lm, (/1,1,1/), (/imt,jmt,lm/), xatrp, 1., 0.)
   ! v-velocity 
   CALL getvara ('vo', iou3, imt*jmt*km*lm, (/1,1,1,1/), (/imt,jmt,km,lm/), v, 1., 0.)
   ! j-direction ocean transport
   CALL getvara ('vmo', iou3, imt*jmt*km*lm, (/1,1,1,1/), (/imt,jmt,km,lm/), vmo, 1., 0.)
   CALL getvara ('sfy', iou3, imt*jmt*km*lm, (/1,1,1,1/), (/imt,jmt,km,lm/), sfy, 1., 0.)
   CALL getvara ('hfy', iou3, imt*jmt*km*lm, (/1,1,1,1/), (/imt,jmt,km,lm/), hfy, 1., 0.)
   ! j-direction ice transport 
   CALL getvara ('ymtrpice', iou3, imt*jmt*lm, (/1,1,1/), (/imt,jmt,lm/), ymtrpice, 1., 0.)
   CALL getvara ('ymtrpsnw', iou3, imt*jmt*lm, (/1,1,1/), (/imt,jmt,lm/), ymtrpsnw, 1., 0.)
   CALL getvara ('yatrp', iou3, imt*jmt*lm, (/1,1,1/), (/imt,jmt,lm/), yatrp, 1., 0.)
   ! nav_lon on grid_T
   CALL getvara ('nav_lon', iou4, imt*jmt, (/1,1/), (/imt,jmt/), nav_lon_t, 1., 0.)
   ! nav_lat on grid_T
   CALL getvara ('nav_lat', iou4, imt*jmt, (/1,1/), (/imt,jmt/), nav_lat_t, 1., 0.)
   ! ssh
   CALL getvara ('zos', iou4, imt*jmt*lm, (/1,1,1/), (/imt,jmt,lm/), ssh, 1., 0.)
   ! WRITE(*,*) 'zos'
   ! ssh(144,45,1,1)=-1.77589 m
   ! WRITE(*,*) ssh(144,45,1)

   print*, '-------------------'
   print*, 'Input data read OK!'
   print*, '-------------------'

   CALL closeall


   !!---------------------------------------------------------
   !! Computations of mfo, msftbarot, opottemptend & osalttend
   !!---------------------------------------------------------
   ALLOCATE( mfo(nline,lm), hfacrossline(nline,lm), sfacrossline(nline,lm), STAT=ierr(1) )

   IF (MAXVAL(ierr) /=0) THEN
       STOP 'Memory allocation error for cmip6_oce_transport'
   ENDIF

   CALL cmip6_oce_transport( umo, vmo, mfo )
   CALL cmip6_oce_transport( hfx, hfy, hfacrossline )
   CALL cmip6_oce_transport( sfx, sfy, sfacrossline )

   DO l = 1,lm
       WRITE(*,*) '--- mfo (Sv) --- time indice l=',l
       WRITE(*,'(15f10.2)')(mfo(i,l) / rho0 * 1e-6, i=1,nline)
       WRITE(*,*) '--- sfacrossline( 1e9 kg/s) --- time indice l=',l
       WRITE(*,'(15f10.5)')(sfacrossline(i,l) * 1e-9, i=1,nline)
       WRITE(*,*) '--- hfacrossline (PW) --- time indice l=',l
       WRITE(*,'(15f10.5)')(hfacrossline(i,l) * 1e-15, i=1,nline)
   END DO


   ALLOCATE( siareaacrossline(nline,lm), simassacrossline(nline,lm), snmassacrossline(nline,lm), STAT=ierr(1) )

   IF (MAXVAL(ierr) /=0) THEN
       STOP 'Memory allocation error for cmip6_ice_transport'
   ENDIF

   CALL cmip6_ice_transport( xatrp,    yatrp,    siareaacrossline )
   CALL cmip6_ice_transport( xmtrpice, ymtrpice, simassacrossline )
   CALL cmip6_ice_transport( xmtrpsnw, ymtrpsnw, snmassacrossline )

   DO l = 1,lm
       WRITE(*,*) '---  siareaacrossline (km2/year) --- time indice l=',l
       WRITE(*,'(15f10.5)')(siareaacrossline(i,l) * 3600*24*365 / 1e6, i=1,nline_ice)
       WRITE(*,*) '--- simassacrossline (km3/year) --- time indice l=',l
       WRITE(*,'(15f10.5)')(simassacrossline(i,l) / 917 * 3600*24*365 / 1e9, i=1,nline_ice)
       WRITE(*,*) '--- snmassacrossline (km3/year) --- time indice l=',l
       WRITE(*,'(15f10.5)')(snmassacrossline(i,l) / 330 * 3600*24*365 / 1e9, i=1,nline_ice)
   END DO

   CALL cmip6_msftbarot

   !!---------------------------------------
   !! Output mfo, msftbarot in NetCDF format
   !!---------------------------------------
   iou = 0
   ntrec = 0
   id_time = 0
   id_tbnds = 0
   id_l = 0
   id_li = 0
   id_s = 0
   id_x = 0
   id_y = 0
   id_z = 0
   !strlen = 31
      
   ! NETCDF output mfo.nc
   DO i = 1, nline
      line(i) = i
   ENDDO
   DO i = 1, nline_ice
      line_ice(i) = i
   ENDDO

   ! If the output file does not exist, abort
   INQUIRE (file="mfo.nc", exist=exists)

   IF (.not. exists) THEN
      print*,"output file mfo.nc not found...creating a new file..."
      !CALL flush(6)
      CALL opennew ("mfo.nc", iou)
      ntrec = 1
      CALL redef (iou)

      ! basic grid specification
      CALL defdim ('time_counter', iou, 0, id_time)
      CALL defdim ('bnds', iou, ntbnds, id_tbnds)
      CALL defdim ('line', iou, nline, id_l)
      CALL defdim ('line_ice', iou, nline_ice, id_li)
      !CALL defdim ('strlen', iou, 31, id_s)
      CALL defvar ('time_counter', iou, 1, (/id_time/), 0., 0., 'T', 'D'   &
                   , long_name, standard_name, units)
      CALL putatttext (iou, 'time_counter', 'calendar', calendar)
      CALL putatttext (iou, 'time_counter', 'time_origin', time_origin)
      CALL putatttext (iou, 'time_counter', 'bounds', bounds)
      CALL defvar ('time_counter_bounds', iou, 2, (/id_tbnds, id_time/), 0., 0., ' ', 'D' &
                   , '', '', '')
      !CALL defvar ('passage', iou, 2, (/id_s, id_l/), 1, 1, 'Y', 'Tstrlen'     &
     !&            , 'ocean passage', 'region', ' ')
      CALL defvar ('line', iou, 1, (/id_l/), 1, 16, ' ', 'I'     &
     &             , 'sections', 'sections', ' ')

      CALL defvar ('mfo', iou, 2, (/id_l, id_time/), 0., 0., ' ', 'F',  &
                   'Sea Water Transport', 'sea_water_transport_across_line', 'kg/s')
      CALL defvar ('sfacrossline', iou, 2, (/id_l, id_time/), 0., 0., ' ', 'F',  &
                   'Ocean Salt Mass Transport across Lines', 'ocean_salt_transport_across_line', 'kg/s')
      CALL defvar ('hfacrossline', iou, 2, (/id_l, id_time/), 0., 0., ' ', 'F',  &
                   'Ocean Heat Transport across Lines', 'ocean_heat_transport_across_line', 'W')

      CALL putatttext (iou, 'mfo',          'coordinates', "time_counter line")
      CALL putatttext (iou, 'sfacrossline', 'coordinates', "time_counter line")
      CALL putatttext (iou, 'hfacrossline', 'coordinates', "time_counter line")

      CALL defvar ('line_ice', iou, 1, (/id_li/), 1, 5, ' ', 'I'     &
     &             , 'sections', 'sections', ' ')
      CALL defvar ('siareaacrossline', iou, 2, (/id_li, id_time/), 0., 0., ' ', 'F',  &
                   'Sea-Ice Area Flux Through Straits', 'sea_ice_area_transport_across_line', 'm2/s')
      CALL putatttext (iou, 'siareaacrossline', 'coordinates', "time_counter line_ice")
      CALL defvar ('simassacrossline', iou, 2, (/id_li, id_time/), 0., 0., ' ', 'F',  &
                   'Sea-Ice Mass Transport Through Straits', 'sea_ice_transport_across_line', 'kg/s')
      CALL putatttext (iou, 'simassacrossline', 'coordinates', "time_counter line_ice")
      CALL defvar ('snmassacrossline', iou, 2, (/id_li, id_time/), 0., 0., ' ', 'F',  &
                   'Snow Mass Transport Through Straits', 'snow_transport_across_line_due_to_sea_ice_dynamics', 'kg/s')
      CALL putatttext (iou, 'snmassacrossline', 'coordinates', "time_counter line_ice")
      CALL enddef (iou)
      ! define the section axis
      !CALL putvara ('passage', iou, nline, (/1/), (/nline/)           &
     !&              , line, 1., 0.)
      CALL putvara ('line', iou, nline, (/1/), (/nline/)           &
     &              , line, 1., 0.)
      CALL putvara ('line_ice', iou, nline_ice, (/1/), (/nline_ice/)           &
     &              , line_ice, 1., 0.)

      CALL putvara ('time_counter', iou, lm, (/1/), (/lm/), time, 1., 0.)
      CALL putvara ('time_counter_bounds', iou, ntbnds*lm, (/1,1/), (/ntbnds,lm/), time_bnds, 1., 0.)
      ! mfo    
      CALL putvara ('mfo', iou, nline*lm, (/1,1/), (/nline, lm/), mfo(:,:), 1., 0.)
      CALL putvara ('sfacrossline', iou, nline*lm, (/1,1/), (/nline, lm/), sfacrossline(:,:), 1., 0.)
      CALL putvara ('hfacrossline', iou, nline*lm, (/1,1/), (/nline, lm/), hfacrossline(:,:), 1., 0.)
      CALL putvara ('siareaacrossline', iou, nline_ice*lm, (/1,1/), (/nline_ice, lm/), siareaacrossline(:,:), 1., 0.)
      CALL putvara ('simassacrossline', iou, nline_ice*lm, (/1,1/), (/nline_ice, lm/), simassacrossline(:,:), 1., 0.)
      CALL putvara ('snmassacrossline', iou, nline_ice*lm, (/1,1/), (/nline_ice, lm/), snmassacrossline(:,:), 1., 0.)
      !ENDDO
      print*, '------------------'
      print*, 'mfo.nc written OK!'
      print*, '------------------'
      call closefile (iou)
   ELSE 
      print*, 'mfo.nc already exists'
   ENDIF

   ! NETCDF output msftbarot.nc
   ! If the output file does not exist, abort
   INQUIRE (file="msftbarot.nc", exist=exists)
   IF (.not. exists) THEN
      print*,"output file msftbarot.nc not found...creating a new file..."
      !call flush(6)
      CALL opennew ("msftbarot.nc", iou)
      ntrec = 1
      CALL redef (iou)

      ! basic grid specification
      CALL defdim ('time_counter', iou, 0, id_time)
      CALL defdim ('bnds', iou, ntbnds, id_tbnds)
      CALL defdim ('x', iou, imt, id_x)
      CALL defdim ('y', iou, jmt, id_y)
      CALL defvar ('time_counter', iou, 1, (/id_time/), 0., 0., 'T', 'D'   &
                   , long_name, standard_name, units)
      CALL putatttext (iou, 'time_counter', 'calendar', calendar)
      CALL putatttext (iou, 'time_counter', 'time_origin', time_origin)
      CALL putatttext (iou, 'time_counter', 'bounds', bounds)
      CALL defvar ('time_counter_bounds', iou, 2, (/id_tbnds, id_time/), 0., 0., ' ', 'D' &
                   , '', '', '')
      !CALL defvar ('nav_lon', iou, 2, (/id_x, id_y/), 0., 0., ' ', 'F', &
      !             'Longitude', 'longitude', 'degrees_east')
      !CALL putatttext (iou, 'nav_lon', 'valid_min', '-180.f')
      !CALL putatttext (iou, 'nav_lon', 'valid_max', '179.9999f')
      !CALL putatttext (iou, 'nav_lon', 'nav_model', 'Default grid')
      !CALL defvar ('nav_lat', iou, 2, (/id_x, id_y/), 0., 0., ' ', 'F', &
      !             'Latitude', 'latitude', 'degrees_north')
      !CALL putatttext (iou, 'nav_lat', 'valid_min', '-78.3935f')
      !CALL putatttext (iou, 'nav_lat', 'valid_max', '89.78919f')
      !CALL putatttext (iou, 'nav_lat', 'nav_model', 'Default grid')
      ! msftbarot
      CALL defvar ('msftbarot', iou, 3, (/id_x, id_y, id_time/), 0., 0., ' ', 'F', &
                   'Ocean Barotropic Mass Streamfunction', 'ocean_barotropic_mass_streamfunction', 'kg/s')
      CALL putatttext (iou, 'msftbarot', 'comment', 'written on f grid')
      CALL putatttext (iou, 'msftbarot', 'coordinates', 'time_counter nav_lat nav_lon')
      CALL enddef (iou)
      !CALL putvara ('nav_lon', iou, imt*jmt, (/1,1/), (/imt, jmt/), nav_lon_u(:,:), 1., 0.)
      !CALL putvara ('nav_lat', iou, imt*jmt, (/1,1/), (/imt, jmt/), nav_lat_u(:,:), 1., 0.)
      CALL putvara ('time_counter', iou, lm, (/1/), (/lm/), time, 1., 0.)
      CALL putvara ('time_counter_bounds', iou, ntbnds*lm, (/1,1/), (/ntbnds,lm/), time_bnds, 1., 0.)
      CALL putvara ('msftbarot', iou, imt*jmt*lm, (/1,1,1/), (/imt, jmt, lm/), &
                     msftbarot(:,:,:), 1., 0.)
      print*, '------------------------'
      print*, 'msftbarot.nc written OK!'
      print*, '------------------------'

      CALL closefile (iou)
   ELSE
      print*, 'msftbarot.nc already exists'
   ENDIF

END PROGRAM nemo_diag
