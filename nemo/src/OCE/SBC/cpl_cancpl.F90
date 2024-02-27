MODULE cpl_cancpl
!DIR$ NOOPTIMIZE
  !!=======================================================================
  !!                    ***  MODULE cpl_cancpl  ***
  !!
  !! Coupled ocean-atmosphere using the coupler CanCPL
  !!
  !! This module is intended to serve the same function as cpl_oasis3 does
  !! in nemo v3.4.1, except (of course) it will communicate with CanCPL
  !!
  !! Larry Solheim Aug,2015
#if defined key_cancpl
  !!=======================================================================
  !!-----------------------------------------------------------------------
  !!   'lk_cancpl'                    coupled Ocean/Atmosphere via CanCPL
  !!-----------------------------------------------------------------------
  !!   cpl_cancpl_init     : initialize coupled mode communication
  !!   cpl_cancpl_define   : define all fields to be sent of received
  !!   cpl_cancpl_snd      : send fields in coupled mode
  !!   cpl_cancpl_rcv      : receive fields in coupled mode
  !!   cpl_cancpl_freq     : return the coupling frequency of a given field
  !!   cpl_cancpl_finalize : finalize the coupled mode communication
  !!-----------------------------------------------------------------------

  !--- CanCPL variables/routines common to all component models
  use com_cpl

  use par_oce                      ! ocean parameters
  use dom_oce                      ! ocean space and time domain
  use in_out_manager               ! I/O manager
  use lbclnk                       ! ocean lateral boundary conditions (or mpp link)
  use timing
  use par_kind, only : wp
  use lib_mpp, only : mpi_comm_oce, ctl_stop, mppgather, mppsync, mppscatter, mppstop, mpp_max
  use lib_mpp, only : reconstruct_global_2d, mppgather_scalar_integer
  use cpl_types, only : srcv, ssnd, FLD_C, FLD_CPL, nmaxfld

  implicit none
  private

  public :: cpl_cancpl_init
  public :: cpl_cancpl_define
  public :: cpl_cancpl_snd
  public :: cpl_cancpl_rcv
  public :: cpl_cancpl_freq
  public :: cpl_cancpl_finalize
  public :: set_cancpl_params
  public :: check_value2d, check_value3d
  public :: query_start_cpl2ocn

  logical, public, parameter ::   lk_cpl = .true.   !: coupled flag
  integer, public, save      ::   oasis_idle = 0    !: return code if no send or recv
  integer, public, save      ::   oasis_rcv  = 1    !: return code if field received
  integer, public, save      ::   oasis_snd  = 2    !: return code if field sent

  !--- These are defined in com_cpl
  public :: cpl_vinfo_t, find_cpl_vinfo
  public :: bcast_inter, cpl_time_string, cpl_elapsed_time_secs, cpl_master

  integer            ::   nerror        ! return error code

  integer :: nn_fsbc, nn_ice
  !--- tmp space for use with MPI gather/scatter operations
  real(wp), allocatable, save, dimension(:,:,:), private :: png

  !--- tmp char space
  character(512), save :: strng

  !--- Work space used to temporarily hold fields passed via MPI
  integer, parameter    :: maxx=8392704  !---4098x2048 = (2+2^12)x(2^11)
  real(kind=8), save    :: wrk(maxx)
  integer(kind=8), save :: ibuf(8)

  !--- A derived type holding coupler related information
  !--- cpl_vinfo_t is defined in the com_cpl module
  type(cpl_vinfo_t), save :: cpl_vinfo

  !--- NOTE: nproc is not equal to the MPI task in model_communicator since it will always
  !--- be one of 0,1,2,...(jpnij-1) and the AGCM gets the first set of MPI tasks.
  !--- However nproc == 0 should still correspond with the ocn_master task
  !--- nproc is use associated through the module dom_oce

contains


  !DBG
  subroutine check_value2d(name,var,kt,msg,mode)
    character(*) :: name
    real(wp) :: var(:,:)
    integer :: kt
    character(*), optional :: msg
    integer, optional :: mode
    real(wp) :: absmaxval
    integer :: lmode, iu
    logical :: exists
    character(256) :: strng
    if ( present(mode) ) then
      lmode = mode
    else
      lmode = 0
    endif
    absmaxval = max(abs(maxval(var)), abs(minval(var)))
    if ( absmaxval /= 0.0_wp ) then
      if ( present(msg) ) then
         write(numout,*)"** EE ** kt=",kt,"  absolute max value of ", &
              trim(name)," on tile ",narea," is non-zero.   ",absmaxval,"  ",trim(msg)
      else
         write(numout,*)"** EE ** kt=",kt,"  absolute max value of ", &
              trim(name)," on tile ",narea," is non-zero.   ",absmaxval
      endif
      if ( lmode == 0 ) then
        call ctl_stop("STOP", " check_value2d", trim(name)//" is out of range")
      endif
    endif
    if ( lmode == 2 ) then
      strng=" "
      write(strng,'("out.",a,"_",i4.4)')trim(name),narea-1
      inquire(file=trim(strng),exist=exists)
      if ( .not. exists ) then
        !--- Only write the first time this variable is passed
        iu = 827+narea
        open(iu,file=trim(strng),form="unformatted")
        write(iu) var
        close(iu)
      endif
    endif
  end subroutine check_value2d

  subroutine check_value3d(name,var,kt,msg,mode)
    character(*) :: name
    real(wp) :: var(:,:,:)
    integer :: kt
    character(*), optional :: msg
    integer, optional :: mode
    real(wp) :: absmaxval
    integer :: lmode, iu
    logical :: exists
    character(256) :: strng
    if ( present(mode) ) then
      lmode = mode
    else
      lmode = 0
    endif
    absmaxval = max(abs(maxval(var)), abs(minval(var)))
    absmaxval = max(abs(maxval(var)), abs(minval(var)))
    if ( absmaxval /= 0.0_wp ) then
      if ( present(msg) ) then
         write(numout,*)"** EE ** kt=",kt,"  absolute max value of ", &
              trim(name)," on tile ",narea," is non-zero.   ",absmaxval,"  ",trim(msg)
      else
         write(numout,*)"** EE ** kt=",kt,"  absolute max value of ", &
              trim(name)," on tile ",narea," is non-zero.   ",absmaxval
      endif
      if ( lmode == 0 ) then
        call ctl_stop("STOP", " check_value2d", trim(name)//" is out of range")
      endif
    endif
    if ( lmode == 2 ) then
      strng=" "
      write(strng,'("out.",a,"_",i4.4)')trim(name),narea-1
      inquire(file=trim(strng),exist=exists)
      if ( .not. exists ) then
        !--- Only write the first time this variable is passed
        iu = 927+narea
        open(iu,file=trim(strng),form="unformatted")
        write(iu) var
        close(iu)
      endif
    endif
  end subroutine check_value3d

  subroutine dump_array1d(name,var,pos)
    character(*) :: name
    real(wp) :: var(:)
    integer, optional :: pos
    integer :: lpos, iu
    logical :: exists
    character(256) :: strng
    if ( present(pos) ) then
      lpos = pos
    else
      lpos = 0
    endif
    strng=" "
    write(strng,'("out.",a,"_",i4.4)')trim(name),narea-1
    iu = 727+narea
    if ( lpos == 0 ) then
      !--- Only write the first time this name is used
      inquire(file=trim(strng),exist=exists)
      if ( .not. exists ) then
        open(iu,file=trim(strng),form="unformatted")
        write(iu) var
        close(iu)
      endif
    else if ( lpos == 1 ) then
      !--- Overwrite the file each time a write is requested
      open(iu,file=trim(strng),form="unformatted")
      rewind(iu)
      write(iu) var
      close(iu)
    else if ( lpos == 2 ) then
      !--- Append to the file each time a write is requested
      open(iu,file=trim(strng),form="unformatted",position="append")
      write(iu) var
      close(iu)
    endif
  end subroutine dump_array1d

  subroutine dump_array2d(name,var,pos)
    character(*) :: name
    real(wp) :: var(:,:)
    integer, optional :: pos
    integer :: lpos, iu
    logical :: exists
    character(256) :: strng
    if ( present(pos) ) then
      lpos = pos
    else
      lpos = 0
    endif
    strng=" "
    write(strng,'("out.",a,"_",i4.4)')trim(name),narea-1
    iu = 727+narea
    if ( lpos == 0 ) then
      !--- Only write the first time this name is used
      inquire(file=trim(strng),exist=exists)
      if ( .not. exists ) then
        open(iu,file=trim(strng),form="unformatted")
        write(iu) var
        close(iu)
      endif
    else if ( lpos == 1 ) then
      !--- Overwrite the file each time a write is requested
      open(iu,file=trim(strng),form="unformatted")
      rewind(iu)
      write(iu) var
      close(iu)
    else if ( lpos == 2 ) then
      !--- Append to the file each time a write is requested
      open(iu,file=trim(strng),form="unformatted",position="append")
      write(iu) var
      close(iu)
    endif
  end subroutine dump_array2d

  subroutine dump_array3d(name,var,pos)
    character(*) :: name
    real(wp) :: var(:,:,:)
    integer, optional :: pos
    integer :: lpos, iu
    logical :: exists
    character(256) :: strng
    if ( present(pos) ) then
      lpos = pos
    else
      lpos = 0
    endif
    strng=" "
    write(strng,'("out.",a,"_",i4.4)')trim(name),narea-1
    iu = 727+narea
    if ( lpos == 0 ) then
      !--- Only write the first time this name is used
      inquire(file=trim(strng),exist=exists)
      if ( .not. exists ) then
        open(iu,file=trim(strng),form="unformatted")
        write(iu) var
        close(iu)
      endif
    else if ( lpos == 1 ) then
      !--- Overwrite the file each time a write is requested
      open(iu,file=trim(strng),form="unformatted")
      rewind(iu)
      write(iu) var
      close(iu)
    else if ( lpos == 2 ) then
      !--- Append to the file each time a write is requested
      open(iu,file=trim(strng),form="unformatted",position="append")
      write(iu) var
      close(iu)
    endif
  end subroutine dump_array3d

  subroutine cpl_cancpl_init( kl_comm )
     !!-------------------------------------------------------------------
     !!             ***  ROUTINE cpl_cancpl_init  ***
     !!
     !! ** Purpose :   Initialize coupled mode communication for ocean
     !!    exchange between AGCM, OGCM and COUPLER.
     !!--------------------------------------------------------------------------
     integer, intent(out) ::   kl_comm   ! MPI group ID for the ocean comm_world
     !!--------------------------------------------------------------------------

     integer(kind=impi) :: rank, ierr
     integer(kind=impi) :: local_ocn_comm

     !!============================================
     !! WARNING: No write in numout in this routine
     !!============================================

     !--- Initialize groups for cpl, atm, ocn, ice, ...
     !    This will, among other things, define the communicator for all model components,
     !      as well as cpl_master, atm_master, ocn_master
     !      It also returns an local ocean only communicator as local_ocn_comm
     !    NOTE: ocn_master is the rank in model_communicator not the rank in local_ocn_comm
     local_ocn_comm = -1
     call define_group('ocn', local_ocn_comm)
     call init_common_coupler_parameters()

     kl_comm  = local_ocn_comm

     !---Determine the rank of the calling process in model_communicator
     call mpi_comm_rank ( model_communicator, rank, ierr )

     !--- ocn_master is defined during the call to define_group
     if ( rank == ocn_master ) then
       !--- Write to stdout (unit 6) since numout is not attached yet
       write(6,*) 'cpl_cancpl_init: ocean comm_world = ',kl_comm
       call flush(6)
     endif

  end subroutine cpl_cancpl_init


  subroutine cpl_cancpl_define( krcv, ksnd, kcplmodel, potential_snd_order )
     !!-------------------------------------------------------------------
     !!             ***  ROUTINE cpl_cancpl_define  ***
     !!
     !! ** Purpose :   Define grid and field information for ocean
     !!    exchange between AGCM, OGCM and COUPLER, and check that the
     !!    proposed send/receive operations from the coupler match up.
     !!
     !!    Note that the potential send order is defined by potential_snd_order,
     !!     while the receive order is defined by looping through the sequential
     !!     indices from 1:krcv
     !!--------------------------------------------------------------------
     integer, intent(in) :: krcv                ! Number of all possible fields received
     integer, intent(in) :: ksnd                ! Number of all possible fields sent
     integer, intent(in) :: kcplmodel           ! Number of models to send too. Note this is a dummy argument for now
                                                ! so that the interface matches the oasis equivalent
     integer, dimension(ksnd), intent(in) :: potential_snd_order ! the hardcoded possible send order from nemo
                                                                 !  (see sbc_cpl_snd)

     !--- Local
     integer :: ji,jc,jx
     integer :: cpl_order_index, ssnd_index
     character(len=8) :: zclname
     integer :: ldbg=1
     integer(kind=impi) :: rank, ierr
     integer :: verbose=2
     integer :: min_rank, min_index

     !--- Determine the rank of the calling process in model_communicator
     call mpi_comm_rank ( model_communicator, rank, ierr )

     if ( rank == ocn_master ) then
       write(numout,*)
       write(numout,*) 'cpl_cancpl_define: initialize coupled ocean/atmosphere'
       write(numout,*) '~~~~~~~~~~~~~~~~~'
       write(numout,*)
       call flush(numout)
     endif

     if ( rank == ocn_master .and. verbose > 1 ) then
       write(numout,*) 'cpl_cancpl_define: Assign sent variables'
       call flush(numout)
     endif

     ! ---------------------------------------------------
     ! ... Check send/receive order arrays (from com_cpl)
     ! ---------------------------------------------------
     !  This will avoid lock ups in the communication calls to the coupler
     !      and make sure we are sending / receiving the expected fields
     !
     !--- Send variables
     cpl_order_index = 1
     do ji = 1, ksnd
       ssnd_index = potential_snd_order(ji)
       if ( ssnd(ssnd_index)%laction ) then
           ! check if there are multiple categories (ie ice thickness)
           if ( ssnd(ji)%nct > 1 ) then
               write(numout,*) "cpl_cancpl_define: Sending multiple categories not supported"
               call ctl_stop("STOP", "cpl_cancpl_define", "Sending multiple categories not supported")
           end if

           ! make sure order matches
           if ( trim(adjustl(ssnd(ssnd_index)%clname)) /= trim(adjustl(nemo_send_var(cpl_order_index))) ) then
               write(numout,*) "COUPLER SEND ORDER MISMATCH"
               write(numout,*) "  NEMO WANTS TO SEND ", trim(adjustl(ssnd(ssnd_index)%clname)), " AT SEND", cpl_order_index
               write(numout,*) "  BUT CANCPL EXPECTS ", trim(adjustl(nemo_send_var(cpl_order_index)))
               write(numout,*) "UPDATE nl_coupler_par!"
               write(6,*) "COUPLER SEND ORDER MISMATCH"
               write(6,*) "  NEMO WANTS TO SEND ", trim(adjustl(ssnd(ssnd_index)%clname)), " AT SEND", cpl_order_index
               write(6,*) "  BUT CANCPL EXPECTS ", trim(adjustl(nemo_send_var(cpl_order_index)))
               write(6,*) "UPDATE nl_coupler_par!"
               call ctl_stop("STOP", "cpl_cancpl_define", "Send order mismatch")
           else
               ! send order matches, check next variable
               cpl_order_index = cpl_order_index + 1
           end if
       end if
     end do

     !--- Recv variables
     cpl_order_index = 1
     do ji = 1, krcv
        ! sbc_cpl_rcv simply loops over srcv, so we can just check that
        if ( srcv(ji)%laction ) then
            ! check if there are multiple categories
            if ( srcv(ji)%nct > 1 ) then
                write(numout,*) "cpl_cancpl_define: Receiving multiple categories not supported"
                call ctl_stop("STOP", "cpl_cancpl_define", "Receiving multiple categories not supported")
            end if

            ! make sure order matches
            if ( trim(adjustl(srcv(ji)%clname)) /= trim(adjustl(nemo_recv_var(cpl_order_index))) ) then
                write(numout,*) "COUPLER RECV ORDER MISMATCH"
                write(numout,*) "  NEMO WANTS TO RECV ", trim(adjustl(srcv(ji)%clname)), "AT RECV", cpl_order_index
                write(numout,*) "  BUT CANCPL EXPECTS ", trim(adjustl(nemo_recv_var(cpl_order_index)))
                write(numout,*) "UPDATE nl_coupler_par!"
                write(6,*) "COUPLER RECV ORDER MISMATCH"
                write(6,*) "  NEMO WANTS TO RECV ", trim(adjustl(srcv(ji)%clname)), "AT RECV", cpl_order_index
                write(6,*) "  BUT CANCPL EXPECTS ", trim(adjustl(nemo_recv_var(cpl_order_index)))
                write(6,*) "UPDATE nl_coupler_par!"
                call ctl_stop("STOP", "cpl_cancpl_define", "Receive order mismatch")
            else
                ! recv order matches, check next variable
                cpl_order_index = cpl_order_index + 1
            end if
        end if
     end do
     !--------------------------------------------------------------------------------
     ! Assign values that will be communicated to CanCPL during cpl_initialize_events
     !--------------------------------------------------------------------------------

     !--- Set a value for nemo_rn_rdt, defined in com_cpl
     !--- rn_rdt is defined in the module dom_oce
     nemo_rn_rdt = nint(rn_rdt,8)

     !--- Set a value for nemo_nn_ice, defined in com_cpl
     nemo_nn_ice = nn_ice

     !--- Set a value for nemo_nn_fsbc, defined in com_cpl
     !--- nn_fsbc is defined in the namelist namsbc
     nemo_nn_fsbc = nn_fsbc

     !--- Set a value for nemo_nn_it000, defined in com_cpl
     !--- nn_it000 is defined in the module in_out_manager
     nemo_nn_it000 = nn_it000

     !--- Set a value for nemo_nn_it000, defined in com_cpl
     !--- nn_itend is defined in the module in_out_manager
     nemo_nn_itend = nn_itend

     !--- Set a value for nemo_nn_it000, defined in com_cpl
     !--- nn_date0 is defined in the module in_out_manager
     nemo_nn_date0 = nn_date0

     !--- Set a value for nemo_ncat, defined in com_cpl
     !--- ncat is defined in the CICE module ice_domain_size
#if defined key_cice
     nemo_ncat = ncat
#else
     nemo_ncat = 1
#endif

     !--- Set values for nemo_jpiglo and nemo_jpjglo, defined in com_cpl
     !--- jpiglo and jpjglo are defined in the module par_oce
     nemo_jpiglo = jpiglo
     nemo_jpjglo = jpjglo

     if ( rank == ocn_master .and. verbose > 1 ) then
       write(6,*)"cpl_cancpl_define: READ namsbc_cpl namelist"
       call flush(6)
     endif

    !--- Gather glamt into nemo_glamt (found in com_cpl)
    !--- glamt is found in module dom_oce
    call cpl_gather("glamt", rank)

    !--- Gather glamu into nemo_glamu (found in com_cpl)
    !--- glamu is found in module dom_oce
    call cpl_gather("glamu", rank)

    !--- Gather glamv into nemo_glamv (found in com_cpl)
    !--- glamv is found in module dom_oce
    call cpl_gather("glamv", rank)

    !--- Gather glamf into nemo_glamf (found in com_cpl)
    !--- glamf is found in module dom_oce
    call cpl_gather("glamf", rank)

    !--- Gather gphit into nemo_gphit (found in com_cpl)
    !--- gphit is found in module dom_oce
    call cpl_gather("gphit", rank)

    !--- Gather gphiu into nemo_gphiu (found in com_cpl)
    !--- gphiu is found in module dom_oce
    call cpl_gather("gphiu", rank)

    !--- Gather gphiv into nemo_gphiv (found in com_cpl)
    !--- gphiv is found in module dom_oce
    call cpl_gather("gphiv", rank)

    !--- Gather gphif into nemo_gphif (found in com_cpl)
    !--- gphif is found in module dom_oce
    call cpl_gather("gphif", rank)

    !--- Gather e1t into nemo_e1t (found in com_cpl)
    !--- e1t is found in module dom_oce
    call cpl_gather("e1t", rank)

    !--- Gather e1u into nemo_e1u (found in com_cpl)
    !--- e1u is found in module dom_oce
    call cpl_gather("e1u", rank)

    !--- Gather e1v into nemo_e1v (found in com_cpl)
    !--- e1v is found in module dom_oce
    call cpl_gather("e1v", rank)

    !--- Gather e1f into nemo_e1f (found in com_cpl)
    !--- e1f is found in module dom_oce
    call cpl_gather("e1f", rank)

    !--- Gather e2t into nemo_e2t (found in com_cpl)
    !--- e2t is found in module dom_oce
    call cpl_gather("e2t", rank)

    !--- Gather e2u into nemo_e2u (found in com_cpl)
    !--- e2u is found in module dom_oce
    call cpl_gather("e2u", rank)

    !--- Gather e2v into nemo_e2v (found in com_cpl)
    !--- e2v is found in module dom_oce
    call cpl_gather("e2v", rank)

    !--- Gather e2f into nemo_e2f (found in com_cpl)
    !--- e2f is found in module dom_oce
    call cpl_gather("e2f", rank)

     !--- Gather tmask_i into nemo_tmask (found in com_cpl)
     !--- tmask_i is found in module dom_oce
     call cpl_gather("tmask_i", rank)

     !--- Gather umask (level 1) into nemo_umask (found in com_cpl)
     !--- umask is found in module dom_oce
     call cpl_gather("umask", rank)

     !--- Gather vmask (level 1) into nemo_vmask (found in com_cpl)
     !--- vmask is found in module dom_oce
     call cpl_gather("vmask", rank)

     !--- Gather fmask (level 1) into nemo_fmask (found in com_cpl)
     !--- fmask is found in module dom_oce
     call cpl_gather("fmask", rank)

     if ( rank == ocn_master .and. verbose > 1 ) then
       write(6,*)"cpl_cancpl_define: call cpl_initialize_events()"
       call flush(6)
     endif

     !--- Initialize coupler events and broadcast global variables
     call cpl_initialize_events()

     if ( rank == ocn_master .and. verbose > 1 ) then
       write(6,*)"cpl_cancpl_define: call bcastGroup(cpl_time_string, cpl_master, model_communicator)"
       write(6,*)"cpl_cancpl_define: cpl_master = ",cpl_master
       write(6,*)"cpl_cancpl_define: model_communicator = ",model_communicator
       call flush(6)
     endif

     !--- Broadcast the initial date and time from the coupler to all tasks
     !--- cpl_time_string is defined in com_cpl
     call bcastGroup(cpl_time_string, cpl_master, model_communicator)

     ! -----------------------------------------------------------------
     ! ... Assign MPI tags to ssnd and srcv variables
     !--- This must be done after the call to cpl_initialize_events
     !--- because it will define these tags
     ! -----------------------------------------------------------------
     if ( nemo_n_send_var > 0 ) then
       do ji=1,nemo_n_send_var
         cpl_vinfo = find_cpl_vinfo( name=trim(nemo_send_var(ji)) )
         do jx=1,nmaxfld
           if ( trim(adjustl(nemo_send_var(ji))) .eq. trim(adjustl(ssnd(jx)%clname)) ) then
             !--- jx is the index in ssnd for this name
             do jc=1,ssnd(jx)%nct
               ssnd(jx)%nid(jc,1) = cpl_vinfo%tag
             enddo
           endif
         enddo
         if ( rank == ocn_master .and. verbose > -1 ) then
           !--- Write to NEMO's ocean.output file
           write(numout,*) "cpl_cancpl_define: Send field ",ji, &
               "  name=",trim(nemo_send_var(ji))," tag=",cpl_vinfo%tag
           call flush(numout)

           !--- Also write to stdout (unit 6)
           write(6,*) "cpl_cancpl_define: Send field ",ji, &
               "  name=",trim(nemo_send_var(ji))," tag=",cpl_vinfo%tag
           call flush(6)
         endif
       enddo
     endif

     if ( nemo_n_recv_var > 0 ) then
       do ji=1,nemo_n_recv_var
         cpl_vinfo = find_cpl_vinfo( name=trim(nemo_recv_var(ji)) )
         do jx=1,nmaxfld
           if ( trim(adjustl(nemo_recv_var(ji))) .eq. trim(adjustl(srcv(jx)%clname)) ) then
             !--- jx is the index in srcv for this name
             do jc=1,srcv(jx)%nct
               srcv(jx)%nid(jc,1) = cpl_vinfo%tag
             enddo
           endif
         enddo
         if ( rank == ocn_master .and. verbose > -1 ) then
           !--- Write to NEMO's ocean.output file
           write(numout,*) "cpl_cancpl_define: Recv field ",ji, &
               "  name=",trim(nemo_recv_var(ji))," tag=",cpl_vinfo%tag
           call flush(numout)

           !--- Also write to stdout (unit 6)
           write(6,*) "cpl_cancpl_define: Recv field ",ji, &
               "  name=",trim(nemo_recv_var(ji))," tag=",cpl_vinfo%tag
           call flush(6)
         endif
       enddo
     endif

  end subroutine cpl_cancpl_define

  subroutine cpl_gather(vname, rank)
    character(*), intent(in) :: vname
    integer(kind=impi), intent(in) :: rank

    !--- Gather the variable vname into a global array named nemo_vname
    !--- This data is then sent to the coupler in cpl_initialize_events

    select case (trim(adjustl(vname)))
      case ("glamt")
        call reconstruct_global_2d_ptr(glamt,0,nemo_glamt,'T')

      case ("glamu")
        call reconstruct_global_2d_ptr(glamu,0,nemo_glamu)

      case ("glamv")
        call reconstruct_global_2d_ptr(glamv,0,nemo_glamv)

      case ("glamf")
        call reconstruct_global_2d_ptr(glamf,0,nemo_glamf)

      case ("gphit")
        call reconstruct_global_2d_ptr(gphit,0,nemo_gphit,'T')

      case ("gphiu")
        call reconstruct_global_2d_ptr(gphiu,0,nemo_gphiu)

      case ("gphiv")
        call reconstruct_global_2d_ptr(gphiv,0,nemo_gphiv)

      case ("gphif")
        call reconstruct_global_2d_ptr(gphif,0,nemo_gphif)

      case ("e1t")
        call reconstruct_global_2d_ptr(e1t,0,nemo_e1t,'T')

      case ("e1u")
        call reconstruct_global_2d_ptr(e1u,0,nemo_e1u)

      case ("e1v")
        call reconstruct_global_2d_ptr(e1v,0,nemo_e1v)

      case ("e1f")
        call reconstruct_global_2d_ptr(e1f,0,nemo_e1f)

      case ("e2t")
        call reconstruct_global_2d_ptr(e2t,0,nemo_e2t,'T')

      case ("e2u")
        call reconstruct_global_2d_ptr(e2u,0,nemo_e2u)

      case ("e2v")
        call reconstruct_global_2d_ptr(e2v,0,nemo_e2v)

      case ("e2f")
        call reconstruct_global_2d_ptr(e2f,0,nemo_e2f)

      case ("tmask_i")
        call reconstruct_global_2d_ptr(tmask_i,0,nemo_tmask, 'T')

      case ("tmask")
        call reconstruct_global_2d_ptr(tmask(:,:,1),0,nemo_tmask, 'T')

      case ("umask")
        call reconstruct_global_2d_ptr(umask(:,:,1),0,nemo_umask)

      case ("vmask")
        call reconstruct_global_2d_ptr(vmask(:,:,1),0,nemo_vmask)

      case ("fmask")
        call reconstruct_global_2d_ptr(fmask(:,:,1),0,nemo_fmask)

      case default
        write(6,*)"cpl_gather: Invalid variable name ",trim(vname)
        call flush(6)

    end select
  end subroutine cpl_gather

  SUBROUTINE reconstruct_global_2d_ptr( ptab, kp, pio, grid )
      !!----------------------------------------------------------------------
      !!                  ***  routine mppscatter  ***
      !!
      !! ** Purpose :   Reconstruct a global 2d array from each subdomain.
      !!                This wrapper is needed for cpl_cancpl which might need
      !!                to allocate memory
      !!
      !!----------------------------------------------------------------------
      REAL(wp), DIMENSION(jpi,jpj)      , INTENT(IN   )  ::   ptab   ! subdomain array input
      INTEGER                           , INTENT(IN   )  ::   kp     ! Tag (not used with MPI
      REAL(wp), DIMENSION(:,:), POINTER , INTENT(  OUT)  ::   pio    ! output array
      CHARACTER(LEN=1),         OPTIONAL, INTENT(IN)     ::   grid   ! grid type    (T,U,V,F)

      REAL, DIMENSION(jpi,jpj) :: ptab_local

      IF (.NOT. ASSOCIATED(pio)) ALLOCATE(pio(jpiglo,jpjglo))
      IF (PRESENT(grid))  THEN
         ptab_local(:,:) = ptab(:,:)
         call lbc_lnk('cpl_cancpl_snd', ptab_local, grid, 1.)
         CALL reconstruct_global_2d(ptab_local, kp, pio)
      ELSE
         CALL reconstruct_global_2d(ptab, kp, pio)
      ENDIF


  END SUBROUTINE reconstruct_global_2d_ptr


  subroutine copy_1d_to_3d_global(wrk, png)
    !------------------------------------------------------------------------
    !--- Copy values from a global 1D wrk array containing data received from
    !--- the agcm to global 3D array suitable for use with mppscatter
    !------------------------------------------------------------------------
    real(kind=8), intent(in) :: wrk(:)
    real(wp), intent(out) :: png(jpi,jpj,jpnij)

    !--- Local
    real(kind=8) :: glob_arr(jpiglo, jpjglo)

    glob_arr = 0.0_8
    glob_arr(1:jpiglo,1:jpjglo) = reshape( wrk(1:jpiglo*jpjglo), (/ jpiglo,jpjglo /) )

    call copy_2d_to_3d_global(glob_arr, png)

  end subroutine copy_1d_to_3d_global

  subroutine copy_2d_to_3d_global(glob_a2d, png)
    !------------------------------------------------------------------------
    !--- Copy values from a global 2D array dimensioned (jpiglo, jpjglo)
    !--- to a global 3D array suitable for use with mppscatter
    !------------------------------------------------------------------------
    real(kind=8) :: glob_a2d(jpiglo, jpjglo)
    real(wp), intent(out) :: png(jpi,jpj,jpnij)

    !--- Local
    integer :: ji, jj, jn, ji_glob, jj_glob

    do jn = 1,jpnij
      !--- jn loops over all subdomains
      png(:,:,jn) = 0.0_8
      do ji=nldit(jn),nleit(jn)
        do jj=nldjt(jn),nlejt(jn)
          !--- nimppt(jn),njmppt(jn) are the global indicies corresponding to the
          !--- (1,1) grid cell in the local index space of the current subdomain
          ji_glob = ji + nimppt(jn) - 1
          jj_glob = jj + njmppt(jn) - 1
          if ( ji_glob < 1      .or. jj_glob < 1 .or. &
               ji_glob > jpiglo .or. jj_glob > jpjglo ) then
            write(6,*)'copy_2d_to_3d_global: Global index is out of range.'
            write(6,*)'jn, ji, jj, ji_glob, jj_glob: ',jn, ji, jj, ji_glob, jj_glob
            call ctl_stop("STOP", "copy_2d_to_3d_global", "Global index is out of range")
          endif
          png(ji,jj,jn) = glob_a2d(ji_glob,jj_glob)
        enddo
      enddo
    enddo

  end subroutine copy_2d_to_3d_global

  subroutine copy_3d_to_1d_global(wrk, png)
    !------------------------------------------------------------------------
    !--- Copy values from a global 3D array containing data from a recent
    !--- call to mppgather to a global 1D wrk array to be sent to the agcm
    !------------------------------------------------------------------------
    real(kind=8), intent(out) :: wrk(:)
    real(wp), intent(in) :: png(jpi,jpj,jpnij)

    !--- Local
    real(kind=8) :: glob_arr(jpiglo, jpjglo)

    call  copy_3d_to_2d_global(glob_arr, png)

    wrk = 0.0_8
    wrk(1:jpiglo*jpjglo) = reshape( glob_arr(1:jpiglo,1:jpjglo), (/ jpiglo*jpjglo /) )

  end subroutine copy_3d_to_1d_global

  subroutine copy_3d_to_2d_global(glob_a2d, png)
    !------------------------------------------------------------------------
    !--- Copy values from a global 3D array containing data from a recent
    !--- call to mppgather to a global 2D array to be sent to the agcm
    !------------------------------------------------------------------------
    real(kind=8), intent(out) :: glob_a2d(jpiglo, jpjglo)
    real(wp), intent(in) :: png(jpi,jpj,jpnij)

    !--- Local
    integer :: ji, jj, jn, ji_glob, jj_glob

    glob_a2d = 0.0_8
    do jn = 1,jpnij
      !--- jn loops over all subdomains
      do ji=nldit(jn),nleit(jn)
        do jj=nldjt(jn),nlejt(jn)
          !--- nimppt(jn),njmppt(jn) are the global indicies corresponding to the
          !--- (1,1) grid cell in the local index space of the current subdomain
          ji_glob = ji + nimppt(jn) - 1
          jj_glob = jj + njmppt(jn) - 1
          if ( ji_glob < 1      .or. jj_glob < 1 .or. &
               ji_glob > jpiglo .or. jj_glob > jpjglo ) then
            write(6,*)'copy_3d_to_2d_global: Global index is out of range.'
            write(6,*)'jn, ji, jj, ji_glob, jj_glob: ',jn, ji, jj, ji_glob, jj_glob
            call ctl_stop("STOP", "copy_3d_to_2d_global", "Global index is out of range")
          endif
          glob_a2d(ji_glob,jj_glob) = png(ji,jj,jn)
        enddo
      enddo
    enddo

  end subroutine copy_3d_to_2d_global


  subroutine cpl_cancpl_snd( kid, kstep, pdata, kinfo )
     !!---------------------------------------------------------------------
     !!              ***  ROUTINE cpl_cancpl_snd  ***
     !!
     !! ** Purpose : - At each coupling time step,this routine sends the field
     !!                associated with the index kid to the coupler
     !!----------------------------------------------------------------------
     !--- Index in the array ssnd of the variable to be sent to the coupler
     integer,  intent(in)  :: kid

     !--- Ocean time in seconds
     integer,  intent(in)  :: kstep

     !--- pdata contains data on the local domain (local MPI task) to be sent
     !--- It will be dimensioned pdata(jpi, jpj, ssnd(kid)%nct)
     real(wp), intent(in   )  :: pdata(:,:,:)

     !--- Integer flag to indicate if srcv(kid) was sent or not
     !--- kinfo = OASIS_idle means the field was not sent to the coupler
     !--- kinfo = OASIS_snd  means the field was sent to the coupler
     integer,  intent(out) :: kinfo

     !-- Local
     integer :: jc
     integer :: ldbg=1
     integer :: freq
     integer(kind=impi) :: rank, ierr
     integer :: idx, nwrds
     integer :: verbose=3
     real(wp), dimension(jpiglo,jpjglo) :: global_array
     !!--------------------------------------------------------------------

     !--- Determine the rank of the calling process in model_communicator
     call mpi_comm_rank ( model_communicator, rank, ierr )

     !--- Loop over all "catagories" (normally only 1) for this variable
     !--- sending separate data to the coupler for each catagory
     do jc = 1, ssnd(kid)%nct
       !--- The MPI tag associated with this transfer is ssnd(kid)%nid(jc)

       kinfo = OASIS_idle

       !--- Ensure that this variable was configured
       if ( ssnd(kid)%nid(jc,1) <= 0 ) then
         write(numout,*)'cpl_cancpl_snd: ',trim(ssnd(kid)%clname), &
           ' is not sent in this configuration.  kid = ',kid
         call ctl_stop("STOP", "cpl_cancpl_snd", &
                       "Invalid send variable "//trim(ssnd(kid)%clname))
       endif

       !--- Determine if this variable should be coupled now
       cpl_vinfo = find_cpl_vinfo( tag=ssnd(kid)%nid(jc,1) )
       freq = cpl_vinfo%freq

       !--- Ignore the rest of this loop if this is not a coupling time step
       if ( mod(kstep,freq) /= 0 ) then
         if ( rank == ocn_master .and. verbose > 2 ) then
           write(numout,'(a,i8,3a,i8)')'cpl_cancpl_snd: ',kstep, &
             ' is not a coupling time step for ',trim(ssnd(kid)%clname),'  freq=',freq
           call flush(numout)
         endif
         cycle
       endif

       if ( rank == ocn_master .and. verbose > 2 ) then
         write(numout,*)'cpl_cancpl_snd: NEMO sending ',trim(ssnd(kid)%clname), &
             ' from task ',rank,' to task ',cpl_master,'  kstep=',kstep,'  freq=',freq, &
             ' catagory=',jc
         call flush(numout)
       endif

       kinfo = OASIS_Snd

       if ( ln_ctl .and. verbose > 1 ) then
         !--- Write info for each sub-domain to the ocean output file
         write(numout,*) '****************'
         write(numout,*) 'cpl_cancpl_snd: Outgoing ', ssnd(kid)%clname
         write(numout,*) 'cpl_cancpl_snd:      tag ', ssnd(kid)%nid(jc,1)
         write(numout,*) 'cpl_cancpl_snd:    kstep ', kstep
         write(numout,*) 'cpl_cancpl_snd: mpi task ', rank
         write(numout,*) '      - minimum value is ', minval(pdata(:,:,jc))
         write(numout,*) '      - maximum value is ', maxval(pdata(:,:,jc))
         write(numout,*) '      -     sum value is ', sum(pdata(:,:,jc))
         write(numout,*) '****************'
       endif

       IF( ln_timing )   call timing_start('cancpl_snd_gather')
       !--- Gather data into the global array png
       call reconstruct_global_2d(pdata(:,:,jc),0,global_array)
       IF( ln_timing )   call timing_stop('cancpl_snd_gather')

       !--- Skip the rest of this loop unless this is the master task
       if ( rank /= ocn_master ) cycle

       if ( verbose > 2 ) then
         !--- Count the number of NaNs in the global global_array array
         idx = count( global_array /= global_array )
         write(numout,*)'cpl_cancpl_snd: ',trim(ssnd(kid)%clname),'  Nans in global_array = ',idx
         write(numout,*)'cpl_cancpl_snd: ',trim(ssnd(kid)%clname),'  min,max,avg = ', &
             minval(global_array),maxval(global_array),sum(global_array)/real(size(global_array),kind=8)
         call flush(numout)
       endif

       !--- Map the the global 3D array png onto the 1D wrk array
       wrk(1:jpiglo*jpjglo) = reshape(global_array,[jpiglo*jpjglo])
      !  call copy_3d_to_1d_global(wrk, png)

       if ( verbose > 2 ) then
         !--- Count the number of NaNs in the wrk array
         nwrds = jpiglo*jpjglo
         idx = count( wrk(1:nwrds) /= wrk(1:nwrds) )
         write(numout,*)'cpl_cancpl_snd: ',trim(ssnd(kid)%clname),'  Nans in wrk = ',idx
         write(numout,*)'cpl_cancpl_snd: ',trim(ssnd(kid)%clname),'  min,max,avg = ', &
             minval(wrk(1:nwrds)),maxval(wrk(1:nwrds)),sum(wrk(1:nwrds))/real(nwrds,kind=8)
         call flush(numout)
       endif

       if ( verbose > 3 ) then
         write(numout,*) &
           'cpl_cancpl_snd: kstep=',kstep,'  Sending ', trim(ssnd(kid)%clname), &
           ' from task ',rank,' to task ',cpl_master
         call flush(numout)
       endif

       !--- Send the global array to the coupler
       call send_data_rec(wrk, cpl_master, trim(ssnd(kid)%clname), dbg=ldbg)

       if ( verbose > 0 ) then
         strng = sprint_var_stats(wrk, cpl_vinfo%size, name=ssnd(kid)%clname)
         write(numout,*)'cpl_cancpl_snd: kstep=',kstep,'  Sent ', &
             trim(ssnd(kid)%clname),'  ',trim(strng)
         call flush(numout)
       endif

     enddo

  end subroutine cpl_cancpl_snd


  subroutine cpl_cancpl_rcv( kid, kstep, pdata, pmask, kinfo )
     !!---------------------------------------------------------------------
     !!              ***  ROUTINE cpl_cancpl_rcv  ***
     !!
     !! ** Purpose : - At each coupling time-step,this routine receives fields
     !!      like stresses and fluxes from the coupler or remote application.
     !!----------------------------------------------------------------------

     !--- Index in the array srcv of the variable to be received from the coupler
     integer,  intent(in   ) :: kid

     !--- ocean time in seconds (ie number of seconds since time step nit000)
     integer,  intent(in   ) :: kstep

     !--- Space for data to be received
     !--- IN to keep the value if nothing is done
     !--- pdata contains data on the local domain (local MPI task) to be received
     !--- It will be dimensioned pdata(jpi, jpj, srcv(kid)%nct)
     real(wp), intent(inout) :: pdata(:,:,:)

     REAL(wp), DIMENSION(:,:,:), INTENT(in   ) ::   pmask     ! coupling mask

     !--- Integer flag to indicate if srcv(kid) was recieved or not
     !--- kinfo = OASIS_idle means the field was not received from the coupler
     !--- kinfo = OASIS_rcv  means the field was received from the coupler
     integer,  intent(  out) :: kinfo

     !--- Local
     integer :: jc
     integer :: ldbg=1
     integer :: freq, idx, nwrds
     integer(kind=impi) :: rank, ierr, sz, tag
     integer :: verbose=1
     integer (kind=impi) :: status(MPI_status_size)
     type(FLD_CPL), pointer :: cpl_ptr
     real, dimension(jpiglo,jpjglo) :: wrk2d
     !!--------------------------------------------------------------------

     !---Determine the rank of the calling process in model_communicator
     call mpi_comm_rank ( model_communicator, rank, ierr )
     cpl_ptr => srcv(kid)
     !--- Loop over all "catagories" (normally only 1) for this variable
     !--- receiving separate data from the coupler for each catagory

     do jc = 1, srcv(kid)%nct
       !--- The MPI tag associated with this transfer is srcv(kid)%nid(jc)

       kinfo = OASIS_idle

       ! The following is no longer true. srcv(kid)%laction determines whether
       ! it should be received
      !  !--- This routine is called for every variable that could be coupled
      !  !--- so ignore variables that are not to be coupled
      !  !--- srcv(:)%nid(:) is initialized to zero then defined in
      !  !--- cpl_cancpl_define for variables that are to be coupled and so
      !  !--- it will only be non-zero for fields that are coupled
      !  if ( srcv(kid)%nid(jc,1) <= 0 ) cycle

       !--- Determine if this variable should be coupled now
       cpl_vinfo = find_cpl_vinfo( tag=srcv(kid)%nid(jc,1) )
       freq = cpl_vinfo%freq

       !--- Ignore the rest of this loop if this is not a coupling time step
       if ( mod(kstep,freq) /= 0 ) then
         if ( rank == ocn_master .and. verbose > 2 ) then
           write(numout,'(a,i8,3a,i8)')'cpl_cancpl_rvc: ',kstep, &
             ' is not a coupling time step for ',trim(srcv(kid)%clname),'  freq=',freq
           call flush(numout)
         endif
         cycle
       endif

       kinfo = OASIS_Rcv

       if ( rank == ocn_master ) then
         !--- This is the ocean master task
         if ( verbose > 2 ) then
           write(numout,'(3a,i2,a,i4,a,i8,a,i8)') 'cpl_cancpl_rcv: NEMO receiving ', &
             trim(srcv(kid)%clname),' from task ',cpl_master, &
             '  tag=',srcv(kid)%nid(jc,1),'  kstep=',kstep,'  freq=',freq
           call flush(numout)
         endif

         !--- Receive the global array from the coupler
         call recv_data_rec(wrk, ibuf, cpl_master, trim(srcv(kid)%clname), dbg=ldbg)

         !--- Map the 1D wrk array onto the global 3D array png
        !  call copy_1d_to_3d_global(wrk, png)
       endif

       IF( ln_timing )   call timing_start('cancpl_rcv_scatter')
       !--- Scatter the global array onto each NEMO task
       wrk2d = RESHAPE(wrk,[jpiglo,jpjglo])
       call mppsync
       call mppscatter(wrk2d, 0, pdata(:,:,jc))
       call mppsync
       IF( ln_timing )   call timing_stop('cancpl_rcv_scatter')

       if ( rank == ocn_master .and. verbose > 2 ) then
         !--- Count the number of NaNs in the global png array
         idx = count( png /= png )
         write(numout,*)'cpl_cancpl_rcv: ',trim(srcv(kid)%clname),'  Before lbc_lnk'
         write(numout,*)'cpl_cancpl_rcv: ',trim(srcv(kid)%clname),'  Nans in png = ',idx
         write(numout,*)'cpl_cancpl_rcv: ',trim(srcv(kid)%clname),'  min,max,avg = ', &
             minval(png),maxval(png),sum(png)/real(size(png),kind=8)
         call flush(numout)
       endif

       !--- Fill overlap areas and extra hallows and check periodicity
       call lbc_lnk( 'cpl_cancpl', pdata(:,:,jc), srcv(kid)%clgrid, srcv(kid)%nsgn )

       if ( rank == ocn_master .and. verbose > 2 ) then
         !--- Count the number of NaNs in the global png array
         idx = count( png /= png )
           ! write(numout,*)'cpl_cancpl_rcv: ',trim(srcv(kid)%clname),'  After lbc_lnk'
           write(numout,*)'cpl_cancpl_rcv: ',trim(srcv(kid)%clname),'  Nans in png = ',idx
           ! write(numout,*)'cpl_cancpl_rcv: ',trim(srcv(kid)%clname),'  min,max,avg = ', &
           !     minval(png),maxval(png),sum(png)/real(size(png),kind=8)
           call flush(numout)
       endif

       if ( ln_ctl .and. verbose > 1 ) then
         !--- Write info for each sub-domain to the ocean output file
         write(numout,*) '****************'
         write(numout,*) 'cpl_cancpl_rcv: Incoming ', srcv(kid)%clname
         write(numout,*) 'cpl_cancpl_rcv: ivarid ',   srcv(kid)%nid(jc,1)
         write(numout,*) 'cpl_cancpl_rcv:   kstep', kstep
         write(numout,*) 'cpl_cancpl_rcv:   info ', kinfo
         write(numout,*) '     - minimum value is ', minval(pdata(:,:,jc))
         write(numout,*) '     - maximum value is ', maxval(pdata(:,:,jc))
         write(numout,*) '     -     sum value is ', sum(pdata(:,:,jc))
         write(numout,*) '****************'
       endif

       if ( rank == ocn_master .and. verbose > 0 ) then
         strng = sprint_var_stats(wrk, cpl_vinfo%size, name=srcv(kid)%clname)
         write(numout,*)'cpl_cancpl_rcv: kstep=',kstep,'  Received ', &
             trim(srcv(kid)%clname),'  ',trim(strng)
         call flush(numout)
       endif

     enddo

  end subroutine cpl_cancpl_rcv


  function cpl_cancpl_freq( vname ) result(freq)
    !!---------------------------------------------------------------------
    !!              ***  ROUTINE cpl_cancpl_freq  ***
    !!
    !! ** Purpose : - send back the coupling frequency for a particular field
    !!----------------------------------------------------------------------
    !--- vname is the name of the variable whose frequency is requested
    !--- This is the name known to the coupler e.g. srcv(:)%clname
    character(*), intent(in) :: vname
    integer :: freq
    !!----------------------------------------------------------------------

!xxx    !--- Find the coupling frequency for this variable
!xxx    cpl_vinfo = find_cpl_vinfo( name=trim(vname) )
!xxx    freq = cpl_vinfo%freq

    !--- cpl_ocn_freq is defined in the com_cpl module
    freq = cpl_ocn_freq

    if ( freq < 1 ) then
      write(6,*)"cpl_cancpl_freq: Invalid coupling frequency ",freq," for ",trim(vname)
      call flush(6)
      call ctl_stop("STOP", " cpl_cancpl_freq", "Invalid coupling frequency")
    endif

  end function cpl_cancpl_freq


  subroutine cpl_cancpl_finalize
    !!---------------------------------------------------------------------
    !!              ***  ROUTINE cpl_cancpl_finalize  ***
    !!
    !! ** Purpose : - Finalizes the coupling. If MPI_init has not been
    !!      called explicitly before cpl_cancpl_init it will also close
    !!      MPI communication.
    !!----------------------------------------------------------------------

    if ( allocated(png) ) DEALLOCATE( png )
    call mppstop
    !--- TODO --- Also tell coupler that the ocean has stopped

  end subroutine cpl_cancpl_finalize

  !> Propagate parameters from NEMO to CanCPL
  subroutine set_cancpl_params( coupled_fields, num_ice_steps, num_boundary_calls )
    type(FLD_C), dimension(:), intent(in) :: coupled_fields !< Contains all the field descriptors for coupled fields
    integer,                   intent(in) :: num_ice_steps  !< How many dynamics timesteps per ice timestep
    integer,                   intent(in) :: num_boundary_calls !< How many dynamics timesteps per surface boundary call

    integer :: i

    ! Set the coupling strategy
    !! Note that for now this retains the need for a static mapping between the incoming fields and what cancpl expects
    nemo_namsbc_cpl_cldes(:) = " "
    do i = 1,SIZE(coupled_fields,1)
      nemo_namsbc_cpl_cldes(i) = trim(coupled_fields(i)%cldes)
    enddo

    ! Set other
    nn_ice = num_ice_steps
    nn_fsbc = num_boundary_calls

  end subroutine set_cancpl_params

  !> Subroutine to detect when the ocean should get ready to receive fields from teh coupler
  subroutine query_start_cpl2ocn( isec )
    integer, intent(in) :: isec

    type(cpl_vinfo_t) :: cpl_vinfo

      cpl_vinfo = find_cpl_vinfo( name="start_cpl2ocn" )
      if ( mod(isec,cpl_vinfo%freq) == 0 ) then
        !--- Receive cpl_time_string from the coupler
        !--- cpl_time_string is found in the com_cpl module
        call bcast_inter(cpl_time_string, cpl_master, "ocn")
        !--- Send elapsed coupler time in seconds from the coupler to the ocean
        !--- cpl_elapsed_time_secs is found in the com_cpl module
        call bcast_inter(cpl_elapsed_time_secs, cpl_master, "ocn")
        write(numout,*)"isec=",isec,"  cpl_elapsed_time_secs=",cpl_elapsed_time_secs
        call flush(numout)
      endif
  end subroutine query_start_cpl2ocn

#else


  use par_kind, only : wp
  use cpl_types, only : FLD_C

  public :: cpl_cancpl_init
  public :: cpl_cancpl_define
  public :: cpl_cancpl_snd
  public :: cpl_cancpl_rcv
  public :: cpl_cancpl_freq
  public :: cpl_cancpl_finalize
  public :: set_cancpl_params
  public :: query_start_cpl2ocn
  logical, public, parameter ::   lk_cpl = .false.   !: coupled flag

contains

  subroutine cpl_cancpl_init( kl_comm )
     !!-------------------------------------------------------------------
     !!             ***  ROUTINE cpl_cancpl_init  ***
     !!
     !!--------------------------------------------------------------------------
     integer, intent(out) ::   kl_comm   ! MPI group ID for the ocean comm_world
     kl_comm = 0
     WRITE(numout,*) 'cpl_cancpl_init: Error you sould not be there...'
  end subroutine cpl_cancpl_init
  subroutine cpl_cancpl_define( krcv, ksnd, kcplmodel )
     !!-------------------------------------------------------------------
     !!             ***  ROUTINE cpl_cancpl_define  ***
     !!
     !!--------------------------------------------------------------------
     integer, intent(in) :: krcv   ! Number of all possible fields received
     integer, intent(in) :: ksnd   ! Number of all possible fields sent
     integer, intent(in) :: kcplmodel ! Number of models to send too. Note this is a dummy argument for now
     WRITE(numout,*) 'cpl_cancpl_define: Error you sould not be there...'
  end subroutine cpl_cancpl_define
  subroutine cpl_cancpl_snd( kid, kstep, pdata, kinfo )
     !!---------------------------------------------------------------------
     !!              ***  ROUTINE cpl_cancpl_snd  ***
     !!
     !!----------------------------------------------------------------------
     !--- Index in the array ssnd of the variable to be sent to the coupler
     integer,  intent(in)  :: kid
     integer,  intent(in)  :: kstep
     real(wp), intent(in   )  :: pdata(:,:,:)
     integer,  intent(out) :: kinfo
     kinfo=0 
     WRITE(numout,*) 'cpl_cancpl_snd: Error you sould not be there...'
  end subroutine cpl_cancpl_snd
  subroutine cpl_cancpl_rcv( kid, kstep, pdata, pmask, kinfo )
     !!---------------------------------------------------------------------
     !!              ***  ROUTINE cpl_cancpl_rcv  ***
     !!
     !!----------------------------------------------------------------------
     integer,  intent(in   ) :: kid
     integer,  intent(in   ) :: kstep
     real(wp), intent(inout) :: pdata(:,:,:)
     REAL(wp), DIMENSION(:,:,:), INTENT(in   ) ::   pmask     ! coupling mask
     integer,  intent(  out) :: kinfo
     kinfo=0; pdtata=0. 
     WRITE(numout,*) 'cpl_cancpl_rcv: Error you sould not be there...'
  end subroutine cpl_cancpl_rcv
  function cpl_cancpl_freq( vname ) result(freq)
    !!---------------------------------------------------------------------
    !!              ***  ROUTINE cpl_cancpl_freq  ***
    !!
    !!----------------------------------------------------------------------
    character(*), intent(in) :: vname
    integer :: freq
    freq=0
     WRITE(numout,*) 'cpl_cancpl_freq: Error you sould not be there...'
  end function cpl_cancpl_freq
  subroutine cpl_cancpl_finalize
    !!---------------------------------------------------------------------
    !!              ***  ROUTINE cpl_cancpl_finalize  ***
    !!
    !!----------------------------------------------------------------------
     WRITE(numout,*) 'cpl_cancpl_finalize: Error you sould not be there...'
  end subroutine cpl_cancpl_finalize
  subroutine set_cancpl_params( coupled_fields, num_ice_steps, num_boundary_calls )
    type(FLD_C), dimension(:), intent(in) :: coupled_fields !< Contains all the field descriptors for coupled fields
    integer,                   intent(in) :: num_ice_steps  !< How many dynamics timesteps per ice timestep
    integer,                   intent(in) :: num_boundary_calls !< How many dynamics timesteps per surface boundary call
    WRITE(numout,*) 'set_cancpl_params: Error you sould not be there...'
  end subroutine set_cancpl_params
  subroutine query_start_cpl2ocn( isec )
    integer, intent(in) :: isec
    WRITE(numout,*) 'query_start_cpl2ocn: Error you sould not be there...'
  end subroutine query_start_cpl2ocn

#endif

end module cpl_cancpl
