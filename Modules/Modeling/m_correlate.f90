module m_correlate
use m_either
use m_string
use m_mpienv
use m_message
use m_arrayop
use m_setup
use m_sysio
use m_checkpoint
use m_suformat
use m_model
use m_computebox

    private

    public :: correlate_init, correlate_assemble

    real,dimension(:,:,:,:),allocatable,public :: correlate_energy, correlate_image, correlate_gradient, correlate_pgradient

    type,public :: t_correlate

        character(:),allocatable :: name

        contains

        procedure :: scale
        procedure :: stack
        procedure :: write
        final :: final

    end type

    !correlate's nt, dt
    integer :: nt
    real :: dt

    !snapshot
    logical :: if_snapshot
    type(t_string),dimension(:),allocatable :: snapshot
    integer :: i_snapshot, n_snapshot

    contains

    subroutine correlate_init(nt_in,dt_in)
        logical,save :: is_first_call=.true.

        nt=nt_in
        dt=dt_in

        !snapshot
        snapshot=setup%get_strs('SNAPSHOT')
        if_snapshot=size(snapshot)>0 .and. mpiworld%is_master
        if(if_snapshot) then
            n_snapshot=setup%get_int('REF_NUMBER_SNAPSHOT','NSNAPSHOT',o_default='50')
            if(n_snapshot==0) n_snapshot=50
            i_snapshot=ceiling(nt*1./n_snapshot)

            !rm existing snap files
            if(is_first_call) then
                call sysio_rm('snap*')
                is_first_call=.false.
            endif

        endif

    end subroutine

    subroutine correlate_assemble(small,big)
        real,dimension(:,:,:) :: small, big

        big(cb%ioz:cb%ioz+cb%mz-1,&
            cb%iox:cb%iox+cb%mx-1,&
            cb%ioy:cb%ioy+cb%my-1  ) = &
        big(cb%ioz:cb%ioz+cb%mz-1,&
            cb%iox:cb%iox+cb%mx-1,&
            cb%ioy:cb%ioy+cb%my-1  ) + small

    end subroutine

    subroutine scale(self,array,scaler)
        class(t_correlate) :: self
        real,dimension(:,:,:) :: array
        real :: scaler

        if(allocated(array)) then
            array=array*scaler
            array(1,:,:)=array(2,:,:)
            array(:,1,:)=array(:,2,:)
        endif

    end subroutine

    subroutine stack(self,array)
        class(t_correlate) :: self
        real,dimension(:,:,:) :: array

        if(allocated(array)) then
            call mpi_reduce(mpi_in_place, array, m%n, mpi_real, mpi_sum, 0, mpiworld%communicator, mpiworld%ierr)
        endif

    end subroutine

    subroutine write(self,array,suffix,o_it)
        class(t_correlate) :: self
        real,dimension(:,:,:) :: array
!         character(*) :: scomp
        character(*) :: suffix
        integer,optional :: o_it

	logical if_write

	if(.not.if_snapshot) return

    if(.not.allocated(array)) return

!	if_write=.false.
!         do i=1,size(snapshot)
!             if(snapshot(i)%s==comp) then
!                 if_write=.true.
!                 break
!             endif
!         enddo
!	if(.not.if_write) return

        if(.not.present(o_it)) then !just write
            call sysio_write(self%name//'%'//suffix,array,cb%mz*cb%mx*cb%my) !NOTE that cb%mz*cb%mx*cb%my /= m%n esp when ADD_APERTURE is enabled
            return
        endif

	!write snapshots
	if(o_it==1 .or. mod(o_it,i_snapshot)==0 .or. o_it==nt) then
	call sysio_write('snap_'//self%name//'%'//suffix,array,cb%mz*cb%mx*cb%my,o_mode='append')

    end subroutine

end
