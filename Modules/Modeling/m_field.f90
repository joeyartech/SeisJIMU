module m_field
include '../System/general.h'
use m_resampler
use m_model
use m_shot
use m_computebox

use, intrinsic :: ieee_arithmetic

    private

    public :: field_init,field_boundary_transport

    interface field_boundary_transport
        module procedure bnd3d_scalar
        module procedure bnd3d_vector
        module procedure bnd2d_vector
    end interface

    type,public :: t_field

        character(:),allocatable :: name

        !adjointness
        logical :: is_adjoint

        !boundary components for wavefield recontruction
        logical :: if_will_reconstruct

        !shear components
        logical :: if_shear

        !blooming
        integer,dimension(:,:),allocatable :: bloom

        !source time function
        real,dimension(:,:),allocatable :: wavelet

        !synthetic seismograms
        real,dimension(:,:),allocatable :: seismo

        contains
        procedure :: init
        procedure :: init_bloom
        procedure :: reinit
        procedure :: check_value
        procedure :: ignite
        procedure :: acquire
        procedure :: write

    end type

    integer nt
    real dt

    !bloombox
    logical :: if_bloom
    integer,parameter :: initial_half_bloomwidth=5 !half bloom width at ift, should involve hicks points

    !snapshot
    logical :: if_snapshot
    type(t_string),dimension(:),allocatable :: snapshot
    integer :: i_snapshot, n_snapshot

    contains

    subroutine field_init(self,nt_in,dt_in)
        class(t_field) :: self

        logical,save :: is_first_call=.true.

        nt=nt_in
        dt=dt_in

        if_bloom=setup%get_bool('IF_BLOOM',o_default='T')

        !snapshot
        snapshot=setup%get_strs('SNAPSHOT','SNAP')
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

    subroutine init(self,name)
        class(t_field) :: self
        character(*) :: name

        self%name=name

    end subroutine

    subroutine init_bloom(self)
        class(t_field) :: self

        !blooming
        call alloc(self%bloom,6,nt)

        if(if_bloom) then
            !directional maximum propagation distance per time step
            distz = cb%velmax * dt / m%dz
            distx = cb%velmax * dt / m%dx
            disty = cb%velmax * dt / m%dy

            if(.not.self%is_adjoint) then
                self%bloom(1,1)=max(shot%src%iz-cb%ioz -initial_half_bloomwidth, cb%ifz)
                self%bloom(2,1)=min(shot%src%iz-cb%ioz +initial_half_bloomwidth, cb%ilz)
                self%bloom(3,1)=max(shot%src%ix-cb%iox -initial_half_bloomwidth, cb%ifx)
                self%bloom(4,1)=min(shot%src%ix-cb%iox +initial_half_bloomwidth, cb%ilx)
                self%bloom(5,1)=max(shot%src%iy-cb%ioy -initial_half_bloomwidth, cb%ify)
                self%bloom(6,1)=min(shot%src%iy-cb%ioy +initial_half_bloomwidth, cb%ily)
                do it=2,nt
                    self%bloom(1,it)=max(nint(self%bloom(1,1)-it*distz),cb%ifz) !bloombox ifz
                    self%bloom(2,it)=min(nint(self%bloom(2,1)+it*distz),cb%ilz) !bloombox ilz
                    self%bloom(3,it)=max(nint(self%bloom(3,1)-it*distx),cb%ifx) !bloombox ifx
                    self%bloom(4,it)=min(nint(self%bloom(4,1)+it*distx),cb%ilx) !bloombox ilx
                    self%bloom(5,it)=max(nint(self%bloom(5,1)-it*disty),cb%ify) !bloombox ify
                    self%bloom(6,it)=min(nint(self%bloom(6,1)+it*disty),cb%ily) !bloombox ily
                enddo

            else
                self%bloom(1,nt)=max(minval(shot%rcv(:)%iz)-cb%ioz -initial_half_bloomwidth, cb%ifz)
                self%bloom(2,nt)=min(maxval(shot%rcv(:)%iz)-cb%ioz +initial_half_bloomwidth, cb%ilz)
                self%bloom(3,nt)=max(minval(shot%rcv(:)%ix)-cb%iox -initial_half_bloomwidth, cb%ifx)
                self%bloom(4,nt)=min(maxval(shot%rcv(:)%ix)-cb%iox +initial_half_bloomwidth, cb%ilx)
                self%bloom(5,nt)=max(minval(shot%rcv(:)%iy)-cb%ioy -initial_half_bloomwidth, cb%ify)
                self%bloom(6,nt)=min(maxval(shot%rcv(:)%iy)-cb%ioy +initial_half_bloomwidth, cb%ily)
                do it=nt-1,1,-1
                    it_fwd=nt-it+1
                    self%bloom(1,it)=max(nint(self%bloom(1,nt)-it_fwd*distz),cb%ifz) !bloombox ifz
                    self%bloom(2,it)=min(nint(self%bloom(2,nt)+it_fwd*distz),cb%ilz) !bloombox ilz
                    self%bloom(3,it)=max(nint(self%bloom(3,nt)-it_fwd*distx),cb%ifx) !bloombox ifx
                    self%bloom(4,it)=min(nint(self%bloom(4,nt)+it_fwd*distx),cb%ilx) !bloombox ilx
                    self%bloom(5,it)=max(nint(self%bloom(5,nt)-it_fwd*disty),cb%ify) !bloombox ify
                    self%bloom(6,it)=min(nint(self%bloom(6,nt)+it_fwd*disty),cb%ily) !bloombox ily
                enddo

            endif

        else
            self%bloom(1,:)=cb%ifz
            self%bloom(2,:)=cb%ilz
            self%bloom(3,:)=cb%ifx
            self%bloom(4,:)=cb%ilx
            self%bloom(5,:)=cb%ify
            self%bloom(6,:)=cb%ily

        endif

        if(.not.m%is_cubic) self%bloom(5:6,:)=1

    end subroutine

    subroutine reinit(self)
        class(t_field) :: self

    end subroutine

    subroutine check_value(self,array)
        class(t_field) :: self
        real,dimension(:,:,:) :: array

        if(mpiworld%is_master) write(*,*) self%name//' minmax values:',minval(array),maxval(array)

        if(any(.not. ieee_is_finite(array))) then
            call error(self%name//' values become Infinity on '//shot%sindex//' !!')
        endif
        if(any(ieee_is_nan(array))) then
            call error(self%name//' values become NaN on '//shot%sindex//' !!')
        endif

    end subroutine

    subroutine ignite(self,o_wavelet)
        class(t_field) :: self
        real,dimension(:,:),optional :: o_wavelet !use external wavelet instead of shot%wavelet or %dadj

        nr=either(shot%nrcv,1,self%is_adjoint)
        call alloc(self%wavelet,nr,nt)

        !w/ o_wavelet
        if(present(o_wavelet)) then
            if(size(o_wavelet,2)/=nr) then
                call hud('size(o_wavelet,2) vs required size = '//num2str(size(o_wavelet,2))//' vs '//num2str(nr))
                call error('field%ignite: External o_wavelet do NOT have the required shape!')
            endif

            if(size(o_wavelet,1)/=nt) then
                call hud('size(o_wavelet,1) vs required size = '//num2str(size(o_wavelet,1))//' vs '//num2str(nt))
                call warn('field%ignite: Resample o_wavelet to have the required size!')
                 do i=1,nr !implicit transpose
                    self%wavelet(i,:) = resampler(o_wavelet(:,i), 1,&
                        din=shot%dt, nin=size(o_wavelet,1),&
                        dout=dt, nout=nt)
                enddo

            else
                self%wavelet=transpose(o_wavelet)

            endif

            return

        endif

        !w/o o_wavelet
        if(self%is_adjoint) then
            do i=1,shot%nrcv !implicit transpose
                self%wavelet(i,:) = resampler(shot%dadj(:,i), 1,&
                    din=shot%dt, nin=shot%nt,&
                    dout=dt, nout=nt)
            enddo

        else
            self%wavelet(1,:) = resampler(shot%wavelet, 1,&
                din=shot%dt, nin=shot%nt,&
                dout=dt, nout=nt)
        endif

    end subroutine

    subroutine acquire(self,o_seismo)
        class(t_field) :: self
        real,dimension(:,:),allocatable,optional :: o_seismo

        if(present(o_seismo)) then
            call alloc(o_seismo,shot%nt,shot%nrcv)
            do i=1,shot%nrcv
                o_seismo(:,i) = resampler(self%seismo(i,:), 1,&
                    din=dt, nin=nt,&
                    dout=shot%dt, nout=shot%nt)
            enddo

        else

            call alloc(shot%dsyn,shot%nt,shot%nrcv)
            do i=1,shot%nrcv
                shot%dsyn(:,i) = resampler(self%seismo(i,:), 1,&
                    din=dt, nin=nt,&
                    dout=shot%dt, nout=shot%nt)
            enddo

        endif

    end subroutine

    subroutine write(self,array,scomp,suffix,o_it)
        class(t_field) :: self
        real,dimension(:,:,:) :: array
        character(*) :: scomp
        character(*) :: suffix
        integer,optional :: o_it

        logical if_write

        if(.not.if_snapshot) return

        if(.not.allocated(array)) return

        if_write=.false.
        do i=1,size(snapshot)
            if(snapshot(i)%s==scomp) then
                if_write=.true.
                break
            endif
        enddo
        if(.not.if_write) return

        if(.not.present(o_it)) then
            call sysio_write('snap_'//self%name//'%'//scomp//suffix,array,cb%n,o_mode='append')
            return
        endif

        if(o_it==1 .or. mod(o_it,i_snapshot)==0 .or. o_it==nt) then
            call sysio_write('snap_'//self%name//'%'//scomp//suffix,array,cb%n,o_mode='append')
        endif

    end subroutine

    subroutine bnd2d_vector(action,z,x,top,bot,left,rite,it) !2+4=6 arrays
        character(4) :: action
        integer :: it

        real,dimension(cb%n) :: z,x
        real,dimension(*),optional :: top,bot,left,rite

        nz=cb%mz
        nx=cb%mx

            !top
            call copy(action,z,top(:,it),  [1,3],    [1,nx],[1,ny])
            !bottom
            call copy(action,z,bot(:,it),  [nz-1,nz+1],[1,nx],[1,ny])
            !left
            call copy(action,x,left(:,it), [1,nz],[1,3],      [1,ny])
            !right
            call copy(action,x,rite(:,it), [1,nz],[nx-1,nx+1],[1,ny])

        ! !old code for shear part
        ! if(if_shear) then
        !     if(m%is_cubic) then
        !     else
        !         !top
        !         call copy(action,self%x,self%bnd%x_top(:,it),  [1,3],    [1,nx],[1,1])
        !         !bottom
        !         call copy(action,self%x,self%bnd%x_bot(:,it),  [nz-2,nz  ],[1,nx],[1,1])
        !         !left
        !         call copy(action,self%z,self%bnd%z_left(:,it), [1,nz],[1,3],    [1,1])
        !         !right
        !         call copy(action,self%z,self%bnd%z_right(:,it),[1,nz],[nx-2,nx  ],[1,1])
        !     endif
        ! endif

    end subroutine

    subroutine bnd3d_vector(action,z,x,y,top,bot,left,rite,frnt,rear,it) !3+6=9 arrays
        character(4) :: action
        integer :: it

        real,dimension(cb%n) :: z,x
        real,dimension(*),optional :: y
        real,dimension(*),optional :: top,bot,left,rite,frnt,rear

        nz=cb%mz
        nx=cb%mx
        ny=cb%my
        if(m%is_cubic) ny=1

            !top
            call copy(action,z,top(:,it),  [1,3],    [1,nx],[1,ny])
            !bottom
            call copy(action,z,bot(:,it),  [nz-1,nz+1],[1,nx],[1,ny])
            !left
            call copy(action,x,left(:,it), [1,nz],[1,3],      [1,ny])
            !right
            call copy(action,x,rite(:,it), [1,nz],[nx-1,nx+1],[1,ny])
        if(.not.m%is_cubic) then
            !front
            call copy(action,y,frnt(:,it),[1,nz],[1,nx],[1,3])
            !rear
            call copy(action,y,rear(:,it), [1,nz],[1,nx],[ny-1,ny+1])
        endif

    end subroutine

    subroutine bnd3d_scalar(action,p,top,bot,left,rite,frnt,rear,it) !1+6=7 arrays
        character(4) :: action
        integer :: it

        real,dimension(cb%n) :: p
        real,dimension(*),optional :: top,bot,left,rite,frnt,rear

        nz=cb%mz
        nx=cb%mx
        ny=cb%my
        if(m%is_cubic) ny=1

            !top
            call copy(action,p,top(:,it),  [1,3],      [1,nx],[1,ny])
            !bottom
            call copy(action,p,bot(:,it),  [nz-1,nz+1],[1,nx],[1,ny])
            !left
            call copy(action,p,left(:,it), [1,nz],[1,3],      [1,ny])
            !right
            call copy(action,p,rite(:,it), [1,nz],[nx-1,nx+1],[1,ny])
        if(.not.m%is_cubic) then
            !front
            call copy(action,p,frnt(:,it),[1,nz],[1,nx],[1,3])
            !rear
            call copy(action,p,rear(:,it), [1,nz],[1,nx],[ny-1,ny+1])
        endif

    end subroutine

    subroutine copy(action,v,bv,iiz,iix,iiy)
        character(4) :: action
        real,dimension(cb%n) :: v
        real,dimension(*) :: bv
        integer,dimension(2),intent(in) :: iiz,iix,iiy

        ifz=iiz(1); ilz=iiz(2)
        ifx=iix(1); ilx=iix(2)
        ify=iiy(1); ily=iiy(2)

        nnz=iiz(2)-iiz(1)+1
        nnx=iix(2)-iix(1)+1
        nny=iiy(2)-iiy(1)+1

        if(action=='save') then !save
            do iy=ify,ily
            do ix=ifx,ilx
            do iz=ifz,ilz
                i = (iz-cb%ifz) + (ix-cb%ifx)*cb%nz + (iy-cb%ify)*cb%nz*cb%nx +1 !field indexing
                k = (iz-ifz)    + (ix-ifx)*nnz      + (iy-ify)*nnz*nnx +1 !boundary_field indexing

                bv(k) = v(i)
            enddo
            enddo
            enddo

        else !load
            do iy=ify,ily
            do ix=ifx,ilx
            do iz=ifz,ilz
                i = (iz-cb%ifz) + (ix-cb%ifx)*cb%nz + (iy-cb%ify)*cb%nz*cb%nx +1
                k = (iz-ifz)    + (ix-ifx)*nnz      + (iy-ify)*nnz*nnx +1

                v(i) = bv(k)
            enddo
            enddo
            enddo
        endif

    end subroutine

end
