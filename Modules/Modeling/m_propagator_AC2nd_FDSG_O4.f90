module m_propagator
use m_either
use m_string
use m_mpienv
use m_message
use m_arrayop
use m_setup
use m_sysio
use m_checkpoint
use m_suformat
use m_hicks, only : hicks_r
use m_resampler
use m_model
use m_shot
use m_computebox
use m_FDTD
use m_field
use m_correlate
use m_cpml

    private

    !scaling source wavelet
    real :: wavelet_scaler

    type,public :: t_propagator
        !info
        character(i_str_xxlen) :: info = &
            'Time-domain ISOtropic 2D/3D ACoustic propagation'//s_NL// &
            '2nd-order Pressure formulation'//s_NL// &
            'Required model attributes: vp, rho'//s_NL// &
            'Extended field components: p, p_prev, p_next'//s_NL// &
            'Required boundary layer thickness: 2'//s_NL// &
            'Imaging conditions: ipp = ∫ rf%p sf%p dt'//s_NL// &
            'Energy terms: epp = ∫ sf%p² dt'//s_NL// &
            'Basic gradients: gbuo, gikpa'

        integer :: nbndlayer=max(2,hicks_r) !minimum absorbing layer thickness
        integer :: ngrad=2 !number of basic gradients
        integer :: nimag=1 !number of basic images
        !integer :: nengy=1 !number of energy terms

        !local models shared between fields
        real,dimension(:,:,:),allocatable :: buoz, buox, buoy, kpa

        !time frames
        integer :: nt
        real :: dt, dt2
        
        contains
        procedure :: print_info
        procedure :: estim_RAM
        procedure :: check_model
        procedure :: check_discretization
        procedure :: init => init_propagator
        procedure :: init_abslayer
        procedure :: assemble

        procedure :: forward
        procedure :: adjoint
        
        procedure :: inject_pressure
        procedure :: update_pressure
        procedure :: evolve_pressure
        procedure :: extract

        final :: final_propagator

    end type

    type(t_propagator),public :: ppg

    type, extends(t_field) :: t_propagator_field
        !wavefield components in computation domain
        real,dimension(:,:,:),pointer :: p=> null(), p_prev=> null(), p_next=> null() !negated pressure
        !N.B. pressure is defined >0 for inward stress, but here, to be compatible with szz etc, p is defined >0 for outward stress
        real,dimension(:,:,:),allocatable :: lap
        
        !cpml components for absorbing boundary wavefield
        real,dimension(:,:,:),allocatable :: dp_dz,dp_dx,dp_dy
        real,dimension(:,:,:),allocatable :: dpz_dz,dpx_dx,dpzz_dz,dpxx_dx,dpyy_dy

        !boundary components for wavefield recontruction
        real,dimension(:,:),allocatable :: p_top,  p_bot
        real,dimension(:,:),allocatable :: p_left, p_rite
        real,dimension(:,:),allocatable :: p_frnt, p_rear

        contains
        procedure :: init => init_field
        procedure :: save_boundary
        procedure :: load_boundary
        final :: final_field

    end type

    type, extends(t_correlate) :: t_propagator_correlate
        !gradient components
        real,dimension(:,:,:),allocatable :: gbuo, gikpa

        !image components
        real,dimension(:,:,:),allocatable :: ipp

        !energy components
        real,dimension(:,:,:),allocatable :: epp

        contains
        procedure :: init => init_correlate
        final :: final_correlate

    end type

    logical :: if_hicks
    integer :: irdt
    real :: rdt

    logical :: propagator_if_record_adjseismo=.false.
    logical,public :: propagator_if_compute_engy=.false.

    contains

    subroutine print_info(self)
        class(t_propagator) :: self

        call hud('Used propagator info : '//s_NL//self%info)
        call hud('Used FDTD info : '//s_NL//FDTD_info)
        
    end subroutine
    
    subroutine estim_RAM(self)
        class(t_propagator) :: self
    end subroutine
    
    subroutine check_model(self)
        class(t_propagator) :: self
        
        if(index(self%info,'vp')>0  .and. .not. allocated(m%vp)) then
            !call error('vp model is NOT given.')
            call alloc(m%vp,m%nz,m%nx,m%ny,o_init=1500.)
            call warn('Constant vp model (1500 m/s) is allocated by propagator.')
        endif

        if(index(self%info,'rho')>0 .and. .not. allocated(m%rho)) then
            call alloc(m%rho,m%nz,m%nx,m%ny,o_init=1000.)
            call warn('Constant rho model (1000 kg/m³) is allocated by propagator.')
        endif
                
    end subroutine

    subroutine check_discretization(self)
        class(t_propagator) :: self

        call FDTD_check_discretization(self%nt,self%dt)
        self%dt2=self%dt*self%dt
        
    end subroutine

    subroutine init(self)
        class(t_propagator) :: self

        wavelet_scaler=self%dt2/m%cell_volume

        if_hicks=shot%if_hicks

        call alloc(self%buoz,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%buox,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%buoy,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%kpa, [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])

        self%kpa=cb%rho*cb%vp**2

        self%buoz(cb%ifz,:,:)=1./cb%rho(cb%ifz,:,:)
        self%buox(:,cb%ifx,:)=1./cb%rho(:,cb%ifx,:)
        self%buoy(:,:,cb%ify)=1./cb%rho(:,:,cb%ify)

        do iz=cb%ifz+1,cb%ilz
            self%buoz(iz,:,:)=0.5/cb%rho(iz,:,:)+0.5/cb%rho(iz-1,:,:)
        enddo
        
        do ix=cb%ifx+1,cb%ilx
            self%buox(:,ix,:)=0.5/cb%rho(:,ix,:)+0.5/cb%rho(:,ix-1,:)
        enddo

        do iy=cb%ify+1,cb%ily
            self%buoy(:,:,iy)=0.5/cb%rho(:,:,iy)+0.5/cb%rho(:,:,iy-1)
        enddo

        ! call alloc(self%r2,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        ! self%r2 = (cb%vp*self%dt/m%dx)**2

        !absorbing boundary
        call cpml%init
        
        !initialize m_field
        call field_init(self%nt,self%dt)

        !initialize m_correlate
        call correlate_init(self%nt,self%dt)
        
        !rectified interval for time integration
        !default to Nyquist, and must be a multiple of dt
        rdt=setup%get_real('REF_RECT_TIME_INTEVAL','RDT',o_default=num2str(0.5/shot%fmax))
        irdt=floor(rdt/self%dt)
        if(irdt==0) irdt=1
        rdt=irdt*self%dt
        call hud('rdt, irdt = '//num2str(rdt)//', '//num2str(irdt))

    end subroutine

    subroutine final_propagator(self)
        type(t_propagator) :: self
        call dealloc(self%buoz, self%buox, self%buoy, self%kpa)
    end subroutine

    subroutine init_field(self,name,ois_adjoint,oif_will_reconstruct)
        type(t_propagator_field) :: self
        character(*) :: name
        logical,optional :: oif_will_reconstruct
        logical,optional :: ois_adjoint
        
        self%name=name

        self%is_adjoint=either(ois_adjoint,.false.,present(ois_adjoint))

        call self%init_bloom

        call alloc(self%p     , [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%p_prev, [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%p_next, [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])

        call alloc(self%lap, [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        
        call alloc(self%dp_dz, [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%dp_dx, [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%dp_dy, [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])

        call alloc(self%dpzz_dz, [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%dpxx_dx, [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%dpyy_dy, [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        
        !shear components
        self%if_shear=.false.
        
        !saving boundary
        self%if_will_reconstruct=either(oif_will_reconstruct,.not.f%is_adjoint,present(oif_will_reconstruct))
        
        if(self%if_will_reconstruct) then
            !save 3 grid points, for 4th order FD only
            !different indexing
            n=3*cb%mx*cb%my
            call alloc(self%p_top,n,ppg%nt)
            call alloc(self%p_bot,n,ppg%nt)

            n=cb%mz*3*cb%my
            call alloc(self%p_left,n,ppg%nt)
            call alloc(self%p_rite,n,ppg%nt)

            if(m%is_cubic) then
                n=cb%mz*cb%mx*3
                call alloc(self%p_frnt,n,ppg%nt)
                call alloc(self%p_rear,n,ppg%nt)
            endif
        endif

    end subroutine

    subroutine save_boundary(self,it)
        class(t_propagator_field) :: self

        call field_boundary_transport('save',&
            self%p,&
            self%p_top, self%p_bot, &
            self%p_left,self%p_rite,&
            self%p_frnt,self%p_rear,&
            it)

    end subroutine

    subroutine load_boundary(self,it)
        class(t_propagator_field) :: self

        call field_boundary_transport('load',&
            self%p,&
            self%p_top, self%p_bot, &
            self%p_left,self%p_rite,&
            self%p_frnt,self%p_rear,&
            it)

    end subroutine

    subroutine final_field(self)
        class(t_propagator_field) :: self

        call dealloc(self%p,self%p_prev,self%p_next)
        call dealloc(self%lap)

        call dealloc(self%dp_dz,  self%dp_dx,  self%dp_dy  )
        call dealloc(self%dpzz_dz,self%dpxx_dx,self%dpyy_dy)

        call dealloc(self%p_top, self%p_bot)
        call dealloc(self%p_left,self%p_rite)
        call dealloc(self%p_frnt,self%p_rear)

        call dealloc(self%bloom)
        call dealloc(self%wavelet,self%seismo)

    end subroutine

    subroutine init_correlate(self,name)
        class(t_propagator_correlate) :: self
        character(*) :: name

        self%name=name

        if(allocated(correlate_gradient))then
            call alloc(self%gbuo, m%nz,m%nx,m%ny)
            call alloc(self%gikpa,m%nz,m%nx,m%ny)
        endif

        if(allocated(correlate_image))then
            call alloc(self%ipp,m%nz,m%nx,m%ny)
        endif

        if(allocated(correlate_energy))then
          call alloc(self%epp,m%nz,m%nx,m%ny)
        endif

    end subroutine

    subroutine final_correlate(self)
        type(t_propagator_correlate) :: self

        call dealloc(self%gbuo,self%gikpa)

        call dealloc(self%ipp)
        call dealloc(self%epp)

    end subroutine

    subroutine assemble(self,corr)
        class(t_propagator) :: self
        type(t_propagator_correlate) :: corr

        if(allocated(correlate_energy)) then
            call correlate_assemble(corr%epp,   correlate_energy(:,:,:,1))
        endif

        if(allocated(correlate_image)) then
            call correlate_assemble(corr%ipp,   correlate_image(:,:,:,1))
        endif

        if(allocated(correlate_gradient)) then
            call correlate_assemble(corr%gbuo,  correlate_gradient(:,:,:,1))
            call correlate_assemble(corr%gikpa, correlate_gradient(:,:,:,2))
        endif        
        
    end subroutine

    
    !========= Derivations =================
    !PDE:      A u = ϰ∂ₜ²u - ∇·b∇u = f
    !Adjoint:  Aᵀa = ϰ∂ₜ²a - ∇·b∇a = d
    !where
    !u=p=tr(s)=szz=sxx=syy is (hydrostatic) pressure
    !f=fp*δ(x-xs), d is recorded data
    !b=ρ⁻¹ is buoyancy, ϰ=κ⁻¹ is bulk compliance (inverse of modulus)
    !and a=pᵃ is the adjoint field
    !
    !Discrete case:
    !Meshing with staggered grids in time and space (2D example):
    !                     |       |   -½ ∂zp      |       |
    !                     |       |       bz      |       |
    !                     |       |       |       |       |
    !                     κ   bx  κ   bx  κ   bx  κ   bx  κ
    !  --p--p--p--→ t    -p--∂ₓp--p--∂ₓp--p--∂ₓp--p--∂ₓp--p-→ x
    !   -1  0  1         -2  -1½ -1  -½   0   ½   1   1½  2    
    !                     |       |       |       |       | 
    !                     |       |    ½ ∂zp      |       | 
    !                     |       |       bz      |       | 
    !                     |       |       |       |       | 
    !                    -|-------|-----1-p-------|-------|-
    !                     |       |       κ       |       | 
    !                     |       |       |       |       | 
    !                     |       |   1½ ∂zp      |       | 
    !                     |       |       bz      |       | 
    !                     |       |       |       |       | 
    !                                   z ↓
    !
    !Convention for half-integer index:
    !(array index)  =>    (real index)     
    !∂zp(iz,ix,iy)  => ∂zp[iz-½,ix,  iy  ]^n   :=vz((iz-½)*dz,ix*dx,iy*dy,n*dt)
    !∂ₓp(iz,ix,iy)  => ∂ₓp[iz,  ix-½,iy  ]^n  
    !∂yp(iz,ix,iy)  => ∂yp[iz,  ix,  iy-½]^n  
    !  p(iz,ix,iy)  =>   p[iz,  ix,  iy  ]^n+½ :=p(iz*dz,ix*dx,iy*dy,(n+½)*dt)
    !
    !Forward:
    !FD eqn:
    !ϰ*∂ₜ²p = ∂zᶠ(bz*∂zᵇp) + ∂ₓᶠ(bx*∂ₓᵇp) +f
    !ϰ*∂ₜ²p = [∂zᶠ ∂ₓᶠ][bz  ][∂zᵇ]p
    !                  [  bx][∂ₓᵇ]
    !where
    !∂ₜ²*dt² := p^n+1 -2p^n +p^n-1  ~O(t²)
    !∂zᵇ*dz  := p(iz  )-p(iz-1)     ~O(x¹)
    !∂zᶠ*dz  := p(iz+1)-p(iz  )     ~O(x¹)
    !Step #1: p^n  += src
    !Step #2: sample p^n at receivers
    !Step #3: save p^n to boundary values
    !Step #4: p^n+1 = 2p^n -p^n-1 +laplacian of p^n
    !Step #5: (p^n-1,p^n) = (p^n,p^n+1)
    !in reverse time:
    !Step #5: (p^n,p^n+1) = (p^n-1,p^n)
    !Step #4: p^n-1 = 2p^n -p^n+1 +laplacian of p^n
    !Step #3: load boundary values for p^n+1
    !Step #1: p^n -= src
    !
    !Adjoint:
    !since
    !∂ₜ²ᵀ = ∂ₜ²
    !∂zᵇᵀ = p(iz)-p(iz+1) = -∂zᶠ, ∂zᶠᵀ = -∂zᵇ
    !FD eqn:
    !ϰ*∂ₜ²ᵀpᵃ = [∂zᵇᵀ ∂ₓᵇᵀ][bz  ][∂zᶠᵀ]pᵃ = [∂zᶠ ∂ₓᶠ][bz  ][∂zᵇ]pᵃ
    !                      [  bx][∂ₓᶠᵀ]              [  bx][∂ₓᵇ]  
    !ie. ϰ*∂ₜ²pᵃ = ∂zᶠbz*(∂zᵇpᵃ) + ∂ₓᶠbx*(∂ₓᵇpᵃ) +d
    !SAME as the discretized FD eqn!
    !
    !Time marching (in reverse time):
    !Step #1: pᵃ^n += adjsrc
    !Step #2: sample pᵃ^n at source
    !Step #4: pᵃ^n-1 = 2pᵃ^n -pᵃ^n+1 +laplacian of pᵃ^n
    !Step #5: (pᵃ^n,pᵃ^n+1) = (pᵃ^n-1,pᵃ^n)
        

    subroutine forward(self,fld_u)
        class(t_propagator) :: self
        type(t_propagator_field) :: fld_u

        real,parameter :: time_dir=1. !time direction

        !seismo
        call alloc(fld_u%seismo,shot%nrcv,self%nt)
            
        tt1=0.; tt2=0.; tt3=0.; tt4=0.; tt5=0.; tt6=0.; tt7=0.

        ift=1; ilt=self%nt

        do it=ift,ilt
            if(mod(it,500)==0 .and. mpiworld%is_master) then
                write(*,*) 'it----',it
                call fld_u%check_value
            endif

            !do forward time stepping (step# conforms with backward & adjoint time stepping)
            !step 1: add pressure
            call cpu_time(tic)
            call self%inject_pressure(fld_u,time_dir,it)
            call cpu_time(toc)
            tt1=tt1+toc-tic

            !step 2: save p^it+1 in boundary layers
            ! if(fld_E0%if_will_reconstruct) then
                call cpu_time(tic)
                call fld_u%save_boundary(it)
                call cpu_time(toc)
                tt2=tt2+toc-tic
            ! endif
            
            !step 3: update pressure
            call cpu_time(tic)
            call self%update_pressure(fld_u,time_dir,it)
            call cpu_time(toc)
            tt4=tt4+toc-tic

            !step 4: evolve pressure, it -> it+1
            call cpu_time(tic)
            call self%evolve_pressure(fld_u,time_dir,it)
            call cpu_time(toc)
            tt6=tt6+toc-tic

            !step 5: sample p^it+1 at receivers
            call cpu_time(tic)
            call self%extract(fld_u,it)
            call cpu_time(toc)
            tt7=tt7+toc-tic

            !snapshot
            call fld_u%write(fld_u%p,'p','',it)

        enddo

        if(mpiworld%is_master) then
            write(*,*) 'Elapsed time to add source              ',tt1/mpiworld%max_threads
            write(*,*) 'Elapsed time to save boundary           ',tt2/mpiworld%max_threads
            ! write(*,*) 'Elapsed time to set field             ',tt3/mpiworld%max_threads
            write(*,*) 'Elapsed time to update field            ',tt4/mpiworld%max_threads
            write(*,*) 'Elapsed time to evolve field            ',tt6/mpiworld%max_threads
            write(*,*) 'Elapsed time to extract field           ',tt7/mpiworld%max_threads
        endif

        call hud('Viewing the snapshots (if written) with SU ximage/xmovie:')
        call hud('ximage < snap_sfield%*  n1='//num2str(cb%nz)//' perc=99')
        call hud('xmovie < snap_sfield%*  n1='//num2str(cb%nz)//' n2='//num2str(cb%nx)//' clip=?e-?? loop=2 title=%g')

    end subroutine

    subroutine adjoint(self,fld_a,fld_u,a_star_u)
        class(t_propagator) :: self
        type(t_propagator_field) :: fld_a,fld_u
        type(t_propagator_correlate) :: a_star_u

        real,parameter :: time_dir=-1. !time direction

        !reinitialize absorbing boundary for incident wavefield reconstruction
        call fld_u%reinit
        
        !for adjoint test
        if(propagator_if_record_adjseismo)  call alloc(fld_a%seismo,1,self%nt)

        !timing
        tt1=0.; tt2=0.; tt3=0.
        tt4=0.; tt5=0.; tt6=0.
        tt7=0.; tt8=0.; tt9=0.
        tt10=0.;tt11=0.; tt12=0.; tt13=0.
        
        ift=1; ilt=self%nt

        do it=ilt,ift,int(time_dir)
            if(mod(it,500)==0 .and. mpiworld%is_master) then
                write(*,*) 'it----',it
                call fld_a%check_value(fld_a%p)
                call fld_u%check_value(fld_u%p)
            endif

            ! if(present(o_sf)) then
                !backward step 5: it+1 -> it
                call cpu_time(tic)
                call self%evolve_pressure(fld_u,time_dir,it)
                call cpu_time(toc)
                tt1=tt1+toc-tic

                ! !backward step 2: retrieve p^it+1 at boundary layers (BC)
                call cpu_time(tic)
                call fld_u%load_boundary(it)
                call cpu_time(toc)
                tt2=tt2+toc-tic

                !backward step 4:
                call cpu_time(tic)
                call self%update_pressure(fld_u,time_dir,it)
                call cpu_time(toc)
                tt4=tt4+toc-tic

                !backward step 1: rm p^it at source
                call cpu_time(tic)
                call self%inject_pressure(fld_u,time_dir,it)
                call cpu_time(toc)
                tt6=tt6+toc-tic
            ! endif

            !adjoint step 6: inject to p^it+1 at receivers
            call cpu_time(tic)
            call self%inject_pressure(fld_a,time_dir,it)
            call cpu_time(toc)
            tt8=tt8+toc-tic

            !adjoint step 4:
            call cpu_time(tic)
            call self%update_pressure(fld_a,time_dir,it)
            call cpu_time(toc)
            tt9=tt9+toc-tic

            !image: rf%p^it star sf%p^it
            if(mod(it,irdt)==0) then
                call cpu_time(tic)
                call cross_correlate_image(fld_a,fld_u,a_star_u,it)
                call cpu_time(toc)
                tt10=tt10+toc-tic
            endif

            !adjoint step 5
            ! this step is moved to update_pressure for easier management
            call cpu_time(tic)
            call self%evolve_pressure(fld_a,time_dir,it)
            call cpu_time(toc)
            tt11=tt11+toc-tic

            !adjoint step 1: sample p^it at source position
            if(propagator_if_record_adjseismo) then
                call cpu_time(tic)
                call self%extract(fld_a,it)
                call cpu_time(toc)
                tt12=tt12+toc-tic
            endif


            !--------------------------------------------------------!
            
            !snapshot
            call fld_a%write(fld_a%p,'p','_rev',it)
            call fld_u%write(fld_u%p,'p','_rev',it)

            call a_star_u%write(a_star_u%%gbuo, 'gbuo' ,'_rev',it)
            call a_star_u%write(a_star_u%%gikpa,'gikpa','_rev',it)

        enddo
        
        !postprocess
        call cross_correlate_postprocess(a_star_u)
        call a_star_u%scale(a_star_u%gbuo, m%cell_volume*rdt)
        call a_star_u%scale(a_star_u%gikpa,m%cell_volume*rdt)
        
        if(mpiworld%is_master) then
            write(*,*) 'Elapsed time to evolve field        ',tt1/mpiworld%max_threads
            write(*,*) 'Elapsed time to load boundary       ',tt2/mpiworld%max_threads
            ! write(*,*) 'Elapsed time to set field           ',tt3/mpiworld%max_threads
            write(*,*) 'Elapsed time to update field        ',tt4/mpiworld%max_threads
            ! write(*,*) 'Elapsed time to separate field      ',tt3/mpiworld%max_threads
            write(*,*) 'Elapsed time to rm source           ',tt6/mpiworld%max_threads        
            write(*,*) 'Elapsed time -----------------------'
            write(*,*) 'Elapsed time to add adj & virtual src    ',tt8/mpiworld%max_threads
            write(*,*) 'Elapsed time to update adj field         ',tt9/mpiworld%max_threads
            write(*,*) 'Elapsed time to evolve adj field         ',tt11/mpiworld%max_threads
            ! write(*,*) 'Elapsed time to set adj field          ',tt9/mpiworld%max_threads
            write(*,*) 'Elapsed time to extract fields           ',tt12/mpiworld%max_threads
            write(*,*) 'Elapsed time to compute Poynting vectors ',tt3/mpiworld%max_threads
            write(*,*) 'Elapsed time to correlate                ',tt10/mpiworld%max_threads

        endif

        call hud('Viewing the snapshots (if written) with SU ximage/xmovie:')
        call hud('ximage < snap_rfield%*  n1='//num2str(cb%nz)//' perc=99')
        call hud('xmovie < snap_rfield%*  n1='//num2str(cb%nz)//' n2='//num2str(cb%nx)//' clip=?e-?? loop=2 title=%g')
        call hud('ximage < snap_*  n1='//num2str(cb%mz)//' perc=99')
        call hud('xmovie < snap_*  n1='//num2str(cb%mz)//' n2='//num2str(cb%mx)//' clip=?e-?? loop=2 title=%g')

    end subroutine


    subroutine inject_pressure(self,f,time_dir,it)
        class(t_propagator) :: self
        type(t_propagator_field) :: f

        if(.not. f%is_adjoint) then
!this loop takes more time when nthreads>1.
!e.g. 0.1s vs 0.046s from Elapased time to rm source (tt5)
!tobe fixed..

            if(if_hicks) then
                ifz=shot%src%ifz-cb%ioz+1; ilz=shot%src%ilz-cb%ioz+1
                ifx=shot%src%ifx-cb%iox+1; ilx=shot%src%ilx-cb%iox+1
                ify=shot%src%ify-cb%ioy+1; ily=shot%src%ily-cb%ioy+1
            else
                iz=shot%src%iz-cb%ioz+1
                ix=shot%src%ix-cb%iox+1
                iy=shot%src%iy-cb%ioy+1
            endif
            
            wl=time_dir*f%wavelet(1,it)*wavelet_scaler

            !explosion
            if(if_hicks) then
                f%p(ifz:ilz,ifx:ilx,ify:ily) = f%p(ifz:ilz,ifx:ilx,ify:ily) + wl*self%kpa(ifz:ilz,ifx:ilx,ify:ily)*shot%src%interp_coef
            else
                f%p(iz,ix,iy)                = f%p(iz,ix,iy)                + wl*self%kpa(iz,ix,iy)
            endif

            return

        endif

!this loop takes more time when nthreads>1.
!e.g. 38s vs 8.7s from Elapased time to add adj source  (tt6)
!tobe fixed..
        do i=1,shot%nrcv

            if(if_hicks) then
                ifz=shot%rcv(i)%ifz-cb%ioz+1; ilz=shot%rcv(i)%ilz-cb%ioz+1
                ifx=shot%rcv(i)%ifx-cb%iox+1; ilx=shot%rcv(i)%ilx-cb%iox+1
                ify=shot%rcv(i)%ify-cb%ioy+1; ily=shot%rcv(i)%ily-cb%ioy+1
            else
                iz=shot%rcv(i)%iz-cb%ioz+1
                ix=shot%rcv(i)%ix-cb%iox+1
                iy=shot%rcv(i)%iy-cb%ioy+1
            endif

            !adjsource for pressure
            wl = f%wavelet(i,it)*wavelet_scaler    !no time_dir needed!

            if(if_hicks) then 
                f%p(ifz:ilz,ifx:ilx,ify:ily) = f%p(ifz:ilz,ifx:ilx,ify:ily) +wl*self%kpa(ifz:ilz,ifx:ilx,ify:ily)*shot%rcv(i)%interp_coef
            else
                f%p(iz,ix,iy)                = f%p(iz,ix,iy)                +wl*self%kpa(iz,ix,iy)
            endif

        enddo
        
    end subroutine

    subroutine update_pressure(self,f,time_dir,it)
        class(t_propagator) :: self
        type(t_propagator_field) :: f


        if(m%is_cubic) then
            call FDTD_field_laplacian(f%p,                           &
                                      f%dp_dz,  f%dp_dx,  f%dp_dy,   &
                                      f%dpzz_dz,f%dpxx_dx,f%dpyy_dy, &
                                      f%lap,                         &
                                      self%buoz,self%buox,self%buoy, &
                                      f%bloom(1:6,it))
        else
            call FDTD_field_laplacian(f%p,                &
                                      f%dp_dz,f%dp_dx,    &
                                      f%dpzz_dz,f%dpxx_dx,&
                                      f%lap,              &
                                      self%buoz,self%buox,&
                                      f%bloom(1:4,it))
        endif


        if(time_dir>0.) then !in forward time
            f%p_next(ifz:ilz,ifx:ilx,:) = 2*f%p(ifz:ilz,ifx:ilx,:) -f%p_prev(ifz:ilz,ifx:ilx,:) & 
                +self%dt2*self%kpa(ifz:ilz,ifx:ilx,:)*f%lap(ifz:ilz,ifx:ilx,:)
        else !in reverse time
            f%p_prev(ifz:ilz,ifx:ilx,:) = 2*f%p(ifz:ilz,ifx:ilx,:) -f%p_next(ifz:ilz,ifx:ilx,:) &
                +self%dt2*self%kpa(ifz:ilz,ifx:ilx,:)*f%lap(ifz:ilz,ifx:ilx,:)
        endif

        !apply free surface boundary condition if needed
        if(m%is_freesurface) call fd_freesurface_stress(f%p)

        ! ! apply Dirichlet conditions at the bottom of the C-PML layers,
        ! ! the right condition to keep C-PML stable at long time
        ! f%p_next(cb%ifz,:,:)=0.
        ! f%p_next(cb%ilz,:,:)=0.
        ! f%p_next(:,cb%ifx,:)=0.
        ! f%p_next(:,cb%ilx,:)=0.
        ! f%p_next(:,:,cb%ify)=0.
        ! f%p_next(:,:,cb%ily)=0.

    end subroutine

    subroutine evolve_pressure(self,f,time_dir,it)
        class(t_propagator) :: self
        type(t_propagator_field) :: f

        real,dimension(:,:,:),pointer :: tmp

        if(time_dir>0.) then !in forward time
            tmp=>f%p_prev
            f%p_prev=>f%p
            f%p     =>f%p_next
            f%p_next=>tmp
            
        else !in reverse time
            tmp=>f%p_next
            f%p_next=>f%p
            f%p     =>f%p_prev
            f%p_prev=>tmp
            
        endif

        nullify(tmp)
        
    end subroutine

    subroutine extract(self,f,it)
        class(t_propagator) :: self
        type(t_propagator_field) :: f
        
        if(.not.f%is_adjoint) then

            do i=1,shot%nrcv
                ifz=shot%rcv(i)%ifz-cb%ioz+1; iz=shot%rcv(i)%iz-cb%ioz+1; ilz=shot%rcv(i)%ilz-cb%ioz+1
                ifx=shot%rcv(i)%ifx-cb%iox+1; ix=shot%rcv(i)%ix-cb%iox+1; ilx=shot%rcv(i)%ilx-cb%iox+1
                ify=shot%rcv(i)%ify-cb%ioy+1; iy=shot%rcv(i)%iy-cb%ioy+1; ily=shot%rcv(i)%ily-cb%ioy+1

                if(if_hicks) then
                    select case (shot%rcv(i)%comp)
                        case default
                        !case ('p')
                        f%seismo(i,it)=sum(f%p(ifz:ilz,ifx:ilx,ify:ily) *shot%rcv(i)%interp_coef)

                        ! case ('vz')
                        ! f%seismo(i,it)=sum(f%vz(ifz:ilz,ifx:ilx,ify:ily)*shot%rcv(i)%interp_coef)
                        ! case ('vx')
                        ! f%seismo(i,it)=sum(f%vx(ifz:ilz,ifx:ilx,ify:ily)*shot%rcv(i)%interp_coef)
                        ! case ('vy')
                        ! f%seismo(i,it)=sum(f%vy(ifz:ilz,ifx:ilx,ify:ily)*shot%rcv(i)%interp_coef)
                    end select
                    
                else
                    select case (shot%rcv(i)%comp)
                        case default
                        !case ('p') !p[iz,ix,iy]
                        f%seismo(i,it)=f%p(iz,ix,iy)

                        ! case ('vz') !vz[iz-0.5,ix,iy]
                        ! f%seismo(i,it)=f%vz(iz,ix,iy)
                        ! case ('vx') !vx[iz,ix-0.5,iy]
                        ! f%seismo(i,it)=f%vx(iz,ix,iy)
                        ! case ('vy') !vy[iz,ix,iy-0.5]
                        ! f%seismo(i,it)=f%vy(iz,ix,iy)
                    end select
                    
                endif

            enddo

            return

        endif

            ifz=shot%src%ifz-cb%ioz+1; iz=shot%src%iz-cb%ioz+1; ilz=shot%src%ilz-cb%ioz+1
            ifx=shot%src%ifx-cb%iox+1; ix=shot%src%ix-cb%iox+1; ilx=shot%src%ilx-cb%iox+1
            ify=shot%src%ify-cb%ioy+1; iy=shot%src%iy-cb%ioy+1; ily=shot%src%ily-cb%ioy+1
            
            if(if_hicks) then
                select case (shot%src%comp)
                    case default
                    !case ('p')
                    f%seismo(1,it)=sum(f%p(ifz:ilz,ifx:ilx,ify:ily) *shot%src%interp_coef)
                    
                    ! case ('vz')
                    ! f%seismo(1,it)=sum(f%vz(ifz:ilz,ifx:ilx,ify:ily)*shot%src%interp_coef)
                    
                    ! case ('vx')
                    ! f%seismo(1,it)=sum(f%vx(ifz:ilz,ifx:ilx,ify:ily)*shot%src%interp_coef)
                    
                    ! case ('vy')
                    ! f%seismo(1,it)=sum(f%vy(ifz:ilz,ifx:ilx,ify:ily)*shot%src%interp_coef)
                    
                end select
                
            else
                select case (shot%src%comp)
                    case default
                    !case ('p') !p[iz,ix,iy]
                    f%seismo(1,it)=f%p(iz,ix,iy)
                    
                    ! case ('vz') !vz[iz-0.5,ix,iy]
                    ! f%seismo(1,it)=f%vz(iz,ix,iy)
                    
                    ! case ('vx') !vx[iz,ix-0.5,iy]
                    ! f%seismo(1,it)=f%vx(iz,ix,iy)
                    
                    ! case ('vy') !vy[iz,ix,iy-0.5]
                    ! f%seismo(1,it)=f%vy(iz,ix,iy)
                    
                end select
                
            endif
        
    end subroutine

    !========= gradient, imaging or other correlations ===================
    !For gradient:
    !Kₘ<a|Au> = Kₘ<a|ϰ∂ₜ²u - ∇·b∇u>
    !for ϰ: Kₘ<a|Au> = ∫ a ∂ₜ²u dt ≐ ∫ a κ∇·b∇u dt 
    !for b: Kₘ<a|Au> = -Kₘ<a|∇·b∇u> = ∫ ∇a·∇u dt

    subroutine auto_correlate(f,corr,it)
        type(t_propagator_field), intent(in) :: f
        type(t_propagator_correlate) :: corr
    end subroutine

    subroutine cross_correlate_gbuo(rf,sf,corr,it)
        type(t_propagator_field), intent(in) :: rf, sf
        type(t_propagator_correlate) :: corr
        
        if(allocated(cross_gradient))then
        if(m%is_cubic) then
            call FDTD_correlate_diva_dot_dovu(rf%p,sf%p, &
                                              corr%gbuo, &
                                              rf%bloom(1:6,it),sf%bloom(1:6,it))
                             
        else
            call FDTD_correlate_diva_dot_dovu_dot_divu(rf%p,sf%p, &
                                              corr%gbuo,          &
                                              rf%bloom(1:4,it),sf%bloom(1:4,it))
        endif
        endif
        
    end subroutine
    
    subroutine cross_correlate_gikpa(rf,sf,corr,it)
        type(t_propagator_field), intent(in) :: rf, sf
        type(t_propagator_correlate) :: corr
        
        if(allocated(cross_gradient))then
        if(m%is_cubic) then
            call FDTD_correlate_a_times_u(rf%p,sf%lap, &
                                          corr%gikpa,  &
                                          rf%bloom(1:6,it),sf%bloom(1:6,it))
                             
        else
            call FDTD_correlate_a_times_u(rf%p,sf%lap, &
                                          corr%gikpa,  &
                                          rf%bloom(1:4,it),sf%bloom(1:4,it))
        endif
        endif
        
    end subroutine

    subroutine cross_correlate_image(rf,sf,corr,it)
        type(t_propagator_field), intent(in) :: rf, sf
        type(t_propagator_correlate) :: corr
        
        if(allocated(cross_image))then
        if(m%is_cubic) then
            call FDTD_correlate_a_times_u(rf%p,sf%p, &
                                          corr%ipp,  &
                                          rf%bloom(1:6,it),sf%bloom(1:6,it))
                             
        else
            call FDTD_correlate_a_times_u(rf%p,sf%p, &
                                          corr%gipp, &
                                          rf%bloom(1:4,it),sf%bloom(1:4,it))
        endif
        endif
        
    end subroutine

    subroutine cross_correlate_postprocess(corr)
        type(t_propagator_correlate) :: corr
        
        if(allocated(correlate_gradient)) then
            
            corr%gikpa(:,:,:) = corr%gikpa(:,:,:) * ppg%kpa(1:cb%mz,1:cb%mx,1:cb%my)
            
            !remove singular point at the src position,
            !because we didn't consider src when deriving the gradient formula    
            iz=shot%src%iz-cb%ioz+1
            ix=shot%src%ix-cb%iox+1
            !for point source
            !safeguards
            ifz=either(iz-2,iz,iz>=3); ilz=either(iz+2,iz,iz<=m%nz-2)
            ifx=either(ix-2,ix,ix>=3); ilx=either(ix+2,ix,ix<=m%nx-2)
            
            corr%gbuo (iz,ix,1)=0.
            corr%gikpa(iz,ix,1)=0 !first remove otherwise will appear in the sum below
            ncells=size(corr%gikpa(ifz:ilz,ifx:ilx,1))-1
            corr%gbuo (iz,ix,1) = sum(corr%gbuo (ifz:ilz,ifx:ilx,1))/ncells
            corr%gikpa(iz,ix,1) = sum(corr%gikpa(ifz:ilz,ifx:ilx,1))/ncells
            
                    
            !remove singular top boundary..
            corr%gbuo (1,:,:) = corr%gbuo (2,:,:)
            corr%gikpa(1,:,:) = corr%gikpa(2,:,:)
            
        endif

        if(allocated(correlate_image)) then
            corr%ipp  (1,:,:) = corr%ipp (2,:,:))
        endif

    end subroutine
    
end

