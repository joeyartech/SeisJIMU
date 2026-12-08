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
        character(i_str_xxxlen) :: info = &
            'Time-domain ISOtropic 2D/3D ACoustic propagation'//s_NL// &
            '1st-order Velocity-Stress formulation'//s_NL// &
            'Required model attributes: vp, rho'//s_NL// &
            'Extended field components: vz, vx, vy(3D), p'//s_NL// &
            'Required boundary layer thickness: 2'//s_NL// &
            'Imaging conditions: ipp = ∫ rf%p sf%p dt'//s_NL// &
            'Energy terms: epp = ∫ sf%p² dt'//s_NL// &
            'Basic gradients: grho gikpa'

        integer :: nbndlayer=max(2,hicks_r) !minimum absorbing layer thickness
        integer :: ngrad=2 !number of basic gradients
        integer :: nimag=1 !number of basic images
        integer :: nengy=1 !number of energy terms

        !local models shared between fields
        real,dimension(:,:,:),allocatable :: buoz, buox, buoy, kpa

        !time frames
        integer :: nt
        real :: dt

        contains
        procedure :: print_info
        procedure :: estim_RAM
        procedure :: check_model
        procedure :: check_discretization
        procedure :: init => init_propagator
        procedure :: assemble

        procedure :: forward
        procedure :: adjoint
        
        procedure :: inject_velocities
        procedure :: inject_stresses
        procedure :: update_velocities
        procedure :: update_stresses
        procedure :: extract

        final :: final_propagator

    end type

    type(t_propagator),public :: ppg

    type, extends(t_field) :: t_propagator_field
        !wavefield components in computation domain
        real,dimension(:,:,:),allocatable :: vz,vx,vy !velocities
        real,dimension(:,:,:),allocatable :: p !negated pressure

        !temporal derivative of wavefield
        real,dimension(:,:,:),allocatable :: dvz,dvx,dvy
        real,dimension(:,:,:),allocatable :: dp

        !cpml components for absorbing boundary wavefield
        real,dimension(:,:,:),allocatable :: dvz_dz,dvx_dx,dvy_dy
        real,dimension(:,:,:),allocatable :: dp_dz,dp_dx,dp_dy

        !boundary components for wavefield recontruction
        real,dimension(:,:),allocatable :: vz_top,  vz_bot
        real,dimension(:,:),allocatable :: vx_left, vx_rite
        real,dimension(:,:),allocatable :: vy_frnt, vy_rear

        contains
        procedure :: init => init_field
        procedure :: init_temp_deri => init_temp_deri_field
        procedure :: save_boundary
        procedure :: load_boundary
        final :: final_field

    end type

    type, extends(t_correlate) :: t_propagator_correlate
        !gradient components
        real,dimension(:,:,:),allocatable :: grho, gikpa
        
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

    logical,public :: propagator_if_record_adjseismo=.false.
    logical,public :: propagator_if_compute_energy=.false.
        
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

    end subroutine

    subroutine init_propagator(self)
        class(t_propagator) :: self

        wavelet_scaler=self%dt/m%cell_volume

        if_hicks=shot%if_hicks

        call alloc(self%buoz,   [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%buox,   [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%buoy,   [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%kpa,    [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        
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

        call self%init_bloom

        self%is_adjoint=either(ois_adjoint,.false.,present(ois_adjoint))

        call alloc(self%vz,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%vx,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%vy,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%p, [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])

        call alloc(self%dvz_dz,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%dvx_dx,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%dvy_dy,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%dp_dz, [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%dp_dx, [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%dp_dy, [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])

        !shear components
        self%if_shear=.false.

        !saving boundary
        self%if_will_reconstruct=either(oif_will_reconstruct,.not.selff%is_adjoint,present(oif_will_reconstruct))

        if(self%if_will_reconstruct) then
            !save 3 grid points, for 4th order FD only
            !different indexing
            n=3*cb%mx*cb%my
            call alloc(self%vz_top,n,ppg%nt)
            call alloc(self%vz_bot,n,ppg%nt)

            n=cb%mz*3*cb%my
            call alloc(self%vx_left,n,ppg%nt)
            call alloc(self%vx_rite,n,ppg%nt)

            if(m%is_cubic) then
                n=cb%mz*cb%mx*3
                call alloc(self%vy_frnt,n,ppg%nt)
                call alloc(self%vy_rear,n,ppg%nt)
            endif
        endif

    end subroutine

    subroutine init_temp_deri_field(self)
        type(t_propagator_field) :: self

        call alloc(self%dvz,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%dvx,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%dvy,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])
        call alloc(self%dp, [cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%ify,cb%ily])

    end subroutine

    subroutine save_boundary(self,it)
        class(t_propagator_field) :: self

        call field_boundary_transport('save',&
            self%vz,self%vx,self%vy,  &
            self%vz_top, self%vz_bot, &
            self%vx_left,self%vx_rite,&
            self%vy_frnt,self%vy_rear,&
            it)

    end subroutine

    subroutine load_boundary(self,it)
        class(t_propagator_field) :: self

        call field_boundary_transport('load',&
            self%vz,self%vx,self%vy,  &
            self%vz_top, self%vz_bot, &
            self%vx_left,self%vx_rite,&
            self%vy_frnt,self%vy_rear,&
            it)

    end subroutine

    subroutine final_field(self)
        class(t_propagator_field) :: self

        call dealloc(self%vz,self%vx,self%vy,self%p)
        call dealloc(self%dvz,self%dvx,self%dvy,self%dp)
        call dealloc(self%dvz_dz,self%dvx_dx,self%dvy_dy)
        call dealloc(self%dp_dz,self%dp_dx,self%dp_dy)

        call dealloc(self%vz_top,self%vz_bot)
        call dealloc(self%vx_left,self%vx_rite)
        call dealloc(self%vy_frnt,self%vy_rear)

        call dealloc(self%bloom)
        call dealloc(self%wavelet,self%seismo)

    end subroutine

    subroutine init_correlate(self,name)
        class(t_propagator_correlate) :: self
        character(*) :: name

        self%name=name

        if(allocated(correlate_gradient))then
            call alloc(self%grho, m%nz,m%nx,m%ny)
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

        call dealloc(self%grho,self%gikpa)
        call dealloc(self%ipp)
        call dealloc(self%epp)

    end subroutine

    subroutine assemble(self,corr)
        class(t_propagator) :: self
        type(t_propagator_correlate) :: corr

        if(allocated(correlate_gradient)) then
            call correlate_assemble(corr%grho, correlate_gradient(:,:,:,1))
            call correlate_assemble(corr%gikpa,correlate_gradient(:,:,:,2))
        endif
        
        if(allocated(correlate_image)) then
            call correlate_assemble(corr%ipp,correlate_image(:,:,:,1))
        endif

        if(allocated(correlate_gradient)) then
            call correlate_assemble(corr%epp,correlate_energy(:,:,:,1))
        endif

    end subroutine

    
    !========= Derivations =================
    !PDE:      A u = M ∂ₜ u - D u = f
    !Adjoint:  Aᵀa = M ∂ₜᵀa - Dᵀa = d
    !where
    !u=[vz vx vy p]ᵀ, [vz vx vy] are velocities, p=tr(s)=szz=sxx=syy is (hydrostatic) pressure
    !f=[fz fx fy fp]ᵀδ(x-xs), d is recorded data
    !M=[diag(ρ) ϰ], N=M⁻¹=[diag(b) κ], 
    !where ϰ=κ⁻¹ is bulk compliance (κ is incompressibility), b=ρ⁻¹ is buoyancy (ρ is density),
    !  [0   0   0   ∂z]
    !D=|0   0   0   ∂ₓ|
    !  |0   0   0   ∂y|
    !  [∂z  ∂ₓ  ∂y  0 ]
    !and a=[vzᵃ vxᵃ vyᵃ pᵃ]ᵀ is the adjoint field
    !
    !Continuous case:
    !<a|Au> = ∫ a(x,t) (M∂ₜ-D)u(x,t) dx³dt
    !Integration by parts, eg.:
    !∫aᵀM∂ₜu dt = aMu|ₜ₌₀ᵀ - ∫(∂ₜa)ᵀMu dt, and freely choosing a(t=T)=0 (final condition),
    !∫aᵀM∂ₜu dt = -∫(∂ₜa)ᵀMu dt
    !Similar procedure on spatial derivatives, we have
    !∫aᵀDu dx³ = -∫(Dᵀa)ᵀ u dx³, with same boundary conditions on a
    !Therefore, Aᵀa = ∂ₜa - Dᵀa
    !However, this method (finding the adjoint FD eqn by integration by parts)
    !is NOT accurate enough in the discrete world to pass the adjoint test.
    !
    !Discrete case:
    !Meshing with staggered grids in time and space (2D example):
    !                      |      |   -½ vz     |      |
    !                      |      |      bz     |      |
    !                      |      |      |      |      |
    !                      κ  bx  κ  bx  κ  bx  κ  bx  κ
    !  -v--p-v-p-v-→ t    -p--vx--p--vx--p--vx--p--vx--p-→ x
    !  -1 -½ 0 ½ 1        -2 -1½ -1  -½  0   ½  1  1½  2    
    !                      |      |      |      |      | 
    !                      |      |    ½ vz     |      | 
    !                      |      |      bz     |      | 
    !                      |      |      |      |      | 
    !                     -|------|----1-p------|------|-
    !                      |      |      κ      |      | 
    !                      |      |      |      |      | 
    !                      |      |   1½ vz     |      | 
    !                      |      |      bz     |      | 
    !                      |      |      |      |      | 
    !                                  z ↓
    !
    !Convention for half-integer index:
    !(array index)  =>    (real index)     
    ! vz(iz,ix,iy)  =>  vz[iz-½,ix,  iy  ]^n   :=vz((iz-½)*dz,ix*dx,iy*dy,n*dt)
    ! vx(iz,ix,iy)  =>  vx[iz,  ix-½,iy  ]^n  
    ! vy(iz,ix,iy)  =>  vy[iz,  ix,  iy-½]^n  
    !  p(iz,ix,iy)  =>   p[iz,  ix,  iy  ]^n+½ :=p(iz*dz,ix*dx,iy*dy,(n+½)*dt)
    !
    !Forward:
    !FD eqn:
    !      [vz^n  ]   [ 0     0    ∂zᵇ][vz^n+1]      [∂zᵇ p^n+½              ] 
    !M ∂ₜᶠ |vx^n  | = | 0     0    ∂ₓᵇ||vx^n+1| +f = |∂ₓᵇ p^n+½              | +f
    !      [ p^n+1]   [∂zᶠ   ∂ₓᶠ    0 ][ p^n+½]      [∂zᶠ vz^n+1 + ∂ₓᶠ vx^n+1]
    !where
    !∂ₜᶠ*dt := v^n+1 - v^n                               ~O(t²)
    !∂zᵇ*dz := c₁(p(iz  )-p(iz-1)) +c₂(p(iz+1)-p(iz-2))  ~O(x⁴)
    !∂zᶠ*dz := c₁(v(iz+1)-v(iz  )) +c₂(v(iz+2)-v(iz-1))  ~O(x⁴)
    !
    !Time marching:
    ![vz^n+1 ]   [vz^n  ]      [∂zᵇ p^n+½              ]
    !|vx^n+1 | = |vx^n  | + M⁻¹|∂ₓᵇ p^n+½              |dt  +M⁻¹f*dt
    ![ p^n+1½]   [ p^n+½]      [∂zᶠ vz^n+1 + ∂ₓᶠ vx^n+1]
    !Step #1: v^n += src
    !Step #2: v^n+1 = v^n + spatial FD(p^n+½)
    !Step #3: p^n+½ += src
    !Step #4: p^n+1½ = p^n+½ + spatial FD(v^n+1)
    !Step #5: sample v^n & p^n++½ at receivers
    !Step #6: save v^n+1 to boundary values
    !
    !Reverse time marching (for wavefield reconstruction)
    ![ p^n+½]   [ p^n+1½]      [∂zᶠ vz^n+1 + ∂ₓᶠ vx^n+1]
    !|vx^n  | = |vx^n+1 | - M⁻¹|∂ₓᵇ p^n+½              |dt  -M⁻¹f*dt
    ![vz^n  ]   [vz^n+1 ]      [∂zᵇ p^n+½              ]
    !Step #6: load boundary values for v^n+1
    !Step #4: p^n+½ = p^n+1½ - spatial FD(v^n+1)
    !Step #3: p^n+½ -= src
    !Step #2: v^n+1 = v^n - spatial FD(p^n+½)
    !Step #1: v^n -= src
    !N.B. Same codes for spatial FDs as in forward time marching, with a negated dt.
    !
    !Adjoint:
    !FD eqn:
    !      [vzᵃ^n  ]   [ 0      0     ∂zᶠᵀ][vzᵃ^n+1]
    !M ∂ₜᶠᵀ|vxᵃ^n  | = | 0      0     ∂ₓᶠᵀ||vxᵃ^n+1|  +d
    !      [ pᵃ^n+1]   [∂zᵇᵀ   ∂ₓᵇᵀ    0  ][ pᵃ^n+½]
    !∂ₜᶠᵀ = v^n-1 -v^n   = -∂ₜᵇ
    !∂zᵇᵀ = c₁(v[i  ]-v[i+½]) +c₂(v[i- ½]-v[i+1½]) = -∂zᶠ
    !∂zᶠᵀ = c₁(p[i-½]-p[i  ]) +c₂(p[i-1½]-p[i+ ½]) = -∂zᵇ
    !      [vzᵃ^n  ]   [ 0      0     ∂zᵇ ][vzᵃ^n+1]
    !M ∂ₜᵇ |vxᵃ^n  | = | 0      0     ∂ₓᵇ ||vxᵃ^n+1|  -d
    !      [ pᵃ^n+1]   [∂zᶠ    ∂ₓᶠ    0   ][ pᵃ^n+½]
    !ie. Dᵀ=-D, antisymmetric
    !
    !Time marching:
    ![vzᵃ^n+1 ]   [vzᵃ^n  ]      [∂zᵇ pᵃ^n+½               ]
    !|vxᵃ^n+1 | = |vxᵃ^n  | + M⁻¹|∂ₓᵇ pᵃ^n+½               |dt  -M⁻¹d*dt
    ![ pᵃ^n+1½]   [ pᵃ^n+½]      [∂zᶠ vzᵃ^n+1 + ∂ₓᶠ vxᵃ^n+1]
    !but we have to do it in reverse time:
    ![ pᵃ^n+½]   [ pᵃ^n+1½]      [∂zᶠ vzᵃ^n+1 + ∂ₓᶠ vxᵃ^n+1]
    !|vxᵃ^n  | = |vxᵃ^n+1 | - M⁻¹|∂ₓᵇ pᵃ^n+½               |dt  +M⁻¹d*dt
    ![vzᵃ^n  ]   [vzᵃ^n+1 ]      [∂zᵇ pᵃ^n+½               ]
    !Step #5: pᵃ^n+1½ += adjsrc
    !Step #4: pᵃ^n+½ = pᵃ^n+1½ - spatial FD(vᵃ^n+1)
    !Step #3: vᵃ^n+1 += adjsrc
    !Step #2: vᵃ^n = vᵃ^n+1 - spatial FD(pᵃ^n+½)
    !N.B. Same codes for spatial FDs as in forward time marching, with a negated dt, but the RHS should use a "+" sign (regardless of the reverse time direction).
    !
    !For adjoint test:
    !In each step of forward time marching: dsyn=RGANf
    !f:source wavelet, N=M⁻¹dt: diagonal
    !A:inject source into field, G:propagator, R:extract field at receivers
    !while in each step of reverse-time adjoint marching: dadj=NAᵀGᵀRᵀdsyn=AᵀGᵀRᵀNdsyn
    !Rᵀ:inject adjoint sources, Gᵀ:adjoint propagator, Aᵀ:extract adjoint fields
    !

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
                call fld_u%check_value(fld_u%vz)
            endif

            !do forward time stepping (step# conforms with backward & adjoint time stepping)
            !step 1: add forces to v^it
            call cpu_time(tic)
            call self%inject_velocities(fld_u,time_dir,it)
            call cpu_time(toc)
            tt1=tt1+toc-tic

            !step 2: from v^it to v^it+1 by differences of s^it+0.5
            call cpu_time(tic)
            call self%update_velocities(fld_u,time_dir,it)
            call cpu_time(toc)
            tt2=tt2+toc-tic

            !step 3: add pressure to s^it+0.5
            call cpu_time(tic)
            call self%inject_stresses(fld_u,time_dir,it)
            call cpu_time(toc)
            tt3=tt3+toc-tic

            !step 4: from s^it+0.5 to s^it+1.5 by differences of v^it+1
            call cpu_time(tic)
            call self%update_stresses(fld_u,time_dir,it)
            call cpu_time(toc)
            tt4=tt4+toc-tic

            !step 5: sample v^it+1 or s^it+1.5 at receivers
            call cpu_time(tic)
            call self%extract(fld_u,it)
            call cpu_time(toc)
            tt5=tt5+toc-tic

            !snapshot
            call fld_u%write(fld_u%vz,'vz','',it)
            call fld_u%write(fld_u%vx,'vx','',it)
            call fld_u%write(fld_u%vy,'vy','',it)
            call fld_u%write(fld_u%p ,'p' ,'',it)

            !step 6: save v^it+1 in boundary layers
            ! if(fld_u%if_will_reconstruct) then
                call cpu_time(tic)
                call fld_u%save_boundary(it)
                call cpu_time(toc)
                tt6=tt6+toc-tic
            ! endif

        enddo

        if(mpiworld%is_master) then
            write(*,*) 'Elapsed time to add source velocities',tt1/mpiworld%max_threads
            write(*,*) 'Elapsed time to update velocities    ',tt2/mpiworld%max_threads
            write(*,*) 'Elapsed time to add source stresses  ',tt3/mpiworld%max_threads
            write(*,*) 'Elapsed time to update stresses      ',tt4/mpiworld%max_threads
            write(*,*) 'Elapsed time to extract field        ',tt5/mpiworld%max_threads
            write(*,*) 'Elapsed time to save boundary        ',tt6/mpiworld%max_threads
            write(*,*) 'Total elapsed time (min):',(tt1+tt2+tt3+tt4+tt5+tt6)/60./mpiworld%max_threads
        endif

        call hud('Viewing the snapshots (if written) with SU ximage/xmovie:')
        call hud('ximage < snap_sfield%*  n1='//num2str(cb%nz)//' perc=99')
        call hud('xmovie < snap_sfield%*  n1='//num2str(cb%nz)//' n2='//num2str(cb%nx)//' clip=?e-?? loop=2 title=%g')

    end subroutine

    subroutine adjoint(self,fld_a,fld_u, a_star_u)
    !adjoint_a_star_Du
        class(t_propagator) :: self
        type(t_propagator_field) :: fld_a,fld_u
        type(t_propagator_correlate) :: a_star_u
        
        real,parameter :: time_dir=-1. !time direction

        !reinitialize absorbing boundary for incident wavefield reconstruction
        call fld_u%init_temp_deri
        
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
                call fld_a%check_value(fld_a%vz)
                call fld_u%check_value(fld_u%vz)
            endif            

            !do backward time stepping to reconstruct the source (incident) wavefield
            !and adjoint time stepping to compute the receiver (adjoint) field
            !step# conforms with forward time stepping

            ! if(present(o_sf)) then

                !backward step 6: retrieve v^it+1 at boundary layers (BC)
                call cpu_time(tic)
                call fld_u%load_boundary(it)
                call cpu_time(toc)
                tt1=tt1+toc-tic
                
                !backward step 4: s^it+1.5 -> s^it+0.5 by FD of v^it+1
                call cpu_time(tic)
                call self%update_stresses(fld_u,time_dir,it)
                call cpu_time(toc)
                tt2=tt2+toc-tic

                !backward step 3: rm pressure from s^it+0.5
                call cpu_time(tic)
                call self%inject_stresses(fld_u,time_dir,it)
                call cpu_time(toc)
                tt3=tt3+toc-tic
            ! endif

            !--------------------------------------------------------!

            !adjoint step 5: inject to s^it+1.5 at receivers
            call cpu_time(tic)
            call self%inject_stresses(fld_a,time_dir,it)
            call cpu_time(toc)
            tt4=tt4+toc-tic

            !adjoint step 4: s^it+1.5 -> s^it+0.5 by FD^T of v^it+1
            call cpu_time(tic)
            call self%update_stresses(fld_a,time_dir,it)
            call cpu_time(toc)
            tt5=tt5+toc-tic

            !gkpa: rf%s^it+0.5 star D sf%s_dt^it+0.5
            !use sf%v^it+1 to compute sf%s_dt^it+0.5, as backward step

            if(mod(it,irdt)==0) then
                call cpu_time(tic)
                call cross_correlate_gikpa(fld_a,fld_u,a_star_u,it)
                call cross_correlate_ipp  (fld_a,fld_u,a_star_u,it)
                call cross_correlate_epp  (fld_a,fld_u,a_star_u,it)
                call cpu_time(toc)
                tt6=tt6+toc-tic
            endif
                            
            !========================================================!

            ! if(present(o_sf)) then
                !backward step 2: v^it+1 -> v^it by FD of s^it+0.5
                call cpu_time(tic)
                call self%update_velocities(fld_u,time_dir,it)
                call cpu_time(toc)
                tt7=tt7+toc-tic

                !backward step 1: rm forces from v^it
                call cpu_time(tic)
                call self%inject_velocities(fld_u,time_dir,it)
                call cpu_time(toc)
                tt8=tt8+toc-tic
            ! endif

            !--------------------------------------------------------!

            !adjoint step 3: inject to v^it+1 at receivers
            call cpu_time(tic)
            call self%inject_velocities(fld_a,time_dir,it)
            call cpu_time(toc)
            tt9=tt9+toc-tic

            !adjoint step 2: v^it+1 -> v^it by FD^T of s^it+0.5
            call cpu_time(tic)
            call self%update_velocities(fld_a,time_dir,it)
            call cpu_time(toc)
            tt10=tt10+toc-tic
            
            !adjoint step 1: sample v^it or s^it+0.5 at source position
            if(if_record_adjseismo) then
                call cpu_time(tic)
                call self%extract(fld_a,it)
                call cpu_time(toc)
                tt11=tt11+toc-tic
            endif
            
            !grho: sfield%v_dt^it \dot rfield%v^it
            !use sfield%s^it+0.5 to compute sfield%v_dt^it, as backward step 2
            if(mod(it,irdt)==0) then
                call cpu_time(tic)
                call cross_correlate_grho(fld_a,fld_u,a_star_u,it)
                call cpu_time(toc)
                tt6=tt6+toc-tic
            endif
            
            !snapshot
            call fld_a%write(fld_a%vz,'vz','_rev',it)
            call fld_a%write(fld_a%vx,'vx','_rev',it)
            call fld_a%write(fld_a%vy,'vy','_rev',it)
            call fld_a%write(fld_a%p ,'p' ,'_rev',it)
            
            call fld_u%write(fld_u%vz,'vz','_rev',it)
            call fld_u%write(fld_u%vx,'vx','_rev',it)
            call fld_u%write(fld_u%vy,'vy','_rev',it)
            call fld_u%write(fld_u%p ,'p' ,'_rev',it)

            call a_star_u%write(a_star_u%grho, 'grho', '_rev',it)
            call a_star_u%write(a_star_u%gikpa,'gikpa','_rev',it)
            call a_star_u%write(a_star_u%ipp,  'ipp',  '_rev',it)
            call a_star_u%write(a_star_u%epp,  'epp',  '_rev',it)

        enddo
        
        !postprocess
        call cross_correlate_postprocess(a_star_u)
        call a_star_u%scale(a_star_u%grho, m%cell_volume*rdt)
        call a_star_u%scale(a_star_u%gikpa,m%cell_volume*rdt)
        
        if(mpiworld%is_master) then
            write(*,*) 'Elapsed time to load boundary            ',tt1/mpiworld%max_threads
            write(*,*) 'Elapsed time to update stresses          ',tt2/mpiworld%max_threads
            write(*,*) 'Elapsed time to rm source stresses       ',tt3/mpiworld%max_threads
            write(*,*) 'Elapsed time to update velocities        ',tt7/mpiworld%max_threads
            write(*,*) 'Elapsed time to rm source velocities     ',tt8/mpiworld%max_threads
            write(*,*) 'Total elapsed time for forward (min)',(tt1+tt2+tt3+tt7+tt8)/60./mpiworld%max_threads
            write(*,*) ' ---------------------------- '
            write(*,*) 'Elapsed time to add adjsource stresses   ',tt4/mpiworld%max_threads
            write(*,*) 'Elapsed time to update adj stresses      ',tt5/mpiworld%max_threads
            write(*,*) 'Elapsed time to add adjsource velocities ',tt9/mpiworld%max_threads
            write(*,*) 'Elapsed time to update adj velocities    ',tt10/mpiworld%max_threads
            write(*,*) 'Elapsed time to extract&write fields     ',tt11/mpiworld%max_threads
            write(*,*) 'Elapsed time to correlate                ',tt6/mpiworld%max_threads
            write(*,*) 'Total elapsed time for adjoint&correlate (min)',(tt4+tt5+tt9+tt10+tt11+tt6)/60./mpiworld%max_threads
            write(*,*) 'Total elapsed time (min):',(tt1+tt2+tt3+tt7+tt8+tt4+tt5+tt9+tt10+tt11+tt6)/60./mpiworld%max_threads

        endif

        call hud('Viewing the snapshots (if written) with SU ximage/xmovie:')
        call hud('ximage < snap_rfield%*  n1='//num2str(cb%nz)//' perc=99')
        call hud('xmovie < snap_rfield%*  n1='//num2str(cb%nz)//' n2='//num2str(cb%nx)//' clip=?e-?? loop=2 title=%g')
        call hud('ximage < snap_*  n1='//num2str(cb%mz)//' perc=99')
        call hud('xmovie < snap_*  n1='//num2str(cb%mz)//' n2='//num2str(cb%mx)//' clip=?e-?? loop=2 title=%g')
        
    end subroutine


    !forward: add RHS to v^it
    !adjoint: add RHS to v^it+1
    subroutine inject_velocities(self,f,time_dir,it)
        class(t_propagator) :: self
        type(t_propagator_field) :: f
        
        if(.not. f%is_adjoint) then

            ifz=shot%src%ifz-cb%ioz+1; iz=shot%src%iz-cb%ioz+1; ilz=shot%src%ilz-cb%ioz+1
            ifx=shot%src%ifx-cb%iox+1; ix=shot%src%ix-cb%iox+1; ilx=shot%src%ilx-cb%iox+1
            ify=shot%src%ify-cb%ioy+1; iy=shot%src%iy-cb%ioy+1; ily=shot%src%ily-cb%ioy+1
            
            wl=time_dir*f%wavelet(1,it)*wavelet_scaler
            
            if(if_hicks) then
                select case (shot%src%comp)
                    case ('vz')
                    f%vz(ifz:ilz,ifx:ilx,ify:ily) = f%vz(ifz:ilz,ifx:ilx,ify:ily) + wl*self%buoz(ifz:ilz,ifx:ilx,ify:ily) *shot%src%interp_coef
                    
                    case ('vx')
                    if(m%is_freesurface.and.shot%src%iz==1) wl=2*wl !required to pass adjointtest. Why weaker when vx as src?
                    f%vx(ifz:ilz,ifx:ilx,ify:ily) = f%vx(ifz:ilz,ifx:ilx,ify:ily) + wl*self%buox(ifz:ilz,ifx:ilx,ify:ily) *shot%src%interp_coef
                    
                    case ('vy')
                    f%vy(ifz:ilz,ifx:ilx,ify:ily) = f%vy(ifz:ilz,ifx:ilx,ify:ily) + wl*self%buoy(ifz:ilz,ifx:ilx,ify:ily) *shot%src%interp_coef
                    
                end select
                
            else
                select case (shot%src%comp)
                    case ('vz') !vertical force     on vz[iz-0.5,ix,iy]
                    f%vz(iz,ix,iy) = f%vz(iz,ix,iy) + wl*self%buoz(iz,ix,iy)
                    
                    case ('vx') !horizontal x force on vx[iz,ix-0.5,iy]
                    if(m%is_freesurface.and.shot%src%iz==1) wl=2*wl !required to pass adjointtest. Why weaker when vx as src?
                    f%vx(iz,ix,iy) = f%vx(iz,ix,iy) + wl*self%buox(iz,ix,iy)
                    
                    case ('vy') !horizontal y force on vy[iz,ix,iy-0.5]
                    f%vy(iz,ix,iy) = f%vy(iz,ix,iy) + wl*self%buoy(iz,ix,iy)
                    
                end select
                
            endif

            return

        endif


            do i=1,shot%nrcv
                ifz=shot%rcv(i)%ifz-cb%ioz+1; iz=shot%rcv(i)%iz-cb%ioz+1; ilz=shot%rcv(i)%ilz-cb%ioz+1
                ifx=shot%rcv(i)%ifx-cb%iox+1; ix=shot%rcv(i)%ix-cb%iox+1; ilx=shot%rcv(i)%ilx-cb%iox+1
                ify=shot%rcv(i)%ify-cb%ioy+1; iy=shot%rcv(i)%iy-cb%ioy+1; ily=shot%rcv(i)%ily-cb%ioy+1
                
                wl=f%wavelet(i,it)*wavelet_scaler
                
                if(if_hicks) then
                    select case (shot%rcv(i)%comp)
                        case ('vz') !vertical z adjsource
                        f%vz(ifz:ilz,ifx:ilx,ify:ily) = f%vz(ifz:ilz,ifx:ilx,ify:ily) + wl*self%buoz(ifz:ilz,ifx:ilx,ify:ily)*shot%rcv(i)%interp_coef !no time_dir needed!

                        case ('vx') !horizontal x adjsource
                        if(m%is_freesurface.and.shot%rcv(i)%iz==1) wl=2*wl !required to pass adjointtest. Why weaker when vx as src?
                        f%vx(ifz:ilz,ifx:ilx,ify:ily) = f%vx(ifz:ilz,ifx:ilx,ify:ily) + wl*self%buox(ifz:ilz,ifx:ilx,ify:ily)*shot%rcv(i)%interp_coef !no time_dir needed!
                        
                        case ('vy') !horizontal y adjsource
                        f%vy(ifz:ilz,ifx:ilx,ify:ily) = f%vy(ifz:ilz,ifx:ilx,ify:ily) + wl*self%buoy(ifz:ilz,ifx:ilx,ify:ily)*shot%rcv(i)%interp_coef !no time_dir needed!
                        
                    end select
                    
                else
                    select case (shot%rcv(i)%comp)
                        case ('vz') !vertical z adjsource
                        !vz[ix,iy,iz-0.5]
                        f%vz(iz,ix,iy) = f%vz(iz,ix,iy) + wl*self%buoz(iz,ix,iy) !no time_dir needed!

                        case ('vx') !horizontal x adjsource
                        !vx[ix-0.5,iy,iz]
                        if(m%is_freesurface.and.shot%rcv(i)%iz==1) wl=2*wl !required to pass adjointtest. Why weaker when vx as src?
                        f%vx(iz,ix,iy) = f%vx(iz,ix,iy) + wl*self%buox(iz,ix,iy) !no time_dir needed!
                        
                        case ('vy') !horizontal y adjsource
                        !vy[ix,iy-0.5,iz]
                        f%vy(iz,ix,iy) = f%vy(iz,ix,iy) + wl*self%buoy(iz,ix,iy) !no time_dir needed!
                        
                    end select
                    
                endif
                
            enddo
        
    end subroutine
    
    !forward: v^it -> v^it+1 by FD  of s^it+0.5
    !adjoint: v^it+1 -> v^it by FDᵀ of s^it+0.5
    subroutine update_velocities(self,f,time_dir,it)
        class(t_propagator) :: self
        type(t_propagator_field) :: f

        if(time_dir<0.and.mod(it,irdt)==0.and.not.f%is_adjoint) then
            f%dvz = f%vz
            f%dvx = f%vx
            f%dvy = f%vy
        endif

        if(m%is_cubic) then
            call FDTD_field_forward(f%vz,f%vx,f%vy,f%p,             &
                                    f%dp_dz,f%dp_dx,f%dp_dy,        &
                                    self%buoz,self%buox,self%buoy,  &
                                    f%bloom(1:6,it),time_dir*self%dt)

        else
            call FDTD_field_forward(f%vz,f%vx,f%p,                  &
                                    f%dp_dz,f%dp_dx,                &
                                    self%buoz,self%buox,            &
                                    f%bloom(1:4,it),time_dir*self%dt)

        endif

        !apply free surface boundary condition if needed
        if(m%is_freesurface) call freesurface_velocity(f%vz,f%vx,f%vy)

        if(time_dir<0.and.mod(it,irdt)==0.and.not.f%is_adjoint) then
            f%dvz = (f%dvz-f%vz)/self%dt
            f%dvx = (f%dvx-f%vx)/self%dt
            f%dvy = (f%dvy-f%vy)/self%dt
        endif

    end subroutine

    !forward: add RHS to s^it+0.5
    !adjoint: add RHS to s^it+1.5
    subroutine inject_stresses(self,f,time_dir,it)
        class(t_propagator) :: self
        type(t_propagator_field) :: f

        if(.not. f%is_adjoint) then

            ifz=shot%src%ifz-cb%ioz+1; iz=shot%src%iz-cb%ioz+1; ilz=shot%src%ilz-cb%ioz+1
            ifx=shot%src%ifx-cb%iox+1; ix=shot%src%ix-cb%iox+1; ilx=shot%src%ilx-cb%iox+1
            ify=shot%src%ify-cb%ioy+1; iy=shot%src%iy-cb%ioy+1; ily=shot%src%ily-cb%ioy+1
            
            wl=time_dir*f%wavelet(1,it)*wavelet_scaler
            
            if(if_hicks) then
                if(shot%src%comp=='p') then
                    f%p(ifz:ilz,ifx:ilx,ify:ily) = f%p(ifz:ilz,ifx:ilx,ify:ily) + wl*self%kpa(ifz:ilz,ifx:ilx,ify:ily)*shot%src%interp_coef
                endif
                
            else
                if(shot%src%comp=='p') then
                    !explosion on s[iz,ix,iy]
                    f%p(iz,ix,iy) = f%p(iz,ix,iy) + wl*self%kpa(iz,ix,iy)
                endif
                
            endif

            return

        endif

            do i=1,shot%nrcv

                if(shot%rcv(i)%comp=='p') then

                    ifz=shot%rcv(i)%ifz-cb%ioz+1; iz=shot%rcv(i)%iz-cb%ioz+1; ilz=shot%rcv(i)%ilz-cb%ioz+1
                    ifx=shot%rcv(i)%ifx-cb%iox+1; ix=shot%rcv(i)%ix-cb%iox+1; ilx=shot%rcv(i)%ilx-cb%iox+1
                    ify=shot%rcv(i)%ify-cb%ioy+1; iy=shot%rcv(i)%iy-cb%ioy+1; ily=shot%rcv(i)%ily-cb%ioy+1
                    
                    !adjsource for pressure
                    wl=f%wavelet(i,it)*wavelet_scaler
                    
                    if(if_hicks) then 

                        f%p(ifz:ilz,ifx:ilx,ify:ily) = f%p(ifz:ilz,ifx:ilx,ify:ily) +wl*self%kpa(ifz:ilz,ifx:ilx,ify:ily)*shot%rcv(i)%interp_coef !no time_dir needed!

                    else           
                        !p[iz,ix,iy]
                        f%p(iz,ix,iy) = f%p(iz,ix,iy) +wl*self%kpa(iz,ix,iy) !no time_dir needed!

                    endif

                endif

            enddo
        
    end subroutine

    !forward: s^it+0.5 -> s^it+1.5 by FD of v^it+1
    !adjoint: s^it+1.5 -> s^it+0.5 by FD^T of v^it+1
    subroutine update_stresses(self,f,time_dir,it)
        class(t_propagator) :: self
        type(t_propagator_field) :: f

        if(time_dir<0.and.mod(it,irdt)==0.and.not.f%is_adjoint) then
            f%dp = f%p
        endif

        if(m%is_cubic) then
            call FDTD_field_backward(f%vz,f%vx,f%vy,f%p,             &
                                     f%dvz_dz,f%dvx_dx,f%dvy_dy,     &
                                     self%kpa,                       &
                                     f%bloom(1:6,it),time_dir*self%dt)
        else
            call FDTD_field_backward(f%vz,f%vx,f%p,                  &
                                     f%dvz_dz,f%dvx_dx,              &
                                     self%kpa,                       &
                                     f%bloom(1:4,it),time_dir*self%dt)
        endif

        !apply free surface boundary condition if needed
        if(m%is_freesurface) call fd_freesurface_stress(f%p)

        if(time_dir<0.and.mod(it,irdt)==0.and.not.f%is_adjoint) then
            f%dp = (f%dp-f%p)/self%dt
        endif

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
                        
                        case ('p')
                        f%seismo(i,it)=sum(f%p(ifz:ilz,ifx:ilx,ify:ily) *shot%rcv(i)%interp_coef)
                        case ('vz')
                        f%seismo(i,it)=sum(f%vz(ifz:ilz,ifx:ilx,ify:ily)*shot%rcv(i)%interp_coef)
                        case ('vx')
                        f%seismo(i,it)=sum(f%vx(ifz:ilz,ifx:ilx,ify:ily)*shot%rcv(i)%interp_coef)
                        case ('vy')
                        f%seismo(i,it)=sum(f%vy(ifz:ilz,ifx:ilx,ify:ily)*shot%rcv(i)%interp_coef)
                    end select
                    
                else
                    select case (shot%rcv(i)%comp)
                        case ('p') !p[iz,ix,iy]
                        f%seismo(i,it)=f%p(iz,ix,iy)
                        case ('vz') !vz[iz-0.5,ix,iy]
                        f%seismo(i,it)=f%vz(iz,ix,iy)
                        case ('vx') !vx[iz,ix-0.5,iy]
                        f%seismo(i,it)=f%vx(iz,ix,iy)
                        case ('vy') !vy[iz,ix,iy-0.5]
                        f%seismo(i,it)=f%vy(iz,ix,iy)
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
                    case ('p')
                    f%seismo(1,it)=sum(f%p(ifz:ilz,ifx:ilx,ify:ily) *shot%src%interp_coef)
                    
                    case ('vz')
                    f%seismo(1,it)=sum(f%vz(ifz:ilz,ifx:ilx,ify:ily)*shot%src%interp_coef)
                    
                    case ('vx')
                    f%seismo(1,it)=sum(f%vx(ifz:ilz,ifx:ilx,ify:ily)*shot%src%interp_coef)
                    
                    case ('vy')
                    f%seismo(1,it)=sum(f%vy(ifz:ilz,ifx:ilx,ify:ily)*shot%src%interp_coef)
                    
                end select
                
            else
                select case (shot%src%comp)
                    case ('p') !p[iz,ix,iy]
                    f%seismo(1,it)=f%p(iz,ix,iy)
                    
                    case ('vz') !vz[iz-0.5,ix,iy]
                    f%seismo(1,it)=f%vz(iz,ix,iy)
                    
                    case ('vx') !vx[iz,ix-0.5,iy]
                    f%seismo(1,it)=f%vx(iz,ix,iy)
                    
                    case ('vy') !vy[iz,ix,iy-0.5]
                    f%seismo(1,it)=f%vy(iz,ix,iy)
                    
                end select
                
            endif
        
    end subroutine
    
    !========= gradient, imaging or other correlations ===================
    !For gradient:
    !Kₘ<a|Au> = Kₘ<a|M∂ₜu-Du> = ∫ aᵀ KₘM ∂ₜu dt =: a★u
    !In particular, we compute
    !  grho  = vᵃ·∂ₜv
    !  gikpa = pᵃ ∂ₜp
    !
    !For imaging:
    !I = ∫ a u dt =: a★u

    subroutine cross_correlate_grho(rf,sf,corr,it)
        type(t_propagator_field), intent(in) :: rf, sf
        type(t_propagator_correlate) :: corr

        if(allocated(cross_gradient))then
        if(m%is_cubic) then
            call FDTD_correlate_a_dot_u(rf%vz,rf%vx,rf%vy,sf%dvz,sf%dvx,sf%dvy,&
                                        corr%grho,                             &
                                        rf%bloom(1:6,it),sf%bloom(1:6,it))
        else
            call FDTD_correlate_a_dot_u(rf%vz,rf%vx,sf%dvz,sf%dvx,&
                                        corr%grho,                &
                                        rf%bloom(1:4,it),sf%bloom(1:4,it))
        endif
        endif

    end subroutine

    subroutine cross_correlate_gikpa(rf,sf,corr,it)
        type(t_propagator_field), intent(in) :: rf, sf
        type(t_propagator_correlate) :: corr

        if(allocated(cross_gradient))then
        if(m%is_cubic) then
            call FDTD_correlate_a_times_u(rf%p,sf%dp, &
                                          corr%gkpa,  &
                                          rf%bloom(1:6,it),sf%bloom(1:6,it))
        else
            call FDTD_correlate_a_times_u(rf%p,sf%dp, &
                                          corr%gkpa,  &
                                          rf%bloom(1:4,it),sf%bloom(1:4,it))
        endif
        endif

    end subroutine

    subroutine cross_correlate_ipp(rf,sf,corr,it)
        type(t_propagator_field), intent(in) :: rf, sf
        type(t_propagator_correlate) :: corr
        
        if(allocated(cross_image))then
        if(m%is_cubic) then
            call FDTD_correlate_a_times_u(rf%p,sf%p, &
                                          corr%ipp,  &
                                          rf%bloom(1:6,it),sf%bloom(1:6,it))
        else
            call FDTD_correlate_a_times_u(rf%p,sf%p, &
                                          corr%ipp,  &
                                          rf%bloom(1:4,it),sf%bloom(1:4,it))
        endif
        endif

    end subroutine

    subroutine cross_correlate_epp(rf,sf,corr,it)
        type(t_propagator_field), intent(in) :: rf, sf
        type(t_propagator_correlate) :: corr
        
        if(allocated(cross_energy))then
        if(m%is_cubic) then
            call FDTD_correlate_a_times_u(sf%p,sf%p, &
                                          corr%ipp,  &
                                          sf%bloom(1:6,it),sf%bloom(1:6,it))
        else
            call FDTD_correlate_a_times_u(sf%p,sf%p, &
                                          corr%ipp,  &
                                          sf%bloom(1:4,it),sf%bloom(1:4,it))
        endif
        endif

    end subroutine

    subroutine cross_correlate_postprocess(corr)
        type(t_propagator_correlate) :: corr
        
        if(allocated(correlate_gradient)) then

            !remove singular point at the src position,
            !because we didn't consider src when deriving the gradient formula    
            iz=shot%src%iz-cb%ioz+1
            ix=shot%src%ix-cb%iox+1
            !for point source
            !safeguards
            ifz=either(iz-2,iz,iz>=3); ilz=either(iz+2,iz,iz<=m%nz-2)
            ifx=either(ix-2,ix,ix>=3); ilx=either(ix+2,ix,ix<=m%nx-2)
            
            corr%grho (iz,ix,1)=0.
            corr%gikpa(iz,ix,1)=0 !first remove otherwise will appear in the sum below
            ncells=size(corr%grho(ifz:ilz,ifx:ilx,1))-1
            corr%grho (iz,ix,1) = sum(corr%grho (ifz:ilz,ifx:ilx,1))/ncells
            corr%gikpa(iz,ix,1) = sum(corr%gikpa(ifz:ilz,ifx:ilx,1))/ncells
                                
            !remove singular top boundary
            corr%grho (1,:,:) = corr%grho (2,:,:)
            corr%gikpa(1,:,:) = corr%gikpa(2,:,:)
            
        endif

        if(allocated(correlate_image)) then
            corr%ipp (1,:,:) = corr%ipp (2,:,:)
        endif

    end subroutine

    subroutine fd_freesurface_velocities(vz)
        real,dimension(cb%ifz:cb%ilz,cb%ifx:cb%ilx,cb%ify:cb%ily) :: vz

        !free surface is located at [1,ix,iy] level
        !so symmetric mirroring: vz[0.5]=vz[1.5], ie. vz(1,ix,iy)=vz(2,ix,iy) -> dp(1,ix,iy)=0.
            vz(1,:,:)=vz(2,:,:)
            ! !$omp parallel default (shared)&
            ! !$omp private(ix,iy,i)
            ! !$omp do schedule(dynamic)
            ! do iy=ify,ily
            ! do ix=ifx,ilx
            !     i=(1-cb%ifz) + (ix-cb%ifx)*nz + (iy-cb%ify)*nz*nx +1 !iz=1,ix,iy
                
            !     f%vz(i)=f%vz(i+1)
            ! enddo
            ! enddo
            ! !$omp enddo
            ! !$omp end parallel

    end subroutine

    subroutine fd_freesurface_stresses(p)
        real,dimension(cb%ifz:cb%ilz,cb%ifx:cb%ilx,cb%ify:cb%ily) :: p

        !free surface is located at [1,ix,iy] level
        !so explicit boundary condition: p(1,ix,iy)=0
        !and antisymmetric mirroring: p(0,ix,iy)=-p(2,ix,iy) -> vz(2,ix,iy)=vz(1,ix,iy)
            p(1,:,:)=0.
            p(0,:,:)=-p(2,:,:)
            ! !$omp parallel default (shared)&
            ! !$omp private(ix,iy,i)
            ! !$omp do schedule(dynamic)
            ! do iy=ify,ily
            ! do ix=ifx,ilx
            !     i=(1-cb%ifz) + (ix-cb%ifx)*nz + (iy-cb%ify)*nz*nx +1 !iz=1,ix,iy 
                
            !     f%p(i)=0.
                
            !     f%p(i-1)=-f%p(i+1)
            ! enddo
            ! enddo
            ! !$omp enddo
            ! !$omp end parallel

    end subroutine

end
