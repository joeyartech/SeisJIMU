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

use, intrinsic :: ieee_arithmetic

    private

    !scaling source wavelet
    real :: wavelet_scaler

    character(:),allocatable :: FS_method

    type,public :: t_propagator
        !info
        character(i_str_xxlen) :: info = &
            'Time-domain ISOtropic 2D P-SV (ELastic) propagation'//s_NL//
            '1st-order Momemtum-Strain formulation'//s_NL// &
            'Required model attributes: vp, vs, rho'//s_NL// &
            'Extended field components: pz, px, ez, ex, es'//s_NL// &
            'Required boundary layer thickness: 2'//s_NL// &
            'Basic gradients: gbuo glda gmu'

        integer :: nbndlayer=max(2,hicks_r) !minimum absorbing layer thickness
        integer :: ngrad=3 !number of basic gradients
        !integer :: nimag=1 !number of basic images
        !integer :: nengy=1 !number of energy terms

        !local models shared between fields
        real,dimension(:,:),allocatable :: buoz, buox, kpa, lda, mu
        real,dimension(:,:),allocatable :: inv_kop_4mu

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
        
        procedure :: inject_momenta
        procedure :: inject_strains
        procedure :: update_momenta
        procedure :: update_strains
        procedure :: extract


        final :: final

    end type

    type(t_propagator),public :: ppg
    
    type, extends(t_field) :: t_propagator_field
        !wavefield components in computation domain
        real,dimension(:,:,:),allocatable :: pz,px !momenta
        real,dimension(:,:,:),allocatable :: ez,ex,es !strains

        !temporal derivative of wavefield (for gradient computation)
        real,dimension(:,:,:),allocatable :: dpz,dpx
        real,dimension(:,:,:),allocatable :: dez,dex,des

        !cpml components for absorbing boundary wavefield
        real,dimension(:,:,:),allocatable :: dpz_dz,dpz_dx,dpx_dx,dpx_dz
        real,dimension(:,:,:),allocatable :: dez_dz,dez_dx,dex_dz,dex_dx,des_dz,des_dx

        !boundary components for wavefield recontruction
        real,dimension(:,:),allocatable :: pz_top,  pz_bot
        real,dimension(:,:),allocatable :: px_left, px_rite
        real,dimension(:,:),allocatable :: px_top,px_bot,pz_left,pz_rite

        contains
        procedure :: init => init_field
        procedure :: init_temp_deri => init_temp_deri_field
        procedure :: save_boundary
        procedure :: load_boundary
        final :: final_field

    end type

    type, extends(t_correlate) :: t_propagator_correlate

        !gradient components
        real,dimension(:,:,:),allocatable :: gbuo, glda, gmu

        ! !image components
        ! real,dimension(:,:,:),allocatable :: ipp
        ! real,dimension(:,:,:),allocatable :: ibksc, ifwsc !backward & forward scatters

        ! !energy components
        ! real,dimension(:,:,:),allocatable :: epp

        contains
        procedure :: init => init_correlate
        final :: final_correlate

    end type

    !conversion from shear strain to es
    !real,parameter :: ezx_es=2

    logical :: if_hicks
    integer :: irdt
    real :: rdt

    logical,public :: propagator_if_record_adjseismo=.false.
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
            call alloc(m%vp,m%nz,m%nx,1,o_init=1500.)
            call warn('Constant vp model (1500 m/s) is allocated by propagator.')
        endif

        if(index(self%info,'vs')>0  .and. .not. allocated(m%vs)) then
            call alloc(m%vs,m%nz,m%nx,1)
            m%vs=m%vp/sqrt(3.)
            call warn('Poisson solid (vs=vp/√3) is assumed by propagator.')
        endif

        if(index(self%info,'rho')>0 .and. .not. allocated(m%rho)) then
            call alloc(m%rho,m%nz,m%nx,1,o_init=1000.)
            call warn('Constant rho model (1000 kg/m³) is allocated by propagator.')
        endif
                
    end subroutine
    
    subroutine check_discretization(self)
        class(t_propagator) :: self

        call FDTD_check_discretization(self%nt,self%dt)

    end subroutine

    subroutine init_propagator(self)
        class(t_propagator) :: self

        real,dimension(:,:),allocatable :: temp_mu

        wavelet_scaler=self%dt/m%cell_volume

        if_hicks=shot%if_hicks

        if(if_hicks.and.m%is_freesurface) then
            if(shot%src%comp=='ez') then
            if(shot%src%iz>1.and.shot%src%ifz<1) then 
                write(*,*) shot%sindex//"'s iz, ifz = "//num2str(shot%src%iz)//', '//num2str(shot%src%ifz)
                call error("ez src below FS but some Hick interp coef are above FS. Code stop as I don't know how to do Hicks interpolation.")
            endif
            endif

            do i=1,shot%nrcv
                if(shot%rcv(i)%comp=='ez') then
                if(shot%rcv(i)%iz>1.and.shot%rcv(i)%ifz<1) then 
                    write(*,*) shot%sindex//"has receiver iz, ifz = "//num2str(shot%src%iz)//', '//num2str(shot%src%ifz)
                    call error("ez rcv below FS but some Hick interp coef are above FS. Code stop as I don't know how to do Hicks interpolation.")
                endif
                endif

            enddo

        endif

        FS_method=setup%get_str('FS_METHOD',o_default='stress_image')

        call alloc(self%buoz,        [cb%ifz,cb%ilz],[cb%ifx,cb%ilx])
        call alloc(self%buox,        [cb%ifz,cb%ilz],[cb%ifx,cb%ilx])
        call alloc(self%kpa,         [cb%ifz,cb%ilz],[cb%ifx,cb%ilx])
        call alloc(self%lda,         [cb%ifz,cb%ilz],[cb%ifx,cb%ilx])
        call alloc(self%mu,          [cb%ifz,cb%ilz],[cb%ifx,cb%ilx])
        call alloc(self%inv_kop_4mu, [cb%ifz,cb%ilz],[cb%ifx,cb%ilx])


        call alloc(temp_mu,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx])

        self%kpa(:,:)=cb%rho(:,:,1)*cb%vp(:,:,1)**2
         temp_mu(:,:)=cb%rho(:,:,1)*cb%vs(:,:,1)**2

        self%lda=self%kpa-2.*temp_mu
        ! if(mpiworld%is_master) then
        ! write(*,*) 'self%kpa sanity:', minval(self%kpa),maxval(self%kpa)
        ! write(*,*) 'self%lda sanity:', minval(self%lda),maxval(self%lda)
        ! endif

        self%inv_kop_4mu=0.25/(self%lda+temp_mu)/temp_mu

        !interpolat mu by harmonic average
        temp_mu=1./temp_mu

        do ix=cb%ifx+1,cb%ilx
        do iz=cb%ifz+1,cb%ilz
            self%mu(iz,ix)=4./(temp_mu(iz-1,ix-1) &
                              +temp_mu(iz-1,ix  ) &
                              +temp_mu(iz  ,ix-1) &
                              +temp_mu(iz  ,ix  ))
        end do
        end do

        where( ieee_is_nan(self%mu) .or. .not.ieee_is_finite(self%mu) )
            self%mu=0.
        endwhere

        ! open(8,file='self%mu',access='stream')
        ! write(8) self%mu
        ! close(8)

        ! !interpolat mu by arithmic average
        ! do ix=cb%ifx+1,cb%ilx
        ! do iz=cb%ifz+1,cb%ilz
        !         self%mu(iz,ix)=( temp_mu(iz-1,ix-1) &
        !                       +temp_mu(iz-1,ix  ) &
        !                       +temp_mu(iz  ,ix-1) &
        !                       +temp_mu(iz  ,ix  ))
        ! end do
        ! end do
        ! self%mu=self%mu*0.25

        deallocate(temp_mu)


        self%mu(cb%ifz,:)=self%mu(cb%ifz+1,:)
        self%mu(:,cb%ifx)=self%mu(:,cb%ifx+1)

        !check mu values
        if(mpiworld%is_master) then
            write(*,*) 'ppg%mu sanity:', minval(self%mu),maxval(self%mu), any(ieee_is_nan(self%mu)), any(.not. ieee_is_finite(self%mu))
        endif

        self%buoz(cb%ifz,:)=1./cb%rho(cb%ifz,:,1)
        self%buox(:,cb%ifx)=1./cb%rho(:,cb%ifx,1)

        do iz=cb%ifz+1,cb%ilz
            self%buoz(iz,:)=0.5/cb%rho(iz,:,1)+0.5/cb%rho(iz-1,:,1)
        enddo
        
        do ix=cb%ifx+1,cb%ilx
            self%buox(:,ix)=0.5/cb%rho(:,ix,1)+0.5/cb%rho(:,ix-1,1)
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
        call dealloc(self%buoz, self%buox)
        call dealloc(self%kpa, self%lda, self%mu)
        call dealloc(self%inv_kop_4mu)
    end subroutine

    subroutine init_field(self,name,ois_adjoint,oif_will_reconstruct)
        class(t_propagator_field) :: self
        character(*) :: name
        logical,optional :: oif_will_reconstruct
        logical,optional :: ois_adjoint

        self%name=name

        call self%init_bloom
        
        self%is_adjoint=either(ois_adjoint,.false.,present(ois_adjoint))

        call alloc(self%pz,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])
        call alloc(self%px,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])
        call alloc(self%ez,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])
        call alloc(self%ex,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])
        call alloc(self%es,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])

        call alloc(self%dpz_dz,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])
        call alloc(self%dpz_dx,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])
        call alloc(self%dpx_dx,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])
        call alloc(self%dpx_dz,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])
        call alloc(self%dez_dz,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])
        call alloc(self%dez_dx,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])
        call alloc(self%dex_dz,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])
        call alloc(self%dex_dx,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])
        call alloc(self%des_dz,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])
        call alloc(self%des_dx,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])
        
        !shear components
        self%if_shear=.true.

        !saving boundary
        self%if_will_reconstruct=either(oif_will_reconstruct,.not.self%is_adjoint,present(oif_will_reconstruct))
        
        if(self%if_will_reconstruct) then
            !save 3 grid points, for 4th order FD only
            !different indexing
            n=3*cb%mx
            call alloc(self%pz_top,n,ppg%nt)
            call alloc(self%pz_bot,n,ppg%nt)
            call alloc(self%px_top,n,ppg%nt)
            call alloc(self%px_bot,n,ppg%nt)

            n=cb%mz*3
            call alloc(self%px_left,n,ppg%nt)
            call alloc(self%px_rite,n,ppg%nt)
            call alloc(self%pz_left,n,ppg%nt)
            call alloc(self%pz_rite,n,ppg%nt)
        endif

    end subroutine

    subroutine init_temp_deri_field(self)
        type(t_propagator_field) :: self
        
        call alloc(self%dpz,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])
        call alloc(self%dpx,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])
        call alloc(self%dez,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])
        call alloc(self%dex,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])
        call alloc(self%des,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[1,1])

    end subroutine

    subroutine save_boundary(self,it)
        class(t_propagator_field) :: self

        call field_boundary_transport('save',&
            self%pz,self%px,&
            self%pz_top, self%pz_bot, &
            self%px_left,self%px_rite,&
            it)

        call field_boundary_transport('save',&
            self%ex,self%ez,          &
            self%ex_top, self%ex_bot, &
            self%ez_left,self%ez_rite,&
            it)

    end subroutine

    subroutine load_boundary(self,it)
        class(t_propagator_field) :: self

        call field_boundary_transport('load',&
            self%pz,self%px,&
            self%pz_top, self%pz_bot, &
            self%px_left,self%px_rite,&
            it)

        call field_boundary_transport('load',&
            self%px,self%pz,          &
            self%px_top, self%px_bot, &
            self%pz_left,self%pz_rite,&
            it)

    end subroutine

    subroutine final_field(self)
        type(t_propagator_field) :: self

        call dealloc(self%pz, self%px, self%ez, self%ex, self%es)
        call dealloc(self%dpz,self%dpx,self%dez,self%dex,self%des)

        call dealloc(self%dpz_dz,self%dpz_dx,self%dpx_dx,self%dpx_dz)
        call dealloc(self%dez_dz,self%dez_dx,self%dex_dz,self%dex_dx,self%des_dz,self%des_dx)

        call dealloc(self%pz_top,self%pz_bot,self%px_left,self%px_rite)
        call dealloc(self%px_top,self%px_bot,self%pz_left,self%pz_rite)

        call dealloc(self%bloom)
        call dealloc(self%wavelet,self%seismo)

    end subroutine

    subroutine init_correlate(self,name)
        class(t_propagator_correlate) :: self
        character(*) :: name

        self%name=name

        call alloc(self%gbuo,m%nz,m%nx,m%ny)
        call alloc(self%glda,m%nz,m%nx,m%ny)
        call alloc(self%gmu, m%nz,m%nx,m%ny)

    end subroutine

    subroutine final_correlate(self)
        type(t_propagator_correlate) :: self

        call dealloc(self%gbuo,self%glda,self%gmu)

    end subroutine

    subroutine assemble(self,corr)
        class(t_propagator) :: self
        type(t_propagator_correlate) :: corr

        if(allocated(correlate_gradient)) then
            call correlate_assemble(corr%gbuo,correlate_gradient(:,:,:,1))
            call correlate_assemble(corr%glda,correlate_gradient(:,:,:,2))
            call correlate_assemble(corr%gmu, correlate_gradient(:,:,:,3))
        endif        
        
    end subroutine
    
    !========= Derivations =================
    !PDE:      A u = M ∂ₜ u - MD Mu = f
    !Adjoint:  Aᵀa = M ∂ₜᵀa - MDᵀMa = d
    !where
    !u=[pz px ez ex es]ᵀ, [pz px] are momenta, [ez ex] are normal strains, es is shear strain
    !f=[fz fx sz sx ss]ᵀδ(x-xs) with xs source position, d is recorded data
    !  [b              ]    [0  0  ∂z 0  ∂ₓ]
    !  |  b            |    |0  0  0  ∂ₓ ∂z|
    !M=|    λ+2μ  λ    |, D=|∂z 0  0  0  0 |
    !  |     λ   λ+2μ  |    |0  ∂ₓ 0  0  0 |
    !  [              μ]    [∂ₓ ∂z 0  0  0 ]
    !a=[pzᵃ pxᵃ ezᵃ, exᵃ, esᵃ]ᵀ is the adjoint field
    !
    !Continuous case:
    !<a|Au> = ∫ a(x,t) (M∂ₜ-MD)u(x,t) dx³dt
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
    !                         |    es    |   es -½ pz  es    |   es    |
    !                         |    μ     |   μ     bz  μ     |   μ     |
    !                         |          |         |         |         |
    !                        λ,μ   bx   λ,μ  bx   λ,μ  bx   λ,μ  bx   λ,μ
    !  -pz--e-pz-e-pz-→ t    -sn---px---sn---px---en---px---en---px---sn-→ x
    !   -1 -½  0 ½ 1          -2  -1½   -1   -½    0    ½    1   1½    2    
    !                         |          |         |         |         | 
    !                         |    es    |   es  ½ pz  es    pz  es    | 
    !                         |    μ     |   μ     bz  μ     bz  μ     | 
    !                         |          |         |         |         | 
    !                        -|----------|-------1-en--------en--------|-
    !                         |          |        λ,μ       λ,μ        | 
    !                         |          |         |         |         | 
    !                         |          |      1½ pz        |         | 
    !                         |          |         bz        |         | 
    !                         |          |         |         |         | 
    !                                            z ↓
    !
    ! en: ez or ex (normal strains)
    ! es: shear strains
    ! λ,μ: λ and λ+2μ
    !
    !Convention for half-integer index:
    !(array index)  =>     (real index)     
    !  pz(iz,ix)    =>   pz[iz-½,ix  ]^n   :=pz((iz-½)*dz,ix*dx,n*dt)
    !  px(iz,ix)    =>   px[iz,  ix-½]^n  
    !  en(iz,ix)    =>   en[iz,  ix  ]^n+½ :=en(iz*dz,    ix*dx,(n+½)*dt)
    !  es(iz,ix)    =>   es[iz-½,ix-½]^n  
    !
    !Forward:
    !FD eqn:
    !    [pz^n  ]   [ 0     0    ∂zᵇ  0  ∂ₓᶠ] [pz^n+1]         [∂zᵇ(λ+2μ)ez^n+½ + ∂zᵇ λez^n+½ + ∂ₓᶠ μes^n+½]  [                     ρfz ]
    !    |px^n  |   | 0     0     0  ∂ₓᵇ ∂zᶠ| |px^n+1|         |∂ₓᵇ(λ+2μ)ex^n+½ + ∂ₓᵇ λex^n+½ + ∂zᶠ μes^n+½|  |                     ρfx |
    !∂ₜᶠ |ez^n+1| = |∂zᶠ    0     0   0   0 |M|ez^n+½| +M⁻¹f = |∂zᶠ bpz^n+1                                | +|det⁻¹((λ+2μ)sz -     λsx)|
    !    |ex^n+1|   | 0    ∂ₓᶠ    0   0   0 | |ex^n+½|         |∂ₓᶠ bpx^n+1                                |  |det⁻¹(    -λsz +(λ+2μ)sx)|
    !    [es^n+1]   [∂ₓᵇ   ∂zᵇ    0   0   0 ] [es^n+½]         [∂ₓᵇ bpz^n+1 + ∂zᵇ bpx^n+1                  ]  [                   μ⁻¹ss ]
    !where det=(λ+2μ)²-λ²=4(λ+μ)μ
    !∂ₜᶠ*dt := pz^n+1 - pz^n                             ~O(t²)
    !∂zᵇ*dz := c₁(ez(iz  )-ez(iz-1) +c₂(ez(iz+1)-ez(iz-2)  ~O(x⁴)
    !∂zᶠ*dz := c₁(pz(iz+1)-pz(iz  ) +c₂(pz(iz+2)-pz(iz-1)  ~O(x⁴)
    !
    !Time marching:
    ![pz^n+1 ]   [pz^n  ]   [∂zᵇ(λ+2μ)ez^n+½ + ∂zᵇ λez^n+½ + ∂ₓᶠ μes^n+½]
    !|px^n+1 |   |px^n  |   |∂ₓᵇ(λ+2μ)ex^n+½ + ∂ₓᵇ λex^n+½ + ∂zᶠ μes^n+½|
    !|ez^n+1½| = |ez^n+½| + |∂zᶠ bpz^n+1                                |dt +M⁻¹f*dt
    !|ex^n+1½|   |ex^n+½|   |∂ₓᶠ bpx^n+1                                |
    ![es^n+1½]   [es^n+½]   [∂ₓᵇ bpz^n+1 + ∂zᵇ bpx^n+1                  ]
    !Step #1: pz^n += src
    !Step #2: pz^n+1 = pz^n + spatial FD(e^n+½)
    !Step #3: e^n+½ += src
    !Step #4: e^n+1½ = e^n+½ + spatial FD(pz,px^n+1)
    !Step #5: sample pz,px^n & e^n+1½ at receivers
    !Step #6: save pz,px^n+1 to boundary values
    !
    !Reverse time marching (for wavefield reconstruction)
    ![es^n+½]   [es^n+1½]   [∂zᵇ(λ+2μ)ez^n+½ + ∂zᵇ λez^n+½ + ∂ₓᶠ μes^n+½]
    !|ex^n+½|   |ex^n+1½|   |∂ₓᵇ(λ+2μ)ex^n+½ + ∂ₓᵇ λex^n+½ + ∂zᶠ μes^n+½|
    !|ez^n+½| = |ez^n+1½| - |∂zᶠ bpz^n+1                                |dt -M⁻¹f*dt
    !|px^n  |   |px^n+1 |   |∂ₓᶠ bpx^n+1                                |
    ![pz^n  ]   [pz^n+1 ]   [∂ₓᵇ bpz^n+1 + ∂zᵇ bpx^n+1                  ]
    !Step #6: load boundary values for pz,px^n+1
    !Step #4: e^n+½ = e^n+1½ - spatial FD(pz,px^n+1)
    !Step #3: e^n+½ -= src
    !Step #2: pz^n+1 = pz^n - spatial FD(e^n+½)
    !Step #1: pz^n -= src
    !N.B. Same codes for spatial FDs as in forward time marching, with a negated dt.
    !
    !Adjoint:
    !FD eqn:
    !    [pzᵃ^n  ]   [ 0     0    ∂zᶠᵀ  0   ∂ₓᵇᵀ] [pz^n+1]
    !    |pxᵃ^n  |   | 0     0     0   ∂ₓᶠᵀ ∂zᵇᵀ| |px^n+1|
    !∂ₜᶠᵀ|ezᵃ^n+1| = |∂zᵇᵀ   0     0    0    0  |M|ez^n+½| +M⁻¹d
    !    |exᵃ^n+1|   | 0    ∂ₓᵇᵀ   0    0    0  | |ex^n+½|
    !    [esᵃ^n+1]   [∂ₓᶠᵀ  ∂zᶠᵀ   0    0    0  ] [es^n+½]
    !where
    !∂ₜᶠᵀ = pz^n-1 -pz^n   = -∂ₜᵇ
    !∂zᵇᵀ = c₁(ez[i  ]-ez[i+½]) +c₂(ez[i- ½]-ez[i+1½]) = -∂zᶠ
    !∂zᶠᵀ = c₁(pz[i-½]-pz[i  ]) +c₂(pz[i-1½]-pz[i+ ½]) = -∂zᵇ
    !    [pzᵃ^n  ]   [ 0    0   ∂zᵇ  0  ∂ₓᶠ] [pzᵃ^n+1]         [∂zᵇ(λ+2μ)ez^n+½ + ∂zᵇ λez^n+½ + ∂ₓᶠ μes^n+½]   
    !    |pxᵃ^n  |   | 0    0    0  ∂ₓᵇ ∂zᶠ| |pxᵃ^n+1|         |∂ₓᵇ(λ+2μ)ex^n+½ + ∂ₓᵇ λex^n+½ + ∂zᶠ μes^n+½|   
    !∂ₜᵇ |ezᵃ^n+1| = |∂zᶠ   0    0   0   0 |M|ezᵃ^n+½| -M⁻¹d = |∂zᶠ bpz^n+1                                | -M⁻¹d
    !    |exᵃ^n+1|   | 0   ∂ₓᶠ   0   0   0 | |exᵃ^n+½|         |∂ₓᶠ bpx^n+1                                |   
    !    [esᵃ^n+1]   [∂ₓᵇ  ∂zᵇ   0   0   0 ] [esᵃ^n+½]         [∂ₓᵇ bpz^n+1 + ∂zᵇ bpx^n+1                  ]   
    !ie. Dᵀ=-D, antisymmetric
    !
    !Time marching:
    ![pzᵃ^n+1 ]   [pzᵃ^n  ]   [∂zᵇ(λ+2μ)ez^n+½ + ∂zᵇ λez^n+½ + ∂ₓᶠ μes^n+½]        
    !|pxᵃ^n+1 |   |pxᵃ^n  |   |∂ₓᵇ(λ+2μ)ex^n+½ + ∂ₓᵇ λex^n+½ + ∂zᶠ μes^n+½|        
    !|ezᵃ^n+1½| = |ezᵃ^n+½| + |∂zᶠ bpz^n+1                                |dt -M⁻¹d*dt
    !|exᵃ^n+1½|   |exᵃ^n+½|   |∂ₓᶠ bpx^n+1                                |        
    ![esᵃ^n+1½]   [esᵃ^n+½]   [∂ₓᵇ bpz^n+1 + ∂zᵇ bpx^n+1                  ]        
    !but we have to do it in reverse time:
    ![esᵃ^n+½] = [esᵃ^n+1½]   [∂zᵇ(λ+2μ)ez^n+½ + ∂zᵇ λez^n+½ + ∂ₓᶠ μes^n+½]        
    !|exᵃ^n+½| = |exᵃ^n+1½|   |∂ₓᵇ(λ+2μ)ex^n+½ + ∂ₓᵇ λex^n+½ + ∂zᶠ μes^n+½|        
    !|ezᵃ^n+½| = |ezᵃ^n+1½| - |∂zᶠ bpz^n+1                                |dt +M⁻¹d*dt
    !|pxᵃ^n  | = |pxᵃ^n+1 |   |∂ₓᶠ bpx^n+1                                |        
    ![pzᵃ^n  ] = [pzᵃ^n+1 ]   [∂ₓᵇ bpz^n+1 + ∂zᵇ bpx^n+1                  ]        
    !Step #5: eᵃ^n+1½ += adjsrc
    !Step #4: eᵃ^n+½ = eᵃ^n+1½ - spatial FD(pzᵃ,pxᵃ^n+1)
    !Step #3: pzᵃ^n+1 += adjsrc
    !Step #2: pzᵃ^n = pzᵃ^n+1 - spatial FD(eᵃ^n+½)
    !N.B. Same codes for spatial FDs as in forward time marching, with a negated dt, but the RHS should use a "+" sign (regardless of the reverse time direction).
    !N.B. data residuals in ez (or ex) are adjoint sources for both ezᵃ & exᵃ, due to off-diagonal terms of M⁻¹ ("source cross-talk")
    !
    !For adjoint test:
    !In each step of forward time marching: dsyn=RGANf
    !f:source wavelet, N=M⁻¹dt: NOT diagonal, that's why we have inv_ldapmu_4mu and
    !appreance of -sx on ez, -sz on ex, respectively.
    !A:inject source into field, G:propagator, R:extract field at receivers
    !while in each step of reverse-time adjoint marching: dadj=NAᵀGᵀRᵀdsyn~=AᵀGᵀRᵀNdsyn
    !Rᵀ:inject adjoint sources, Gᵀ:adjoint propagator, Aᵀ:extract adjoint fields
    !

    subroutine forward(self,fld_u)
        class(t_propagator) :: self
        type(t_propagator_field) :: fld_u

        real,parameter :: time_dir=1. !time direction

        !seismo
        call alloc(fld_u%seismo,shot%nrcv,self%nt)
            
        tt1=0.; tt2=0.; tt3=0.; tt4=0.; tt5=0.; tt6=0.
        
        ift=1; ilt=self%nt

        do it=ift,ilt
            if(mod(it,500)==0 .and. mpiworld%is_master) then
                write(*,*) 'it----',it
                call fld_u%check_value(fld_u%pz)
            endif

            !do forward time stepping (step# conforms with backward & adjoint time stepping)
            !step 1: add forces to pz^it
            call cpu_time(tic)
            call self%inject_momenta(fld_u,time_dir,it)
            call cpu_time(toc)
            tt1=tt1+toc-tic

            !step 2: from pz^it to pz^it+1 by differences of e^it+0.5
            call cpu_time(tic)
            call self%update_momenta(fld_u,time_dir,it)
            call cpu_time(toc)
            tt2=tt2+toc-tic

            !step 3: add pressure to e^it+0.5
            call cpu_time(tic)
            call self%inject_strains(fld_u,time_dir,it)
            call cpu_time(toc)
            tt3=tt3+toc-tic

            !step 4: from e^it+0.5 to e^it+1.5 by differences of pz^it+1
            call cpu_time(tic)
            call self%update_strains(fld_u,time_dir,it)
            call cpu_time(toc)
            tt4=tt4+toc-tic

            !step 5: sample pz^it+1 or e^it+1.5 at receivers
            call cpu_time(tic)
            call self%extract(fld_u,it)
            call cpu_time(toc)
            tt5=tt5+toc-tic

            !snapshot
            call fld_u%write(fld_u%pz,'pz','',it)
            call fld_u%write(fld_u%px,'px','',it)
            call fld_u%write(fld_u%ez,'ez','',it)
            call fld_u%write(fld_u%ex,'ex','',it)
            call fld_u%write(fld_u%es,'es','',it)

            !step 6: save pz^it+1 in boundary layers
            ! if(fld_u%if_will_reconstruct) then
                call cpu_time(tic)
                call fld_u%save_boundary(it)
                call cpu_time(toc)
                tt6=tt6+toc-tic
            ! endif

        enddo

        if(mpiworld%is_master) then
            write(*,*) 'Elapsed time to add source momenta',tt1/mpiworld%max_threads
            write(*,*) 'Elapsed time to update momenta    ',tt2/mpiworld%max_threads
            write(*,*) 'Elapsed time to add source strains  ',tt3/mpiworld%max_threads
            write(*,*) 'Elapsed time to update strains      ',tt4/mpiworld%max_threads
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
        call fld_u%reinit
        call fld_u%init_temp_deri
        
        !for adjoint test
        if(propagator_if_record_adjseismo)  call alloc(fld_a%seismo,1,self%nt)

        !timing
        tt1=0.; tt2=0.; tt3=0.
        tt4=0.; tt5=0.; tt6=0.
        tt7=0.; tt8=0.; tt9=0.
        tt10=0.;tt11=0.; tt12=0.; tt13=0.
        
        ift=1; ilt=self%nt

        ! call alloc(sf_p_save,[cb%ifz,cb%ilz],[cb%ifx,cb%ilx],[cb%1,cb%1])
        
        do it=ilt,ift,int(time_dir)
            if(mod(it,500)==0 .and. mpiworld%is_master) then
                write(*,*) 'it----',it
                call fld_a%check_value(fld_a%pz)
                call fld_u%check_value(fld_u%pz)
            endif            

            !do backward time stepping to reconstruct the source (incident) wavefield
            !and adjoint time stepping to compute the receiver (adjoint) field
            !step# conforms with forward time stepping

            ! if(present(o_sf)) then

                !backward step 6: retrieve pz^it+1 at boundary layers (BC)
                call cpu_time(tic)
                call fld_u%load_boundary(it)
                call cpu_time(toc)
                tt1=tt1+toc-tic
                
                !backward step 4: e^it+1.5 -> e^it+0.5 by FD of pz^it+1
                call cpu_time(tic)
                call self%update_strains(fld_u,time_dir,it)
                call cpu_time(toc)
                tt2=tt2+toc-tic

                !backward step 3: rm pressure from e^it+0.5
                call cpu_time(tic)
                call self%inject_strains(fld_u,time_dir,it)
                call cpu_time(toc)
                tt3=tt3+toc-tic
            ! endif

            !--------------------------------------------------------!

            !adjoint step 5: inject to e^it+1.5 at receivers
            call cpu_time(tic)
            call self%inject_strains(fld_a,time_dir,it)
            call cpu_time(toc)
            tt4=tt4+toc-tic

            !adjoint step 4: e^it+1.5 -> e^it+0.5 by FD^T of pz^it+1
            call cpu_time(tic)
            call self%update_strains(fld_a,time_dir,it)
            call cpu_time(toc)
            tt5=tt5+toc-tic

            !gkpa: rf%e^it+0.5 star D sf%s_dt^it+0.5
            !use sf%pz^it+1 to compute sf%s_dt^it+0.5, as backward step 4
            if(mod(it,irdt)==0) then
                call cpu_time(tic)
                call cross_correlate_glda_gmu(fld_a,fld_u,a_star_u,it)
                call cpu_time(toc)
                tt6=tt6+toc-tic
            endif
                            
            !========================================================!

            ! if(present(o_sf)) then
                !backward step 2: pz^it+1 -> pz^it by FD of e^it+0.5
                call cpu_time(tic)
                call self%update_momenta(fld_u,time_dir,it)
                call cpu_time(toc)
                tt7=tt7+toc-tic

                !backward step 1: rm forces from pz^it
                call cpu_time(tic)
                call self%inject_momenta(fld_u,time_dir,it)
                call cpu_time(toc)
                tt8=tt8+toc-tic
            ! endif

            !--------------------------------------------------------!

            !adjoint step 3: inject to pz^it+1 at receivers
            call cpu_time(tic)
            call self%inject_momenta(fld_a,time_dir,it)
            call cpu_time(toc)
            tt9=tt9+toc-tic

            !adjoint step 2: pz^it+1 -> pz^it by FD^T of e^it+0.5
            call cpu_time(tic)
            call self%update_momenta(fld_a,time_dir,it)
            call cpu_time(toc)
            tt10=tt10+toc-tic
            
            !adjoint step 1: sample pz^it or e^it+0.5 at source position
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
                call cross_correlate_gbuo(fld_a,fld_u,a_star_u,it)
                call cpu_time(toc)
                tt6=tt6+toc-tic
            endif
            
            !snapshot
            call fld_a%write(fld_a%pz,'pz','_rev',it)
            call fld_a%write(fld_a%px,'px','_rev',it)
            call fld_a%write(fld_a%ez,'ez','_rev',it)
            call fld_a%write(fld_a%ex,'ex','_rev',it)
            call fld_a%write(fld_a%es,'es','_rev',it)
            call fld_u%write(fld_u%pz,'pz','_rev',it)
            call fld_u%write(fld_u%px,'px','_rev',it)
            call fld_u%write(fld_u%ez,'ez','_rev',it)
            call fld_u%write(fld_u%ex,'ex','_rev',it)
            call fld_u%write(fld_u%es,'es','_rev',it)

            call a_star_u%write(a_star_u%gbuo,'grho','_rev',it)
            call a_star_u%write(a_star_u%glda,'glda','_rev',it)
            call a_star_u%write(a_star_u%gmu, 'gmu','_rev', it)

        enddo
        
        !postprocess
        call cross_correlate_postprocess(a_star_u)
        call a_star_u%scale(a_star_u%gbuo,m%cell_volume*rdt)
        call a_star_u%scale(a_star_u%glda,m%cell_volume*rdt)
        call a_star_u%scale(a_star_u%gmu, m%cell_volume*rdt)
        
        if(mpiworld%is_master) then
            write(*,*) 'Elapsed time to load boundary            ',tt1/mpiworld%max_threads
            write(*,*) 'Elapsed time to update strains           ',tt2/mpiworld%max_threads
            write(*,*) 'Elapsed time to rm source strains        ',tt3/mpiworld%max_threads
            write(*,*) 'Elapsed time to update momenta           ',tt7/mpiworld%max_threads
            write(*,*) 'Elapsed time to rm source momenta        ',tt8/mpiworld%max_threads
            write(*,*) 'Total elapsed time for forward (min)',(tt1+tt2+tt3+tt7+tt8)/60./mpiworld%max_threads
            write(*,*) ' ---------------------------- '
            write(*,*) 'Elapsed time to add adjsource strains    ',tt4/mpiworld%max_threads
            write(*,*) 'Elapsed time to update adj strains       ',tt5/mpiworld%max_threads
            write(*,*) 'Elapsed time to add adjsource momenta    ',tt9/mpiworld%max_threads
            write(*,*) 'Elapsed time to update adj momenta       ',tt10/mpiworld%max_threads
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


    !forward: add RHS to pz^it
    !adjoint: add RHS to pz^it+1
    subroutine inject_momenta(self,f,time_dir,it)
        class(t_propagator) :: self
        type(t_propagator_field) :: f
        
        if(.not. f%is_adjoint) then

            ifz=shot%src%ifz-cb%ioz+1; iz=shot%src%iz-cb%ioz+1; ilz=shot%src%ilz-cb%ioz+1
            ifx=shot%src%ifx-cb%iox+1; ix=shot%src%ix-cb%iox+1; ilx=shot%src%ilx-cb%iox+1
            
            wl=time_dir*f%wavelet(1,it)*wavelet_scaler
            
            if(if_hicks) then
                select case (shot%src%comp)
                case ('pz')
                    !f%pz(ifz:ilz,ifx:ilx,1) = f%pz(ifz:ilz,ifx:ilx,1) + wl*shot%src%interp_coef(:,:,1)
                    f%pz(ifz:ilz,ifx:ilx,1) = f%pz(ifz:ilz,ifx:ilx,1) + wl/self%buoz(ifz:ilz,ifx:ilx) *shot%src%interp_coef(:,:,1)
                    
                case ('px')
                    !f%px(ifz:ilz,ifx:ilx,1) = f%px(ifz:ilz,ifx:ilx,1) + wl*shot%src%interp_coef(:,:,1)
                    if(m%is_freesurface.and.shot%src%iz==1) wl=2*wl !required to pass adjointtest. Why weaker when vx as src?
                    f%px(ifz:ilz,ifx:ilx,1) = f%px(ifz:ilz,ifx:ilx,1) + wl/self%buox(ifz:ilz,ifx:ilx) *shot%src%interp_coef(:,:,1)

                case ('vz')
                    f%pz(ifz:ilz,ifx:ilx,1) = f%pz(ifz:ilz,ifx:ilx,1) + wl*shot%src%interp_coef(:,:,1)

                case ('vx')
                    if(m%is_freesurface.and.shot%src%iz==1) wl=2*wl
                    f%px(ifz:ilz,ifx:ilx,1) = f%px(ifz:ilz,ifx:ilx,1) + wl*shot%src%interp_coef(:,:,1)
                    
                end select
                
            else
                select case (shot%src%comp)
                case ('pz') !vertical force     on pz[iz-0.5,ix]
                    !f%pz(iz,ix,1) = f%pz(iz,ix,1) + wl
                    f%pz(iz,ix,1) = f%pz(iz,ix,1) + wl/self%buoz(iz,ix)
                    
                case ('px') !horizontal x force on px[iz,ix-0.5]
                    !f%px(iz,ix,1) = f%px(iz,ix,1) + wl
                    if(m%is_freesurface.and.shot%src%iz==1) wl=2*wl
                    f%px(iz,ix,1) = f%px(iz,ix,1) + wl/self%buox(iz,ix)
                    
                case ('vz')
                    f%pz(iz,ix,1) = f%pz(iz,ix,1) + wl

                case ('vx')
                    if(m%is_freesurface.and.shot%src%iz==1) wl=2*wl
                    f%px(iz,ix,1) = f%px(iz,ix,1) + wl
                    
                end select
                
            endif

            return

        endif


            do i=1,shot%nrcv
                ifz=shot%rcv(i)%ifz-cb%ioz+1; iz=shot%rcv(i)%iz-cb%ioz+1; ilz=shot%rcv(i)%ilz-cb%ioz+1
                ifx=shot%rcv(i)%ifx-cb%iox+1; ix=shot%rcv(i)%ix-cb%iox+1; ilx=shot%rcv(i)%ilx-cb%iox+1
                
                wl=f%wavelet(i,it)*wavelet_scaler
                
                if(if_hicks) then
                    select case (shot%rcv(i)%comp)
                    case ('pz') !vertical z adjsource
                        f%pz(ifz:ilz,ifx:ilx,1) = f%pz(ifz:ilz,ifx:ilx,1) + wl/self%buoz(ifz:ilz,ifx:ilx)*shot%rcv(i)%interp_coef(:,:,1) !no time_dir needed!

                    case ('px') !horizontal x adjsource
                        if(m%is_freesurface.and.shot%rcv(i)%iz==1) wl=2*wl !required to pass adjointtest. Why weaker when vx as src?
                        f%px(ifz:ilz,ifx:ilx,1) = f%px(ifz:ilz,ifx:ilx,1) + wl/self%buox(ifz:ilz,ifx:ilx)*shot%rcv(i)%interp_coef(:,:,1) !no time_dir needed!

                    case ('vz') !vertical z adjsource
                        f%pz(ifz:ilz,ifx:ilx,1) = f%pz(ifz:ilz,ifx:ilx,1) + wl*shot%rcv(i)%interp_coef(:,:,1)
                    case ('vx') !horizontal x adjsource
                        f%px(ifz:ilz,ifx:ilx,1) = f%px(ifz:ilz,ifx:ilx,1) + wl*shot%rcv(i)%interp_coef(:,:,1)
                        
                    end select
                    
                else
                    select case (shot%rcv(i)%comp)
                    case ('pz') !vertical z adjsource
                        !pz[ix,1,iz-0.5]
                        f%pz(iz,ix,1) = f%pz(iz,ix,1) + wl/self%buoz(iz,ix)  !self%buoz(iz,ix) !no time_dir needed!

                    case ('px') !horizontal x adjsource
                        !px[ix-0.5,1,iz]
                        if(m%is_freesurface.and.shot%rcv(i)%iz==1) wl=2*wl
                        f%px(iz,ix,1) = f%px(iz,ix,1) + wl/self%buox(iz,ix) !no time_dir needed!
                        
                    case ('vz')
                        f%pz(iz,ix,1) = f%pz(iz,ix,1) + wl

                    case ('vx')
                        if(m%is_freesurface.and.shot%src%iz==1) wl=2*wl
                        f%px(iz,ix,1) = f%px(iz,ix,1) + wl

                    end select
                    
                endif
                
            enddo
        
    end subroutine
    
    !forward: pz^it -> pz^it+1 by FD  of e^it+0.5
    !adjoint: pz^it+1 -> pz^it by FDᵀ of e^it+0.5
    subroutine update_momenta(self,f,time_dir,it)
        class(t_propagator) :: self
        type(t_propagator_field) :: f

        if(time_dir<0.and.mod(it,irdt)==0.and.not.f%is_adjoint) then
            f%dpz = f%pz
            f%dpx = f%px
        endif

        call FDTD_field_forward(f%pz,f%px,f%ez,f%ex,f%es,            &
                                f%dez_dz,f%dex_dx,f%des_dz,f%des_dx,&
                                self%buoz,self%buox,                    &
                                f%bloom(1:4,it),time_dir*self%dt)

        
        !apply free surface boundary condition if needed
        if(m%is_freesurface) call freesurface_velocity(f%pz,f%px)

        if(time_dir<0.and.mod(it,irdt)==0.and.not.f%is_adjoint) then
            f%dpz = (f%dpz-f%pz)/self%dt
            f%dpx = (f%dpx-f%px)/self%dt
        endif

    end subroutine
    
    !forward: add RHS to e^it+0.5
    !adjoint: add RHS to e^it+1.5
    subroutine inject_strains(self,f,time_dir,it)
        class(t_propagator) :: self
        type(t_propagator_field) :: f

        if(.not. f%is_adjoint) then

            ifz=shot%src%ifz-cb%ioz+1; iz=shot%src%iz-cb%ioz+1; ilz=shot%src%ilz-cb%ioz+1
            ifx=shot%src%ifx-cb%iox+1; ix=shot%src%ix-cb%iox+1; ilx=shot%src%ilx-cb%iox+1

            wl=time_dir*f%wavelet(1,it)*wavelet_scaler
            
            if(if_hicks) then
                select case (shot%src%comp)
                case ('ez')
                    if(m%is_freesurface.and.shot%src%iz==1) then !on FS
                        f%ez(ifz:ilz,ifx:ilx,1) = f%ez(ifz:ilz,ifx:ilx,1) + wl*self%inv_kop_4mu(ifz:ilz,ifx:ilx)*( self%lda(ifz:ilz,ifx:ilx)**2/self%kpa(ifz:ilz,ifx:ilx))*shot%src%interp_coef_symm(:,:,1)
                        f%ex(ifz:ilz,ifx:ilx,1) = f%ex(ifz:ilz,ifx:ilx,1) + wl*self%inv_kop_4mu(ifz:ilz,ifx:ilx)*(-self%lda(ifz:ilz,ifx:ilx))                             *shot%src%interp_coef_symm(:,:,1)

                    else !no interfaction with FS
                        f%ez(ifz:ilz,ifx:ilx,1) = f%ez(ifz:ilz,ifx:ilx,1) + wl*self%inv_kop_4mu(ifz:ilz,ifx:ilx)*  self%kpa(ifz:ilz,ifx:ilx) *shot%src%interp_coef_full(:,:,1)
                        f%ex(ifz:ilz,ifx:ilx,1) = f%ex(ifz:ilz,ifx:ilx,1) + wl*self%inv_kop_4mu(ifz:ilz,ifx:ilx)*(-self%lda(ifz:ilz,ifx:ilx))*shot%src%interp_coef_full(:,:,1)

                    endif

                case ('ex')
                    f%ez(ifz:ilz,ifx:ilx,1) = f%ez(ifz:ilz,ifx:ilx,1) + wl*self%inv_kop_4mu(ifz:ilz,ifx:ilx)*(-self%lda(ifz:ilz,ifx:ilx))*shot%src%interp_coef_symm(:,:,1)
                    f%ex(ifz:ilz,ifx:ilx,1) = f%ex(ifz:ilz,ifx:ilx,1) + wl*self%inv_kop_4mu(ifz:ilz,ifx:ilx)*  self%kpa(ifz:ilz,ifx:ilx) *shot%src%interp_coef_symm(:,:,1)

                case ('es')
                    f%es(ifz:ilz,ifx:ilx,1) = f%es(ifz:ilz,ifx:ilx,1) +   wl/self%mu(ifz:ilz,ifx:ilx) *shot%src%interp_coef_anti(:,:,1)

                endselect
                
            else
                select case (shot%src%comp)
                case ('ez')
                    !if(m%is_freesurface.and.shot%src%iz==1) wl=2*wl
                    f%ez(iz,ix,1) = f%ez(iz,ix,1) + wl*self%inv_kop_4mu(iz,ix)*  self%kpa(iz,ix)
                    f%ex(iz,ix,1) = f%ex(iz,ix,1) + wl*self%inv_kop_4mu(iz,ix)*(-self%lda(iz,ix))

                case ('ex')
                    if(m%is_freesurface.and.shot%src%iz==1) wl=2*wl
                    f%ez(iz,ix,1) = f%ez(iz,ix,1) + wl*self%inv_kop_4mu(iz,ix)*(-self%lda(iz,ix))
                    f%ex(iz,ix,1) = f%ex(iz,ix,1) + wl*self%inv_kop_4mu(iz,ix)*  self%kpa(iz,ix)

                case ('es')
                    f%es(iz,ix,1) = f%es(iz,ix,1) +   wl/self%mu(iz,ix)

                endselect

            endif

            return

        endif

            do i=1,shot%nrcv
                ifz=shot%rcv(i)%ifz-cb%ioz+1; iz=shot%rcv(i)%iz-cb%ioz+1; ilz=shot%rcv(i)%ilz-cb%ioz+1
                ifx=shot%rcv(i)%ifx-cb%iox+1; ix=shot%rcv(i)%ix-cb%iox+1; ilx=shot%rcv(i)%ilx-cb%iox+1
                
                wl=f%wavelet(i,it)*wavelet_scaler
                    
                if(if_hicks) then
                    select case (shot%rcv(i)%comp)
                    case ('ez')
                        if(m%is_freesurface.and.shot%rcv(i)%iz==1) then !on FS
                            f%ez(ifz:ilz,ifx:ilx,1) = f%ez(ifz:ilz,ifx:ilx,1) + wl*self%inv_kop_4mu(ifz:ilz,ifx:ilx)*( self%lda(ifz:ilz,ifx:ilx)**2/self%kpa(ifz:ilz,ifx:ilx))*shot%rcv(i)%interp_coef_symm(:,:,1)
                            f%ex(ifz:ilz,ifx:ilx,1) = f%ex(ifz:ilz,ifx:ilx,1) + wl*self%inv_kop_4mu(ifz:ilz,ifx:ilx)*(-self%lda(ifz:ilz,ifx:ilx))                             *shot%rcv(i)%interp_coef_symm(:,:,1)

                        else !no interfaction with FS
                            f%ez(ifz:ilz,ifx:ilx,1) = f%ez(ifz:ilz,ifx:ilx,1) + wl*self%inv_kop_4mu(ifz:ilz,ifx:ilx)*  self%kpa(ifz:ilz,ifx:ilx) *shot%rcv(i)%interp_coef_full(:,:,1)
                            f%ex(ifz:ilz,ifx:ilx,1) = f%ex(ifz:ilz,ifx:ilx,1) + wl*self%inv_kop_4mu(ifz:ilz,ifx:ilx)*(-self%lda(ifz:ilz,ifx:ilx))*shot%rcv(i)%interp_coef_full(:,:,1)

                        endif


                    case ('ex')
                    f%ez(ifz:ilz,ifx:ilx,1) = f%ez(ifz:ilz,ifx:ilx,1) + wl*self%inv_kop_4mu(ifz:ilz,ifx:ilx)*(-self%lda(ifz:ilz,ifx:ilx))*shot%rcv(i)%interp_coef_symm(:,:,1)
                    f%ex(ifz:ilz,ifx:ilx,1) = f%ex(ifz:ilz,ifx:ilx,1) + wl*self%inv_kop_4mu(ifz:ilz,ifx:ilx)*  self%kpa(ifz:ilz,ifx:ilx) *shot%rcv(i)%interp_coef_symm(:,:,1)

                    case ('es')
                        f%es(ifz:ilz,ifx:ilx,1) = f%es(ifz:ilz,ifx:ilx,1) +   wl/self%mu(ifz:ilz,ifx:ilx) *shot%rcv(i)%interp_coef_anti(:,:,1)

                    endselect

                else           
                    select case (shot%rcv(i)%comp)
                    case ('ez')
                        !if(m%is_freesurface.and.shot%rcv(i)%iz==1) wl=2*wl
                        f%ez(iz,ix,1) = f%ez(iz,ix,1) + wl*self%inv_kop_4mu(iz,ix)*  self%kpa(iz,ix)
                        f%ex(iz,ix,1) = f%ex(iz,ix,1) + wl*self%inv_kop_4mu(iz,ix)*(-self%lda(iz,ix))

                    case ('ex')
                        if(m%is_freesurface.and.shot%rcv(i)%iz==1) wl=2*wl
                        f%ez(iz,ix,1) = f%ez(iz,ix,1) + wl*self%inv_kop_4mu(iz,ix)*(-self%lda(iz,ix))
                        f%ex(iz,ix,1) = f%ex(iz,ix,1) + wl*self%inv_kop_4mu(iz,ix)*  self%kpa(iz,ix)

                    case ('es')
                        f%es(iz,ix,1) = f%es(iz,ix,1) +wl/self%mu(iz,ix)

                    endselect

                endif

            enddo
        
    end subroutine

    !forward: e^it+0.5 -> e^it+1.5 by FD of pz^it+1
    !adjoint: e^it+1.5 -> e^it+0.5 by FD^T of pz^it+1
    subroutine update_strains(self,f,time_dir,it)
        class(t_propagator) :: self
        type(t_propagator_field) :: f

        real factor

        if(time_dir<0.and.mod(it,irdt)==0.and.not.f%is_adjoint) then
            f%dez = f%ez
            f%dex = f%ex
            f%des = f%es
        endif

        call FDTD_field_backward(f%pz,f%px,f%ez,f%ex,f%es,           &
                                 f%dpz_dz,f%dpx_dx,f%dpz_dx,f%dpx_dz,&
                                 self%kpa,self%lda,self%mu,          &
                                 f%bloom(1:4,it),time_dir*self%dt)  

        if(m%is_freesurface) then
            call freesurface_strain(self%inv_kop_4mu,self%kpa,self%lda,time_dir*self%dt,&
                                    f%ez,f%ex,f%px,f%es)
        endif

        if(time_dir<0.and.mod(it,irdt)==0.and.not.f%is_adjoint) then
            f%dez = (f%dez-f%ez)/self%dt
            f%dex = (f%dex-f%ex)/self%dt
            f%des = (f%des-f%es)/self%dt
        endif

    end subroutine

    subroutine extract(self,f,it)
        class(t_propagator) :: self
        type(t_propagator_field) :: f
        
        if(.not.f%is_adjoint) then

            do i=1,shot%nrcv
                ifz=shot%rcv(i)%ifz-cb%ioz+1; iz=shot%rcv(i)%iz-cb%ioz+1; ilz=shot%rcv(i)%ilz-cb%ioz+1
                ifx=shot%rcv(i)%ifx-cb%iox+1; ix=shot%rcv(i)%ix-cb%iox+1; ilx=shot%rcv(i)%ilx-cb%iox+1
                
                if(if_hicks) then
                    select case (shot%rcv(i)%comp)

                    case ('vz')
                        f%seismo(i,it)=sum(self%buoz(ifz:ilz,ifx:ilx)*f%pz(ifz:ilz,ifx:ilx,1)*shot%rcv(i)%interp_coef(:,:,1) )
                    case ('vx')
                        f%seismo(i,it)=sum(self%buox(ifz:ilz,ifx:ilx)*f%px(ifz:ilz,ifx:ilx,1)*shot%rcv(i)%interp_coef(:,:,1) )

                    case ('pz')
                        f%seismo(i,it)=sum(f%pz(ifz:ilz,ifx:ilx,1)*shot%rcv(i)%interp_coef(:,:,1) )
                    case ('px')
                        f%seismo(i,it)=sum(f%px(ifz:ilz,ifx:ilx,1)*shot%rcv(i)%interp_coef(:,:,1) )
                        
                    case ('ez')
                        f%seismo(i,it)=sum(f%ez(ifz:ilz,ifx:ilx,1)*shot%rcv(i)%interp_coef_full(:,:,1) )
                    case ('ex')
                        f%seismo(i,it)=sum(f%ex(ifz:ilz,ifx:ilx,1)*shot%rcv(i)%interp_coef_full(:,:,1) )

                    case ('es')
                        f%seismo(i,it)=sum(f%es(ifz:ilz,ifx:ilx,1)*shot%rcv(i)%interp_coef(:,:,1) )

                    end select
                    
                else
                    select case (shot%rcv(i)%comp)
                    case ('vz') !pz[iz-0.5,ix]
                        f%seismo(i,it)=self%buoz(iz,ix)*f%pz(iz,ix,1)
                    case ('vx') !px[iz,ix-0.5]
                        f%seismo(i,it)=self%buox(iz,ix)*f%px(iz,ix,1)

                    case ('pz') !pz[iz-0.5,ix]
                        f%seismo(i,it)=f%pz(iz,ix,1)
                    case ('px') !px[iz,ix-0.5]
                        f%seismo(i,it)=f%px(iz,ix,1)

                    case ('ez') !ez[iz,ix]
                        f%seismo(i,it)=f%ez(iz,ix,1)
                    case ('ex') !ez[iz,ix]
                        f%seismo(i,it)=f%ex(iz,ix,1)

                    case ('es') !ez[iz,ix]
                        f%seismo(i,it)=f%es(iz,ix,1)

                    end select
                    
                endif

            enddo

            return

        endif

            ifz=shot%src%ifz-cb%ioz+1; iz=shot%src%iz-cb%ioz+1; ilz=shot%src%ilz-cb%ioz+1
            ifx=shot%src%ifx-cb%iox+1; ix=shot%src%ix-cb%iox+1; ilx=shot%src%ilx-cb%iox+1
            
            if(if_hicks) then
                select case (shot%src%comp)
                case ('vz')
                    f%seismo(1,it)=sum(f%pz(ifz:ilz,ifx:ilx,1)*shot%src%interp_coef(:,:,1))
                case ('vx')
                    f%seismo(1,it)=sum(f%px(ifz:ilz,ifx:ilx,1)*shot%src%interp_coef(:,:,1))

                case ('pz')
                    f%seismo(1,it)=sum(f%pz(ifz:ilz,ifx:ilx,1)*shot%src%interp_coef(:,:,1))
                case ('px')
                    f%seismo(1,it)=sum(f%px(ifz:ilz,ifx:ilx,1)*shot%src%interp_coef(:,:,1))
                
                case ('ez')
                    f%seismo(1,it)=sum(f%ez(ifz:ilz,ifx:ilx,1)*shot%src%interp_coef_full(:,:,1))
                case ('ex')
                    f%seismo(1,it)=sum(f%ex(ifz:ilz,ifx:ilx,1)*shot%src%interp_coef_full(:,:,1))

                case ('es')
                    f%seismo(1,it)=sum(f%es(ifz:ilz,ifx:ilx,1)*shot%src%interp_coef(:,:,1))
                
                end select
                
            else
                select case (shot%src%comp)
                case ('pz') !pz[iz-0.5,ix,1]
                    f%seismo(1,it)=f%pz(iz,ix,1)
                case ('px') !px[iz,ix-0.5,1]
                    f%seismo(1,it)=f%px(iz,ix,1)
                
                case ('ez') !ez[iz-0.5,ix,1]
                    f%seismo(1,it)=f%ez(iz,ix,1)
                case ('ex') !ex[iz-0.5,ix,1]
                    f%seismo(1,it)=f%ex(iz,ix,1)

                case ('es') !ex[iz-0.5,ix,1]
                    f%seismo(1,it)=f%es(iz,ix,1)
                
                end select
                
            endif
        
    end subroutine
    
    subroutine final(self)
        type(t_propagator) :: self
        call dealloc(self%buoz, self%buox)
        call dealloc(self%kpa, self%lda, self%mu)
        ! call dealloc(self%two_ldapmu, self%inv_kop_4mu)
    end subroutine

    !========= gradient, imaging or other correlations ===================
    !For gradient:
    !Kₘ<a|Au> = Kₘ<a|M∂ₜu-Du> = ∫ aᵀ KₘM ∂ₜu dt
    !  [b              ]
    !  |  b            |
    !M=|    λ+2μ  λ    |
    !  |     λ   λ+2μ  |
    !  [              μ]
    !
    !It's easy to see gbuo = pᵃ·∂ₜp
    !        [1 1  ]
    !K_λM₃ = |1 1  |
    !        [    0]
    !
    !        [2    ]
    !K_μM₃ = |  2  |
    !        [    1]
    !
    !Therefore,
    !glda = sᵃW∂ₜs = szzᵃszz + szzᵃsxx + sxxᵃszz + sxxᵃsxx
    !gmu  = sᵃW∂ₜs = 2szzᵃszz + 2sxxᵃsxx + szxᵃszx

    subroutine cross_correlate_gbuo(rf,sf,corr,it)
        type(t_propagator_field), intent(in) :: rf, sf
        type(t_propagator_correlate) :: corr

        if(allocated(cross_gradient))then
            call FDTD_2D_correlate_a_dot_u(rf%pz,rf%px,sf%dpz,sf%dpx,        &
                                            corr%gbuo,                       &
                                            rf%bloom(1:4,it),sf%bloom(1:4,it))
        endif

    end subroutine

    subroutine cross_correlate_glda_gmu(rf,sf,corr,it)
        type(t_propagator_field), intent(in) :: rf, sf
        type(t_propagator_correlate) :: corr

        
        if(allocated(cross_gradient))then
!         call FDTD_2D_correlate_a_dotdot_u(rf%szz,rf%sxx,sf%dszz,sf%dsxx,  &
!                                           corr%gikop,            &
!                                           rf%bloom(1:4,it),sf%bloom(1:4,it))
            call FDTD_correlate_a_W_u(rf%szz,rf%sxx,rf%szx,sf%dszz,sf%dsxx,sf%szx,&
                                    [1.,1.,0., 1.,1.,0., 0.,0.,0.],corr%glda,     &
                                    [2.,0.,0., 0.,2.,0., 0.,0.,1.],corr%gmu,      &
                                    rf%bloom(1:4,it),sf%bloom(1:4,it))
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
            
            corr%gbuo(iz,ix,1)=0 !first remove otherwise will appear in the sum below
            corr%glda(iz,ix,1)=0
            corr%gmu (iz,ix,1)=0
            ncells=size(corr%gbuo(ifz:ilz,ifx:ilx,1))-1
            corr%gbuo(iz,ix,1) = sum(corr%gbuo(ifz:ilz,ifx:ilx,1))/ncells
            corr%glda(iz,ix,1) = sum(corr%glda(ifz:ilz,ifx:ilx,1))/ncells
            corr%gmu (iz,ix,1) = sum(corr%gmu (ifz:ilz,ifx:ilx,1))/ncells
            
            !remove singular top boundary..
            corr%gbuo(1,:,:) = corr%gbuo(2,:,:)
            corr%glda(1,:,:) = corr%glda(2,:,:)
            corr%gmu (1,:,:) = corr%gmu (2,:,:)
            
            where( ieee_is_nan(corr%glda(:,:,1)) .or. .not.ieee_is_finite(corr%glda(:,:,1)) )
                corr%glda(:,:,1)=0.
            endwhere

            where( ieee_is_nan(corr%gmu (:,:,1)) .or. .not.ieee_is_finite(corr%gmu (:,:,1)) )
                corr%gmu(:,:,1)=0.
            endwhere

        endif

    end subroutine

end
