module m_parametrizer_common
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
use m_shotlist
use m_shot
use m_computebox
use m_field
use m_correlate
use m_cpml
use m_empirical

    private
    public :: parametrizer_init

    type t_parameter
        character(:),allocatable :: name
        real :: min, max, range
    end type

    type,public :: t_parametrizer_common
        type(t_parameter),dimension(:),allocatable :: pars
        integer :: npars

        integer :: n1,n2,n3,n
        real :: d1,d2,d3
        
    end type
    
    logical :: is_grho,is_gbuo,is_gkpa,is_gikpa,is_gikop,is_glda,is_gmu,is_gimu
    
    contains
    
    subroutine parametrizer_pretransform(o_gvp,o_gvs,o_grho)
        real,dimension(:,:,:),allocatable,optional :: o_gvp,o_gvs,o_grho
        
        real,dimension(:,:,:),allocatable :: tmp_kop,tmp_iip,tmp_iis,tmp_ip,tmp_is
        logical,save :: if_first_call=.true.
        
        call empirical_init
        
        if(if_first_call) then
            !check basic gradients provided from propagator
            !and pre-transform them to velocities & density
            is_grho = index(ppg%info,'grho' )>0
            is_gbuo = index(ppg%info,'gbuo' )>0
            is_gkpa = index(ppg%info,'gkpa' )>0
            is_gikpa= index(ppg%info,'gikpa')>0
            is_gikop= index(ppg%info,'gikop')>0
            is_glda = index(ppg%info,'glda' )>0
            is_gmu  = index(ppg%info,'gmu'  )>0
            is_gimu = index(ppg%info,'gimu' )>0
            
            if_first_call=.false.
            
        endif

        if(is_grho.and.is_gikpa) then !from m_propagator_AC
            call hud('Parametrizer finds grho & gikpa')
            !correlate_gradient(:,:,:,1) = grho0
            !correlate_gradient(:,:,:,2) = gikpa
            !
            !ikpa= rho⁻¹vp⁻²
            !rho0= rho
            !
            ![gvp ] = [grho0*∂rho0/∂vp  + gikpa*∂ikpa/∂vp ] = [∂rho0/∂vp  ∂ikpa/∂vp ][grho0] = A [grho0]
            ![grho]   [grho0*∂rho0/∂rho + gikpa*∂ikpa/∂rho]   [∂rho0/∂rho ∂ikpa/∂rho][gikpa]     [gikpa]
            !     A is the transformation matrix
            !       = [0 -2rho⁻¹vp⁻³] = [0 -2ip⁻¹vp⁻²]
            !         [1  -rho⁻²vp⁻²]   [1  -ip⁻²    ]
            
            call alloc(tmp_iip, m%nz,m%nx,m%ny)
            tmp_iip = 1./(m%rho*m%vp)
            
            if(present(o_gvp)) o_gvp =                             -2*tmp_iip/m%vp**2 *correlate_gradient(:,:,:,2)
            if(present(o_grho))o_grho= correlate_gradient(:,:,:,1) -tmp_iip**2        *correlate_gradient(:,:,:,2)
            
            return
            
        endif
        
        if(is_gbuo.and.is_gikpa) then !from m_propagator_AC2nd
            call hud('Parametrizer finds gbuo & gikpa')
            !correlate_gradient(:,:,:,1) = gbuo
            !correlate_gradient(:,:,:,2) = gikpa
            !
            !ikpa= rho⁻¹vp⁻²
            !buo = rho⁻¹
            !
            ![gvp ] = [∂buo/∂vp  ∂ikpa/∂vp ][gbuo ] = A [gbuo ]
            ![grho]   [∂buo/∂rho ∂ikpa/∂rho][gikpa]     [gikpa]
            !     A = [0      -2rho⁻¹vp⁻³] = [0      -2ip⁻¹vp⁻²]
            !         [-rho⁻²  -rho⁻²vp⁻²]   [-rho⁻²  -ip⁻²    ]

            call alloc(tmp_iip, m%nz,m%nx,m%ny)
            tmp_iip = 1./(m%rho*m%vp)
            
            if(present(o_gvp)) o_gvp =                                          -2*tmp_iip/m%vp**2 *correlate_gradient(:,:,:,2)
            if(present(o_grho))o_grho= -m%rho**(-2)*correlate_gradient(:,:,:,1) -tmp_iip**2        *correlate_gradient(:,:,:,2)
            
            return
            
        endif
        
        if(is_grho.and.is_ikop.and.is_gimu) then !from m_propagator_PSV
            call hud('Parametrizer finds grho gikop & gimu')
            !correlate_gradient(:,:,:,1) = grho0
            !correlate_gradient(:,:,:,2) = gikop
            !correlate_gradient(:,:,:,3) = gimu
            !
            !ikop = kop⁻¹, kop = lda+mu = rho(vp²-vs²)
            !imu  = rho⁻¹vs⁻²
            !rho0 = rho
            !
            ![gvp ] = [∂rho0/∂vp  ∂ikop/∂vp  ∂imu/∂vp ][grho0] =   [grho0]
            !|gvs | = |∂rho0/∂vs  ∂ikop/∂vs  ∂imu/∂vs ||gikop| = A [gikop|
            ![grho]   [∂rho0/∂rho ∂ikop/∂rho ∂imu/∂rho][gimu ]     [gimu ]
            !   where ∂ikop/∂vp =-kop⁻²*∂kop/∂vp
            !         ∂ikop/∂rho=-rho⁻²/(vp²-vs²)
            !
            !         [0 -kop⁻²*rho*2vp       0      ]   [0 -2kop⁻²ip        0      ]
            !     A = |0 -kop⁻²(-rho*2vs) -2rho⁻¹vs⁻³| = |0  2kop⁻²is     -2is⁻¹vs⁻²|
            !         |1 -rho⁻²/(vp²-vs²)  -rho⁻²vs⁻²]   |1  -1/(ip²-is²) -is⁻²     ]
            
            call alloc(tmp_kop, m%nz,m%nx,m%ny)
            call alloc(tmp_iip, m%nz,m%nx,m%ny)
            call alloc(tmp_iis, m%nz,m%nx,m%ny)
            
            tmp_ikop= 1/(m%rho*(m%vp+m%vs)*(m%vp-m%vs)) !Is squaring really more expensive than multiplication than addition?
            tmp_iip = 1/(m%rho*m%vp)
            tmp_iis = 1/(m%rho*m%vs)
            
            if(present(o_gvp)) o_gvp =                                        -2*tmp_ikop**2*tmp_ip *correlate_gradient(:,:,:,2)
            if(present(o_gvs)) o_gvs =                                         2*tmp_ikop**2*tmp_is *correlate_gradient(:,:,:,2) -2*tmp_iis*m%vs**(-2) *correlate_gradient(:,:,:,3)
            if(present(o_grho))o_grho= correlate_gradient(:,:,:,1) -1/(tmp_iip**(-2)-tmp_iis**(-2)) *correlate_gradient(:,:,:,2)           -tmp_iis**2 *correlate_gradient(:,:,:,3)
            
            return
            
        endif
        
        if(is_gbuo.and.is_glda.and.is_gmu) then !from m_propagator_DAS
            call hud('Parametrizer finds gbuo glda & gmu')
            !correlate_gradient(:,:,:,1) = gbuo
            !correlate_gradient(:,:,:,2) = glda
            !correlate_gradient(:,:,:,3) = gmu
            !
            !lda = rho(vp²-2vs²)
            !mu  = rho vs²
            !buo = rho⁻¹
            !
            ![gvp ] = [∂buo/∂vp  ∂lda/∂vp  ∂mu/∂vp ][gbuo] =   [gbuo]
            !|gvs | = |∂buo/∂vs  ∂lda/∂vs  ∂mu/∂vs |[glda| = A [glda|
            ![grho]   [∂buo/∂rho ∂lda/∂rho ∂mu/∂rho][gmu ]     [gmu ]
            !
            !         [  0     2rho*vp      0  ]   [  0      2ip     0 ]
            !     A = |  0    -4rho*vs  2rho*vs| = |  0     -4is    2is|
            !         |-rho⁻²  vp²-2vs²    vs² ]   |-rho⁻² vp²-2vs² vs²]
            
            call alloc(tmp_ip, m%nz,m%nx,m%ny)
            call alloc(tmp_is, m%nz,m%nx,m%ny)
            
            tmp_ip = m%rho*m%vp
            tmp_is = m%rho*m%vs
            
            if(present(o_gvp)) o_gvp =                                                       2*tmp_ip *correlate_gradient(:,:,:,2)
            if(present(o_gvs)) o_gvs =                                                      -4*tmp_is *correlate_gradient(:,:,:,2) -2*tmp_is *correlate_gradient(:,:,:,3)
            if(present(o_grho))o_grho= -m%rho**(-2) *correlate_gradient(:,:,:,1) +(m%vp**2-2*m%vs**2) *correlate_gradient(:,:,:,2)  +m%vs**2 *correlate_gradient(:,:,:,3)
            
            return
            
        endif
        
    end subroutine
    
end module  
