module m_FDTD
    use m_either
    use m_string
    use m_mpienv
    use m_message
    use m_arrayop
    use m_setup
    use m_cpml
    use m_model
    use m_shot
    use m_computebox

    private

    public :: FDTD_check_discretization
    public :: FDTD_field_forward, FDTD_field_backward, FDTD_field_laplacian
    public :: FDTD_correlate_a_times_u
    public :: FDTD_correlate_a_dot_u
    public :: FDTD_correlate_diva_dot_dovu
    public :: FDTD_correlate_a_W_u

    interface FDTD_field_forward
        module procedure fd3d_fwd_AC
        module procedure fd2d_fwd_AC
        module procedure fd2d_fwd_PSV
        module procedure fd2d_fwd_DAS
    end interface

    interface FDTD_field_backward
        module procedure fd3d_bwd_AC
        module procedure fd2d_bwd_AC
        module procedure fd2d_bwd_PSV
        module procedure fd2d_bwd_DAS
    end interface

    interface FDTD_derivative_x
        module procedure FDTD_deriv_x_fs
    end interface

    interface FDTD_field_laplacian
        module procedure fd3d_laplacian
        module procedure fd2d_laplacian
!         module procedure fd2d_laplacian_nocpml
    end interface
    
    interface FDTD_correlate_a_times_u
        module procedure fd3d_a_times_u
        module procedure fd2d_a_times_u
    end interface
    
    interface FDTD_correlate_a_dot_u
        module procedure fd3d_a_dot_u
        module procedure fd2d_a_dot_u
    end interface
    
    interface FDTD_correlate_diva_dot_dovu
        module procedure fd3d_diva_dot_divu
        module procedure fd2d_diva_dot_divu
    end interface
    
    interface FDTD_correlate_a_W_u
        module procedure fd2d_a_W3x3_u
    end interface
    
    !FD coef: Fornberg, 1988, Generation of Finite-Difference Formulas on Arbitrary Spaced Grids.
    include 'Fornberg.h'
    coef = fd_hg_1st_O8
    
    real :: c1x, c1y, c1z
    real :: c2x, c2y, c2z
    real :: c3x, c3y, c3z
    real :: c4x, c4y, c4z

    !local const
    real :: dt2, inv_dt, inv_dt2, inv_2dt
    real :: inv_2dz, inv_2dx, inv_2dy
    
    character(*) :: FDTD_info = &
        'Vireux-Levandar Staggered-Grid Finite Difference in the Time Domain (FDTD)'//s_NL// &
        '   on flattened arrays'//s_NL// &
        'Cartesian O(x⁴,t²) stencil'//s_NL// &
        'FDTD coef: '//num2str(coef(1))//', '//num2str(coef(2)))//s_NL// &
        'CFL = Σ|coef| *Vmax *dt /rev_cell_diagonal'//s_NL// &
        '   -> dt ≤ 0.606(for 2D) or 0.494(3D) *Vmax/dx'

    contains

    subroutine FDTD_check_discretization(nt,dt)

        !spatial discretization
        c1x=coef(1)/m%dx; c1y=coef(1)/m%dy; c1z=coef(1)/m%dz
        c2x=coef(2)/m%dx; c2y=coef(2)/m%dy; c2z=coef(2)/m%dz
        c3x=coef(3)/m%dx; c3y=coef(3)/m%dy; c3z=coef(3)/m%dz
        c4x=coef(4)/m%dx; c4y=coef(4)/m%dy; c4z=coef(4)/m%dz

        inv_2dz =1./2/m%dz
        inv_2dx =1./2/m%dx
        inv_2dy =1./2/m%dy
    
        !grid dispersion condition
        if (5.*m%dmin > cb%velmin/shot%fmax) then  !O(x4) rule: 5 points per wavelength
            call warn(shot%sindex//' can have grid dispersion!'//s_NL// &
                ' 5*dz, velmin, fmax = '//num2str(5.*m%dmin)//', '//num2str(cb%velmin)//', '//num2str(shot%fmax))
        endif
        
        !temporal discretization
        nt=shot%nt
        dt=shot%dt
        time_window=(shot%nt-1)*shot%dt

        sumcoef=sum(abs(coef))

        CFL = sumcoef*cb%velmax*dt*m%rev_cell_diagonal !R. Courant, K. O. Friedrichs & H. Lewy (1928)

        call hud('CFL value: '//num2str(CFL))
        
        if(CFL>1.) then
            dt = setup%get_real('CFL',o_default='0.9')/(sumcoef*cb%velmax*m%rev_cell_diagonal)
            nt=nint(time_window/self%dt)+1

            call warn('CFL > 1 on '//shot%sindex//'!'//s_NL//&
                'vmax, dt, 1/dx = '//num2str(cb%velmax)//', '//num2str(dt)//', '//num2str(m%rev_cell_diagonal) //s_NL//&
                'Adjusted dt, nt = '//num2str(dt)//', '//num2str(nt))

        endif
        
        dt2    =dt**2
        inv_dt =1./dt
        inv_dt2=1./dt2
        inv_2dt =1./2/dt
        
    end subroutine
    
    !========= Finite-Difference on flattened arrays ==================
    
    !FDTD_field_forward 10+1 arrays
    subroutine fd3d_fwd_AC(vz,vx,vy,p,        &
                           dp_dz,dp_dx,dp_dy, &
                           buoz,buox,buoy,    &
                           bloom,dt)
        real,dimension(*) :: vz,vx,vy,p
        real,dimension(*) :: dp_dz,dp_dx,dp_dy
        real,dimension(*) :: buoz,buox,buoy
        real,dimension(6) :: bloom

        ifz=bloom(1)+4
        ilz=bloom(2)-2
        ifx=bloom(3)+4
        ilx=bloom(4)-2
        ify=bloom(5)+4
        ily=bloom(6)-2
        if(m%is_freesurface) ifz=max(ifz,1)

        nz=cb%nz
        nx=cb%nx
        ny=cb%ny
        
        dp_dz_=0.;dp_dx_=0.;dp_dy_=0.
        
        !$omp parallel default (shared)&
        !$omp private(iz,ix,iy,i,&
        !$omp         izm4_ix_iy,izm3_ix_iy,izm2_ix_iy,izm1_ix_iy,iz_ix_iy,izp1_ix_iy,izp2_ix_iy,izp3_ix_iy,&
        !$omp         iz_ixm4_iy,iz_ixm3_iy,iz_ixm2_iy,iz_ixm1_iy,iz_ixp1_iy,iz_ixp2_iy,iz_ixp3_iy,&
        !$omp         iz_ix_iym4,iz_ix_iym3,iz_ix_iym2,iz_ix_iym1,iz_ix_iyp1,iz_ix_iyp2,iz_ix_iyp3,&
        !$omp         dp_dz_,dp_dx_,dp_dy_)
        !$omp do schedule(dynamic) collapse(2)
        do iy=ify,ily
        do ix=ifx,ilx
        
            !dir$ simd
            do iz=ifz,ilz
                
                i=(iz-cb%ifz)+(ix-cb%ifx)*nz+(iy-cb%ify)*nz*nx+1

                izm4_ix_iy=i-4  !iz-4,ix,iy
                izm3_ix_iy=i-3  !iz-3,ix,iy                
                izm2_ix_iy=i-2  !iz-2,ix,iy
                izm1_ix_iy=i-1  !iz-1,ix,iy
                iz_ix_iy  =i    !iz,ix,iy
                izp1_ix_iy=i+1  !iz+1,ix,iy
                izp2_ix_iy=i+2  !iz+2,ix,iy
                izp3_ix_iy=i+3  !iz+3,ix,iy

                iz_ixm4_iy=i  -4*nz  !iz,ix-4,iy
                iz_ixm3_iy=i  -3*nz  !iz,ix-3,iy                
                iz_ixm2_iy=i  -2*nz  !iz,ix-2,iy
                iz_ixm1_iy=i    -nz  !iz,ix-1,iy
                iz_ixp1_iy=i    +nz  !iz,ix+1,iy
                iz_ixp2_iy=i    +nz  !iz,ix+2,iy
                iz_ixp3_iy=i    +nz  !iz,ix+3,iy

                iz_ix_iym4=i  -4*nz*nx  !iz,ix,iy-4
                iz_ix_iym3=i  -3*nz*nx  !iz,ix,iy-3                
                iz_ix_iym2=i  -2*nz*nx  !iz,ix,iy-2
                iz_ix_iym1=i    -nz*nx  !iz,ix,iy-1
                iz_ix_iyp1=i    +nz*nx  !iz,ix,iy+1
                iz_ix_iyp2=i    +nz*nx  !iz,ix,iy+2
                iz_ix_iyp3=i    +nz*nx  !iz,ix,iy+3
                
                dp_dz_= c1z*(p(iz_ix_iy)-p(izm1_ix_iy)) +c2z*(p(izp1_ix_iy)-p(izm2_ix_iy)) +c3z*(p(izp2_ix_iy)-p(izm3_ix_iy)) +c4z*(p(izp3_ix_iy)-p(izm4_ix_iy))
                dp_dx_= c1x*(p(iz_ix_iy)-p(iz_ixm1_iy)) +c2x*(p(iz_ixp1_iy)-p(iz_ixm2_iy)) +c1x*(p(iz_ixp2_iy)-p(iz_ixm3_iy)) +c2x*(p(iz_ixp3_iy)-p(iz_ixm4_iy))
                dp_dy_= c1y*(p(iz_ix_iy)-p(iz_ix_iym1)) +c2y*(p(iz_ix_iyp1)-p(iz_ix_iym2)) +c1y*(p(iz_ix_iyp2)-p(iz_ix_iym3)) +c2y*(p(iz_ix_iyp3)-p(iz_ix_iym4))
                
                !cpml
                dp_dz(iz_ix_iy)= cpml%b_z_half(iz)*dp_dz(iz_ix_iy) + cpml%a_z_half(iz)*dp_dz_
                dp_dx(iz_ix_iy)= cpml%b_x_half(ix)*dp_dx(iz_ix_iy) + cpml%a_x_half(ix)*dp_dx_
                dp_dy(iz_ix_iy)= cpml%b_y_half(iy)*dp_dy(iz_ix_iy) + cpml%a_y_half(iy)*dp_dy_

                dp_dz_ = dp_dz_*cpml%kpa_z_half(iz) + dp_dz(iz_ix_iy)
                dp_dx_ = dp_dx_*cpml%kpa_x_half(ix) + dp_dx(iz_ix_iy)
                dp_dy_ = dp_dy_*cpml%kpa_y_half(iy) + dp_dy(iz_ix_iy)
                
                !velocity
                vz(iz_ix_iy)=vz(iz_ix_iy) + dt*buoz(iz_ix_iy)*dp_dz_
                vx(iz_ix_iy)=vx(iz_ix_iy) + dt*buox(iz_ix_iy)*dp_dx_
                vy(iz_ix_iy)=vy(iz_ix_iy) + dt*buoy(iz_ix_iy)*dp_dy_
                
            enddo
            
        enddo
        enddo
        !$omp end do
        !$omp end parallel
        
    end subroutine
    
    !FDTD_field_forward 7+1 arrays
    subroutine fd2d_fwd_AC(vz,vx,p,     &
                           dp_dz,dp_dx, &
                           buoz,buox,   &
                           bloom,dt)
        real,dimension(*) :: vz,vx,p
        real,dimension(*) :: dp_dz,dp_dx
        real,dimension(*) :: buoz,buox
        real,dimension(4) :: bloom

        ifz=bloom(1)+4
        ilz=bloom(2)-2
        ifx=bloom(3)+4
        ilx=bloom(4)-2
        if(m%is_freesurface) ifz=max(ifz,1)
        
        nz=cb%nz
        nx=cb%nx
        
        dp_dx=0.; dp_dz=0.
        
        !$omp parallel default (shared)&
        !$omp private(iz,ix,i,&
         !$omp         izm4_ix_iy,izm3_ix_iy,izm2_ix_iy,izm1_ix_iy,iz_ix_iy,izp1_ix_iy,izp2_ix_iy,izp3_ix_iy,&
        !$omp         iz_ixm4_iy,iz_ixm3_iy,iz_ixm2_iy,iz_ixm1_iy,iz_ixp1_iy,iz_ixp2_iy,iz_ixp3_iy,&
        !$omp         dp_dz_,dp_dx_)
        !$omp do schedule(dynamic) collapse(2)
        do iy=ify,ily
        do ix=ifx,ilx
        
            !dir$ simd
            do iz=ifz,ilz
                
                i=(iz-cb%ifz)+(ix-cb%ifx)*nz+1

                izm4_ix_iy=i-4  !iz-4,ix,iy
                izm3_ix_iy=i-3  !iz-3,ix,iy                
                izm2_ix_iy=i-2  !iz-2,ix,iy
                izm1_ix_iy=i-1  !iz-1,ix,iy
                iz_ix_iy  =i    !iz,ix,iy
                izp1_ix_iy=i+1  !iz+1,ix,iy
                izp2_ix_iy=i+2  !iz+2,ix,iy
                izp3_ix_iy=i+3  !iz+3,ix,iy

                iz_ixm4_iy=i  -4*nz  !iz,ix-4,iy
                iz_ixm3_iy=i  -3*nz  !iz,ix-3,iy                
                iz_ixm2_iy=i  -2*nz  !iz,ix-2,iy
                iz_ixm1_iy=i    -nz  !iz,ix-1,iy
                iz_ixp1_iy=i    +nz  !iz,ix+1,iy
                iz_ixp2_iy=i    +nz  !iz,ix+2,iy
                iz_ixp3_iy=i    +nz  !iz,ix+3,iy
                
                dp_dz_= c1z*(p(iz_ix_iy)-p(izm1_ix_iy)) +c2z*(p(izp1_ix_iy)-p(izm2_ix_iy)) +c3z*(p(izp2_ix_iy)-p(izm3_ix_iy)) +c4z*(p(izp3_ix_iy)-p(izm4_ix_iy))
                dp_dx_= c1x*(p(iz_ix_iy)-p(iz_ixm1_iy)) +c2x*(p(iz_ixp1_iy)-p(iz_ixm2_iy)) +c1x*(p(iz_ixp2_iy)-p(iz_ixm3_iy)) +c2x*(p(iz_ixp3_iy)-p(iz_ixm4_iy))
                
                !cpml
                dp_dz(iz_ix_iy)= cpml%b_z_half(iz)*dp_dz(iz_ix_iy) + cpml%a_z_half(iz)*dp_dz_
                dp_dx(iz_ix_iy)= cpml%b_x_half(ix)*dp_dx(iz_ix_iy) + cpml%a_x_half(ix)*dp_dx_

                dp_dz_ = dp_dz_*cpml%kpa_z_half(iz) + dp_dz(iz_ix_iy)
                dp_dx_ = dp_dx_*cpml%kpa_x_half(ix) + dp_dx(iz_ix_iy)
                
                !velocity
                vz(iz_ix_iy)=vz(iz_ix_iy) + dt*buoz(iz_ix_iy)*dp_dz_
                vx(iz_ix_iy)=vx(iz_ix_iy) + dt*buox(iz_ix_iy)*dp_dx_
                
            enddo
            
        enddo
        !$omp end do
        !$omp end parallel

    end subroutine
    
    !FDTD_field_backward 8+1 arrays
    subroutine fd3d_bwd_AC(vz,vx,vy,p,               &
                            dvz_dz,dvx_dx,dvy_dy,    &
                            kpa,                     &
                            bloom,dt)
        real,dimension(*) :: vz,vx,vy,p
        real,dimension(*) :: dvz_dz,dvx_dx,dvy_dy
        real,dimension(*) :: kpa
        real,dimension(6) :: bloom

        ifz=bloom(1)+2
        ilz=bloom(2)-4
        ifx=bloom(3)+2
        ilx=bloom(4)-4
        ify=bloom(5)+2
        ily=bloom(6)-4
        if(m%is_freesurface) ifz=max(ifz,1)

        
        nz=cb%nz
        nx=cb%nx
        ny=cb%ny
        
        dvz_dz_=0.;dvx_dx_=0.;dvy_dy_=0.
        
        !$omp parallel default (shared)&
        !$omp private(iz,ix,iy,i,&
        !$omp         izm3_ix_iy,izm2_ix_iy,izm1_ix_iy,iz_ix_iy,izp1_ix_iy,izp2_ix_iy,izp3_ix_iy,izp4_ix_iy,&
        !$omp         iz_ixm3_iy,iz_ixm2_iy,iz_ixm1_iy,iz_ixp1_iy,iz_ixp2_iy,iz_ixp3_iy,iz_ixp4_iy,&
        !$omp         iz_ix_iym3,iz_ix_iym2,iz_ix_iym1,iz_ix_iyp1,iz_ix_iyp2,iz_ix_iyp3,iz_ix_iyp4,&
        !$omp         dvz_dz_,dvx_dx_,dvy_dy_)
        !$omp do schedule(dynamic) collapse(2)
        do iy=ify,ily
        do ix=ifx,ilx
        
            !dir$ simd
            do iz=ifz,ilz
            
                i=(iz-cb%ifz)+(ix-cb%ifx)*nz+(iy-cb%ify)*nz*nx+1

                izm3_ix_iy=i-3  !iz-3,ix,iy
                izm2_ix_iy=i-2  !iz-2,ix,iy                
                izm1_ix_iy=i-1  !iz-1,ix,iy
                iz_ix_iy  =i    !iz,ix,iy
                izp1_ix_iy=i+1  !iz+1,ix,iy
                izp2_ix_iy=i+2  !iz+2,ix,iy
                izp3_ix_iy=i+3  !iz+3,ix,iy
                izp4_ix_iy=i+4  !iz+4,ix,iy

                iz_ixm3_iy=i     -3*nz  !iz,ix-3,iy
                iz_ixm2_iy=i     -2*nz  !iz,ix-2,iy                
                iz_ixm1_iy=i       -nz  !iz,ix-1,iy
                iz_ixp1_iy=i       +nz  !iz,ix+1,iy
                iz_ixp2_iy=i     +2*nz  !iz,ix+2,iy
                iz_ixp3_iy=i     +3*nz  !iz,ix+3,iy
                iz_ixp4_iy=i     +4*nz  !iz,ix+4,iy

                iz_ix_iym3=i  -3*nz*nx  !iz,ix,iy-3
                iz_ix_iym2=i  -2*nz*nx  !iz,ix,iy-2                
                iz_ix_iym1=i    -nz*nx  !iz,ix,iy-1
                iz_ix_iyp1=i    +nz*nx  !iz,ix,iy+1
                iz_ix_iyp2=i  +2*nz*nx  !iz,ix,iy+2
                iz_ix_iyp3=i  +3*nz*nx  !iz,ix,iy+3
                iz_ix_iyp4=i  +4*nz*nx  !iz,ix,iy+4

                dvz_dz_= c1z*(vz(izp1_ix_iy)-vz(iz_ix_iy)) +c2z*(vz(izp2_ix_iy)-vz(izm1_ix_iy)) +c1z*(vz(izp3_ix_iy)-vz(izm2_ix_iy)) +c2z*(vz(izp4_ix_iy)-vz(izm3_ix_iy))                
                dvx_dx_= c1x*(vx(iz_ixp1_iy)-vx(iz_ix_iy)) +c2x*(vx(iz_ixp2_iy)-vx(iz_ixm1_iy)) +c1x*(vx(iz_ixp3_iy)-vx(iz_ixm2_iy)) +c2x*(vx(iz_ixp4_iy)-vx(iz_ixm3_iy))
                dvy_dy_= c1y*(vy(iz_ix_iyp1)-vy(iz_ix_iy)) +c2y*(vy(iz_ix_iyp2)-vy(iz_ix_iym1)) +c1y*(vy(iz_ix_iyp3)-vy(iz_ix_iym2)) +c2y*(vy(iz_ix_iyp4)-vy(iz_ix_iym3))
                
                !cpml
                dvz_dz(iz_ix_iy)=cpml%b_z(iz)*dvz_dz(iz_ix_iy)+cpml%a_z(iz)*dvz_dz_
                dvx_dx(iz_ix_iy)=cpml%b_x(ix)*dvx_dx(iz_ix_iy)+cpml%a_x(ix)*dvx_dx_
                dvy_dy(iz_ix_iy)=cpml%b_y(iy)*dvy_dy(iz_ix_iy)+cpml%a_y(iy)*dvy_dy_

                dvz_dz_=dvz_dz_*cpml%kpa_z(iz) + dvz_dz(iz_ix_iy)
                dvx_dx_=dvx_dx_*cpml%kpa_x(ix) + dvx_dx(iz_ix_iy)
                dvy_dy_=dvy_dy_*cpml%kpa_y(iy) + dvy_dy(iz_ix_iy)
                
                !pressure
                p(iz_ix_iy) = p(iz_ix_iy) + dt * kpa(iz_ix_iy)*(dvz_dz_+dvx_dx_+dvy_dy_)
                
            enddo
            
        enddo
        enddo
        !$omp enddo 
        !$omp end parallel
        
    end subroutine
    
    subroutine fd2d_bwd_AC(vz,vx,vy,p,               &
                            dvz_dz,dvx_dx,dvy_dy,    &
                            kpa,                     &
                            bloom,dt)
        real,dimension(*) :: vz,vx,vy,p
        real,dimension(*) :: dvz_dz,dvx_dx,dvy_dy
        real,dimension(*) :: kpa
        real,dimension(4) :: bloom

        ifz=bloom(1)+2
        ilz=bloom(2)-4
        ifx=bloom(3)+2
        ilx=bloom(4)-4
        if(m%is_freesurface) ifz=max(ifz,1)
        
        nz=cb%nz
        nx=cb%nx
        
        dvz_dz_=0.;dvx_dx_=0.;dvy_dy_=0.
        
        !$omp parallel default (shared)&
        !$omp private(iz,ix,iy,i,&
        !$omp         izm3_ix_iy,izm2_ix_iy,izm1_ix_iy,iz_ix_iy,izp1_ix_iy,izp2_ix_iy,izp3_ix_iy,izp4_ix_iy,&
        !$omp         iz_ixm3_iy,iz_ixm2_iy,iz_ixm1_iy,iz_ixp1_iy,iz_ixp2_iy,iz_ixp3_iy,iz_ixp4_iy,&
        !$omp         dvz_dz_,dvx_dx_,dvy_dy_)
        !$omp do schedule(dynamic) collapse(2)
        do ix=ifx,ilx
        
            !dir$ simd
            do iz=ifz,ilz
            
                i=(iz-cb%ifz)+(ix-cb%ifx)*nz+1

                izm3_ix_iy=i-3  !iz-3,ix,iy
                izm2_ix_iy=i-2  !iz-2,ix,iy                
                izm1_ix_iy=i-1  !iz-1,ix,iy
                iz_ix_iy  =i    !iz,ix,iy
                izp1_ix_iy=i+1  !iz+1,ix,iy
                izp2_ix_iy=i+2  !iz+2,ix,iy
                izp3_ix_iy=i+3  !iz+3,ix,iy
                izp4_ix_iy=i+4  !iz+4,ix,iy

                iz_ixm3_iy=i     -3*nz  !iz,ix-3,iy
                iz_ixm2_iy=i     -2*nz  !iz,ix-2,iy                
                iz_ixm1_iy=i       -nz  !iz,ix-1,iy
                iz_ixp1_iy=i       +nz  !iz,ix+1,iy
                iz_ixp2_iy=i     +2*nz  !iz,ix+2,iy
                iz_ixp3_iy=i     +3*nz  !iz,ix+3,iy
                iz_ixp4_iy=i     +4*nz  !iz,ix+4,iy
                dvz_dz_= c1z*(vz(izp1_ix_iy)-vz(iz_ix_iy)) +c2z*(vz(izp2_ix_iy)-vz(izm1_ix_iy)) +c1z*(vz(izp3_ix_iy)-vz(izm2_ix_iy)) +c2z*(vz(izp4_ix_iy)-vz(izm3_ix_iy))                
                dvx_dx_= c1x*(vx(iz_ixp1_iy)-vx(iz_ix_iy)) +c2x*(vx(iz_ixp2_iy)-vx(iz_ixm1_iy)) +c1x*(vx(iz_ixp3_iy)-vx(iz_ixm2_iy)) +c2x*(vx(iz_ixp4_iy)-vx(iz_ixm3_iy))
                dvy_dy_= c1y*(vy(iz_ix_iyp1)-vy(iz_ix_iy)) +c2y*(vy(iz_ix_iyp2)-vy(iz_ix_iym1)) +c1y*(vy(iz_ix_iyp3)-vy(iz_ix_iym2)) +c2y*(vy(iz_ix_iyp4)-vy(iz_ix_iym3))
                
                !cpml
                dvz_dz(iz_ix_iy)=cpml%b_z(iz)*dvz_dz(iz_ix_iy)+cpml%a_z(iz)*dvz_dz_
                dvx_dx(iz_ix_iy)=cpml%b_x(ix)*dvx_dx(iz_ix_iy)+cpml%a_x(ix)*dvx_dx_

                dvz_dz_=dvz_dz_*cpml%kpa_z(iz) + dvz_dz(iz_ix_iy)
                dvx_dx_=dvx_dx_*cpml%kpa_x(ix) + dvx_dx(iz_ix_iy)
                
                !pressure
                p(iz_ix_iy) = p(iz_ix_iy) + dt * kpa(iz_ix_iy)*(dvz_dz_+dvx_dx_)
                
            enddo
            
        enddo
        !$omp enddo 
        !$omp end parallel
        
    end subroutine

end
