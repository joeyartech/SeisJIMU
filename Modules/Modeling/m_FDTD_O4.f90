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
    coef = fd_hg_1st_O4
    
    real :: c1x, c1y, c1z
    real :: c2x, c2y, c2z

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

        ifz=bloom(1)+2
        ilz=bloom(2)-1
        ifx=bloom(3)+2
        ilx=bloom(4)-1
        ify=bloom(5)+2
        ily=bloom(6)-1
        if(m%is_freesurface) ifz=max(ifz,1)

        nz=cb%nz
        nx=cb%nx
        ny=cb%ny
        
        dp_dz_=0.;dp_dx_=0.;dp_dy_=0.
        
        !$omp parallel default (shared)&
        !$omp private(iz,ix,iy,i,&
        !$omp         izm2_ix_iy,izm1_ix_iy,iz_ix_iy,izp1_ix_iy,&
        !$omp         iz_ixm2_iy,iz_ixm1_iy,iz_ixp1_iy,&
        !$omp         iz_ix_iym2,iz_ix_iym1,iz_ix_iyp1,&
        !$omp         dp_dz_,dp_dx_,dp_dy_)
        !$omp do schedule(dynamic) collapse(2)
        do iy=ify,ily
        do ix=ifx,ilx
        
            !dir$ simd
            do iz=ifz,ilz
                
                i=(iz-cb%ifz)+(ix-cb%ifx)*nz+(iy-cb%ify)*nz*nx+1
                
                izm2_ix_iy=i-2  !iz-2,ix,iy
                izm1_ix_iy=i-1  !iz-1,ix,iy
                iz_ix_iy  =i    !iz,ix,iy
                izp1_ix_iy=i+1  !iz+1,ix,iy
                
                iz_ixm2_iy=i  -2*nz  !iz,ix-2,iy
                iz_ixm1_iy=i    -nz  !iz,ix-1,iy
                iz_ixp1_iy=i    +nz  !iz,ix+1,iy
                
                iz_ix_iym2=i  -2*nz*nx  !iz,ix,iy-2
                iz_ix_iym1=i    -nz*nx  !iz,ix,iy-1
                iz_ix_iyp1=i    +nz*nx  !iz,ix,iy+1
                
                dp_dz_= c1z*(p(iz_ix_iy)-p(izm1_ix_iy)) +c2z*(p(izp1_ix_iy)-p(izm2_ix_iy))
                dp_dx_= c1x*(p(iz_ix_iy)-p(iz_ixm1_iy)) +c2x*(p(iz_ixp1_iy)-p(iz_ixm2_iy))
                dp_dy_= c1y*(p(iz_ix_iy)-p(iz_ix_iym1)) +c2y*(p(iz_ix_iyp1)-p(iz_ix_iym2))
                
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

        ifz=bloom(1)+2
        ilz=bloom(2)-1
        ifx=bloom(3)+2
        ilx=bloom(4)-1
        if(m%is_freesurface) ifz=max(ifz,1)
        
        nz=cb%nz
        nx=cb%nx
        
        dp_dz_=0.; dp_dx_=0.

        !$omp parallel default (shared)&
        !$omp private(iz,ix,i,&
        !$omp         izm2_ix,izm1_ix,iz_ix,izp1_ix,&
        !$omp         iz_ixm2,iz_ixm1,iz_ixp1,&
        !$omp         dp_dz_,dp_dx_)
        !$omp do schedule(dynamic)
        do ix=ifx,ilx

            !dir$ simd
            do iz=ifz,ilz

                i=(iz-cb%ifz)+(ix-cb%ifx)*nz+1
                
                izm2_ix=i-2  !iz-2,ix
                izm1_ix=i-1  !iz-1,ix
                iz_ix  =i    !iz,ix
                izp1_ix=i+1  !iz+1,ix
                
                iz_ixm2=i  -2*nz  !iz,ix-2
                iz_ixm1=i    -nz  !iz,ix-1
                iz_ixp1=i    +nz  !iz,ix+1

                dp_dz_= c1z*(p(iz_ix)-p(izm1_ix)) +c2z*(p(izp1_ix)-p(izm2_ix))
                dp_dx_= c1x*(p(iz_ix)-p(iz_ixm1)) +c2x*(p(iz_ixp1)-p(iz_ixm2))

                !cpml
                dp_dz(iz_ix)= cpml%b_z_half(iz)*dp_dz(iz_ix) + cpml%a_z_half(iz)*dp_dz_
                dp_dx(iz_ix)= cpml%b_x_half(ix)*dp_dx(iz_ix) + cpml%a_x_half(ix)*dp_dx_

                dp_dz_=dp_dz_*cpml%kpa_z_half(iz) + dp_dz(iz_ix)
                dp_dx_=dp_dx_*cpml%kpa_x_half(ix) + dp_dx(iz_ix)

                !velocity
                vz(iz_ix)=vz(iz_ix) + dt*buoz(iz_ix)*dp_dz_
                vx(iz_ix)=vx(iz_ix) + dt*buox(iz_ix)*dp_dx_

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

        ifz=bloom(1)+1
        ilz=bloom(2)-2
        ifx=bloom(3)+1
        ilx=bloom(4)-2
        ify=bloom(5)+1
        ily=bloom(6)-2
        if(m%is_freesurface) ifz=max(ifz,1)

        
        nz=cb%nz
        nx=cb%nx
        ny=cb%ny
        
        dvz_dz_=0.;dvx_dx_=0.;dvy_dy_=0.
        
        !$omp parallel default (shared)&
        !$omp private(iz,ix,iy,i,&
        !$omp         izm1_ix_iy,iz_ix_iy,izp1_ix_iy,izp2_ix_iy,&
        !$omp         iz_ixm1_iy,iz_ixp1_iy,iz_ixp2_iy,&
        !$omp         iz_ix_iym1,iz_ix_iyp1,iz_ix_iyp2,&
        !$omp         dvz_dz_,dvx_dx_,dvy_dy_)
        !$omp do schedule(dynamic) collapse(2)
        do iy=ify,ily
        do ix=ifx,ilx
        
            !dir$ simd
            do iz=ifz,ilz
            
                i=(iz-cb%ifz)+(ix-cb%ifx)*nz+(iy-cb%ify)*nz*nx+1
                
                izm1_ix_iy=i-1  !iz-1,ix,iy
                iz_ix_iy  =i    !iz,ix,iy
                izp1_ix_iy=i+1  !iz+1,ix,iy
                izp2_ix_iy=i+2  !iz+2,ix,iy
                
                iz_ixm1_iy=i       -nz  !iz,ix-1,iy
                iz_ixp1_iy=i       +nz  !iz,ix+1,iy
                iz_ixp2_iy=i     +2*nz  !iz,ix+2,iy
                
                iz_ix_iym1=i    -nz*nx  !iz,ix,iy-1
                iz_ix_iyp1=i    +nz*nx  !iz,ix,iy+1
                iz_ix_iyp2=i  +2*nz*nx  !iz,ix,iy+2

                dvz_dz_= c1z*(vz(izp1_ix_iy)-vz(iz_ix_iy)) +c2z*(vz(izp2_ix_iy)-vz(izm1_ix_iy))                
                dvx_dx_= c1x*(vx(iz_ixp1_iy)-vx(iz_ix_iy)) +c2x*(vx(iz_ixp2_iy)-vx(iz_ixm1_iy))
                dvy_dy_= c1y*(vy(iz_ix_iyp1)-vy(iz_ix_iy)) +c2y*(vy(iz_ix_iyp2)-vy(iz_ix_iym1))
                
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
    
    !FDTD_field_backward 6+1 arrays
    subroutine fd2d_bwd_AC(vz,vx,p,           &
                            dvz_dz,dvx_dx,    &
                            kpa,              &
                            bloom,dt)
        real,dimension(*) :: vz,vx,p
        real,dimension(*) :: dvz_dz,dvx_dx
        real,dimension(*) :: kpa
        real,dimension(4) :: bloom

        ifz=bloom(1)+1
        ilz=bloom(2)-2
        ifx=bloom(3)+1
        ilx=bloom(4)-2
        if(m%is_freesurface) ifz=max(ifz,1)
        
        nz=cb%nz
        nx=cb%nx
        
        dvz_dz_=0.;dvx_dx_=0.
        
        !$omp parallel default (shared)&
        !$omp private(iz,ix,i,&
        !$omp         izm1_ix,iz_ix,izp1_ix,izp2_ix,&
        !$omp         iz_ixm1,iz_ixp1,iz_ixp2,&
        !$omp         dvz_dz_,dvx_dx_)
        !$omp do schedule(dynamic)
        do ix=ifx,ilx
        
            !dir$ simd
            do iz=ifz,ilz
            
                i=(iz-cb%ifz)+(ix-cb%ifx)*nz+1
                
                izm1_ix=i-1  !iz-1,ix
                iz_ix  =i    !iz,ix
                izp1_ix=i+1  !iz+1,ix
                izp2_ix=i+2  !iz+2,ix
                
                iz_ixm1=i  -nz  !iz,ix-1
                iz_ixp1=i  +nz  !iz,ix+1
                iz_ixp2=i  +2*nz !iz,ix+2
                
                dvz_dz_= c1z*(vz(izp1_ix)-vz(iz_ix))  +c2z*(vz(izp2_ix)-vz(izm1_ix))
                dvx_dx_= c1x*(vx(iz_ixp1)-vx(iz_ix))  +c2x*(vx(iz_ixp2)-vx(iz_ixm1))
                
                !cpml
                dvz_dz(iz_ix)=cpml%b_z(iz)*dvz_dz(iz_ix)+cpml%a_z(iz)*dvz_dz_
                dvx_dx(iz_ix)=cpml%b_x(ix)*dvx_dx(iz_ix)+cpml%a_x(ix)*dvx_dx_

                dvz_dz_=dvz_dz_*cpml%kpa_z(iz) + dvz_dz(iz_ix)
                dvx_dx_=dvx_dx_*cpml%kpa_x(ix) + dvx_dx(iz_ix)
                
                !pressure
                p(iz_ix) = p(iz_ix) + dt * kpa(iz_ix)*(dvz_dz_+dvx_dx_)
                
            enddo
            
        enddo
        !$omp enddo 
        !$omp end parallel
        
    end subroutine
    
    !FDTD_field_forward 11+1 arrays
    subroutine fd2d_fwd_PSV(vz,vx,szz,sxx,szx,              &
                            dszz_dz,dsxx_dx,dszx_dz,dszx_dx,&
                            buoz,buox,                      &
                            bloom,dt)
        real,dimension(*) :: vz,vx,szz,sxx,szx
        real,dimension(*) :: dszz_dz,dsxx_dx,dszx_dz,dszx_dx
        real,dimension(*) :: buoz,buox
        real,dimension(4) :: bloom
        
        ifz=bloom(1)+2
        ilz=bloom(2)-2  !-1
        ifx=bloom(3)+2
        ilx=bloom(4)-2  !-1
        if(m%is_freesurface) ifz=max(ifz,1)
        
        nz=cb%nz
        nx=cb%nx
        
        dszz_dz_=0.; dsxx_dx_=0.; dszx_dz_=0.; dszx_dx_=0.

        !$omp parallel default (shared)&
        !$omp private(iz,ix,i,&
        !$omp         izm2_ix,izm1_ix,iz_ix,izp1_ix,&
        !$omp         iz_ixm2,iz_ixm1,iz_ixp1,&
        !$omp         dszz_dz_,dsxx_dx_,dszx_dz_,dszx_dx_)
        !$omp do schedule(dynamic)
        do ix=ifx,ilx

            !dir$ simd
            do iz=ifz,ilz

                i=(iz-cb%ifz)+(ix-cb%ifx)*nz+1
                
                izm2_ix=i-2  !iz-2,ix
                izm1_ix=i-1  !iz-1,ix
                iz_ix  =i    !iz,ix
                izp1_ix=i+1  !iz+1,ix
                izp2_ix=i+2  !iz+2,ix
                
                iz_ixm2=i  -2*nz  !iz,ix-2
                iz_ixm1=i    -nz  !iz,ix-1
                iz_ixp1=i    +nz  !iz,ix+1
                iz_ixp2=i  +2*nz  !iz,ix+2
                

                dszz_dz_= c1z*(szz(iz_ix)-szz(izm1_ix)) +c2z*(szz(izp1_ix)-szz(izm2_ix))
                dsxx_dx_= c1x*(sxx(iz_ix)-sxx(iz_ixm1)) +c2x*(sxx(iz_ixp1)-sxx(iz_ixm2))

                dszx_dz_= c1z*(szx(izp1_ix)-szx(iz_ix)) +c2z*(szx(izp2_ix)-szx(izm1_ix))
                dszx_dx_= c1x*(szx(iz_ixp1)-szx(iz_ix)) +c2x*(szx(iz_ixp2)-szx(iz_ixm1))
                                
                !cpml
                dszz_dz(i)= cpml%b_z_half(iz)*dszz_dz(i) + cpml%a_z_half(iz)*dszz_dz_
                dsxx_dx(i)= cpml%b_x_half(ix)*dsxx_dx(i) + cpml%a_x_half(ix)*dsxx_dx_
                dszx_dz(i)= cpml%b_z(iz)     *dszx_dz(i) + cpml%a_z(iz)     *dszx_dz_
                dszx_dx(i)= cpml%b_x(ix)     *dszx_dx(i) + cpml%a_x(ix)     *dszx_dx_

                dszz_dz_=dszz_dz_*cpml%kpa_z_half(iz) + dszz_dz(i)
                dsxx_dx_=dsxx_dx_*cpml%kpa_x_half(ix) + dsxx_dx(i)  !kappa's should have been inversed in m_computebox.f90
                dszx_dz_=dszx_dz_*cpml%kpa_z(iz)      + dszx_dz(i)
                dszx_dx_=dszx_dx_*cpml%kpa_x(ix)      + dszx_dx(i)
                
                !velocity
                vz(i)=vz(i) + dt*buoz(i)*(dszz_dz_+dszx_dx_)
                vx(i)=vx(i) + dt*buox(i)*(dszx_dz_+dsxx_dx_)

            enddo
            
        enddo
        !$omp end do
        !$omp end parallel
        
    end subroutine
    
    !FDTD_field_backward 12+1 arrays
    subroutine fd2d_bwd_PSV(vz,vx,szz,sxx,szx,          &
                            dvz_dz,dvx_dx,dvz_dx,dvx_dz,&
                            kpa,lda,mu,                 &
                            bloom,dt)
        real,dimension(*) :: vz,vx,szz,sxx,szx
        real,dimension(*) :: dvz_dz,dvx_dx,dvz_dx,dvx_dz
        real,dimension(*) :: kpa,lda,mu
        real,dimension(4) :: bloom
        
        ifz=bloom(1)+2  !1
        ilz=bloom(2)-2
        ifx=bloom(3)+2  !1
        ilx=bloom(4)-2
        if(m%is_freesurface) ifz=max(ifz,2)
        
        nz=cb%nz
        nx=cb%nx
        
        dvz_dz_=0.
        dvx_dx_=0.
        dvz_dx_=0.
        dvx_dz_=0.
        
        !$omp parallel default (shared)&
        !$omp private(iz,ix,i,&
        !$omp         izm2_ix,izm1_ix,iz_ix,izp1_ix,izp2_ix,&
        !$omp         iz_ixm2,iz_ixm1,iz_ixp1,iz_ixp2,&
        !$omp         dvz_dz_,dvx_dx_,dvz_dx_,dvx_dz_)
        !$omp do schedule(dynamic)
        do ix=ifx,ilx
        
            !dir$ simd
            do iz=ifz,ilz
            
                i=(iz-cb%ifz)+(ix-cb%ifx)*nz+1
                
                izm2_ix=i-2  !iz-2,ix
                izm1_ix=i-1  !iz-1,ix
                iz_ix  =i    !iz,ix
                izp1_ix=i+1  !iz+1,ix
                izp2_ix=i+2  !iz+2,ix
                
                iz_ixm2=i  -2*nz !iz,ix-2
                iz_ixm1=i    -nz !iz,ix-1
                iz_ixp1=i    +nz !iz,ix+1
                iz_ixp2=i  +2*nz !iz,ix+2
                

                dvz_dz_= c1z*(vz(izp1_ix)-vz(iz_ix))  +c2z*(vz(izp2_ix)-vz(izm1_ix))
                dvx_dx_= c1x*(vx(iz_ixp1)-vx(iz_ix))  +c2x*(vx(iz_ixp2)-vx(iz_ixm1))
                
                !cpml
                dvz_dz(i)=cpml%b_z(iz)*dvz_dz(i)+cpml%a_z(iz)*dvz_dz_
                dvx_dx(i)=cpml%b_x(ix)*dvx_dx(i)+cpml%a_x(ix)*dvx_dx_

                dvz_dz_=dvz_dz_*cpml%kpa_z(iz) + dvz_dz(iz_ix)
                dvx_dx_=dvx_dx_*cpml%kpa_x(ix) + dvx_dx(iz_ix)
                
                !normal stresses
                szz(i) = szz(i) + dt * (kpa(i)*dvz_dz_ + lda(i)*dvx_dx_)
                sxx(i) = sxx(i) + dt * (lda(i)*dvz_dz_ + kpa(i)*dvx_dx_)


                dvz_dx_= c1x*(vz(iz_ix)-vz(iz_ixm1))  +c2x*(vz(iz_ixp1)-vz(iz_ixm2))
                dvx_dz_= c1z*(vx(iz_ix)-vx(izm1_ix))  +c2z*(vx(izp1_ix)-vx(izm2_ix))

                !cpml
                dvz_dx(i)=cpml%b_x_half(ix)*dvz_dx(i)+cpml%a_x_half(ix)*dvz_dx_
                dvx_dz(i)=cpml%b_z_half(iz)*dvx_dz(i)+cpml%a_z_half(iz)*dvx_dz_

                dvz_dx_=dvz_dx_*cpml%kpa_x_half(ix) + dvz_dx(i)
                dvx_dz_=dvx_dz_*cpml%kpa_z_half(iz) + dvx_dz(i)

                !shear stress
                szx(i) = szx(i) + dt * mu(i)*(dvz_dx_+dvx_dz_)
                
            enddo
            
        enddo
        !$omp enddo 
        !$omp end parallel
        
    end subroutine
    
    !FDTD_field_forward 14+1 arrays
    subroutine fd2d_fwd_DAS(pz,px,ez,ex,es,                           &
                            dez_dz,dex_dx,dex_dz,dez_dx,des_dz,des_dx,&
                            kpa,lda,mu,&
                            bloom,dt)
        real,dimension(*) :: pz,px,ez,ex,es
        real,dimension(*) :: dez_dz,dex_dx,dex_dz,dez_dx,des_dz,des_dx
        real,dimension(*) :: kpa,lda,mu

        real,dimension(4) :: bloom
        
        ifz=bloom(1)+2
        ilz=bloom(2)-2  !-1
        ifx=bloom(3)+2
        ilx=bloom(4)-2  !-1
        if(m%is_freesurface) ifz=max(ifz,1)
        
        nz=cb%nz
        nx=cb%nx
        
        dez_dz_=0.; dex_dx_=0.; dex_dz_=0.; dez_dx_=0.; des_dz_=0.; des_dx_=0.

        !$omp parallel default (shared)&
        !$omp private(iz,ix,i,&
        !$omp         izm2_ix,izm1_ix,iz_ix,izp1_ix,izp2_ix,&
        !$omp         iz_ixm2,iz_ixm1,iz_ixp1,iz_ixp2,&
        !$omp         dez_dz_,dex_dx_,dex_dz_,dez_dx_,des_dz_,des_dx_)
        !$omp do schedule(dynamic)
        do ix=ifx,ilx

            !dir$ simd
            do iz=ifz,ilz

                i=(iz-cb%ifz)+(ix-cb%ifx)*nz+1
                
                izm2_ix=i-2  !iz-2,ix
                izm1_ix=i-1  !iz-1,ix
                iz_ix  =i    !iz,ix
                izp1_ix=i+1  !iz+1,ix
                izp2_ix=i+2  !iz+2,ix
                
                iz_ixm2=i  -2*nz  !iz,ix-2
                iz_ixm1=i    -nz  !iz,ix-1
                iz_ixp1=i    +nz  !iz,ix+1
                iz_ixp2=i  +2*nz  !iz,ix+2

                dez_dz_= c1z*(ldap2mu(iz_ix)*ez(iz_ix)-ldap2mu(izm1_ix)*ez(izm1_ix)) +c2z*(ldap2mu(izp1_ix)*ez(izp1_ix)-ldap2mu(izm2_ix)*ez(izm2_ix))
                dex_dx_= c1x*(ldap2mu(iz_ix)*ex(iz_ix)-ldap2mu(iz_ixm1)*ex(iz_ixm1)) +c2x*(ldap2mu(iz_ixp1)*ex(iz_ixp1)-ldap2mu(iz_ixm2)*ex(iz_ixm2))

                dex_dz_= c1z*(lda(iz_ix)*ex(iz_ix)-lda(izm1_ix)*ex(izm1_ix)) +c2z*(lda(izp1_ix)*ex(izp1_ix)-lda(izm2_ix)*ex(izm2_ix))
                dez_dx_= c1x*(lda(iz_ix)*ez(iz_ix)-lda(iz_ixm1)*ez(iz_ixm1)) +c2x*(lda(iz_ixp1)*ez(iz_ixp1)-lda(iz_ixm2)*ez(iz_ixm2))

                des_dz_= c1z*(mu(izp1_ix)*es(izp1_ix)-mu(iz_ix)*es(iz_ix)) +c2z*(mu(izp2_ix)*es(izp2_ix)-mu(izm1_ix)*es(izm1_ix))
                des_dx_= c1x*(mu(iz_ixp1)*es(iz_ixp1)-mu(iz_ix)*es(iz_ix)) +c2x*(mu(iz_ixp2)*es(iz_ixp2)-mu(iz_ixm1)*es(iz_ixm1))
                                
                !cpml
                dez_dz(i)= cpml%b_z_half(iz)*dez_dz(i) + cpml%a_z_half(iz)*dez_dz_
                dex_dx(i)= cpml%b_x_half(ix)*dex_dx(i) + cpml%a_x_half(ix)*dex_dx_
                dex_dz(i)= cpml%b_z_half(iz)*dex_dz(i) + cpml%a_z_half(iz)*dex_dz_
                dez_dx(i)= cpml%b_x_half(ix)*dez_dx(i) + cpml%a_x_half(ix)*dez_dx_
                des_dz(i)= cpml%b_z(iz)     *des_dz(i) + cpml%a_z(iz)     *des_dz_
                des_dx(i)= cpml%b_x(ix)     *des_dx(i) + cpml%a_x(ix)     *des_dx_

                dez_dz_=dez_dz_*cpml%kpa_z_half(iz) + dez_dz(i)
                dex_dx_=dex_dx_*cpml%kpa_x_half(ix) + dex_dx(i)  !kappa's should have been inversed in m_computebox.f90
                dex_dz_=dex_dz_*cpml%kpa_z_half(iz) + dex_dz(i)
                dez_dx_=dez_dx_*cpml%kpa_x_half(ix) + dez_dx(i)
                des_dz_=des_dz_*cpml%kpa_z(iz)      + des_dz(i)
                des_dx_=des_dx_*cpml%kpa_x(ix)      + des_dx(i)
                
                !momenta
                pz(i)=pz(i) + dt*(dez_dz_+dex_dz_+des_dx_)
                px(i)=px(i) + dt*(dez_dx_+dex_dx_+des_dz_)

            enddo
            
        enddo
        !$omp end do
        !$omp end parallel
        
    end subroutine
    
    !FDTD_field_backward 11+1 arrays
    subroutine fd2d_bwd_DAS(pz,px,ez,ex,es,             &
                            dpz_dz,dpx_dx,dpz_dx,dpx_dz,&
                            buoz,buox,                  &
                            bloom,dt)
        real,dimension(*) :: pz,px,ez,ex,es
        real,dimension(*) :: dpz_dz,dpx_dx,dpz_dx,dpx_dz
        real,dimension(*) :: buoz,buox
        real,dimension(4) :: bloom
        
        ifz=bloom(1)+2  !1
        ilz=bloom(2)-2
        ifx=bloom(3)+2  !1
        ilx=bloom(4)-2
        if(m%is_freesurface) ifz=max(ifz,2)
        
        nz=cb%nz
        nx=cb%nx
        
        dpz_dz_=0.
        dpx_dx_=0.
        dpz_dx_=0.
        dpx_dz_=0.
        
        !$omp parallel default (shared)&
        !$omp private(iz,ix,i,&
        !$omp         izm2_ix,izm1_ix,iz_ix,izp1_ix,izp2_ix,&
        !$omp         iz_ixm2,iz_ixm1,iz_ixp1,iz_ixp2,&
        !$omp         dpz_dz_,dpx_dx_,dpz_dx_,dpx_dz_)
        !$omp do schedule(dynamic)
        do ix=ifx,ilx
        
            !dir$ simd
            do iz=ifz,ilz
            
                i=(iz-cb%ifz)+(ix-cb%ifx)*nz+1
                
                izm2_ix=i-2  !iz-2,ix
                izm1_ix=i-1  !iz-1,ix
                iz_ix  =i    !iz,ix
                izp1_ix=i+1  !iz+1,ix
                izp2_ix=i+2  !iz+2,ix
                
                iz_ixm2=i  -2*nz !iz,ix-2
                iz_ixm1=i    -nz !iz,ix-1
                iz_ixp1=i    +nz !iz,ix+1
                iz_ixp2=i  +2*nz !iz,ix+2
                

                dpz_dz_= c1z*(buoz(izp1_ix)*pz(izp1_ix)-buoz(iz_ix)*pz(iz_ix))  +c2z*(buoz(izp2_ix)*pz(izp2_ix)-buoz(izm1_ix)*pz(izm1_ix))
                dpx_dx_= c1x*(buox(iz_ixp1)*px(iz_ixp1)-buox(iz_ix)*px(iz_ix))  +c2x*(buox(iz_ixp2)*px(iz_ixp2)-buox(iz_ixm1)*px(iz_ixm1))
                
                !cpml
                dpz_dz(i)=cpml%b_z(iz)*dpz_dz(i)+cpml%a_z(iz)*dpz_dz_
                dpx_dx(i)=cpml%b_x(ix)*dpx_dx(i)+cpml%a_x(ix)*dpx_dx_

                dpz_dz_=dpz_dz_*cpml%kpa_z(iz) + dpz_dz(iz_ix)
                dpx_dx_=dpx_dx_*cpml%kpa_x(ix) + dpx_dx(iz_ix)
                
                !normal strains
                ez(i) = ez(i) + dt * dpz_dz_
                ex(i) = ex(i) + dt * dpx_dx_

                dpz_dx_= c1x*(buoz(iz_ix)*pz(iz_ix)-buoz(iz_ixm1)*pz(iz_ixm1))  +c2x*(buoz(iz_ixp1)*pz(iz_ixp1)-buoz(iz_ixm2)*pz(iz_ixm2))
                dpx_dz_= c1z*(buox(iz_ix)*px(iz_ix)-buox(izm1_ix)*px(izm1_ix))  +c2z*(buox(izp1_ix)*px(izp1_ix)-buox(izm2_ix)*px(izm2_ix))

                !cpml
                dpz_dx(i)=cpml%b_x_half(ix)*dpz_dx(i)+cpml%a_x_half(ix)*dpz_dx_
                dpx_dz(i)=cpml%b_z_half(iz)*dpx_dz(i)+cpml%a_z_half(iz)*dpx_dz_

                dpz_dx_=dpz_dx_*cpml%kpa_x_half(ix) + dpz_dx(i)
                dpx_dz_=dpx_dz_*cpml%kpa_z_half(iz) + dpx_dz(i)

                !shear stress
                es(i) = es(i) + dt * (dpz_dx_+dpx_dz_)
                
            enddo
            
        enddo
        !$omp enddo 
        !$omp end parallel

    end subroutine

    !FDTD_field_laplacian 11+1 arrays
    subroutine fd3d_laplacian(p,dp_dz,dp_dx,dp_dy,&
                            dpzz_dz,dpxx_dx,dpyy_dy&
                            lap,&
                            buoz,buox,buoy,&
                            bloom)
        real,dimension(*) :: p,dp_dz,dp_dx,dp_dy
        real,dimension(*) :: dpzz_dz,dpxx_dx,dpyy_dy
        real,dimension(*) :: lap
        real,dimension(*) :: buoz,buox,buoy
        real,dimension(6) :: bloom

        real,dimension(:),allocatable :: pzz,pxx,pyy
        call alloc(pzz,cb%n)
        call alloc(pxx,cb%n)
        call alloc(pyy,cb%n)
        
        ifz=bloom(1)
        ilz=bloom(2)
        ifx=bloom(3)
        ilx=bloom(4)
        ify=bloom(5)
        ily=bloom(6)
        if(m%is_freesurface) ifz=max(ifz,1)

        nz=cb%nz
        nx=cb%nx
        ny=cb%ny
        
        !flux: b∇u ~= ( bz*∂zᵇp , bx*∂ₓᵇp , by*∂yᵇp )
        !$omp parallel default (shared)&
        !$omp private(iz,ix,iy,i,&
        !$omp         izm2_ix_iy,izm1_ix_iy,iz_ix_iy,izp1_ix_iy,&
        !$omp         iz_ixm2_iy,iz_ixm1_iy,iz_ixp1_iy,&
        !$omp         iz_ix_iym2,iz_ix_iym1,iz_ix_iyp1,&
        !$omp         dp_dz_,dp_dx_,dp_dy_)
        !$omp do schedule(dynamic)
        do iy = ify+2,ily-1
        do ix = ifx+2,ilx-1
            !dir$ simd
            do iz = ifz+2,ilz-1

                i=(iz-cb%ifz)+(ix-cb%ifx)*nz+(iy-cb%ify)*nz*nx+1

                izm2_ix_iy=i-2  !iz-2,ix
                izm1_ix_iy=i-1  !iz-1,ix
                iz_ix_iy  =i    !iz,ix
                izp1_ix_iy=i+1  !iz+1,ix
                
                iz_ixm2_iy=i  -2*nz !iz,ix-2
                iz_ixm1_iy=i  -nz  !iz,ix-1
                iz_ixp1_iy=i  +nz  !iz,ix+1
                
                iz_ix_iym2=i  -2*nz*nx  !iz,ix,iy-2
                iz_ix_iym1=i    -nz*nx  !iz,ix,iy-1
                iz_ix_iyp1=i    +nz*nx  !iz,ix,iy+1
                
                dp_dz_ = c1z*(p(iz_ix_iy) - p(izm1_ix_iy)) +c2z*(p(izp1_ix_iy)-p(izm2_ix_iy))
                dp_dx_ = c1x*(p(iz_ix_iy) - p(iz_ixm1_iy)) +c2x*(p(iz_ixp1_iy)-p(iz_ixm2_iy))
                dp_dy_ = c1y*(p(iz_ix_iy) - p(iz_ix_iym1)) +c2y*(p(iz_ix_iyp1)-p(iz_ix_iym2))

                dp_dz(iz_ix_iy) = cpml%b_z_half(iz)*dp_dz(iz_ix_iy) + cpml%a_z_half(iz)*dp_dz_
                dp_dx(iz_ix_iy) = cpml%b_x_half(ix)*dp_dx(iz_ix_iy) + cpml%a_x_half(ix)*dp_dx_
                dp_dy(iz_ix_iy) = cpml%b_y_half(iy)*dp_dy(iz_ix_iy) + cpml%a_y_half(iy)*dp_dy_

                dp_dz_ = dp_dz_/cpml%kpa_z_half(iz) + dp_dz(iz_ix_iy)
                dp_dx_ = dp_dx_/cpml%kpa_x_half(ix) + dp_dx(iz_ix_iy)
                dp_dy_ = dp_dy_/cpml%kpa_y_half(iy) + dp_dy(iz_ix_iy)

                pzz(iz_ix_iy) = buoz(iz_ix_iy)*dp_dz_
                pxx(iz_ix_iy) = buox(iz_ix_iy)*dp_dx_
                pyy(iz_ix_iy) = buoy(iz_ix_iy)*dp_dy_

            enddo
        enddo
        enddo
        !$omp end do
        !$omp end parallel
        
        !laplacian: ∇·b∇u ~= ∂zᶠ(bz*∂zᵇp) + ∂ₓᶠ(bx*∂ₓᵇp) + ∂yᶠ(by*∂yᵇp)
        !$omp parallel default (shared)&
        !$omp private(iz,ix,iyi,&
        !$omp         izm1_ix_iy,iz_ix_iy,izp1_ix_iy,izp2_ix_iy,&
        !$omp         iz_ixm1_iy,iz_ixp1_iy,iz_ixp2_iy,&
        !$omp         iz_ix_iym1,iz_ix_iyp1,iz_ix_iyp2,&
        !$omp         dpzz_dz_,dpxx_dx_,dpyy_dy_)
        !$omp do schedule(dynamic)
        do iy = ify+1,ily-2
        do ix = ifx+1,ilx-2
            !dir$ simd
            do iz = ifz+1,ilz-2

                i=(iz-cb%ifz)+(ix-cb%ifx)*nz+(iy-cb%ify)*nz*nx+1

                izm1_ix_iy=i-1  !iz-1,ix
                iz_ix_iy  =i    !iz,ix
                izp1_ix_iy=i+1  !iz+1,ix
                izp2_ix_iy=i+2  !iz+2,ix
                
                iz_ixm1_iy=i  -nz  !iz,ix-1
                iz_ixp1_iy=i  +nz  !iz,ix+1
                iz_ixp2_iy=i  +2*nz !iz,ix+2
                
                iz_ix_iym1=i    -nz*nx  !iz,ix,iy-1
                iz_ix_iyp1=i    +nz*nx  !iz,ix,iy+1
                iz_ix_iyp2=i  +2*nz*nx  !iz,ix,iy+2
                
                dpzz_dz_ = c1z*(pzz(izp1_ix_iy) - pzz(iz_ix_iy))  +c2z*(pzz(izp2_ix_iy) - pzz(izm1_ix_iy))
                dpxx_dx_ = c1x*(pxx(iz_ixp1_iy) - pxx(iz_ix_iy))  +c2x*(pxx(iz_ixp2_iy) - pxx(iz_ixm1_iy))
                dpyy_dy_ = c1y*(pyy(iz_ix_iyp1) - pyy(iz_ix_iy))  +c2y*(pyy(iz_ix_iyp2) - pyy(iz_ix_iym1))

                dpzz_dz(iz_ix_iy) = cpml%b_z(iz)*dpzz_dz(iz_ix_iy) + cpml%a_z(iz)*dpzz_dz_
                dpxx_dx(iz_ix_iy) = cpml%b_x(ix)*dpxx_dx(iz_ix_iy) + cpml%a_x(ix)*dpxx_dx_
                dpyy_dy(iz_ix_iy) = cpml%b_y(ix)*dpyy_dy(iz_ix_iy) + cpml%a_y(ix)*dpyy_dy_

                dpzz_dz_ = dpzz_dz_/cpml%kpa_z(iz) + dpzz_dz(iz_ix_iy)
                dpxx_dx_ = dpxx_dx_/cpml%kpa_x(ix) + dpxx_dx(iz_ix_iy)
                dpyy_dx_ = dpyy_dy_/cpml%kpa_y(ix) + dpyy_dy(iz_ix_iy)

                lap(iz_ix) = dpzz_dz_ + dpxx_dx_ + dpyy_dy_

            enddo
        enddo
        enddo
        !$omp end do
        !$omp end parallel

    end subroutine

    !FDTD_field_laplacian 8+1 arrays
    subroutine fd2d_laplacian(p,dp_dz,dp_dx,&
                            dpzz_dz,dpxx_dx,&
                            lap,&
                            buoz,buox,&
                            bloom)
        real,dimension(*) :: p,dp_dz,dp_dx
        real,dimension(*) :: dpzz_dz,dpxx_dx
        real,dimension(*) :: lap
        real,dimension(*) :: buoz,buox
        real,dimension(4) :: bloom

        real,dimension(:),allocatable :: pzz,pxx
        call alloc(pzz,cb%n)
        call alloc(pxx,cb%n)
        
        ifz=bloom(1)
        ilz=bloom(2)
        ifx=bloom(3)
        ilx=bloom(4)
        if(m%is_freesurface) ifz=max(ifz,1)

        nz=cb%nz
        nx=cb%nx
        
        !flux: b∇u ~= ( bz*∂zᵇp , bx*∂ₓᵇp )
        !$omp parallel default (shared)&
        !$omp private(iz,ix,i,&
        !$omp         izm2_ix,izm1_ix,iz_ix,izp1_ix,&
        !$omp         iz_ixm2,iz_ixm1,iz_ixp1,&
        !$omp         dp_dz_,dp_dx_)
        !$omp do schedule(dynamic)
        do ix = ifx+2,ilx-1
            !dir$ simd
            do iz = ifz+2,ilz-1

                i=(iz-cb%ifz)+(ix-cb%ifx)*cb%nz+1

                izm2_ix=i-2  !iz-2,ix
                izm1_ix=i-1  !iz-1,ix
                iz_ix  =i    !iz,ix
                izp1_ix=i+1  !iz+1,ix
                
                iz_ixm2=i  -2*nz !iz,ix-2
                iz_ixm1=i  -nz  !iz,ix-1
                iz_ixp1=i  +nz  !iz,ix+1

                dp_dz_ = c1z*(p(iz_ix) - p(izm1_ix)) +c2z*(p(izp1_ix)-p(izm2_ix))
                dp_dx_ = c1x*(p(iz_ix) - p(iz_ixm1)) +c2x*(p(iz_ixp1)-p(iz_ixm2))

                dp_dz(iz_ix) = cpml%b_z_half(iz)*dp_dz(iz_ix) + cpml%a_z_half(iz)*dp_dz_
                dp_dx(iz_ix) = cpml%b_x_half(ix)*dp_dx(iz_ix) + cpml%a_x_half(ix)*dp_dx_

                dp_dz_ = dp_dz_/cpml%kpa_z_half(iz) + dp_dz(iz_ix)
                dp_dx_ = dp_dx_/cpml%kpa_x_half(ix) + dp_dx(iz_ix)

                pzz(iz_ix) = buoz(iz_ix)*dp_dz_
                pxx(iz_ix) = buox(iz_ix)*dp_dx_

            enddo
        enddo
        !$omp end do
        !$omp end parallel
        
        !laplacian: ∇·b∇u ~= ∂zᶠ(bz*∂zᵇp) + ∂ₓᶠ(bx*∂ₓᵇp)
        !$omp parallel default (shared)&
        !$omp private(iz,ix,i,&
        !$omp         izm1_ix,iz_ix,izp1_ix,izp2_ix,&
        !$omp         iz_ixm1,iz_ixp1,iz_ixp2,&
        !$omp         dpzz_dz_,dpxx_dx_)
        !$omp do schedule(dynamic)
        do ix = ifx+1,ilx-2
            !dir$ simd
            do iz = ifz+1,ilz-2

                i=(iz-cb%ifz)+(ix-cb%ifx)*cb%nz+1

                izm1_ix=i-1  !iz-1,ix
                iz_ix  =i    !iz,ix
                izp1_ix=i+1  !iz+1,ix
                izp2_ix=i+2  !iz+2,ix
                
                iz_ixm1=i  -nz  !iz,ix-1
                iz_ixp1=i  +nz  !iz,ix+1
                iz_ixp2=i  +2*nz !iz,ix+2
                
                dpzz_dz_ = c1z*(pzz(izp1_ix) - pzz(iz_ix))  +c2z*(pzz(izp2_ix) - pzz(izm1_ix))
                dpxx_dx_ = c1x*(pxx(iz_ixp1) - pxx(iz_ix))  +c2x*(pxx(iz_ixp2) - pxx(iz_ixm1))

                dpzz_dz(iz_ix) = cpml%b_z(iz)*dpzz_dz(iz_ix) + cpml%a_z(iz)*dpzz_dz_
                dpxx_dx(iz_ix) = cpml%b_x(ix)*dpxx_dx(iz_ix) + cpml%a_x(ix)*dpxx_dx_

                dpzz_dz_ = dpzz_dz_/cpml%kpa_z(iz) + dpzz_dz(iz_ix)
                dpxx_dx_ = dpxx_dx_/cpml%kpa_x(ix) + dpxx_dx(iz_ix)

                lap(iz_ix) = dpzz_dz_ + dpxx_dx_

            enddo
        enddo
        !$omp end do
        !$omp end parallel

    end subroutine

    subroutine fd2d_laplacian_nocpml(p,&
                                    lap,&
                                    buoz,buox,&
                                    ifz,ilz,ifx,ilx)
        real,dimension(*) :: p
        real,dimension(*) :: lap
        real,dimension(*) :: buoz,buox

        real,dimension(:),allocatable :: pzz,pxx
        call alloc(pzz,cb%n)
        call alloc(pxx,cb%n)
        
        ifz=bloom(1)
        ilz=bloom(2)
        ifx=bloom(3)
        ilx=bloom(4)
        if(m%is_freesurface) ifz=max(ifz,1)
        
        nz=cb%nz
        nx=cb%nx
        
        !flux: b∇u ~= ( bz*∂zᵇp , bx*∂ₓᵇp )
        !$omp parallel default (shared)&
        !$omp private(iz,ix,i,&
        !$omp         izm2_ix,izm1_ix,iz_ix,izp1_ix,&
        !$omp         iz_ixm2,iz_ixm1,iz_ixp1,&
        !$omp         dp_dz_,dp_dx_)
        !$omp do schedule(dynamic)
        do ix = ifx+2,ilx-1
            !dir$ simd
            do iz = ifz+2,ilz-1

                i=(iz-cb%ifz)+(ix-cb%ifx)*cb%nz+1

                izm2_ix=i-2  !iz-2,ix
                izm1_ix=i-1  !iz-1,ix
                iz_ix  =i    !iz,ix
                izp1_ix=i+1  !iz+1,ix
                
                iz_ixm2=i  -2*nz !iz,ix-2
                iz_ixm1=i  -nz  !iz,ix-1
                iz_ixp1=i  +nz  !iz,ix+1

                dp_dz_ = c1z*(p(iz_ix) - p(izm1_ix)) +c2z*(p(izp1_ix)-p(izm2_ix))
                dp_dx_ = c1x*(p(iz_ix) - p(iz_ixm1)) +c2x*(p(iz_ixp1)-p(iz_ixm2))

                pzz(iz_ix) = buoz(iz_ix)*dp_dz_
                pxx(iz_ix) = buox(iz_ix)*dp_dx_

            enddo
        enddo
        !$omp end do
        !$omp end parallel
        
        !laplacian: ∇·b∇u ~= ∂zᶠ(bz*∂zᵇp) + ∂ₓᶠ(bx*∂ₓᵇp)
        !$omp parallel default (shared)&
        !$omp private(iz,ix,i,&
        !$omp         izm1_ix,iz_ix,izp1_ix,izp2_ix,&
        !$omp         iz_ixm1,iz_ixp1,iz_ixp2,&
        !$omp         dpzz_dz_,dpxx_dx_)
        !$omp do schedule(dynamic)
        do ix = ifx+1,ilx-2
            !dir$ simd
            do iz = ifz+1,ilz-2

                i=(iz-cb%ifz)+(ix-cb%ifx)*cb%nz+1

                izm1_ix=i-1  !iz-1,ix
                iz_ix  =i    !iz,ix
                izp1_ix=i+1  !iz+1,ix
                izp2_ix=i+2  !iz+2,ix
                
                iz_ixm1=i  -nz  !iz,ix-1
                iz_ixp1=i  +nz  !iz,ix+1
                iz_ixp2=i  +2*nz !iz,ix+2
                
                dpzz_dz_ = c1z*(pzz(izp1_ix) - pzz(iz_ix))  +c2z*(pzz(izp2_ix) - pzz(izm1_ix))
                dpxx_dx_ = c1x*(pxx(iz_ixp1) - pxx(iz_ix))  +c2x*(pxx(iz_ixp2) - pxx(iz_ixm1))

                lap(iz_ix) = dpzz_dz_ + dpxx_dx_

            enddo
        enddo
        !$omp end do
        !$omp end parallel

    end subroutine

    
    !FDTD_correlate_a_times_u 3+1+1 arrays
    subroutine fd3d_a_times_u(rf_p,sf_p,&
                              corr,            &
                              rf_bloom,sf_bloom)
        real,dimension(*) :: rf_p,sf_p
        real,dimension(*) :: corr
        real,dimension(6) :: rf_bloom,sf_bloom
        
        !nonzero only when sf touches rf
        ifz=max(sf_bloom(1),rf_bloom(1),2)
        ilz=min(sf_bloom(2),rf_bloom(2),cb%mz)
        ifx=max(sf_bloom(3),rf_bloom(3),1)
        ilx=min(sf_bloom(4),rf_bloom(4),cb%mx)
        ify=max(sf_bloom(5),rf_bloom(5),1)
        ily=min(sf_bloom(6),rf_bloom(6),cb%my)
        
        !$omp parallel default (shared)&
        !$omp private(iz,ix,iy,i,j)
        !$omp do schedule(dynamic) collapse(2)
        do iy=ify,ily
        do ix=ifx,ilx
        
            !dir$ simd
            do iz=ifz,ilz
                
                i=(iz-cb%ifz)+(ix-cb%ifx)*cb%nz+(iy-cb%ify)*cb%nz*cb%nx+1 !field has boundary layers
                j=(iz-1)     +(ix-1)     *cb%mz+(iy-1)     *cb%mz*cb%mx+1 !grad has no boundary layers
                
                corr(j)=corr(j) + rf_p*sf_p
                
            end do
            
        end do
        end do
        !$omp end do
        !$omp end parallel
        
    end subroutine
    
    !FDTD_correlate_a_times_u 3+1+1 arrays
    subroutine fd2d_a_times_u(rf_p,sf_p,&
                              corr,            &
                              rf_bloom,sf_bloom)
        real,dimension(*) :: rf_p,sf_p
        real,dimension(*) :: corr
        real,dimension(4) :: rf_bloom,sf_bloom
        
        !nonzero only when sf touches rf
        ifz=max(sf_bloom(1),rf_bloom(1),2)
        ilz=min(sf_bloom(2),rf_bloom(2),cb%mz)
        ifx=max(sf_bloom(3),rf_bloom(3),1)
        ilx=min(sf_bloom(4),rf_bloom(4),cb%mx)
        
        !$omp parallel default (shared)&
        !$omp private(iz,ix,i,j)
        !$omp do schedule(dynamic) collapse(2)
        do ix=ifx,ilx
        
            !dir$ simd
            do iz=ifz,ilz
                
                i=(iz-cb%ifz)+(ix-cb%ifx)*cb%nz+1 !field has boundary layers
                j=(iz-1)     +(ix-1)     *cb%mz+1 !grad has no boundary layers
                
                corr(j)=corr(j) + rf_p*sf_p
                
            end do
            
        end do
        end do
        !$omp end do
        !$omp end parallel
        
    end subroutine
    
    !FDTD_correlate_a_dot_u 7+1+1 arrays
    subroutine fd3d_a_dot_u(rf_vz,rf_vx,rf_vy,&
                            sf_vz,sf_vx,sf_vy,&
                            corr,             &
                            rf_bloom,sf_bloom)
        real,dimension(*) :: rf_vz,rf_vx,rf_vy
        real,dimension(*) :: sf_vz,sf_vx,sf_vy
        real,dimension(*) :: corr
        real,dimension(6) :: rf_bloom,sf_bloom
        
        !nonzero only when sf touches rf
        ifz=max(sf_bloom(1),rf_bloom(1),2)
        ilz=min(sf_bloom(2),rf_bloom(2),cb%mz)
        ifx=max(sf_bloom(3),rf_bloom(3),1)
        ilx=min(sf_bloom(4),rf_bloom(4),cb%mx)
        ify=max(sf_bloom(5),rf_bloom(5),1)
        ily=min(sf_bloom(6),rf_bloom(6),cb%my)
        
        !$omp parallel default (shared)&
        !$omp private(iz,ix,iy,i,j)
        !$omp do schedule(dynamic) collapse(2)
        do iy=ify,ily
        do ix=ifx,ilx
        
            !dir$ simd
            do iz=ifz,ilz
            
                i=(iz-cb%ifz)+(ix-cb%ifx)*cb%nz+(iy-cb%ify)*cb%nz*cb%nx+1 !field has boundary layers
                j=(iz-1)     +(ix-1)     *cb%mz+(iy-1)     *cb%mz*cb%mx+1 !grad has no boundary layers
                
                !complete equation with unnecessary terms e.g. sf_p(iz_ix) for better understanding
                !with flag -O, the compiler should automatically detect such possibilities of simplification
                
                corr(j)=corr(j) + rf_vz*sf_vz + rf_vx*sf_vx + rf_vy*sf_vy
                
            enddo
            
        enddo
        enddo
        !$omp end do
        !$omp end parallel
        
    end subroutine
    
    !FDTD_correlate_a_dot_u 5+1+1 arrays
    subroutine fd2d_a_dot_u(rf_vz,rf_vx,&
                            sf_vz,sf_vx,&
                            corr,       &
                            rf_bloom,sf_bloom)
        real,dimension(*) :: rf_vz,rf_vx
        real,dimension(*) :: sf_vz,sf_vx
        real,dimension(*) :: corr
        real,dimension(4) :: rf_bloom,sf_bloom
        
        !nonzero only when sf touches rf
        ifz=max(sf_bloom(1),rf_bloom(1),2)
        ilz=min(sf_bloom(2),rf_bloom(2),cb%mz)
        ifx=max(sf_bloom(3),rf_bloom(3),1)
        ilx=min(sf_bloom(4),rf_bloom(4),cb%mx)
        
        !$omp parallel default (shared)&
        !$omp private(iz,ix,i,j)
        !$omp do schedule(dynamic) collapse(2)
        do ix=ifx,ilx
        
            !dir$ simd
            do iz=ifz,ilz
            
                i=(iz-cb%ifz)+(ix-cb%ifx)*cb%nz+1 !field has boundary layers
                j=(iz-1)     +(ix-1)     *cb%mz+1 !grad has no boundary layers
                
                !complete equation with unnecessary terms e.g. sf_p(iz_ix) for better understanding
                !with flag -O, the compiler should automatically detect such possibilities of simplification
                
                corr(j)=corr(j) + rf_vz*sf_vz + rf_vx*sf_vx
                
            enddo
            
        enddo
        !$omp end do
        !$omp end parallel
        
    end subroutine
    
    !FDTD_correlate_diva_dot_divu 3+1+1 arrays
    subroutine fd3d_diva_dot_divu(rp,sp,&
                                  corr,             &
                                  rf_bloom,sf_bloom)
        real,dimension(*) :: rp,sp
        real,dimension(*) :: corr
        real,dimension(6) :: rf_bloom,sf_bloom
        
        real c1z, c2z, c1x, c2x, c1y, c2y !no confusion with c1z etc defined in the modules

        !nonzero only when sf touches rf
        ifz=max(sf_bloom(1),rf_bloom(1),2)
        ilz=min(sf_bloom(2),rf_bloom(2),cb%mz)
        ifx=max(sf_bloom(3),rf_bloom(3),1)
        ilx=min(sf_bloom(4),rf_bloom(4),cb%mx)
        ify=max(sf_bloom(5),rf_bloom(5),1)
        ily=min(sf_bloom(6),rf_bloom(6),cb%my)
        
        nz=cb%nz
        nx=cb%nx
        ny=cb%ny
        
        c1z=2./3./m%dz; c2z=-1./12./m%dz
        c1x=2./3./m%dx; c2x=-1./12./m%dx
        c1y=2./3./m%dy; c2y=-1./12./m%dy
        
        !$omp parallel default (shared)&
        !$omp private(iz,ix,iy,i,j,&
        !$omp         izm1_ix_iy,izm2_ix_iy,iz_ix_iy,izp1_ix_iy,izp2_ix_iy,&
        !$omp         iz_ixm2_iy,iz_ixm1_iy,         iz_ixp1_iy,iz_ixp2_iy,&
        !$omp         iz_ix_iym2,iz_ix_iym1,         iz_ix_iyp1,iz_ix_iyp2,&
        !$omp         drp_dz,drp_dx,drp_dy,dsp_dz,dsp_dx,dsp_dy)
        !$omp do schedule(dynamic)
        do iy = ify+2,ily-2
        do ix = ifx+2,ilx-2
            !dir$ simd
            do iz = ifz+2,ilz-2

                i=(iz-cb%ifz)+(ix-cb%ifx)*cb%nz+(iy-cb%ify)*cb%nz*cb%nx+1 !field has boundary layers
                j=(iz-1)     +(ix-1)     *cb%mz+(iy-1)     *cb%mz*cb%mx+1 !grad has no boundary layers                
                
                izm2_ix_iy=i-2
                izm1_ix_iy=i-1       !iz-1,ix
                iz_ix_iy  =i
                izp1_ix_iy=i+1       !iz+1,ix
                izp2_ix_iy=i+2
                
                iz_ixm2_iy=i    -2*nz
                iz_ixm1_iy=i    -nz  !iz,ix-1
                iz_ixp1_iy=i    +nz  !iz,ix+1
                iz_ixp2_iy=i    +2*nz

                iz_ix_iym2=i    -2*nz*nx
                iz_ix_iym1=i    -nz*nx  !iz,ix-1
                iz_ix_iyp1=i    +nz*nx  !iz,ix+1
                iz_ix_iyp2=i    +2*nz *nx
                
                drp_dz = c1z*(rp(izp1_ix_iy)-rp(izm1_ix_iy)) +c2z*(rp(izp2_ix_iy)-rp(izm2_ix_iy))
                drp_dx = c1x*(rp(iz_ixp1_iy)-rp(iz_ixm1_iy)) +c2x*(rp(iz_ixp2_iy)-rp(iz_ixm2_iy))
                drp_dy = c1y*(rp(iz_ix_iyp1)-rp(iz_ix_iym1)) +c2y*(rp(iz_ix_iyp2)-rp(iz_ix_iym2))
                
                dsp_dz = c1z*(sp(izp1_ix_iy)-sp(izm1_ix_iy)) +c2z*(sp(izp2_ix_iy)-sp(izm2_ix_iy))
                dsp_dx = c1x*(sp(iz_ixp1_iy)-sp(iz_ixm1_iy)) +c2x*(sp(iz_ixp2_iy)-sp(iz_ixm2_iy))
                dsp_dy = c1y*(sp(iz_ix_iyp1)-sp(iz_ix_iym1)) +c2y*(sp(iz_ix_iyp2)-sp(iz_ix_iym2))
                
                corr(j) = corr(j) + (drp_dz*dsp_dz + drp_dx*dsp_dx + drp_dy*dsp_dy)
            enddo
        enddo
        enddo
        !$omp end do
        !$omp end parallel
        
    end subroutine
    
    !FDTD_correlate_diva_dot_divu 3+1+1 arrays
    subroutine fd2d_diva_dot_divu(rp,sp,&
                                  corr,             &
                                  rf_bloom,sf_bloom)
        real,dimension(*) :: rp,sp
        real,dimension(*) :: corr
        real,dimension(4) :: rf_bloom,sf_bloom
        
        real c1z, c2z, c1x, c2x !no confusion with c1z etc defined in the modules

        !nonzero only when sf touches rf
        ifz=max(sf_bloom(1),rf_bloom(1),2)
        ilz=min(sf_bloom(2),rf_bloom(2),cb%mz)
        ifx=max(sf_bloom(3),rf_bloom(3),1)
        ilx=min(sf_bloom(4),rf_bloom(4),cb%mx)
        
        nz=cb%nz
        nx=cb%nx
        
        c1z=2./3./m%dz; c2z=-1./12./m%dz
        c1x=2./3./m%dx; c2x=-1./12./m%dx
        
        !$omp parallel default (shared)&
        !$omp private(iz,ix,i,j,&
        !$omp         izm1_ix,izm2_ix,iz_ix,izp1_ix,izp2_ix,&
        !$omp         iz_ixm2,iz_ixm1,      iz_ixp1,iz_ixp2,&
        !$omp         drp_dz,drp_dx,dsp_dz,dsp_dx)
        !$omp do schedule(dynamic)
        do ix = ifx+2,ilx-2
            !dir$ simd
            do iz = ifz+2,ilz-2

                i=(iz-cb%ifz)+(ix-cb%ifx)*cb%nz+1 !field has boundary layers
                j=(iz-1)     +(ix-1)     *cb%mz+1 !grad has no boundary layers                
                
                izm2_ix=i-2
                izm1_ix=i-1       !iz-1,ix
                iz_ix  =i
                izp1_ix=i+1       !iz+1,ix
                izp2_ix=i+2
                
                iz_ixm2=i    -2*nz
                iz_ixm1=i    -nz  !iz,ix-1
                iz_ixp1=i    +nz  !iz,ix+1
                iz_ixp2=i    +2*nz
               
                drp_dz = c1z*(rp(izp1_ix)-rp(izm1_ix)) +c2z*(rp(izp2_ix)-rp(izm2_ix))
                drp_dx = c1x*(rp(iz_ixp1)-rp(iz_ixm1)) +c2x*(rp(iz_ixp2)-rp(iz_ixm2))
                
                dsp_dz = c1z*(sp(izp1_ix)-sp(izm1_ix)) +c2z*(sp(izp2_ix)-sp(izm2_ix))
                dsp_dx = c1x*(sp(iz_ixp1)-sp(iz_ixm1)) +c2x*(sp(iz_ixp2)-sp(iz_ixm2))
                
                corr(j) = corr(j) + (drp_dz*dsp_dz + drp_dx*dsp_dx)
            enddo
        enddo
        !$omp end do
        !$omp end parallel
        
    end subroutine
    
    !FDTD_correlate_a_W_u 6+(1+1)x2+1+1 arrays
    subroutine fd2d_a_W3x3_u(rf_szz,rf_sxx,rf_szx,&
                             sf_szz,sf_sxx,sf_szx,&
                             W1,corr1,&
                             W2,corr2,&
                             rf_bloom,sf_bloom)
        real,dimension(*) :: rf_szz,rf_sxx,rf_szx
        real,dimension(*) :: sf_szz,sf_sxx,sf_szx
        real,dimension(9) :: W1, W2
        real,dimension(*) :: corr1,corr2
        real,dimension(4) :: rf_bloom,sf_bloom
        
        !nonzero only when sf touches rf
        ifz=max(sf_bloom(1),rf_bloom(1),2)
        ilz=min(sf_bloom(2),rf_bloom(2),cb%mz)
        ifx=max(sf_bloom(3),rf_bloom(3),1)
        ilx=min(sf_bloom(4),rf_bloom(4),cb%mx)
        
        !$omp parallel default (shared)&
        !$omp private(iz,ix,i,j)
        !$omp do schedule(dynamic) collapse(2)
        do ix=ifx,ilx
        
            !dir$ simd
            do iz=ifz,ilz
            
                i=(iz-cb%ifz)+(ix-cb%ifx)*cb%nz+1 !field has boundary layers
                j=(iz-1)     +(ix-1)     *cb%mz+1 !grad has no boundary layers
                
                !complete equation with unnecessary terms e.g. sf_p(iz_ix) for better understanding
                !with flag -O, the compiler should automatically detect such possibilities of simplification
                
                corr1(j)=corr1(j) + rf_szz*(W1(1)*sf_szz +W1(2)*sf_sxx +W1(3)*sf_szx) &
                                  + rf_sxx*(W1(4)*sf_szz +W1(5)*sf_sxx +W1(6)*sf_szx) &
                                  + rf_szx*(W1(7)*sf_szz +W1(8)*sf_sxx +W1(9)*sf_szx)
                
                corr2(j)=corr2(j) + rf_szz*(W2(1)*sf_szz +W2(2)*sf_sxx +W2(3)*sf_szx) &
                                  + rf_sxx*(W2(4)*sf_szz +W2(5)*sf_sxx +W2(6)*sf_szx) &
                                  + rf_szx*(W2(7)*sf_szz +W2(8)*sf_sxx +W2(9)*sf_szx)
                                  
            enddo
            
        enddo
        !$omp end do
        !$omp end parallel
        
    end subroutine

    !=======================================================================
    !kernels added on top of the reference implementation, one per physics
    !form that the reference does not cover (DAS momentum-strain, DASAC
    !rotation-angle, DAS2nd strain, SH shear-wave, TE Maxwell).
    !=======================================================================

    real function FDTD_deriv_x_fs(u,b,ix) result(d)
        real,dimension(:,:,:) :: u
        real,dimension(:,:),optional :: b
        integer :: ix

        if(present(b)) then
            d = c1x*(b(1,ix+1)*u(1,ix+1,1)-b(1,ix  )*u(1,ix  ,1)) &
              +c2x*(b(1,ix+2)*u(1,ix+2,1)-b(1,ix-1)*u(1,ix-1,1))
        else
            d = c1x*(u(1,ix+1,1)-u(1,ix  ,1)) &
              +c2x*(u(1,ix+2,1)-u(1,ix-1,1))
        endif

    end function

    subroutine fd2d_freesurf_glda_gmu(rf_sxx,sf_vx,         &
                                         grad_lda,grad_mu,    &
                                         ifx,ilx)
        real,dimension(*) :: rf_sxx,sf_vx
        real,dimension(*) :: grad_lda,grad_mu
        
        nz=cb%nz
        
        sf_dvx_dx=0.
        
        !$omp parallel default (shared)&
        !$omp private(iz,ix,i,j,&
        !$omp         iz_ix,iz_ixm1,iz_ixp1,iz_ixp2,&
        !$omp         sf_dvx_dx)
        !$omp do schedule(dynamic)
        do ix=ifx,ilx
        
            !!!dir$ simd
            iz=1
                
                i=(iz-cb%ifz)+(ix-cb%ifx)*cb%nz+1 !field has boundary layers
                j=(iz-1)     +(ix-1)     *cb%mz+1 !corr has no boundary layers       
                
                iz_ix  = i    !iz  ,ix
                iz_ixm1  = i      -nz  !iz  ,ix-1
                iz_ixp1  = i      +nz  !iz  ,ix+1
                iz_ixp2  = i    +2*nz  !iz  ,ix+2

                sf_dvx_dx = c1x*(sf_vx(iz_ixp1)-sf_vx(iz_ix)) +c2x*(sf_vx(iz_ixp2)-sf_vx(iz_ixm1))

                grad_lda(j)=grad_lda(j) + rf_sxx(i)*sf_dvx_dx

                grad_mu(j) =grad_mu(j)  + rf_sxx(i)*sf_dvx_dx
            
        end do
        !$omp end do
        !$omp end parallel

    end subroutine

end
