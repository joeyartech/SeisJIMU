!Levandar & Roberttson's stress image method for free surface boundary condition
!free surface is located at [1,ix,1] level
module m_freesurface
use m_setup
use m_computebox

	!FD coef: Fornberg, 1988, Generation of Finite-Difference Formulas on Arbitrary Spaced Grids.
    include 'Fornberg.h'
    coef = fd_hg_1st_O4
    
    real :: c1x
    real :: c2x

	contains

	subroutine freesurface_velocity(vz,vx,o_vy)
		real,dimension(cb%ifz:cb%ilz,cb%ifx:cb%ilx,cb%ify:cb%ily) :: vz,vx,o_vy
		optional :: o_vy

		!Roberttson's 2nd method
		! 	!symmetric mirroring: vz[0.5]=vz[1.5], ie. vz(1,ix,iy)=vz(2,ix,iy) -> p(1,ix,iy)=0.
        !     vz(1,:,:)=vz(2,:,:)

        !Roberttson's 3rd method
        vz(cb%ifz:1,:,:)=0.
        vx(cb%ifz:0,:,:)=0.
        if(present(o_vy)) vy(cb%ifz:0,:,:)=0.

	end subroutine

	subroutine freesurface_stress(lda,kpa,dt,szz,o_sxx,o_vx,o_szx)
		real,dimension(cb%ifz:cb%ilz,cb%ifx:cb%ilx,cb%ify:cb%ily) :: lda,kpa
		real,dimension(cb%ifz:cb%ilz,cb%ifx:cb%ilx,cb%ify:cb%ily) :: szz,o_sxx,o_vx,o_szx
		optional :: o_sxx,o_vx,o_szx

	        !image szz
	        szz( 1,:,1)=0.
	        szz(0:cb%ifz:-1, :,1)=-szz(2:2+0-cb%ifz, :,1)

        if(present(o_sxx)) then
	        !spatial discretization
	        c1x=coef(1)/m%dx
	        c2x=coef(2)/m%dx

        	!not image on sxx
	        ! f%sxx(0:cb%ifz:-1,:,1)=0. !no needed
	        do ix=cb%ifx+1,cb%ilx-2
	            dvx_dx_= c1x*(o_vx(1,ix+1,1)-o_vx(1,ix,1))  +c2x*(o_vx(1,ix+2,1)-o_vx(1,ix-1,1))
	            
	            factor=-lda(1,ix)**2/kpa(1,ix) + kpa(1,ix)
	            o_sxx(1,ix,1)  = o_sxx(1,ix,1) + dt * factor*dvx_dx_
	        enddo
	     endif
        
        if(present(o_szx)) then
	        !image szx
	        o_szx(1:cb%ifz:-1, :,1)=-o_szx(2:2+1-cb%ifz, :,1)
	    endif

    end subroutine

	subroutine freesurface_strain(inv_kop_4mu,kpa,lda,dt,ez,ex,px,es)
		real,dimension(cb%ifz:cb%ilz,cb%ifx:cb%ilx,cb%ify:cb%ily) :: inv_kop_4mu,kpa,lda
		real,dimension(cb%ifz:cb%ilz,cb%ifx:cb%ilx,cb%ify:cb%ily) :: ez,ex,px,es

        !above FS
        nnz=0-(-4)+1 !0-cb%ifz+1
        ez(0:-4:-1,:,1) =inv_kop_4mu(2:1+nnz,:)*( &
            -(kpa(2:1+nnz,:)**2+lda(2:1+nnz,:)**2 ) *ez(2:1+nnz,:,1) &
            -2*lda(2:1+nnz,:)*kpa(2:1+nnz,:)        *ex(2:1+nnz,:,1) &
            )
        ex(0:-4:-1,:,1) =inv_kop_4mu(2:1+nnz,:)*( &
             2*lda(2:1+nnz,:)*kpa(2:1+nnz,:)        *ez(2:1+nnz,:,1) &
            +(kpa(2:1+nnz,:)**2+lda(2:1+nnz,:)**2 ) *ex(2:1+nnz,:,1) &
            )
                        
        !on FS
        do ix=cb%ifx+1,cb%ilx-2
        	dvx_dx_= c1x*(buox(1,ix+1,1)*px(1,ix+1,1)-buox(1,ix,  1)*px(1,ix,  1)) &
        	        +c2x*(buox(1,ix+2,1)*px(1,ix+2,1)-buox(1,ix-1,1)*px(1,ix-1,1))
            
            factor = -lda(1,ix)/kpa(1,ix) !Poisson ratio

            ez(1,ix,1) = ez(1,ix,1) +dt * factor*dvx_dx_
            ex(1,ix,1) = ex(1,ix,1) +dt *        dvx_dx_

        enddo

        !image on szx = μ*es
        ! es(1:-4:-1, :,1)=-es(2:2+1-(-4), :,1)
        es(1:cb%ifz:-1, :,1)=-es(2:2+1-cb%ifz, :,1)

    endif

    end subroutine

end

! elseif (FS_method=='effective_medium') then !Mittet, Cao & Chen. but not yet working       

!     !required for high-ord FD
!     ! f%szx(cb%ifz:1,:,1)=0.
!     ! f%szz(cb%ifz:0,:,1)=0.
!     f%szz( 1,:,1)=0.
!     nnz=0-cb%ifz
!     f%szz(cb%ifz:0, :,1)=-f%szz(2+nnz:2:-1, :,1)
!     nnz=1-cb%ifz
!     f%szx(cb%ifz:1, :,1)=-f%szx(2+nnz:2:-1, :,1)
!     f%sxx(cb%ifz:0,:,1)=0.

!     do ix=ifx,ilx
    
!         dvx_dx_= (f%vx(1,ix+1,1)-f%vx(1,ix,1))/m%dx !c1x*(f%vx(1,ix+1,1)-f%vx(1,ix,1))  +c2x*(f%vx(1,ix+2,1)-f%vx(1,ix-1,1))
!         !dvx_dx_= c1x*(f%vx(1,ix+1,1)-f%vx(1,ix,1))  +c2x*(f%vx(1,ix+2,1)-f%vx(1,ix-1,1))
        
!         !normal stresses
!         f%szz(1,ix,1) = 0.

!         factor=-self%lda(1,ix)**2/self%ldap2mu(1,ix) + self%ldap2mu(1,ix)
!         factor=factor/2.
!         f%sxx(1,ix,1) = f%sxx(1,ix,1) + time_dir*self%dt * factor*dvx_dx_


!         dvz_dx_= (f%vz(2,ix,1)-f%vz(2,ix-1,1))/m%dx
!         !dvz_dx_= c1x*(f%vz(2,ix,1)-f%vz(2,ix-1,1))  +c2x*(f%vz(2,ix+1,1)-f%vz(2,ix-2,1))
!         dvx_dz_= (f%vx(2,ix,1)-f%vx(1,ix  ,1))/m%dz
!         !dvx_dz_= c1z*(f%vx(2,ix,1)-f%vx(1,ix  ,1))  +c2z*(f%vx(3,ix  ,1)-f%vx(0,ix  ,1))
        
!         !shear stress
!         f%szx(2,ix,1) = f%szx(2,ix,1) + time_dir*self%dt * self%mu(2,ix)*(dvz_dx_+dvx_dz_)
            
!     enddo