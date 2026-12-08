!zero stress for free surface boundary condition
!free surface is located at [1,ix,1] level
module m_freesurface
use m_setup
use m_computebox

	contains

	subroutine freesurface_velocity(vz,vx)
		real,dimension(cb%ifz:cb%ilz,cb%ifx:cb%ilx,cb%ify:cb%ily) :: vz,vx

		!Δszz=0 : -(λ+2μ)∂_z vz = λ ∂ₓvx
        !         -(λ+2μ)[1,ix]*(vz[1.5,ix]-vz[0.5,ix])/dz = λ[1,ix]*(vx[1,ix-0.5]-vx[1,ix+0.5])/dx
        !         -(λ+2μ)(1,ix)*(vz(2  ,ix)-vz(1  ,ix))/dz = λ(1,ix)*(vx(1,ix    )-vx(1,ix+1  ))/dx
        !          (λ+2μ)(1,ix)*(vz(1  ,ix)-vz(2  ,ix))/dz = λ(1,ix)*(vx(1,ix    )-vx(1,ix+1  ))/dx
        !Δszx=0 : -∂_z vx = ∂ₓvz
        !         -(vx[2,ix+0.5]-vx[0,ix+0.5])/2dz = ( (vz[0.5,ix]+vz[1.5,ix])/2 - (vz[0.5,ix+1]+vz[1.5,ix+1])/2 )/dx
        !         -(vx(2,ix+1  )-vx(0,ix+1  ))/2dz = ( (vz(1  ,ix)+vz(2  ,ix))/2 - (vz(1  ,ix+1)+vz(2  ,ix+1))/2 )/dx
        !          (vx(0,ix+1  )-vx(2,ix+1  ))/ dz = ( (vz(1  ,ix)+vz(2  ,ix))   -  vz(1  ,ix+1)-vz(2  ,ix+1)    )/dx
        dz_dx = m%dz/m%dx

        do ix=ifx,ilx
            vz(1,ix,1)= vz(2,ix,1) + lda(1,ix)*(vx(1,ix,1)-vx(1,ix+1,1))*dz_dx/kpa(1,ix)
            !f%vx(0,ix,1)= f%vx(2,ix,1) + (f%vz(1,ix,1)+f%vz(2,ix,1)-f%vz(1,ix+1,1)-f%vz(2,ix+1,1))*dz_dx/self%kpa(1,ix) !toy2del says this condition is not needed
        enddo

	end subroutine

	subroutine freesurface_stress(sz,o_ss)
		real,dimension(cb%ifz:cb%ilz,cb%ifx:cb%ilx,cb%ify:cb%ily) :: sz, o_ss
		optional :: o_ss
		
        !so explicit boundary condition: szz(1,ix)=0
        !and antisymmetric mirroring: szx[0.5,ix-0.5]=-szx[1.5,ix-0.5] -> szx(1,ix)=-szx(2,ix)
        f%szz(1,:,1)=0.
        f%szx(1,:,1)=-f%szx(2,:,1)
                
        !image ss
        if(present(o_ss)) o_ss(1:cb%ifz:-1, :,1)= -o_ss(2:2+1-cb%ifz, :,1)

    end subroutine

end