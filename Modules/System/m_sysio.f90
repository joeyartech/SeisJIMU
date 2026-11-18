module m_sysio
use m_string
use m_mpienv
use m_message
use m_setup

    character(:),allocatable :: dir_in, dir_out

    contains

    subroutine sysio_init
        logical exist

        !input directory
        dir_in=setup%get_str('DIR_IN',o_default='./')

#ifdef gfortran
        inquire(file=dir_in,exist=exist)
#endif
#ifdef ifort
        inquire(directory=dir_in,exist=exist)
#endif

        n=len(dir_in)
        if(dir_in(n:n)/='/') dir_in=dir_in//'/'
        
        if(.not.exist) then !input directory not exist
            call hud('Input directory: '//dir_in//' does NOT exist, reset to ./')
            dir_in='./'
        endif

        call hud('Input directory: '//dir_in)

        deallocate(setup%dir_in); setup%dir_in=dir_in

        !output directory
        dir_out=setup%get_str('DIR_OUT',o_default='./results/')
        n=len(dir_out)
        if(dir_out(n:n)/='/') dir_out=dir_out//'/'

        call execute_command_line('mkdir -p '//dir_out, wait=.true.)
        
        call hud('Output directory:'//dir_out)

    end subroutine

    subroutine sysio_write(file,array,n,o_mode)
        character(*) :: file
        real,dimension(n) :: array
        character(*),optional :: o_mode
        !integer,optional :: o_iproc

        integer :: file_size
        real,dimension(:),allocatable :: tmp_array

        if(present(o_mode)) then
            if(o_mode=='append') then
                !open(12,file=dir_out//file,access='direct',recl=4*n,position='append')
                open(12,file=dir_out//file,access='stream',position='append')
                write(12) array
            endif
            !this way of stacking cannot work properly without MPI_File and file locks..
            ! if(o_mode=='stack') then
            !     inquire(file=dir_out//file,size=file_size)
            !     if(file_size<4*n) then
            !         open(12,file=dir_out//file,access='direct',recl=4*n)
            !         write(12,rec=1) array
            !     else    
            !         open(12,file=dir_out//file,access='direct',recl=4*n)
            !         allocate(tmp_array(n))
            !         read(12,rec=1) tmp_array
            !         tmp_array=tmp_array+array
            !         write(12,rec=1) tmp_array
            !         deallocate(tmp_array)
            !     endif
            ! endif
        else
            open(12,file=dir_out//file,access='direct',recl=4*n)
            write(12,rec=1) array
        endif
        
        close(12)

    end subroutine

    subroutine sysio_read(file,array,n,o_mode,o_iproc)
        character(*) :: file
        real,dimension(n) :: array
        character(*),optional :: o_mode
        integer,optional :: o_iproc

        if(present(o_iproc)) then
            if(mpiworld%iproc==o_iproc) then
                open(12,file=dir_in//file,access='direct',recl=4*n)
            endif
        else
            open(12,file=dir_in//file,access='direct',recl=4*n)
        endif

        read(12,rec=1) array
        close(12)
        
    end subroutine

    subroutine sysio_mv(file_old,file_new,o_wait)
        character(*) :: file_old,file_new
        logical,optional :: o_wait

        if(mpiworld%is_master) then
            call execute_command_line('mv '//dir_out//file_old//' '//dir_out//file_new,wait=either(o_wait,.true.,present(o_wait)))
        endif

    end subroutine

    subroutine sysio_rm(file,o_wait)
        character(*) :: file
        logical,optional :: o_wait

        if(mpiworld%is_master) then
            call execute_command_line('rm -rf '//dir_out//file,wait=either(o_wait,.true.,present(o_wait)))
        endif

    end subroutine

    subroutine sysio_cmd(cmd,o_wait,oif_catch,oif_parallel)
        character(*) :: cmd
        logical,optional :: o_wait, oif_catch, oif_parallel

        call hud('Call '//cmd//' ...')

        if(either(oif_parallel,.false.,present(oif_parallel))) then
                call execute_command_line(cmd,wait=either(o_wait,.true.,present(o_wait)),exitstat=ierr)

                if(present(oif_catch)) then
                if(oif_catch.eqv..true. .and. ierr/=0) then
                    call error('sysio_cmd returned with error!',o_iproc=mpiworld%iproc)
                endif
                endif

        else
            if(mpiworld%is_master) then
                call execute_command_line(cmd,wait=either(o_wait,.true.,present(o_wait)),exitstat=ierr)

                if(present(oif_catch)) then
                if(oif_catch.eqv..true. .and. ierr/=0) then
                    call error('sysio_cmd returned with error!')
                endif
                endif

            endif

        endif

    end subroutine

end
!     
!     
!     subroutine write_mpi_ascii(array,prefix)
!         real,dimension(*) :: array
!         character(*) :: prefix
!         integer :: i
!             
!         if(setup%nshot_out<0) then !all processors write 
!             open(66,file=trim(adjustl(prefix//mpiworld%cproc)),action="write",position='append')
!             write(66,*) "Iter, fcost's",inv%iter, array
!             close(66)
!         else !selected processors write
!             do i=1,setup%nshot_out
!                 if(mpiworld%iproc==setup%ishot_out(i)) then
!                 open(66,file=trim(adjustl(prefix//mpiworld%cproc)),action="write",position='append')
!                 write(66,*) "Iter, fcost's", inv%iter, array
!                 close(66)
!                 end if
!             end do
!         end if
!     end subroutine
!   
!     subroutine write_mpi_binary(array,prefix)
!         real,dimension(*) :: array
!         character(*) :: prefix
!         integer :: i
!         
!         if(setup%nshoto<0) then !all processors write 
!             open(66,file=trim(adjustl(prefix//mpiworld%cproc)),access='direct',recl=4*size(array))
!             write(66,rec=1)array
!             close(66)
!         else !selected processors write
!             do i=1,setup%nshoto
!                 if(mpiworld%iproc==setup%ishoto(i)) then
!                 open(66,file=trim(adjustl(prefix//mpiworld%cproc)),access='direct',recl=4*size(array))
!                 write(66,rec=1)array
!                 close(66)
!                 end if
!             enddo
!         end if
!     end subroutine
!     
!
!     subroutine write_parameters(mode)
!         integer mode, n
!         integer,save :: k=1
!         n=4*m%nx*m%ny*m%nz
!         
!         if(mpi_world%iproc==0) then
!         
!             select case (mode)
!                 case (1) !write during line search
!                     !just for fun
!                     open(42,file='velocity_history',access='direct',recl=n)
!                     write(42,rec=k)m%vp
!                     close(42)
!                     k=k+1
!                     
!                 case (2) !write for new iteration
!                     if(if_par_vp) then
!                         open(42,file='param_vp_inter',access='direct',recl=n)
!                         write(42,rec=iter)m%vp
!                         close(42)
!                     endif
!                     if(if_par_rho) then
!                         open(42,file='param_rho_inter',access='direct',recl=n)
!                         write(42,rec=iter)m%rho
!                         close(42)
!                     endif
!                     if(if_par_ip) then
!                         open(42,file='param_ip_inter',access='direct',recl=n)
!                         write(42,rec=iter)m%vp*m%rho
!                         close(42)
!                     endif
!                     if(if_par_kappa) then
!                         open(42,file='param_kappa_inter',access='direct',recl=n)
!                         write(42,rec=iter)m%vp*m%vp*m%rho
!                         close(42)
!                     endif
!                 
!                 case (3) ! final writing
!                     open(42,file='param_vp_final',access='direct',recl=n)
!                     write(42,rec=1)m%vp
!                     close(42)
!                     open(42,file='param_rho_final',access='direct',recl=n)
!                     write(42,rec=1)m%rho
!                     close(42)
!                     open(42,file='param_ip_final',access='direct',recl=n)
!                     write(42,rec=1)m%vp * m%rho
!                     close(42)
!                 
!             end select
! 
!         end if
!     end subroutine
