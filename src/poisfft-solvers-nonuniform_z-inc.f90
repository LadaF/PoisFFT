    !Periodic in x and y: complex FFT in x and y, tridiagonal solver in z.
    !In the tridiagonal solvers the first row is decoupled for the x-y null
    !mode (lam == 0) with Neumann at both ends in z, the only singular case.
    subroutine PoisFFT_Solver3D_nonuniform_Z_PeriodicXY(D, Phi, RHS)
      type(PoisFFT_Solver3D_nonuniform_Z), intent(inout) :: D
      real(RP), intent(out) :: Phi(:,:,:)
      real(RP), intent(in)  :: RHS(:,:,:)

      call transform_xy(forward=.true.)

      call solve_z

      call transform_xy(forward=.false.)

    contains

      !RHS to D%cwork when forward, D%cwork to Phi normalized when backward
      subroutine transform_xy(forward)
        logical, intent(in) :: forward
        integer :: k
        integer :: tid      !thread id

        if (D%ny==D%gny) then
          !$omp parallel private(tid,k)
          tid = 1
          !$ tid = omp_get_thread_num()+1

          !$omp do
          do k = 1, D%nz
            if (forward) then
              D%Solvers2D(tid)%cwork = RHS(:,:,k)

              call Execute(D%Solvers2D(tid)%forward,D%Solvers2D(tid)%cwork)

              D%cwork(:,:,k) = D%Solvers2D(tid)%cwork
            else
              D%Solvers2D(tid)%cwork = D%cwork(:,:,k)

              call Execute(D%Solvers2D(tid)%backward,D%Solvers2D(tid)%cwork)

              Phi(:,:,k) = real(D%Solvers2D(tid)%cwork, kind=RP) / (D%norm_factor)
            end if
          end do
          !$omp end do
          !$omp end parallel
#ifdef MPI
        else
          !y distributed, the distributed plan executed for each plane
          do k = 1, D%nz
            if (forward) then
              D%Solvers2D(1)%cwork = RHS(:,:,k)

              call Execute_MPI(D%Solvers2D(1)%forward, D%Solvers2D(1)%cwork)

              D%cwork(:,:,k) = D%Solvers2D(1)%cwork
            else
              D%Solvers2D(1)%cwork = D%cwork(:,:,k)

              call Execute_MPI(D%Solvers2D(1)%backward, D%Solvers2D(1)%cwork)

              Phi(:,:,k) = real(D%Solvers2D(1)%cwork, kind=RP) / (D%norm_factor)
            end if
          end do
#endif
        end if
      end subroutine transform_xy

      subroutine solve_z
        integer :: i, j
        real(RP) :: lam

#ifdef MPI
        if (D%Solvers1D(3)%mpi_transpose_needed) then
          call solve_tridiagonal_1d_complex_z_cwork(D%Solvers1D(3), D)
          return
        end if
#endif
        !$omp parallel do private(i,j,lam) collapse(2)
        do j = 1, D%ny
          do i = 1, D%nx
            lam = D%denomx(i) + D%denomy(j) 
            if (lam==0 .and. all(D%BCs(5:6)==PoisFFT_NeumannStag)) then
              call solve_tridiag(D%mat_b(1), 0._RP, lam, D%cwork(i,j,:))
            else          
              call solve_tridiag(D%mat_b(1), D%mat_c(1), lam, D%cwork(i,j,:))
            end if
          end do
        end do      
        !$omp end parallel do
      end subroutine solve_z
    

      subroutine solve_tridiag(b1, c1, lambdas, x)
          real(RP), intent(in) :: b1, c1, lambdas
          complex(CP), intent(inout) :: x(:)
          real(RP) :: cp(D%gnz)
          real(RP) :: m
          integer :: i, n

          n = D%gnz

  ! initialize c-prime
          m = b1 + lambdas
          if (n==1) then
            !a single layer in z, m==0 for the singular x-y null mode
            if (m/=0) then
              x(1) = x(1) / m
            else
              x(1) = 0
            end if
            return
          end if
          x(1) = x(1) / m
          cp(1) = c1 / m
  ! solve for vectors c-prime and x-prime
          do i = 2, n-1
            m = D%mat_b(i) + lambdas - cp(i-1)*D%mat_a(i)
            cp(i) = D%mat_c(i)/m
            x(i) = (x(i)-x(i-1)*D%mat_a(i)) / m
          enddo
          x(n) = (x(n)-x(n-1)*D%mat_a(n)) / &
                 (D%mat_b(n) + lambdas - cp(n-1)*D%mat_a(n))
  ! solve for x from the vectors c-prime and x-prime
          do i = n-1, 1, -1
            x(i) = x(i) - cp(i)*x(i+1)
          end do

      end subroutine solve_tridiag 
    end subroutine PoisFFT_Solver3D_nonuniform_Z_PeriodicXY

  
    !Any other combination in x and y: real-to-real transforms in x and y
    !(the halfcomplex one in a periodic direction), tridiagonal solver in z.
    subroutine PoisFFT_Solver3D_nonuniform_Z_RealXY(D, Phi, RHS)
      type(PoisFFT_Solver3D_nonuniform_Z), intent(inout) :: D
      real(RP), intent(out) :: Phi(:,:,:)
      real(RP), intent(in)  :: RHS(:,:,:)

      call transform_xy(forward=.true.)

      call solve_z

      call transform_xy(forward=.false.)

    contains

      !RHS to Phi when forward, Phi to Phi normalized when backward
      subroutine transform_xy(forward)
        logical, intent(in) :: forward
        integer :: k
        integer :: tid      !thread id

        if (D%ny==D%gny) then
          !$omp parallel private(tid,k)
          tid = 1
          !$ tid = omp_get_thread_num()+1

          !$omp do
          do k = 1, D%nz
            if (forward) then
              D%Solvers2D(tid)%rwork = RHS(:,:,k)

              call Execute(D%Solvers2D(tid)%forward,D%Solvers2D(tid)%rwork)

              Phi(:,:,k) = D%Solvers2D(tid)%rwork
            else
              D%Solvers2D(tid)%rwork = Phi(:,:,k)

              call Execute(D%Solvers2D(tid)%backward,D%Solvers2D(tid)%rwork)

              Phi(:,:,k) = D%Solvers2D(tid)%rwork / (D%norm_factor)
            end if
          end do
          !$omp end do
          !$omp end parallel
#ifdef MPI
        else
          !y distributed, the distributed plan executed for each plane
          do k = 1, D%nz
            if (forward) then
              D%Solvers2D(1)%rwork = RHS(:,:,k)

              call Execute_MPI(D%Solvers2D(1)%forward)

              Phi(:,:,k) = D%Solvers2D(1)%rwork
            else
              D%Solvers2D(1)%rwork = Phi(:,:,k)

              call Execute_MPI(D%Solvers2D(1)%backward)

              Phi(:,:,k) = D%Solvers2D(1)%rwork / (D%norm_factor)
            end if
          end do
#endif
        end if
      end subroutine transform_xy

      subroutine solve_z
        integer :: i, j
        real(RP) :: lam

#ifdef MPI
        if (D%Solvers1D(3)%mpi_transpose_needed) then
          call solve_tridiagonal_1d_real_z(D%Solvers1D(3), D, Phi)
          return
        end if
#endif
        !$omp parallel do private(i,j,lam) collapse(2)
        do j = 1, D%ny
          do i = 1, D%nx
            lam = D%denomx(i) + D%denomy(j)
            if (lam==0 .and. all(D%BCs(5:6)==PoisFFT_NeumannStag)) then
              call solve_tridiag(D%mat_b(1), 0._RP, lam, Phi(i,j,:))
            else          
              call solve_tridiag(D%mat_b(1), D%mat_c(1), lam, Phi(i,j,:))
            end if
          end do
        end do      
        !$omp end parallel do
      end subroutine solve_z
    

      subroutine solve_tridiag(b1, c1, lambdas, x)
          real(RP), intent(in) :: b1, c1, lambdas
          real(RP), intent(inout) :: x(:)
          real(RP) :: cp(D%gnz)
          real(RP) :: m
          integer :: i, n

          n = D%gnz

  ! initialize c-prime
          m = b1 + lambdas
          if (n==1) then
            !a single layer in z, m==0 for the singular x-y null mode
            if (m/=0) then
              x(1) = x(1) / m
            else
              x(1) = 0
            end if
            return
          end if
          x(1) = x(1) / m
          cp(1) = c1 / m
  ! solve for vectors c-prime and x-prime
          do i = 2, n-1
            m = D%mat_b(i) + lambdas - cp(i-1)*D%mat_a(i)
            cp(i) = D%mat_c(i)/m
            x(i) = (x(i)-x(i-1)*D%mat_a(i)) / m
          enddo
          x(n) = (x(n)-x(n-1)*D%mat_a(n)) / &
                 (D%mat_b(n) + lambdas - cp(n-1)*D%mat_a(n))
  ! solve for x from the vectors c-prime and x-prime
          do i = n-1, 1, -1
            x(i) = x(i) - cp(i)*x(i+1)
          end do

      end subroutine solve_tridiag 
    end subroutine PoisFFT_Solver3D_nonuniform_Z_RealXY


    
    


#ifdef MPI
    subroutine solve_tridiagonal_1d_real_z(D1D, D, Phi)
      type(PoisFFT_Solver1D), intent(inout), target :: D1D
      type(PoisFFT_Solver3D_nonuniform_Z), intent(inout), target :: D
      real(RP), intent(inout) :: Phi(:,:,:)
      integer :: nx, ny, nz
      integer :: i,j,k,l, ie
      integer :: glob_i
      integer :: tid
      real(RP) :: lam

      nx = size(Phi, 1)
      ny = size(Phi, 2)
      nz = size(Phi, 3)

#define m D1D%mpi
  
      !$omp parallel private(i,j,k,tid)
      tid = 1
      !$ tid = omp_get_thread_num()+1

      !step1 local transpose
      !$omp do collapse(3)
      do j = 1, ny
        do i = 1, nx
          do k = 1, nz
            m%tmp1(k,j,i) = Phi(i,j,k)
          end do
        end do
      end do


      !step2 exchange
      !$omp single
      call MPI_AllToAllV(m%tmp1, m%scounts, m%sdispls, MPI_RP, &
                          m%tmp2, m%rcounts, m%rdispls, MPI_RP, &
                          m%comm, ie)
      !$omp end single

      !step3 local reordering of blocks
      !$omp do collapse(3)
      do l = 1, m%np
        do k = 0, m%rnxs(1)-1
          do j = 0, ny-1
            do i = 0, m%rnzs(l)-1
              m%rwork(i+m%sumrnzs(l)+1, j+1, k+1) = &
                m%tmp2(i + j*m%rnzs(l) + k*(ny*m%rnzs(l)) + m%rdispls(l))
            end do
          end do
        end do
      end do

      !$omp do collapse(2)
      do k=1,size(m%rwork,3)
        do j=1,size(m%rwork,2)
          glob_i = k + D1D%mpi%rank * (D%nx / D1D%mpi%np)
          lam = D%denomx(glob_i) + D%denomy(j)
          if (lam==0 .and. all(D%BCs(5:6)==PoisFFT_NeumannStag)) then
              call solve_tridiag(D%mat_b(1), 0._RP, lam, m%rwork(:,j,k))
          else
              call solve_tridiag(D%mat_b(1), D%mat_c(1), lam, m%rwork(:,j,k))
          end if
        end do
      end do

      !step3' local reordering of blocks
      !$omp do collapse(3)
      do l = 1, m%np
        do k = 0, m%rnxs(1)-1
          do j = 0, ny-1
            do i = 0, m%rnzs(l)-1
              m%tmp2(i + j*m%rnzs(l) + k*(ny*m%rnzs(l)) + m%rdispls(l)) = &
                m%rwork(i+m%sumrnzs(l)+1, j+1, k+1)
            end do
          end do
        end do
      end do


      !step2' exchange
      !$omp single
      call MPI_AllToAllV(m%tmp2, m%rcounts, m%rdispls, MPI_RP, &
                          m%tmp1, m%scounts, m%sdispls, MPI_RP, &
                          m%comm, ie)
      !$omp end single

      !$omp do collapse(3)
      do j = 1, ny
        do k = 1, nz
          do i = 1, nx
            Phi(i,j,k) = m%tmp1(k,j,i)
          end do
        end do
      end do

      !$omp end parallel
        
#undef m       
    contains
    
      subroutine solve_tridiag(b1, c1, lambdas, x)
          real(RP), intent(in) :: b1, c1, lambdas
          real(RP), intent(inout) :: x(:)
          real(RP) :: cp(D%gnz)
          real(RP) :: m
          integer :: i, n

          n = D%gnz

  ! initialize c-prime
          m = b1 + lambdas
          if (n==1) then
            !a single layer in z, m==0 for the singular x-y null mode
            if (m/=0) then
              x(1) = x(1) / m
            else
              x(1) = 0
            end if
            return
          end if
          x(1) = x(1) / m
          cp(1) = c1 / m
  ! solve for vectors c-prime and x-prime
          do i = 2, n-1
            m = D%mat_b(i) + lambdas - cp(i-1)*D%mat_a(i)
            cp(i) = D%mat_c(i)/m
            x(i) = (x(i)-x(i-1)*D%mat_a(i)) / m
          enddo
          x(n) = (x(n)-x(n-1)*D%mat_a(n)) / &
                 (D%mat_b(n) + lambdas - cp(n-1)*D%mat_a(n))
  ! solve for x from the vectors c-prime and x-prime
          do i = n-1, 1, -1
            x(i) = x(i) - cp(i)*x(i+1)
          end do

      end subroutine solve_tridiag 

    end subroutine solve_tridiagonal_1d_real_z




    subroutine solve_tridiagonal_1d_complex_z_cwork(D1D, D)
      type(PoisFFT_Solver1D), intent(inout), target :: D1D
      type(PoisFFT_Solver3D_nonuniform_Z), intent(inout), target :: D
      complex(CP), allocatable :: cwork2(:,:,:), ctmp1(:,:,:), ctmp2(:)
      integer :: nx, ny, nz
      integer :: i,j,k,l, ie
      integer :: glob_i
      integer :: tid
      real(RP) :: lam

      nx = size(D%cwork, 1)
      ny = size(D%cwork, 2)
      nz = size(D%cwork, 3)

#define m D1D%mpi

      !$omp parallel private(i,j,k,tid)
      tid = 1
      !$ tid = omp_get_thread_num()+1

      !step1 local transpose
      !$omp do collapse(3)
      do j = 1, ny
        do i = 1, nx
          do k = 1, nz
            m%ctmp1(k,j,i) = D%cwork(i,j,k)
          end do
        end do
      end do


      !step2 exchange
      !$omp single
      call MPI_AllToAllV(m%ctmp1, m%scounts, m%sdispls, MPI_CP, &
                          m%ctmp2, m%rcounts, m%rdispls, MPI_CP, &
                          m%comm, ie)
      !$omp end single

      !step3 local reordering of blocks
      !$omp do collapse(3)
      do l = 1, m%np
        do k = 0, m%rnxs(1)-1
          do j = 0, ny-1
            do i = 0, m%rnzs(l)-1
              m%cwork(i+m%sumrnzs(l)+1, j+1, k+1) = &
                m%ctmp2(i + j*m%rnzs(l) + k*(ny*m%rnzs(l)) + m%rdispls(l))
            end do
          end do
        end do
      end do


      !$omp do collapse(2)
      do k=1,size(m%cwork,3)
        do j=1,size(m%cwork,2)
          glob_i = k + D1D%mpi%rank * (D%nx / D1D%mpi%np)
          lam = D%denomx(glob_i) + D%denomy(j)
          if (lam==0 .and. all(D%BCs(5:6)==PoisFFT_NeumannStag)) then
              call solve_tridiag(D%mat_b(1), 0._RP, lam, m%cwork(:,j,k))
          else
              call solve_tridiag(D%mat_b(1), D%mat_c(1), lam, m%cwork(:,j,k))
          end if
        end do
      end do

      !step3' local reordering of blocks
      !$omp do collapse(3)
      do l = 1, m%np
        do k = 0, m%rnxs(1)-1
          do j = 0, ny-1
            do i = 0, m%rnzs(l)-1
              m%ctmp2(i + j*m%rnzs(l) + k*(ny*m%rnzs(l)) + m%rdispls(l)) = &
                m%cwork(i+m%sumrnzs(l)+1, j+1, k+1)
            end do
          end do
        end do
      end do


      !step2' exchange
      !$omp single
      call MPI_AllToAllV(m%ctmp2, m%rcounts, m%rdispls, MPI_CP, &
                          m%ctmp1, m%scounts, m%sdispls, MPI_CP, &
                          m%comm, ie)
      !$omp end single

      !$omp do collapse(3)
      do j = 1, ny
        do k = 1, nz
          do i = 1, nx
            D%cwork(i,j,k) = m%ctmp1(k,j,i)
          end do
        end do
      end do

      !$omp end parallel

#undef m
    contains

      subroutine solve_tridiag(b1, c1, lambdas, x)
          real(RP), intent(in) :: b1, c1, lambdas
          complex(CP), intent(inout) :: x(:)
          real(RP) :: cp(D%gnz)
          real(RP) :: m
          integer :: i, n

          n = D%gnz

  ! initialize c-prime
          m = b1 + lambdas
          if (n==1) then
            !a single layer in z, m==0 for the singular x-y null mode
            if (m/=0) then
              x(1) = x(1) / m
            else
              x(1) = 0
            end if
            return
          end if
          x(1) = x(1) / m
          cp(1) = c1 / m
  ! solve for vectors c-prime and x-prime
          do i = 2, n-1
            m = D%mat_b(i) + lambdas - cp(i-1)*D%mat_a(i)
            cp(i) = D%mat_c(i)/m
            x(i) = (x(i)-x(i-1)*D%mat_a(i)) / m
          enddo
          x(n) = (x(n)-x(n-1)*D%mat_a(n)) / &
                 (D%mat_b(n) + lambdas - cp(n-1)*D%mat_a(n))
  ! solve for x from the vectors c-prime and x-prime
          do i = n-1, 1, -1
            x(i) = x(i) - cp(i)*x(i+1)
          end do

      end subroutine solve_tridiag

    end subroutine solve_tridiagonal_1d_complex_z_cwork

#endif
