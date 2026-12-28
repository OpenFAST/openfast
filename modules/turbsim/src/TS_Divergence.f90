! SPDX-License-Identifier: Apache-2.0
! Full-field divergence correction based on Dangi, Sodja and Yu (2025),
! Wind Energy 28, e70062, using a consistent fourth-order projection.
module TS_Divergence
   use TurbSim_Types, only: IntKi, B8Ki, ReKi, SiKi, DbKi, ErrID_None, ErrID_Fatal, TurbSim_ParameterType, FileExt_HAWC, &
                           DivFree_Off, DivFree_FFT, DivFree_FFT_Limited, DivFree_Matrix, DivFree_Matrix_Limited, &
                           DivFree_IterationLimit
   use NWTC_FFTPACK, only: FFT_DataType, InitFFT, ApplyFFT_f, ApplyFFT
   use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
   implicit none
   private
   public :: CorrectDivergence, ReportDivergence, DivergenceStats

   type :: DivergenceStats
      real(DbKi) :: mean = 0, minimum = 0, median = 0, maximum = 0
   end type

   real(DbKi), parameter :: Relaxation = 0.9_DbKi, Pi = acos(-1.0_DbKi)
   real(ReKi), parameter :: LimitEps = 1.e-6_ReKi

   ! NWTC_FFTPACK uses single precision even in double-precision builds.
   type :: Transform
      type(FFT_DataType) :: fft
      real(SiKi), allocatable :: line(:)
      real(DbKi), allocatable :: wave(:), cosine(:), sine(:)
      integer :: stride = 1
   end type

contains

   ! Recompute divergence on the physical grid after each bounded update.
   ! Only the FFT solve extends this source by even reflection in x and z.
   subroutine CorrectDivergence(p, v, initial, residual, iter, ErrStat, ErrMsg)
      type(TurbSim_ParameterType), intent(in) :: p
      real(ReKi), intent(inout) :: v(:,:,:)
      type(DivergenceStats), intent(out) :: initial, residual
      integer, intent(out) :: iter
      integer(IntKi), intent(out) :: ErrStat
      character(*), intent(out) :: ErrMsg

      real(DbKi), allocatable :: phi(:,:,:), qy(:,:), qz(:,:), ly(:), lz(:), plane(:,:), band(:,:)
      real(ReKi), allocatable :: original(:,:,:), magnitude(:,:,:)
      type(DivergenceStats) :: history(0:DivFree_IterationLimit)
      type(Transform) :: tx, ty, tz
      real(ReKi) :: dx, dy, dz
      real(DbKi) :: scale
      integer :: nx, ny, nz, j, k, stat
      logical :: useFFT, constrained

      ErrStat = ErrID_None
      ErrMsg = ''
      iter = 0
      if (p%DivFree == DivFree_Off) return

      useFFT = p%DivFree == DivFree_FFT .or. p%DivFree == DivFree_FFT_Limited
      constrained = p%DivFree == DivFree_FFT_Limited .or. p%DivFree == DivFree_Matrix_Limited
      if (.not. useFFT .and. p%DivFree /= DivFree_Matrix .and. p%DivFree /= DivFree_Matrix_Limited) then
         ErrStat = ErrID_Fatal
         ErrMsg = 'Invalid DivFree mode.'
         return
      end if

      ! HAWC writes the full analysis. Other formats use the requested interval.
      nx = p%grid%NumOutSteps
      if (p%WrFile(FileExt_HAWC)) nx = p%grid%NumSteps
      ny = p%grid%NumGrid_Y
      nz = p%grid%NumGrid_Z
      ! InflowWind samples at t + (x0 - x)/UHub. At fixed t, later
      ! samples lie upstream. Use this spacing for both solvers and diagnostics.
      dx = -p%UHub * p%grid%TimeStep
      dy = p%grid%GridRes_Y
      dz = p%grid%GridRes_Z
      if (min(nx,ny,nz) < 5 .or. min(p%UHub,p%grid%TimeStep,dy,dz) <= 0.0_ReKi) then
         ErrStat = ErrID_Fatal
         ErrMsg = 'DivFree requires at least five samples per axis and positive grid spacing and advection speed.'
         return
      end if

      ! Reuse one magnitude buffer for selection. The signed source in phi
      ! must stay in grid order for the next projection.
      allocate(phi(nx,ny,nz),magnitude(nx,ny,nz),stat=stat)
      if (stat /= 0) goto 800
      call Divergence(v,p%grid%GridPtIndx,dx,dy,dz,nx,ny,nz,initial,phi,magnitude)
      if (.not. ieee_is_finite(initial%mean)) goto 900
      residual = initial
      history(0) = initial
      write(p%US,'(/,A)') 'DivFree convergence before encoding (update, mean absolute divergence in 1/s)'
      write(p%US,'(A,I0,1X,ES24.15)') '   DivFreeStep ', iter, residual%mean
      if (p%DivFreeTol > 0.0_DbKi .and. initial%mean <= p%DivFreeTol) then
         call WriteDivergenceHistory(p%US,history(0:0))
         return
      end if

      if (constrained) then
         allocate(original(nx,ny*nz,3),stat=stat)
         if (stat /= 0) goto 800
         do j = 1, ny*nz
            original(:,j,:) = v(:nx,p%grid%GridPtIndx(j),:)
         end do
      end if

      if (useFFT) then
         call InitTransform(tx,nx,dx,.true.,stat)
         if (stat == 0) call InitTransform(ty,ny,dy,.false.,stat)
         if (stat == 0) call InitTransform(tz,nz,dz,.true.,stat)
         if (stat /= 0) goto 820
      else
         scale = 1.0_DbKi/(144.0_DbKi*real(dx,DbKi)**2)
         allocate(qy(ny,ny),qz(nz,nz),ly(ny),lz(nz),plane(nx,max(ny,nz)),band(5,nx),stat=stat)
         if (stat /= 0) goto 800
         call MatchedBasis(nz,dz,.false.,qz,lz,stat)
         if (stat == 0) call MatchedBasis(ny,dy,.true.,qy,ly,stat)
         if (stat /= 0) goto 810
      end if

      do while (iter < min(p%DivFreeMaxIter, DivFree_IterationLimit))
         if (useFFT) then
            ! Reuse the median scratch space for the three gradient transforms.
            call MirroredProjection(v,p%grid%GridPtIndx,phi,magnitude,tx,ty,tz,stat)
            if (stat /= 0) goto 820
         else
            do k = 1, nz
               plane(:,:ny) = matmul(phi(:,:,k),qy)
               phi(:,:,k) = plane(:,:ny)
            end do
            do j = 1, ny
               plane(:,:nz) = matmul(phi(:,j,:),qz)
               do k = 1, nz
                  call SolveMatchedLine(plane(:,k),nx,scale,ly(j)+lz(k),band,stat)
                  if (stat /= 0) then
                     ErrStat = ErrID_Fatal
                     ErrMsg = 'DivFree failed to solve a banded normal equation.'
                     return
                  end if
               end do
               phi(:,j,:) = matmul(plane(:,:nz),transpose(qz))
            end do
            do k = 1, nz
               plane(:,:ny) = matmul(phi(:,:,k),transpose(qy))
               phi(:,:,k) = plane(:,:ny)
            end do
            call SubtractAdjoint(v,p%grid%GridPtIndx,phi,nx,ny,nz,dx,dy,dz,Relaxation)
         end if

         if (constrained) call LimitChanges(v,p%grid%GridPtIndx,original,p%DivFreeMax)
         iter = iter+1
         call Divergence(v,p%grid%GridPtIndx,dx,dy,dz,nx,ny,nz,residual,phi,magnitude)
         if (.not. ieee_is_finite(residual%mean)) goto 900
         history(iter) = residual
         write(p%US,'(A,I0,1X,ES24.15)') '   DivFreeStep ', iter, residual%mean
         if (p%DivFreeTol > 0.0_DbKi .and. residual%mean <= p%DivFreeTol) exit
      end do
      call WriteDivergenceHistory(p%US,history(0:iter))
      return

800   ErrMsg = 'Unable to allocate DivFree workspace. Check the grid and output length.'
      ErrStat = ErrID_Fatal
      return
810   ErrMsg = 'DivFree failed to diagonalize a transverse derivative matrix.'
      ErrStat = ErrID_Fatal
      return
820   ErrMsg = 'DivFree failed during the mirrored fourth-order FFT.'
      ErrStat = ErrID_Fatal
      return
900   ErrMsg = 'DivFree encountered a non-finite divergence.'
      ErrStat = ErrID_Fatal
   end subroutine

   ! Keep the original DivFreeStep records intact for existing postprocessors.
   subroutine WriteDivergenceHistory(unit,history)
      integer(IntKi), intent(in) :: unit
      type(DivergenceStats), intent(in) :: history(0:)
      integer :: i

      write(unit,'(/,A)') 'Absolute divergence over the regular grid and time [1/s] before output encoding'
      write(unit,'(A9,4(1X,A16))') 'Update', 'Minimum', 'Mean', 'Median', 'Maximum'
      do i = 0, ubound(history,1)
         write(unit,'(I9,4(1X,ES16.8))') i, history(i)%minimum, history(i)%mean, history(i)%median, history(i)%maximum
      end do
   end subroutine

   subroutine ReportDivergence(p,unit,nx,iter,initial,residual)
      type(TurbSim_ParameterType), intent(in) :: p
      integer(IntKi), intent(in) :: unit
      integer, intent(in) :: nx, iter
      real(DbKi), intent(in) :: initial, residual

      write(unit,'(/,A)') 'Full-field divergence correction (before output encoding)'
      if (p%DivFree == DivFree_FFT .or. p%DivFree == DivFree_FFT_Limited) then
         write(unit,'(A)') '   FFT divergence extension  = mirrored x and z, periodic y (fourth order)'
      end if
      write(unit,'(A,I0)') '   Time samples              = ', nx
      write(unit,'(A,I0)') '   Iterations                = ', iter
      write(unit,'(A,ES16.8)') '   Initial mean |div| [1/s]  = ', initial
      write(unit,'(A,ES16.8)') '   Final mean |div| [1/s]    = ', residual
      if (p%DivFreeTol == 0.0_DbKi) then
         write(unit,'(A)') '   Fixed iteration count requested (zero tolerance).'
      else if (residual <= p%DivFreeTol) then
         write(unit,'(A)') '   Divergence tolerance reached.'
      else
         write(unit,'(A)') '   Iteration limit reached above tolerance. Check residuals and any component limits.'
      end if
   end subroutine

   ! The centered fourth-order derivative has symbol i*kappa. Use the
   ! same signed kappa for the gradient and its square for the inverse.
   subroutine InitTransform(t,n,h,mirror,stat)
      type(Transform), intent(out) :: t
      integer, intent(in) :: n
      real(ReKi), intent(in) :: h
      logical, intent(in) :: mirror
      integer, intent(out) :: stat
      integer :: m, k
      real(DbKi) :: theta

      allocate(t%wave(n),stat=stat)
      if (stat /= 0) return
      t%wave = 0.0_DbKi
      if (mirror) then
         m = 2*n
         allocate(t%cosine(n-1),t%sine(n-1),stat=stat)
         if (stat /= 0) return
         do k = 1, n-1
            theta = Pi*k/n
            t%cosine(k) = cos(theta/2)
            t%sine(k) = sin(theta/2)
            t%wave(k+1) = (8*sin(theta)-sin(2*theta))/(6.0_DbKi*h)
         end do
      else
         ! NWTC requires even lengths. For odd ny, interleaving zeros
         ! repeats the ny-point spectrum in a 2*ny-point real FFT.
         if (mod(n,2) /= 0) t%stride = 2
         m = n*t%stride
         do k = 1, (n-1)/2
            theta = 2*Pi*k/n
            t%wave(2*k:2*k+1) = (8*sin(theta)-sin(2*theta))/(6.0_DbKi*h)
         end do
         ! DC and the even-length Nyquist frequency remain exactly zero.
      end if
      allocate(t%line(m),stat=stat)
      if (stat == 0) call InitFFT(m,t%fft,ErrStat=stat)
   end subroutine

   ! FFT of [a,flip(a)] in x or z. The repeated endpoints put the
   ! reflection planes half a cell outside the grid. Each Fourier pair
   ! has phase theta/2, so one real amplitude per physical sample suffices.
   subroutine MirrorLine(a,t,inverse,derivative,stat)
      real(DbKi), intent(inout) :: a(:)
      type(Transform), intent(inout) :: t
      logical, intent(in) :: inverse, derivative
      integer, intent(out) :: stat
      integer :: n, k
      real(DbKi) :: amplitude

      n = size(a)
      if (.not. inverse) then
         t%line(:n) = real(a,SiKi)
         t%line(n+1:) = t%line(n:1:-1)
         call ApplyFFT_f(t%line,t%fft,stat)
         if (stat /= 0) return
         a(1) = t%line(1)
         do k = 1, n-1
            a(k+1) = t%cosine(k)*t%line(2*k) + t%sine(k)*t%line(2*k+1)
         end do
      else
         ! Even reflection cancels the Nyquist coefficient. A derivative
         ! multiplies each pair by i*kappa before cropping back to 1:n.
         t%line(1) = merge(0.0_SiKi,real(a(1),SiKi),derivative)
         t%line(2*n) = 0.0_SiKi
         do k = 1, n-1
            if (derivative) then
               amplitude = t%wave(k+1)*a(k+1)
               t%line(2*k)   = real(-t%sine(k)*amplitude,SiKi)
               t%line(2*k+1) = real(t%cosine(k)*amplitude,SiKi)
            else
               t%line(2*k)   = real(t%cosine(k)*a(k+1),SiKi)
               t%line(2*k+1) = real(t%sine(k)*a(k+1),SiKi)
            end if
         end do
         call ApplyFFT(t%line,t%fft,stat)
         if (stat /= 0) return
         a = real(t%line(:n),DbKi)/(2*n)
      end if
   end subroutine

   subroutine PeriodicLine(a,t,inverse,derivative,stat)
      real(DbKi), intent(inout) :: a(:)
      type(Transform), intent(inout) :: t
      logical, intent(in) :: inverse, derivative
      integer, intent(out) :: stat
      integer :: n, k

      n = size(a)
      if (.not. inverse) then
         if (t%stride == 2) t%line(2::2) = 0.0_SiKi
         t%line(::t%stride) = real(a,SiKi)
         call ApplyFFT_f(t%line,t%fft,stat)
         if (stat /= 0) return
         a = real(t%line(:n),DbKi)
      else
         if (t%stride == 2) t%line(n+1:) = 0.0_SiKi
         if (derivative) then
            t%line(1) = 0.0_SiKi
            if (mod(n,2) == 0) t%line(n) = 0.0_SiKi
            do k = 1, (n-1)/2
               t%line(2*k)   = real(-t%wave(2*k)*a(2*k+1),SiKi)
               t%line(2*k+1) = real( t%wave(2*k)*a(2*k),SiKi)
            end do
         else
            t%line(:n) = real(a,SiKi)
         end if
         call ApplyFFT(t%line,t%fft,stat)
         if (stat /= 0) return
         a = real(t%line(::t%stride),DbKi)/n
      end if
   end subroutine

   ! Component zero transforms the source. Components 1:3 recover one
   ! derivative each, without storing a 2*nx by ny by 2*nz volume.
   subroutine TransformBox(a,tx,ty,tz,component,stat)
      real(DbKi), intent(inout) :: a(:,:,:)
      type(Transform), intent(inout) :: tx, ty, tz
      integer, intent(in) :: component
      integer, intent(out) :: stat
      integer :: i, j, k
      logical :: inverse

      inverse = component /= 0
      do k = 1, size(a,3)
         do j = 1, size(a,2)
            call MirrorLine(a(:,j,k),tx,inverse,component==1,stat)
            if (stat /= 0) return
         end do
         do i = 1, size(a,1)
            call PeriodicLine(a(i,:,k),ty,inverse,component==2,stat)
            if (stat /= 0) return
         end do
      end do
      do j = 1, size(a,2)
         do i = 1, size(a,1)
            call MirrorLine(a(i,j,:),tz,inverse,component==3,stat)
            if (stat /= 0) return
         end do
      end do
   end subroutine

   subroutine MirroredProjection(v,grid,phi,modes,tx,ty,tz,stat)
      real(ReKi), intent(inout) :: v(:,:,:)
      integer(IntKi), intent(in) :: grid(:)
      real(DbKi), intent(inout) :: phi(:,:,:)
      real(ReKi), intent(out) :: modes(:,:,:)
      type(Transform), intent(inout) :: tx, ty, tz
      integer, intent(out) :: stat
      integer :: nx, ny, nz, i, j, k, c, pt
      real(DbKi) :: lambda

      nx = size(phi,1)
      ny = size(phi,2)
      nz = size(phi,3)
      call TransformBox(phi,tx,ty,tz,0,stat)
      if (stat /= 0) return
      ! Store minus the Poisson potential so that the velocity update
      ! adds its gradient. No gradient exists for a joint null frequency.
      do k = 1, nz
         do j = 1, ny
            do i = 1, nx
               lambda = tx%wave(i)**2 + ty%wave(j)**2 + tz%wave(k)**2
               if (lambda > 0.0_DbKi) then
                  modes(i,j,k) = real(phi(i,j,k)/lambda,ReKi)
               else
                  modes(i,j,k) = 0.0_ReKi
               end if
            end do
         end do
      end do
      do c = 1, 3
         phi = real(modes,DbKi)
         call TransformBox(phi,tx,ty,tz,c,stat)
         if (stat /= 0) return
         do k = 1, nz
            do j = 1, ny
               pt = grid((k-1)*ny+j)
               v(:nx,pt,c) = v(:nx,pt,c) + real(Relaxation*phi(:,j,k),ReKi)
            end do
         end do
      end do
   end subroutine

   subroutine LimitChanges(v,grid,original,limits)
      real(ReKi), intent(inout) :: v(:,:,:)
      integer(IntKi), intent(in) :: grid(:)
      real(ReKi), intent(in) :: original(:,:,:), limits(3)
      integer :: c, j, i
      real(ReKi) :: delta

      do c = 1, 3
         do j = 1, size(original,2)
            do i = 1, size(original,1)
               delta = v(i,grid(j),c)-original(i,j,c)
               v(i,grid(j),c) = original(i,j,c)+delta*min(1.0_ReKi,limits(c)/(abs(delta)+LimitEps))
            end do
         end do
      end do
   end subroutine

   ! The matrix solver uses the physical divergence D, including the
   ! omitted normal rows, in (D D^T) p = D v. The y and z bases reduce
   ! this system to independent symmetric band solves in x.
   subroutine MatchedBasis(n,h,periodic,q,lambda,stat)
      integer, intent(in) :: n
      real(ReKi), intent(in) :: h
      logical, intent(in) :: periodic
      real(DbKi), intent(out) :: q(n,n), lambda(n)
      integer, intent(out) :: stat
      real(DbKi), allocatable :: deriv(:,:), work(:)
      integer :: i, nullity
      external :: dsyev

      allocate(deriv(n,n), work(3*n), stat=stat)
      if (stat /= 0) return
      deriv = 0.0_DbKi
      do i = 1, n
         if (.not. periodic .and. (i<=2 .or. i>n-2)) cycle
         deriv(i,1+modulo(i-3,n)) =  1.0_DbKi
         deriv(i,1+modulo(i-2,n)) = -8.0_DbKi
         deriv(i,1+modulo(i,n))   =  8.0_DbKi
         deriv(i,1+modulo(i+1,n)) = -1.0_DbKi
      end do
      deriv = deriv/(12.0_DbKi*h)
      q = matmul(deriv,transpose(deriv))
      call dsyev('V','L',n,q,n,lambda,work,size(work),stat)
      if (stat /= 0) return
      ! Periodic centered differences annihilate the constant and (even
      ! n only) Nyquist modes. The other stencil has four zero rows.
      nullity = 4
      if (periodic) nullity = merge(2,1,mod(n,2)==0)
      lambda(:nullity) = 0.0_DbKi
      if (lambda(nullity+1)<=0.0_DbKi) stat = 1
   end subroutine

   subroutine SolveMatchedLine(rhs,n,scale,shift,band,stat)
      integer, intent(in) :: n
      real(DbKi), intent(inout) :: rhs(n)
      real(DbKi), intent(in) :: scale, shift
      real(DbKi), intent(out) :: band(5,n)
      integer, intent(out) :: stat
      integer :: i
      external :: dpbsv

      ! Four zero rows in Dx decouple the end planes. Set only the
      ! true null modes to zero. A global mean subtraction is incorrect.
      if (shift == 0.0_DbKi) then
         rhs(:2) = 0.0_DbKi
         rhs(n-1:) = 0.0_DbKi
      else
         rhs(:2) = rhs(:2)/shift
         rhs(n-1:) = rhs(n-1:)/shift
      end if
      ! Autocorrelation of [1,-8,0,8,-1] gives the five lower diagonals.
      ! scale = 1/(12 dx)^2. The interior block is positive definite.
      do i = 1, n-4
         band(:,i) = [130*scale+shift, -16*scale, -64*scale, 16*scale, -scale]
      end do
      call dpbsv('L',n-4,4,1,band,5,rhs(3),n-4,stat)
   end subroutine

   subroutine SubtractAdjoint(v,grid,phi,nx,ny,nz,dx,dy,dz,weight)
      integer, intent(in) :: nx, ny, nz
      real(ReKi), intent(inout) :: v(:,:,:)
      integer(IntKi), intent(in) :: grid(:)
      real(DbKi), intent(in) :: phi(nx,ny,nz), weight
      real(ReKi), intent(in) :: dx, dy, dz
      integer :: i, j, k, row, pt, jm2, jm1, jp1, jp2
      real(DbKi) :: sx, sy, sz, g

      sx = weight/(12.0_DbKi*dx)
      sy = weight/(12.0_DbKi*dy)
      sz = weight/(12.0_DbKi*dz)
      do k = 1, nz
         row = (k-1)*ny
         do j = 1, ny
            pt = grid(row+j)
            jm2 = 1+modulo(j-3,ny)
            jm1 = 1+modulo(j-2,ny)
            jp1 = 1+modulo(j,ny)
            jp2 = 1+modulo(j+1,ny)
            do i = 1, nx
               ! Gather the transpose of each nonzero row of D. The
               ! omitted normal rows do not imply a zero edge velocity.
               g = 0.0_DbKi
               if (i>=5)    g = g-phi(i-2,j,k)
               if (i>=4 .and. i<=nx-1) g = g+8*phi(i-1,j,k)
               if (i>=2 .and. i<=nx-3) g = g-8*phi(i+1,j,k)
               if (i<=nx-4) g = g+phi(i+2,j,k)
               v(i,pt,1) = v(i,pt,1) - real(sx*g,ReKi)

               g = 8*(phi(i,jm1,k)-phi(i,jp1,k)) + phi(i,jp2,k)-phi(i,jm2,k)
               v(i,pt,2) = v(i,pt,2) - real(sy*g,ReKi)

               g = 0.0_DbKi
               if (k>=5)    g = g-phi(i,j,k-2)
               if (k>=4 .and. k<=nz-1) g = g+8*phi(i,j,k-1)
               if (k>=2 .and. k<=nz-3) g = g-8*phi(i,j,k+1)
               if (k<=nz-4) g = g+phi(i,j,k+2)
               v(i,pt,3) = v(i,pt,3) - real(sz*g,ReKi)
            end do
         end do
      end do
   end subroutine

   ! Quickselect partitions the finite magnitudes around the upper middle
   ! element. For even counts the other middle value is the largest to its left.
   real(DbKi) function MedianMagnitude(n,values) result(median)
      integer(B8Ki), intent(in) :: n
      real(ReKi), intent(inout) :: values(n)
      integer(B8Ki) :: lo, hi, mid, i, j
      real(ReKi) :: pivot, tmp

      lo = 1
      hi = n
      mid = n/2 + 1
      do while (lo < hi)
         pivot = values(lo + (hi-lo)/2)
         i = lo
         j = hi
         do
            do while (values(i) < pivot)
               i = i + 1
            end do
            do while (values(j) > pivot)
               j = j - 1
            end do
            if (i >= j) exit
            tmp = values(i)
            values(i) = values(j)
            values(j) = tmp
            i = i + 1
            j = j - 1
         end do
         if (mid <= j) then
            hi = j
         else
            lo = j + 1
         end if
      end do
      median = values(mid)
      if (mod(n,2_B8Ki) == 0) median = 0.5_DbKi*(median + real(maxval(values(1:mid-1)),DbKi))
   end function

   subroutine Divergence(v,grid,dx,dy,dz,nx,ny,nz,stats,source,magnitude)
      real(ReKi), intent(in) :: v(:,:,:), dx, dy, dz
      integer(IntKi), intent(in) :: grid(:)
      integer, intent(in) :: nx, ny, nz
      real(DbKi), intent(out) :: source(nx,ny,nz)
      real(ReKi), intent(out) :: magnitude(nx,ny,nz)
      type(DivergenceStats), intent(out) :: stats
      real(DbKi) :: residual
      integer :: i, j, k, row, pt, jm2, jm1, jp1, jp2
      real(ReKi) :: d

      residual = 0.0_DbKi
      do k = 1, nz
         row = (k-1)*ny
         do j = 1, ny
            pt = grid(row+j)
            jm2 = grid(row+1+modulo(j-3,ny))
            jm1 = grid(row+1+modulo(j-2,ny))
            jp1 = grid(row+1+modulo(j,ny))
            jp2 = grid(row+1+modulo(j+1,ny))
            do i = 1, nx
               ! Periodic in y. Omit just the normal derivative on
               ! the outer two planes of x and z, as in the reference.
               d = (8*(v(i,jp1,2)-v(i,jm1,2)) - (v(i,jp2,2)-v(i,jm2,2))) / (12*dy)
               if (i > 2 .and. i <= nx-2) then
                  d = d + (8*(v(i+1,pt,1)-v(i-1,pt,1)) - (v(i+2,pt,1)-v(i-2,pt,1))) / (12*dx)
               end if
               if (k > 2 .and. k <= nz-2) then
                  d = d + (8*(v(i,grid(row+j+ny),3)-v(i,grid(row+j-ny),3)) &
                        - (v(i,grid(row+j+2*ny),3)-v(i,grid(row+j-2*ny),3))) / (12*dz)
               end if
               source(i,j,k) = real(d,DbKi)
               magnitude(i,j,k) = abs(d)
               residual = residual + abs(real(d,DbKi))
            end do
         end do
      end do
      stats%mean = residual / (real(nx,DbKi)*ny*nz)
      if (.not. ieee_is_finite(stats%mean)) return
      stats%minimum = minval(magnitude)
      stats%maximum = maxval(magnitude)
      if (stats%minimum == stats%maximum) then
         stats%median = stats%minimum
      else
         ! The explicit-shape array is contiguous in Fortran storage order.
         stats%median = MedianMagnitude(size(magnitude,kind=B8Ki),magnitude)
      end if
   end subroutine

end module TS_Divergence
