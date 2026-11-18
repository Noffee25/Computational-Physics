!=======================================================================
!  xor_minimal.f90
!
!  PHYS 250, HW #3 -- "Vibe-coding your way into the Skynet IPO", part 1
!
!  Question: what is the most economical (simplest) neural network that
!  learns XOR from the same three inputs (x1, x2, 1) that we fed our
!  single-layer perceptron -- and what makes the difference?
!
!  Method: every candidate network is trained exactly as in class:
!  batch gradient descent on E = 1/2 sum (o - t)^2, written with MATMUL,
!  TRANSPOSE and SUM, weights started uniformly in [-1, 1].  Each
!  candidate is trained from 1000 random starts at 5 learning rates.  A
!  run "learns XOR" when all four outputs are within 0.1 of their
!  targets (o < 0.1 for a 0, o > 0.9 for a 1) within 100 000 epochs.
!
!  Candidates (the constant third input is the only bias, as in class):
!     perceptron 3-1        the class network (no hidden layer)
!     3-1-1                 one hidden sigmoid neuron (+ output bias)
!     3-2-1 linear hidden   two hidden neurons WITHOUT transfer function
!     3-2-1                 two hidden sigmoid neurons
!     3-2-1 + output bias   same, plus a constant 1 into the output neuron
!     3-3-1, 3-4-1          wider hidden layers (3-4-1 = iamtrask example)
!     3-1-1 + skip          one hidden neuron, inputs also wired to output
!     1 Gaussian neuron     single neuron, transfer exp(-z^2)
!
!  Build : gfortran -O3 -march=native -fopenmp xor_minimal.f90 -o xor_minimal
!  Run   : ./xor_minimal        (prints a report, writes results/xor_*.dat)
!  (-fopenmp only spreads the 1000 random starts over the CPU cores;
!   without it the program runs serially and gives identical numbers.)
!=======================================================================
module xor_kit
   use, intrinsic :: iso_fortran_env, only: dp => real64, i8 => int64
   implicit none

   ! The XOR set from the slides, one row per case: (x1, x2, 1) -> x1 XOR x2
   real(dp), parameter :: X(4,3) = reshape([0._dp, 0._dp, 1._dp, 1._dp,  &   ! x1
                                            0._dp, 1._dp, 0._dp, 1._dp,  &   ! x2
                                            1._dp, 1._dp, 1._dp, 1._dp], &   ! constant 1
                                           [4, 3])
   real(dp), parameter :: T(4,1) = reshape([0._dp, 1._dp, 1._dp, 0._dp], [4, 1])

   type arch_t
      character(len=24) :: label = ''
      integer :: nh = 0                ! hidden neurons (0 = no hidden layer)
      logical :: lin_hidden = .false.  ! hidden neurons with no transfer function
      logical :: gauss_out  = .false.  ! output transfer exp(-z^2) instead of sigmoid
      logical :: out_bias   = .false.  ! constant 1 also fed to the output neuron
      logical :: skip       = .false.  ! x1, x2, 1 also wired straight to the output
   end type arch_t

   type rng_t                          ! Park-Miller "minimal standard" generator,
      integer(i8) :: s = 1_i8          ! one private copy per run (thread safe)
   end type rng_t

contains

   function urand(r) result(u)
      type(rng_t), intent(inout) :: r
      real(dp) :: u
      r%s = mod(48271_i8*r%s, 2147483647_i8)
      u = real(r%s, dp)/2147483647._dp
   end function urand

   integer function n_inputs_out(a)      ! number of inputs of the output neuron
      type(arch_t), intent(in) :: a
      if (a%nh == 0) then
         n_inputs_out = 3
      else
         n_inputs_out = a%nh + merge(1, 0, a%out_bias) + merge(3, 0, a%skip)
      end if
   end function n_inputs_out

   integer function n_weights(a)
      type(arch_t), intent(in) :: a
      n_weights = 3*a%nh + n_inputs_out(a)
   end function n_weights

   elemental real(dp) function sigmoid(z)
      real(dp), intent(in) :: z
      sigmoid = 1._dp/(1._dp + exp(-max(-40._dp, min(40._dp, z))))
   end function sigmoid

   ! ------------------------------------------------------------------
   ! Forward pass for any number of input rows.
   !   H = f(X W1)          hidden layer             (rows, nh)
   !   B = [H | 1 | X]      inputs of output neuron  (rows, nb)
   !   O = g(B W2)          network output           (rows, 1)
   ! ------------------------------------------------------------------
   subroutine forward(a, Xin, W1, W2, H, B, Z, O)
      type(arch_t), intent(in)  :: a
      real(dp),     intent(in)  :: Xin(:,:), W1(:,:), W2(:,:)
      real(dp),     intent(out) :: H(:,:), B(:,:), Z(:,:), O(:,:)
      integer :: k
      if (a%nh > 0) then
         H = matmul(Xin, W1)
         if (.not. a%lin_hidden) H = sigmoid(H)
         B(:, 1:a%nh) = H
         k = a%nh
         if (a%out_bias) then
            B(:, k + 1) = 1._dp
            k = k + 1
         end if
         if (a%skip) B(:, k + 1:k + 3) = Xin
      else
         B = Xin
      end if
      Z = matmul(B, W2)
      if (a%gauss_out) then
         O = exp(-Z**2)
      else
         O = sigmoid(Z)
      end if
   end subroutine forward

   ! ------------------------------------------------------------------
   ! Train one network from one random start with batch gradient descent.
   ! If rec_ep is present, E is recorded at those epochs and training
   ! always runs the full max_epochs (for plotting error vs epoch).
   ! ------------------------------------------------------------------
   subroutine train_xor(a, alpha, r0, max_epochs, tol, success, epochs, E, O, W1, W2, &
                        rec_ep, rec_E)
      type(arch_t), intent(in)  :: a
      real(dp),     intent(in)  :: alpha, tol
      type(rng_t),  intent(in)  :: r0
      integer,      intent(in)  :: max_epochs
      logical,      intent(out) :: success
      integer,      intent(out) :: epochs          ! epochs needed (max_epochs if never)
      real(dp),     intent(out) :: E, O(4,1)       ! final error and outputs
      real(dp), allocatable, intent(out) :: W1(:,:), W2(:,:)
      integer,  intent(in),  optional :: rec_ep(:)
      real(dp), intent(out), optional :: rec_E(:)
      type(rng_t) :: r
      real(dp), allocatable :: H(:,:), B(:,:), dH(:,:)
      real(dp) :: Z(4,1), d2(4,1)
      integer  :: nb, ep, i, j, irec
      logical  :: record

      record = present(rec_ep)
      r = r0
      nb = n_inputs_out(a)
      allocate (W1(3, a%nh), W2(nb, 1), H(4, a%nh), B(4, nb), dH(4, a%nh))
      do j = 1, a%nh
         do i = 1, 3
            W1(i, j) = 2._dp*urand(r) - 1._dp
         end do
      end do
      do i = 1, nb
         W2(i, 1) = 2._dp*urand(r) - 1._dp
      end do

      success = .false.
      epochs = max_epochs
      irec = 1
      do ep = 0, max_epochs
         call forward(a, X, W1, W2, H, B, Z, O)
         E = 0.5_dp*sum((O - T)**2)
         if (record) then
            do while (irec <= size(rec_ep))
               if (rec_ep(irec) /= ep) exit
               rec_E(irec) = E
               irec = irec + 1
            end do
         end if
         if (.not. success .and. maxval(abs(O - T)) < tol) then
            success = .true.
            epochs = ep
            if (.not. record) exit
         end if
         if (ep == max_epochs) exit

         ! ---- back-propagation: delta rule applied layer by layer ----
         if (a%gauss_out) then
            d2 = (O - T)*(-2._dp*Z*O)              ! d/dz exp(-z^2) = -2 z o
         else
            d2 = (O - T)*O*(1._dp - O)              ! d/dz sigmoid   = o (1 - o)
         end if
         if (a%nh > 0) then
            dH = matmul(d2, transpose(W2(1:a%nh, :)))     ! error sent back to hidden
            if (.not. a%lin_hidden) dH = dH*H*(1._dp - H)
            W1 = W1 - alpha*matmul(transpose(X), dH)
         end if
         W2 = W2 - alpha*matmul(transpose(B), d2)
      end do
   end subroutine train_xor

   real(dp) function median_int(v)
      integer, intent(in) :: v(:)
      integer, allocatable :: w(:)
      integer :: i, j, key, n
      n = size(v)
      if (n == 0) then
         median_int = -1._dp
         return
      end if
      w = v
      do i = 2, n                       ! insertion sort, n <= 1000
         key = w(i)
         j = i - 1
         do while (j >= 1)
            if (w(j) <= key) exit
            w(j + 1) = w(j)
            j = j - 1
         end do
         w(j + 1) = key
      end do
      if (mod(n, 2) == 1) then
         median_int = w((n + 1)/2)
      else
         median_int = 0.5_dp*(w(n/2) + w(n/2 + 1))
      end if
   end function median_int

end module xor_kit


program xor_minimal
   use xor_kit
   implicit none
   integer,  parameter :: n_seeds = 1000, max_epochs = 100000, n_arch = 9, n_alpha = 5
   integer,  parameter :: i_alpha_class = 3          ! alpha = 1, the class default
   real(dp), parameter :: tol = 0.1_dp
   real(dp), parameter :: alphas(n_alpha) = [0.1_dp, 0.3_dp, 1._dp, 3._dp, 10._dp]
   integer,  parameter :: ngrid = 81                 ! decision-map resolution

   type(arch_t) :: arch(n_arch)
   type(rng_t)  :: starts(n_seeds)
   logical  :: ok(n_seeds)
   integer  :: eps(n_seeds)
   real(dp) :: Efin(n_seeds)
   real(dp) :: rate(n_alpha, n_arch), med(n_alpha, n_arch), meanE(n_alpha, n_arch)
   integer  :: ibest(n_arch), rep(n_arch)
   real(dp), allocatable :: W1(:,:), W2(:,:), Hm(:,:), Bm(:,:), rec_E(:,:)
   integer,  allocatable :: rec_ep(:), seedv(:)
   real(dp) :: O(4,1), E, u, x1, x2, Xg(1,3), Zg(1,1), Og(1,1), Zm(4,1)
   integer  :: ia, ja, s, k, nrec, last, nseed, ep, ig, jg, uout
   logical  :: okr
   character(len=64) :: fname

   arch(1) = arch_t('perceptron 3-1',       0, .false., .false., .false., .false.)
   arch(2) = arch_t('3-1-1',                1, .false., .false., .true.,  .false.)
   arch(3) = arch_t('3-2-1 linear hidden',  2, .true.,  .false., .true.,  .false.)
   arch(4) = arch_t('3-2-1',                2, .false., .false., .false., .false.)
   arch(5) = arch_t('3-2-1 + output bias',  2, .false., .false., .true.,  .false.)
   arch(6) = arch_t('3-3-1',                3, .false., .false., .false., .false.)
   arch(7) = arch_t('3-4-1',                4, .false., .false., .false., .false.)
   arch(8) = arch_t('3-1-1 + skip',         1, .false., .false., .false., .true.)
   arch(9) = arch_t('1 Gaussian neuron',    0, .false., .true.,  .false., .false.)

   call execute_command_line('mkdir -p results')

   ! reproducible random starts: run s of every candidate uses the same seed
   call random_seed(size=nseed)
   allocate (seedv(nseed))
   seedv = [(104729*k + 12345, k = 1, nseed)]
   call random_seed(put=seedv)
   do s = 1, n_seeds
      call random_number(u)
      starts(s)%s = 1_i8 + int(u*2147483645._dp, i8)
   end do

   ! log-spaced epochs for the error-vs-epoch curves (1 ... max_epochs)
   allocate (rec_ep(400))
   nrec = 0
   last = -1
   do k = 0, 250
      ep = nint(10._dp**(5._dp*k/250._dp))
      if (ep /= last) then
         nrec = nrec + 1
         rec_ep(nrec) = ep
         last = ep
      end if
   end do
   rec_ep = rec_ep(1:nrec)
   allocate (rec_E(nrec, n_arch))

   write (*, '(a)') '=== XOR with inputs (x1, x2, 1): which network is the cheapest that learns it? ==='
   write (*, '(a,i0,a,i0,a)') '    ', n_seeds, ' random starts per learning rate, at most ', &
      max_epochs, ' epochs, success = all |o - t| < 0.1'

   do ia = 1, n_arch
      do ja = 1, n_alpha
         !$omp parallel do schedule(dynamic, 4) private(W1, W2, O)
         do s = 1, n_seeds
            call train_xor(arch(ia), alphas(ja), starts(s), max_epochs, tol, ok(s), eps(s), &
                           Efin(s), O, W1, W2)
         end do
         !$omp end parallel do
         rate(ja, ia) = 100._dp*count(ok)/n_seeds
         med(ja, ia) = median_int(pack(eps, ok))
         meanE(ja, ia) = sum(Efin)/n_seeds
      end do
      ! best learning rate: highest success rate, then fewest epochs
      ibest(ia) = i_alpha_class
      do ja = 1, n_alpha
         if (rate(ja, ia) > rate(ibest(ia), ia) .or. &
             (rate(ja, ia) == rate(ibest(ia), ia) .and. rate(ja, ia) > 0 .and. &
              med(ja, ia) < med(ibest(ia), ia))) ibest(ia) = ja
      end do
      ! representative run: first start that succeeds at the best alpha
      rep(ia) = 1
      if (rate(ibest(ia), ia) > 0) then
         do s = 1, n_seeds
            call train_xor(arch(ia), alphas(ibest(ia)), starts(s), max_epochs, tol, okr, ep, &
                           E, O, W1, W2)
            if (okr) then
               rep(ia) = s
               exit
            end if
         end do
      end if
      write (*, '(/,a,i0,2a,i0,a,i0,a)') '[', ia, '] ', trim(arch(ia)%label)//'  (', &
         arch(ia)%nh + 1, ' neurons, ', n_weights(arch(ia)), ' weights)'
      do ja = 1, n_alpha
         write (*, '(a,f5.1,a,f6.1,a,f9.0,a,f8.4)') '      alpha =', alphas(ja), '   learns XOR in', &
            rate(ja, ia), ' % of starts,  median epochs', med(ja, ia), ',  mean final E', meanE(ja, ia)
      end do
   end do

   ! ---------- representative runs: curves, outputs, hidden units, maps ----------
   write (*, '(/,a)') '=== Representative runs (best learning rate, first successful start) ==='
   do ia = 1, n_arch
      call train_xor(arch(ia), alphas(ibest(ia)), starts(rep(ia)), max_epochs, tol, okr, ep, &
                     E, O, W1, W2, rec_ep, rec_E(:, ia))
      allocate (Hm(4, arch(ia)%nh), Bm(4, n_inputs_out(arch(ia))))
      call forward(arch(ia), X, W1, W2, Hm, Bm, Zm, O)
      write (*, '(/,a,i0,3a,f5.1,a,l1,a,i0,a,es10.3)') '[', ia, '] ', trim(arch(ia)%label), &
         ':  alpha =', alphas(ibest(ia)), ',  learned =', okr, ' (after ', ep, ' epochs),  E(final) =', E
      write (*, '(a,4f9.4)') '      outputs for 001, 011, 101, 111 :', O(:, 1)
      do k = 1, arch(ia)%nh
         write (*, '(a,i0,a,4f9.4,a,3f9.3)') '      hidden neuron ', k, '          :', Hm(:, k), &
            '   weights (x1,x2,1):', W1(:, k)
      end do
      write (*, '(a,10f9.3)') '      output-neuron weights        :', W2(:, 1)
      deallocate (Hm, Bm)

      ! decision map: network output over the (x1, x2) plane, third input = 1
      write (fname, '(a,i0,a)') 'results/xor_map_', ia, '.dat'
      open (newunit=uout, file=trim(fname), status='replace', action='write')
      write (uout, '(a)') '# x1 x2 output   ('//trim(arch(ia)%label)//')'
      allocate (Hm(1, arch(ia)%nh), Bm(1, n_inputs_out(arch(ia))))
      do ig = 1, ngrid
         x1 = -0.5_dp + 2._dp*(ig - 1)/(ngrid - 1)
         do jg = 1, ngrid
            x2 = -0.5_dp + 2._dp*(jg - 1)/(ngrid - 1)
            Xg(1, :) = [x1, x2, 1._dp]
            call forward(arch(ia), Xg, W1, W2, Hm, Bm, Zg, Og)
            write (uout, '(2f8.4,f10.6)') x1, x2, Og(1, 1)
         end do
         write (uout, *)
      end do
      close (uout)
      deallocate (Hm, Bm)
   end do

   ! ---------- files for the write-up ----------
   open (newunit=uout, file='results/xor_summary.dat', status='replace', action='write')
   write (uout, '(a)') '# id neurons weights best_alpha success_pct median_epochs  label'
   do ia = 1, n_arch
      write (uout, '(i3,i5,i6,f8.2,f9.1,f12.0,3x,a)') ia, arch(ia)%nh + 1, n_weights(arch(ia)), &
         alphas(ibest(ia)), rate(ibest(ia), ia), med(ibest(ia), ia), trim(arch(ia)%label)
   end do
   close (uout)

   open (newunit=uout, file='results/xor_sweep.dat', status='replace', action='write')
   write (uout, '(a)') '# id alpha success_pct median_epochs mean_final_E  label'
   do ia = 1, n_arch
      do ja = 1, n_alpha
         write (uout, '(i3,f7.2,f9.1,f12.0,es14.5,3x,a)') ia, alphas(ja), rate(ja, ia), med(ja, ia), &
            meanE(ja, ia), trim(arch(ia)%label)
      end do
   end do
   close (uout)

   open (newunit=uout, file='results/xor_curves.dat', status='replace', action='write')
   write (uout, '(a,9(1x,a))') 'epoch', 'perc', 'h1', 'lin2', 'h2', 'h2b', 'h3', 'h4', 'skip', 'gauss'
   do k = 1, nrec
      write (uout, '(i7,9es13.5)') rec_ep(k), rec_E(k, :)
   end do
   close (uout)
   write (*, '(/,a)') 'wrote results/xor_summary.dat, xor_sweep.dat, xor_curves.dat, xor_map_*.dat'
end program xor_minimal
