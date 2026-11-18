!=======================================================================
!  charnet.f90
!
!  PHYS 250, HW #3 -- "Vibe-coding your way into the Skynet IPO", part 2
!
!  Question: what is the most economical (simplest) neural network that
!  can do character recognition?  The assignment names MNIST but links
!  the UCI Letter Recognition set, so this program handles both:
!
!    letters : 20 000 capital letters A-Z, each described by 16 integer
!              shape features (0-15).  Rows 1-14000 train, 14001-16000
!              validate, 16001-20000 test (the dataset's authors train
!              on the first 16 000 and test on the last 4 000).
!    mnist   : 28x28-pixel handwritten digits (784 inputs).  The first
!              50 000 training images train, the last 10 000 validate,
!              the official 10 000 test images test.
!    mnist14 : the same digits averaged down to 14x14 pixels (196 inputs),
!              to test whether the input layer can be made cheaper.
!
!  The network is the object we built in class -- layers of neurons,
!  weighted sums with MATMUL, errors sent backwards with TRANSPOSE --
!  plus the standard upgrades that make many-class problems train well:
!    * tanh hidden neurons, a softmax output layer (one neuron per
!      class, outputs sum to 1) and cross-entropy error; for this pair
!      the output-layer delta is simply  o - t
!    * mini-batches (32 or 64 samples), reshuffled every epoch
!    * Adam step sizes (an adaptive learning rate for every weight)
!    * early stopping: keep the weights that score best on the
!      validation set, so the test set is never used to make a choice
!  Every architecture of the sweep is trained from several random
!  starts (spread over the CPU cores with OpenMP).  The "most
!  economical" network is the one with the fewest weights whose mean
!  validation accuracy is within one percentage point of the best
!  network of the sweep.
!
!  Build : gfortran -O3 -march=native -fopenmp charnet.f90 -o charnet
!  Run   : ./charnet letters data/letters/letter-recognition.data
!          ./charnet mnist   data/mnist
!          ./charnet mnist14 data/mnist
!  Output: results/<set>_runs.dat      one line per training run
!          results/<set>_summary.dat   one line per architecture
!          results/<set>_confusion.dat confusion matrix of the pick
!=======================================================================
module kit
   use, intrinsic :: iso_fortran_env, only: sp => real32, dp => real64, i8 => int64
   implicit none
   integer, parameter :: wp = sp           ! network arithmetic in single precision

   type rng_t                              ! Park-Miller "minimal standard",
      integer(i8) :: s = 1_i8              ! one private copy per training run
   end type rng_t

   ! ---------------- data (shared, read-only while training) ----------
   integer :: nfeat = 0, nclass = 0
   real(wp), allocatable :: Xtr(:,:), Xva(:,:), Xte(:,:)   ! (nfeat, samples)
   integer,  allocatable :: ytr(:), yva(:), yte(:)         ! labels 1..nclass
   character(len=1), allocatable :: cname(:)               ! class names

   ! ---------------- network ------------------------------------------
   type layer_t
      real(wp), allocatable :: W(:,:), b(:)                 ! W(n_out, n_in)
      real(wp), allocatable :: mW(:,:), vW(:,:), mb(:), vb(:) ! Adam memory
   end type layer_t
   type net_t
      integer :: nl = 0                                     ! weight layers
      type(layer_t), allocatable :: L(:)
   end type net_t
   type buf_t
      real(wp), allocatable :: A(:,:)                       ! (neurons, batch)
   end type buf_t

   type cfg_t
      integer  :: batch = 32, max_epochs = 300, patience = 30
      real(wp) :: lr0 = 3e-3_wp, decay = 0.99_wp             ! lr = lr0 decay^epoch
   end type cfg_t

   type result_t
      integer  :: nparam = 0, best_epoch = 0, epochs_run = 0
      real(dp) :: acc_tr = 0, acc_va = 0, acc_te = 0, seconds = 0
      integer, allocatable :: conf(:,:)                     ! conf(true, predicted)
   end type result_t

contains

   ! ================= random numbers =================================
   function urand(r) result(u)
      type(rng_t), intent(inout) :: r
      real(dp) :: u
      r%s = mod(48271_i8*r%s, 2147483647_i8)
      u = real(r%s, dp)/2147483647._dp
   end function urand

   integer function rand_int(r, n)            ! uniform integer in 1..n
      type(rng_t), intent(inout) :: r
      integer, intent(in) :: n
      rand_int = min(n, 1 + int(urand(r)*n))
   end function rand_int

   ! ================= data loading ===================================
   subroutine load_letters(path)
      character(*), intent(in) :: path
      integer, parameter :: n = 20000, ntr = 14000, nva = 2000
      real(wp), allocatable :: Xall(:,:)
      integer,  allocatable :: yall(:)
      real(wp) :: mu(16), sd(16)
      integer  :: u, ios, i, f(16)
      character(len=1) :: c

      allocate (Xall(16, n), yall(n))
      open (newunit=u, file=path, status='old', action='read', iostat=ios)
      if (ios /= 0) error stop 'cannot open the letter-recognition data file'
      do i = 1, n
         read (u, *, iostat=ios) c, f               ! e.g.  T,2,8,3,5,1,8,13,0,6,6,10,8,0,8,0,8
         if (ios /= 0) error stop 'unreadable line in the letter-recognition data'
         yall(i) = iachar(c) - iachar('A') + 1
         Xall(:, i) = real(f, wp)
      end do
      close (u)
      nfeat = 16
      nclass = 26
      cname = [(achar(iachar('A') + i - 1), i = 1, 26)]

      Xtr = Xall(:, 1:ntr);                   ytr = yall(1:ntr)
      Xva = Xall(:, ntr + 1:ntr + nva);       yva = yall(ntr + 1:ntr + nva)
      Xte = Xall(:, ntr + nva + 1:n);         yte = yall(ntr + nva + 1:n)

      ! standardise every feature with the TRAINING mean and spread
      mu = sum(Xtr, dim=2)/ntr
      do i = 1, 16
         sd(i) = sqrt(sum((Xtr(i, :) - mu(i))**2)/ntr)
      end do
      do i = 1, size(Xtr, 2)
         Xtr(:, i) = (Xtr(:, i) - mu)/sd
      end do
      do i = 1, size(Xva, 2)
         Xva(:, i) = (Xva(:, i) - mu)/sd
      end do
      do i = 1, size(Xte, 2)
         Xte(:, i) = (Xte(:, i) - mu)/sd
      end do
   end subroutine load_letters

   integer function be32(b)                ! big-endian 32-bit integer (IDX header)
      integer(1), intent(in) :: b(4)
      integer :: k
      be32 = 0
      do k = 1, 4
         be32 = ior(ishft(be32, 8), iand(int(b(k)), 255))
      end do
   end function be32

   subroutine read_idx_images(path, X)
      character(*), intent(in) :: path
      real(wp), allocatable, intent(out) :: X(:,:)
      integer(1) :: hdr(16)
      integer(1), allocatable :: raw(:,:)
      integer :: u, ios, n, npix
      open (newunit=u, file=path, access='stream', form='unformatted', status='old', &
            action='read', iostat=ios)
      if (ios /= 0) error stop 'cannot open an MNIST image file'
      read (u) hdr
      if (be32(hdr(1:4)) /= 2051) error stop 'not an IDX image file'
      n = be32(hdr(5:8))
      npix = be32(hdr(9:12))*be32(hdr(13:16))
      allocate (raw(npix, n))
      read (u) raw
      close (u)
      X = real(iand(int(raw), 255), wp)/255._wp      ! pixels 0..255 -> 0..1
   end subroutine read_idx_images

   subroutine read_idx_labels(path, y)
      character(*), intent(in) :: path
      integer, allocatable, intent(out) :: y(:)
      integer(1) :: hdr(8)
      integer(1), allocatable :: raw(:)
      integer :: u, ios, n
      open (newunit=u, file=path, access='stream', form='unformatted', status='old', &
            action='read', iostat=ios)
      if (ios /= 0) error stop 'cannot open an MNIST label file'
      read (u) hdr
      if (be32(hdr(1:4)) /= 2049) error stop 'not an IDX label file'
      n = be32(hdr(5:8))
      allocate (raw(n))
      read (u) raw
      close (u)
      y = iand(int(raw), 255) + 1                    ! digit d -> class d+1
   end subroutine read_idx_labels

   ! average every 2x2 block of pixels: 28x28 image -> 14x14 image
   ! (a fixed layer with no trainable weights; it cuts the inputs from 784 to 196)
   subroutine pool2x2(X)
      real(wp), allocatable, intent(inout) :: X(:,:)
      real(wp), allocatable :: Y(:,:)
      real(wp) :: M(28, 28)
      integer :: i
      allocate (Y(196, size(X, 2)))
      do i = 1, size(X, 2)
         M = reshape(X(:, i), [28, 28])
         Y(:, i) = reshape(0.25_wp*(M(1::2, 1::2) + M(2::2, 1::2) + M(1::2, 2::2) + M(2::2, 2::2)), [196])
      end do
      call move_alloc(Y, X)
   end subroutine pool2x2

   subroutine load_mnist(dir, pooled)
      character(*), intent(in) :: dir
      logical,      intent(in) :: pooled
      real(wp), allocatable :: Xall(:,:)
      integer,  allocatable :: yall(:)
      integer :: i
      call read_idx_images(dir//'/train-images-idx3-ubyte', Xall)
      call read_idx_labels(dir//'/train-labels-idx1-ubyte', yall)
      call read_idx_images(dir//'/t10k-images-idx3-ubyte', Xte)
      call read_idx_labels(dir//'/t10k-labels-idx1-ubyte', yte)
      if (pooled) then
         call pool2x2(Xall)
         call pool2x2(Xte)
      end if
      nfeat = size(Xall, 1)
      nclass = 10
      cname = [(achar(iachar('0') + i - 1), i = 1, 10)]
      Xtr = Xall(:, 1:50000);       ytr = yall(1:50000)
      Xva = Xall(:, 50001:60000);   yva = yall(50001:60000)
   end subroutine load_mnist

   ! ================= the network ====================================
   integer function n_params(sizes)
      integer, intent(in) :: sizes(:)
      integer :: l
      n_params = 0
      do l = 1, size(sizes) - 1
         n_params = n_params + sizes(l + 1)*(sizes(l) + 1)     ! weights + biases
      end do
   end function n_params

   subroutine net_init(net, sizes, r)
      type(net_t), intent(out) :: net
      integer,     intent(in)  :: sizes(:)          ! [n_in, hidden..., n_out]
      type(rng_t), intent(inout) :: r
      integer  :: l, i, j, nin, nout
      real(dp) :: lim
      net%nl = size(sizes) - 1
      allocate (net%L(net%nl))
      do l = 1, net%nl
         nin = sizes(l)
         nout = sizes(l + 1)
         allocate (net%L(l)%W(nout, nin), net%L(l)%b(nout))
         lim = sqrt(6._dp/(nin + nout))             ! Glorot / Xavier uniform start
         do j = 1, nin
            do i = 1, nout
               net%L(l)%W(i, j) = real((2._dp*urand(r) - 1._dp)*lim, wp)
            end do
         end do
         net%L(l)%b = 0
         allocate (net%L(l)%mW(nout, nin), net%L(l)%vW(nout, nin), &
                   net%L(l)%mb(nout), net%L(l)%vb(nout))
         net%L(l)%mW = 0
         net%L(l)%vW = 0
         net%L(l)%mb = 0
         net%L(l)%vb = 0
      end do
   end subroutine net_init

   subroutine softmax_cols(Z)
      real(wp), intent(inout) :: Z(:,:)
      integer :: j
      do j = 1, size(Z, 2)
         Z(:, j) = exp(Z(:, j) - maxval(Z(:, j)))
         Z(:, j) = Z(:, j)/sum(Z(:, j))
      end do
   end subroutine softmax_cols

   ! A(l)%A(:, 1:nb) = output of layer l for the nb samples (columns) of X
   subroutine forward(net, X, A)
      type(net_t), intent(in)    :: net
      real(wp),    intent(in)    :: X(:,:)
      type(buf_t), intent(inout) :: A(:)
      integer :: l, j, nb
      nb = size(X, 2)
      do l = 1, net%nl
         if (l == 1) then
            A(1)%A(:, 1:nb) = matmul(net%L(1)%W, X)
         else
            A(l)%A(:, 1:nb) = matmul(net%L(l)%W, A(l - 1)%A(:, 1:nb))
         end if
         do j = 1, nb
            A(l)%A(:, j) = A(l)%A(:, j) + net%L(l)%b
         end do
         if (l < net%nl) then
            A(l)%A(:, 1:nb) = tanh(A(l)%A(:, 1:nb))
         else
            call softmax_cols(A(l)%A(:, 1:nb))
         end if
      end do
   end subroutine forward

   subroutine adam(Ly, gW, gb, lr, t)
      type(layer_t), intent(inout) :: Ly
      real(wp), intent(in) :: gW(:,:), gb(:), lr
      integer,  intent(in) :: t
      real(wp), parameter :: b1 = 0.9_wp, b2 = 0.999_wp, eps = 1e-8_wp
      real(wp) :: a
      a = lr*sqrt(1 - b2**t)/(1 - b1**t)              ! bias-corrected step size
      Ly%mW = b1*Ly%mW + (1 - b1)*gW
      Ly%vW = b2*Ly%vW + (1 - b2)*gW**2
      Ly%W  = Ly%W - a*Ly%mW/(sqrt(Ly%vW) + eps)
      Ly%mb = b1*Ly%mb + (1 - b1)*gb
      Ly%vb = b2*Ly%vb + (1 - b2)*gb**2
      Ly%b  = Ly%b - a*Ly%mb/(sqrt(Ly%vb) + eps)
   end subroutine adam

   ! one mini-batch: forward, back-propagate, Adam update
   subroutine train_step(net, X, y, A, D, lr, t)
      type(net_t), intent(inout) :: net
      real(wp),    intent(in)    :: X(:,:)
      integer,     intent(in)    :: y(:)
      type(buf_t), intent(inout) :: A(:), D(:)
      real(wp),    intent(in)    :: lr
      integer,     intent(in)    :: t
      real(wp), allocatable :: gW(:,:), gb(:)
      integer :: l, j, nb, nl
      nb = size(X, 2)
      nl = net%nl
      call forward(net, X, A)
      D(nl)%A(:, 1:nb) = A(nl)%A(:, 1:nb)            ! softmax + cross-entropy:
      do j = 1, nb                                    !   delta = o - t
         D(nl)%A(y(j), j) = D(nl)%A(y(j), j) - 1
      end do
      D(nl)%A(:, 1:nb) = D(nl)%A(:, 1:nb)/nb
      do l = nl, 1, -1
         if (l > 1) then
            gW = matmul(D(l)%A(:, 1:nb), transpose(A(l - 1)%A(:, 1:nb)))
            D(l - 1)%A(:, 1:nb) = matmul(transpose(net%L(l)%W), D(l)%A(:, 1:nb)) &
                                  *(1 - A(l - 1)%A(:, 1:nb)**2)       ! tanh' = 1 - o^2
         else
            gW = matmul(D(1)%A(:, 1:nb), transpose(X))
         end if
         gb = sum(D(l)%A(:, 1:nb), dim=2)
         call adam(net%L(l), gW, gb, lr, t)
      end do
   end subroutine train_step

   subroutine evaluate(net, sizes, X, y, acc, conf)
      type(net_t), intent(in) :: net
      integer,     intent(in) :: sizes(:)
      real(wp),    intent(in) :: X(:,:)
      integer,     intent(in) :: y(:)
      real(dp),    intent(out) :: acc
      integer, intent(inout), optional :: conf(:,:)
      integer, parameter :: chunk = 1000
      type(buf_t), allocatable :: A(:)
      integer :: i0, i1, j, l, nl, ncorrect, p
      nl = size(sizes) - 1
      allocate (A(nl))
      do l = 1, nl
         allocate (A(l)%A(sizes(l + 1), chunk))
      end do
      ncorrect = 0
      do i0 = 1, size(X, 2), chunk
         i1 = min(i0 + chunk - 1, size(X, 2))
         call forward(net, X(:, i0:i1), A)
         do j = 1, i1 - i0 + 1
            p = maxloc(A(nl)%A(:, j), dim=1)                   ! predicted class
            if (p == y(i0 + j - 1)) ncorrect = ncorrect + 1
            if (present(conf)) conf(y(i0 + j - 1), p) = conf(y(i0 + j - 1), p) + 1
         end do
      end do
      acc = 100._dp*ncorrect/size(X, 2)
   end subroutine evaluate

   ! one complete training run of one architecture from one random start
   subroutine train_run(hidden, r0, cfg, res)
      integer,        intent(in)  :: hidden(:)
      type(rng_t),    intent(in)  :: r0
      type(cfg_t),    intent(in)  :: cfg
      type(result_t), intent(out) :: res
      integer,  allocatable :: sizes(:), idx(:), yb(:)
      real(wp), allocatable :: Xb(:,:)
      type(buf_t), allocatable :: A(:), D(:)
      type(net_t) :: net, best
      type(rng_t) :: r
      real(wp) :: lr
      real(dp) :: acc
      integer  :: ntr, nl, l, ep, i, j, k, nb, t, tmp, since_best
      integer(i8) :: c0, c1, crate

      call system_clock(c0, crate)
      r = r0
      sizes = [nfeat, hidden, nclass]
      nl = size(sizes) - 1
      call net_init(net, sizes, r)
      res%nparam = n_params(sizes)
      allocate (A(nl), D(nl))
      do l = 1, nl
         allocate (A(l)%A(sizes(l + 1), cfg%batch), D(l)%A(sizes(l + 1), cfg%batch))
      end do
      ntr = size(Xtr, 2)
      allocate (Xb(nfeat, cfg%batch), yb(cfg%batch))
      idx = [(i, i = 1, ntr)]

      t = 0
      best = net
      res%acc_va = -1
      since_best = 0
      do ep = 1, cfg%max_epochs
         lr = cfg%lr0*cfg%decay**(ep - 1)
         do i = ntr, 2, -1                          ! reshuffle (Fisher-Yates)
            j = rand_int(r, i)
            tmp = idx(i)
            idx(i) = idx(j)
            idx(j) = tmp
         end do
         do i = 1, ntr, cfg%batch
            nb = min(cfg%batch, ntr - i + 1)
            do k = 1, nb
               Xb(:, k) = Xtr(:, idx(i + k - 1))
               yb(k) = ytr(idx(i + k - 1))
            end do
            t = t + 1
            call train_step(net, Xb(:, 1:nb), yb(1:nb), A, D, lr, t)
         end do
         call evaluate(net, sizes, Xva, yva, acc)  ! early stopping on validation
         if (acc > res%acc_va) then
            res%acc_va = acc
            res%best_epoch = ep
            best = net
            since_best = 0
         else
            since_best = since_best + 1
            if (since_best >= cfg%patience) exit
         end if
      end do
      res%epochs_run = min(ep, cfg%max_epochs)

      allocate (res%conf(nclass, nclass))
      res%conf = 0
      call evaluate(best, sizes, Xte, yte, res%acc_te, res%conf)
      call evaluate(best, sizes, Xtr, ytr, res%acc_tr)
      call system_clock(c1)
      res%seconds = real(c1 - c0, dp)/real(crate, dp)
   end subroutine train_run

   function arch_label(hidden) result(s)
      integer, intent(in) :: hidden(:)
      character(len=32) :: s
      integer :: l
      write (s, '(i0)') nfeat
      do l = 1, size(hidden)
         write (s, '(a,a,i0)') trim(s), '-', hidden(l)
      end do
      write (s, '(a,a,i0)') trim(s), '-', nclass
   end function arch_label

end module kit


program charnet
   use kit
   implicit none
   character(len=256) :: dset, path
   type(cfg_t) :: cfg
   integer, allocatable :: hid(:,:), depth(:), seedv(:), conf(:,:), run_a(:), run_s(:), order(:)
   type(result_t), allocatable :: res(:,:)
   type(rng_t),    allocatable :: starts(:)
   real(dp), allocatable :: mte(:), ste(:), mva(:), mtr(:), mep(:), msec(:)
   integer,  allocatable :: npar(:)
   real(dp) :: u, best_va
   integer  :: narch, nseed, nrun, ia, is, irun, k, i, j, upick, uo, nseedrng, ndone
   integer  :: pi, pj, cnt
   integer(i8) :: c0, c1, crate
   character(len=32) :: lab

   call get_command_argument(1, dset)
   call get_command_argument(2, path)

   select case (trim(dset))
   case ('letters')
      if (len_trim(path) == 0) path = 'data/letters/letter-recognition.data'
      call load_letters(trim(path))
      cfg = cfg_t(32, 300, 30, 3e-3_wp, 0.99_wp)
      nseed = 10
      depth = [0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2, 2, 2]
      hid = reshape([0, 0,   4, 0,   8, 0,  12, 0,  16, 0,  24, 0,  32, 0,  48, 0,  64, 0, &
                     96, 0, 128, 0, 192, 0, 256, 0, 512, 0, &
                     16, 16, 32, 32, 64, 64, 128, 128], [2, 18])
   case ('mnist', 'mnist14')
      if (len_trim(path) == 0) path = 'data/mnist'
      call load_mnist(trim(path), pooled=(trim(dset) == 'mnist14'))
      cfg = cfg_t(64, 100, 10, 1e-3_wp, 0.97_wp)
      nseed = 5
      depth = [0, 1, 1, 1, 1, 1, 1, 1, 1, 1, 2, 2]
      hid = reshape([0, 0,   4, 0,   8, 0,  16, 0,  32, 0,  64, 0, 100, 0, 128, 0, 256, 0, &
                     512, 0, 32, 32, 64, 64], [2, 12])   ! 784-100-10 is the network of our slides
   case default
      write (*, '(a)') 'usage:  ./charnet letters [path/to/letter-recognition.data]'
      write (*, '(a)') '        ./charnet mnist   [directory with the four MNIST idx files]'
      write (*, '(a)') '        ./charnet mnist14 [same directory]   (images averaged down to 14x14)'
      error stop
   end select
   narch = size(depth)
   call execute_command_line('mkdir -p results')

   write (*, '(5a)') '=== ', trim(dset), ': ', 'character recognition, architecture sweep ==='
   write (*, '(a,i0,a,i0,a,i0,a,i0,a,i0)') '    inputs ', nfeat, ', classes ', nclass, &
      ', train ', size(Xtr, 2), ', validate ', size(Xva, 2), ', test ', size(Xte, 2)
   write (*, '(a,i0,a,i0,a,i0,a,es8.1,a,f5.3)') '    batch ', cfg%batch, ', max epochs ', &
      cfg%max_epochs, ', patience ', cfg%patience, ', Adam lr ', cfg%lr0, ' x decay^epoch, decay ', cfg%decay

   ! the same random starts are used for every architecture
   call random_seed(size=nseedrng)
   allocate (seedv(nseedrng))
   seedv = [(7919*k + 2718, k = 1, nseedrng)]
   call random_seed(put=seedv)
   allocate (starts(nseed))
   do is = 1, nseed
      call random_number(u)
      starts(is)%s = 1_i8 + int(u*2147483645._dp, i8)
   end do

   ! list all runs, most expensive first (better load balance across threads)
   nrun = narch*nseed
   allocate (run_a(nrun), run_s(nrun), order(nrun), res(nseed, narch), npar(narch))
   do ia = 1, narch
      npar(ia) = n_params([nfeat, hid(1:depth(ia), ia), nclass])
   end do
   k = 0
   do ia = 1, narch
      do is = 1, nseed
         k = k + 1
         run_a(k) = ia
         run_s(k) = is
      end do
   end do
   order = [(k, k = 1, nrun)]
   do i = 2, nrun                       ! insertion sort by decreasing size
      k = order(i)
      j = i - 1
      do while (j >= 1)
         if (npar(run_a(order(j))) >= npar(run_a(k))) exit
         order(j + 1) = order(j)
         j = j - 1
      end do
      order(j + 1) = k
   end do

   call system_clock(c0, crate)
   ndone = 0
   !$omp parallel do schedule(dynamic, 1) private(ia, is)
   do irun = 1, nrun
      ia = run_a(order(irun))
      is = run_s(order(irun))
      call train_run(hid(1:depth(ia), ia), starts(is), cfg, res(is, ia))
      !$omp critical
      ndone = ndone + 1
      write (*, '(a,i3,a,i3,3a,i0,a,i0,a,f6.2,a,f6.2,a,i4,a,f7.1,a)') '  [', ndone, '/', nrun, &
         ']  ', arch_label(hid(1:depth(ia), ia)), ' seed ', is, ',  ', npar(ia), ' weights:  test ', &
         res(is, ia)%acc_te, ' %,  val ', res(is, ia)%acc_va, ' %,  best epoch', &
         res(is, ia)%best_epoch, ',', res(is, ia)%seconds, ' s'
      flush (6)
      !$omp end critical
   end do
   !$omp end parallel do
   call system_clock(c1)

   ! ---------------- per-architecture statistics -----------------------
   allocate (mte(narch), ste(narch), mva(narch), mtr(narch), mep(narch), msec(narch))
   do ia = 1, narch
      mte(ia) = sum(res(:, ia)%acc_te)/nseed
      ste(ia) = sqrt(sum((res(:, ia)%acc_te - mte(ia))**2)/max(1, nseed - 1))
      mva(ia) = sum(res(:, ia)%acc_va)/nseed
      mtr(ia) = sum(res(:, ia)%acc_tr)/nseed
      mep(ia) = sum(real(res(:, ia)%best_epoch, dp))/nseed
      msec(ia) = sum(res(:, ia)%seconds)/nseed
   end do

   open (newunit=uo, file='results/'//trim(dset)//'_runs.dat', status='replace', action='write')
   write (uo, '(a)') '# arch nparam seed best_epoch epochs_run acc_train acc_val acc_test seconds  label'
   do ia = 1, narch
      do is = 1, nseed
         write (uo, '(i4,i8,i5,2i6,3f9.3,f10.2,3x,a)') ia, npar(ia), is, res(is, ia)%best_epoch, &
            res(is, ia)%epochs_run, res(is, ia)%acc_tr, res(is, ia)%acc_va, res(is, ia)%acc_te, &
            res(is, ia)%seconds, trim(arch_label(hid(1:depth(ia), ia)))
      end do
   end do
   close (uo)

   open (newunit=uo, file='results/'//trim(dset)//'_summary.dat', status='replace', action='write')
   write (uo, '(a)') 'arch depth h1 h2 nparam test std_test min_test max_test val train best_epoch seconds label'
   do ia = 1, narch
      write (uo, '(i4,i3,2i5,i8,4f9.3,2f9.3,f8.1,f9.2,3x,a)') ia, depth(ia), hid(:, ia), npar(ia), &
         mte(ia), ste(ia), minval(res(:, ia)%acc_te), maxval(res(:, ia)%acc_te), mva(ia), mtr(ia), &
         mep(ia), msec(ia), trim(arch_label(hid(1:depth(ia), ia)))
   end do
   close (uo)

   write (*, '(/,a,i0,a,f7.1,a)') '=== summary over ', nseed, ' random starts (sweep wall time ', &
      real(c1 - c0, dp)/crate, ' s) ==='
   write (*, '(a)') '   network           weights    test acc (%)      val (%)  train (%)  best epoch'
   do ia = 1, narch
      write (*, '(3x,a16,i9,f10.2,a,f5.2,f11.2,f10.2,f11.1)') arch_label(hid(1:depth(ia), ia)), &
         npar(ia), mte(ia), ' +-', ste(ia), mva(ia), mtr(ia), mep(ia)
   end do

   ! ---------------- the most economical network ------------------------
   best_va = maxval(mva)
   upick = 0
   do ia = 1, narch
      if (mva(ia) >= best_va - 1._dp) then
         if (upick == 0) then
            upick = ia
         else if (npar(ia) < npar(upick)) then
            upick = ia
         end if
      end if
   end do
   write (*, '(/,a,f6.2,a)') 'best mean validation accuracy in the sweep: ', best_va, ' %'
   write (*, '(3a,i0,a,f6.2,a,f5.2,a)') 'most economical network (fewest weights within 1 point of it): ', &
      trim(arch_label(hid(1:depth(upick), upick))), ' with ', npar(upick), ' weights, test accuracy ', &
      mte(upick), ' +- ', ste(upick), ' %'
   do k = 1, 2
      u = merge(90._dp, 95._dp, k == 1)
      j = 0
      do ia = 1, narch
         if (mte(ia) >= u) then
            if (j == 0) then
               j = ia
            else if (npar(ia) < npar(j)) then
               j = ia
            end if
         end if
      end do
      if (j > 0) then
         write (*, '(a,f4.0,3a,i0,a)') 'smallest network with mean test accuracy >= ', u, ' %: ', &
            trim(arch_label(hid(1:depth(j), j))), ' (', npar(j), ' weights)'
      else
         write (*, '(a,f4.0,a)') 'no network reached ', u, ' % mean test accuracy'
      end if
   end do

   ! confusion matrix of the pick, summed over its random starts
   allocate (conf(nclass, nclass))
   conf = 0
   do is = 1, nseed
      conf = conf + res(is, upick)%conf
   end do
   lab = arch_label(hid(1:depth(upick), upick))
   open (newunit=uo, file='results/'//trim(dset)//'_confusion.dat', status='replace', action='write')
   write (uo, '(3a,i0,a)') '# confusion matrix of ', trim(lab), ' summed over ', nseed, &
      ' starts; row = true class, column = predicted class'
   write (uo, '(a3,*(5x,a1))') '#', (cname(j), j = 1, nclass)
   do i = 1, nclass
      write (uo, '(a3,*(i6))') cname(i), conf(i, :)
   end do
   close (uo)

   write (*, '(/,3a)') 'most frequent mistakes of ', trim(lab), ' (true -> predicted, test set, all starts):'
   do k = 1, 8
      cnt = 0
      pi = 1
      pj = 1
      do i = 1, nclass
         do j = 1, nclass
            if (i /= j .and. conf(i, j) > cnt) then
               cnt = conf(i, j)
               pi = i
               pj = j
            end if
         end do
      end do
      if (cnt == 0) exit
      write (*, '(4x,a,a,a,i5)') cname(pi), ' -> ', cname(pj), cnt
      conf(pi, pj) = -1
   end do
   write (*, '(/,5a)') 'wrote results/', trim(dset), '_runs.dat, _summary.dat, _confusion.dat'
end program charnet
