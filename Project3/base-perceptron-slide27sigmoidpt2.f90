program perceptron

    implicit none

    real, parameter :: alpha = 1
    integer, parameter :: n_cases = 8
    integer :: j

    ! Training Inputs
    real :: oi(n_cases,3)
    ! Weights
    real :: w(3,1)
    ! Output
    real :: oj(4,1)
    ! Target Output
    real :: tj(n_cases,1)
    real :: delta(4,1)
    real :: otest(4,1)
    ! Timing
    real :: begintime, endtime, finaltime

    ! Example in slides (see slide 27)
    oi = transpose(reshape( [ &
        ! First 4 from slides, last 4 remaining cases
        0,0,1, &
        1,1,1, &
        1,0,1, &
        0,1,1, &
        0,0,0, &
        0,1,0, &
        1,0,0, &
        1,1,0 &
    ], [3,8]))

    tj = transpose(reshape( [ &
        0, &
        1, &
        1, &
        0, &
        0, &
        0, &
        1, &
        1 &
    ], [1,8]))

    w = transpose(reshape( [ &
        0, &
        0, &
        0 &
    ], [1,3]))


    call cpu_time(begintime)
    do j = 1, 100000
        oj = 1./(1.+ exp(-matmul(oi(1:4,:),w)))
        delta = (oj-tj(1:4,:)) * (oj * (1.-oj))
        w = w - alpha * matmul(transpose(oi(1:4,:)), delta)
    end do
    otest = 1./(1.+ exp(-matmul(oi(5:8,:),w)))
    call cpu_time(endtime)
    finaltime = endtime - begintime
    print*, finaltime
    ! Should be 0,0,1,1
    print *, otest










end program perceptron