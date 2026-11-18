program perceptron

    implicit none

    real, parameter :: alpha = 1
    integer, parameter :: n_cases = 4
    integer :: j

    ! Training Inputs
    real :: oi(n_cases,3)
    ! Weights
    real :: w(3,1)
    ! Output
    real :: oj(n_cases,1)
    ! Target Output
    real :: tj(n_cases,1)
    real :: delta(n_cases,1)

    ! XOR input
    oi = transpose(reshape( [ &
        0,0,1, &
        0,1,1, &
        1,0,1, &
        1,1,1 &
    ], [3,4]))

    tj = transpose(reshape( [ &
        0, &
        1, &
        1, &
        0 &
    ], [1,4]))

    w = transpose(reshape( [ &
        0, &
        0, &
        0 &
    ], [1,3]))

    do j = 1, 100000
        oj = 1./(1.+ exp(-matmul(oi,w)))
        delta = (oj-tj) * (oj * (1.-oj))
        w = w - alpha * matmul(transpose(oi), delta)
    end do

    print *, oj










end program perceptron