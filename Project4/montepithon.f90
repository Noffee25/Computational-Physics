program montepi

    implicit none

    double precision :: x, y, approxpi, approxerror, error
    double precision :: pi = 3.1415926535897931d0
    integer :: j
    integer :: N = 1e9
    integer :: N_circ = 0

    open (unit=1, file='piNvary.out', status='unknown')
    open (unit=2, file='pierror.out', status='unknown')
    call random_seed()
    do j = 1, N
        call random_number(x)
        call random_number(y)
        if ( (x**2 + y**2) <= (1) ) then
            N_circ = N_circ + 1
        endif
        approxpi = 4. * (dble(N_circ)/dble(j))
        approxerror = sqrt( pi*(4-pi) / j )
        error = abs( pi-approxpi )
        if (j > 10000) then
            if ( mod(j,10000) == 0 ) then
                write(1,*) approxpi, j
                write(2,*) approxerror, error, j
            endif
        else 
            write(1,*) approxpi, j
            write(2,*) approxerror, error, j
        endif
    end do
    

    stop
end program montepi