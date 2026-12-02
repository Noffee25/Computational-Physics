program oppenheimer
    implicit none

    real :: x, y, z, E, Ef, theta, phi, rn1, rn2, rn3, rn4, vx, vy, vz, sx, sy, sz, xelast, xabsor, dnext, sigma, A, backct, travct, absct, angl, opbacktravct, Pabsorb, Pback, Ptrav, Popbacktrav, CrossSectSum, CrossSect
    real :: Earray(40000), XSarray(40000) ! Arrays for input file columns
    real :: pi = 3.14159265
    real :: rho = 1.62 ! Density of Graphite, given in Physics of The Manhattan Project Book
    real :: N_a = 6.022e23
    integer :: D ! Found optimal thickness (in cm)
    integer :: n = 10000 ! Number of neutrons simulated
    integer :: n_row, j, k, io
    ! For subroutines
    real :: anumbe = 12
    integer :: ix = 12345
    common ix, anumbe


    open (unit=1, file='u235fission.in', status='unknown')
    n_row = 0
    do 
        read(1,*, iostat=io) Earray(n_row+1), XSarray(n_row+1)
        if (io /= 0) then
            exit
        endif
        n_row = n_row + 1
    end do
    close(1)
    ! When a transmission or backscatter even happens we cannot just find where the energies are equal and take the cross-section
    ! since it isn't guaranteed that energy exists in the file (discrete points)
    ! To remedy this we will take the closest energy found via iterating and finding the smallest abs value energy difference:
    ! subroutine closestE(curE, CrossSect, Earray, XSarray, n_row)
    !     integer :: kbest ! k value keeping track of smallest difference, starts at the first value
    !     real :: diff ! the difference between energies
    !     real :: Earray(n_row), XSarray(n_row)
    !    
    !     kbest = 1
    !     do k = 1, n_row
    !         diff = abs(curE - Earray(k))
    !         if (diff < abs(curE - Earray(kbest)) ) then 
    !             kbest = k
    !         endif
    !     end do
    !     CrossSect = XSarray(kbest)
    ! return 
    ! end 
    open (unit=2, file='findOptimalDCrossSectionMethod.out', status='unknown')
    do D = 1, 250 ! Varying the thickness from 1cm to 250cm
        backct = 0
        travct = 0
        absct = 0
        CrossSectSum = 0
        do j = 1, n ! Doing this loop for n neutrons per D
            x = 0
            y = 0
            z = 0
            ! Setup per neutron
            ! ************************************************
            ! Step 2 - Initial Energy
            call ENERGY(E)

            ! Step 3 - Randomize Entry Angles
            call RANDM(rn1)
            call RANDM(rn2)
            phi = rn1 * (2 * pi)  ! Azimuthal angle
            theta = acos(rn2)     ! Polar angle 

            ! Step 4 - Build Velocity Unit Vector
            vx = sin(theta) * cos(phi)
            vy = sin(theta) * sin(phi)
            vz = cos(theta)
            ! ************************************************
            do while (.true.)
                ! Step 5 - Call XSECT(ENE,XELAST,XABSOR) and determine dnext (distance to next interaction), formula given in reactor2.pdf
                call XSECT(E, xelast, xabsor)
                call RANDM(rn3)
                sigma = xelast + xabsor ! Total cross sectional area
                dnext = - ( log(rn3) * anumbe ) / ( sigma * rho * N_a)

                ! Step 6 - Calculate new positions
                x = x + (vx * dnext)
                y = y + (vy * dnext)
                z = z + (vz * dnext)

                ! Step 7 - Backscatter/Traverse/Absorb check
                if (z<0) then 
                    backct = backct + 1
                    call closestE(E, CrossSect, Earray, XSarray, n_row)
                    CrossSectSum = CrossSectSum + CrossSect
                    exit
                elseif (z>D) then
                    travct = travct + 1
                    call closestE(E, CrossSect, Earray, XSarray, n_row)
                    CrossSectSum = CrossSectSum + CrossSect
                    exit
                elseif (0<z .and. z<D) then
                    ! There are two possibilities when within the graphite slab, since it interacts with the carbon nuclei: 
                    ! either the neutron was absorbed or elastic collision. The probability of absorbtion is given by P=xabsor/sigma (0<P<1).
                    ! So, we can generate a random number, rn4. If rn4 < P, then absorbed
                    call RANDM(rn4)
                    if (rn4 < (xabsor/sigma)) then
                        absct = absct + 1
                        exit
                    endif
                endif

                ! Step 8 - Call ELOSS(ENE,ANGL,ENEAFT) to find energy loss and scattering angle
                call ELOSS(E,angl,Ef)

                ! Step 9 - Call EULER(EX,EY,EZ,ANGL,SX,SY,SZ) to find new trajectory
                call EULER(vx,vy,vz,angl,sx,sy,sz)

                ! Step 10 - Loop back
                E = Ef
                vx = sx 
                vy = sy 
                vz = sz
            end do
        end do
        Pback = backct / n
        Pabsorb = absct / n
        Ptrav = travct / n
        write(2,*) Pback, Pabsorb, Ptrav, CrossSectSum, D
    end do






















    ! open (unit=1, file='transmitSpectrumOptimalD.out', status='unknown')
    ! backct = 0
    ! travct = 0
    ! absct = 0
    ! opbacktravct = 0
    ! do j = 1, n ! Doing this loop for n neutrons at D=65cm
    !     x = 0
    !     y = 0
    !     z = 0
    !     ! Setup per neutron
    !     ! ************************************************
    !     ! Step 2 - Initial Energy
    !     call ENERGY(E)

    !     ! Step 3 - Randomize Entry Angles
    !     call RANDM(rn1)
    !     call RANDM(rn2)
    !     phi = rn1 * (2 * pi)  ! Azimuthal angle
    !     theta = acos(rn2)     ! Polar angle 

    !     ! Step 4 - Build Velocity Unit Vector
    !     vx = sin(theta) * cos(phi)
    !     vy = sin(theta) * sin(phi)
    !     vz = cos(theta)
    !     ! ************************************************
    !     do while (.true.)
    !         ! Step 5 - Call XSECT(ENE,XELAST,XABSOR) and determine dnext (distance to next interaction), formula given in reactor2.pdf
    !         call XSECT(E, xelast, xabsor)
    !         call RANDM(rn3)
    !         sigma = xelast + xabsor ! Total cross sectional area
    !         dnext = - ( log(rn3) * anumbe ) / ( sigma * rho * N_a)

    !         ! Step 6 - Calculate new positions
    !         x = x + (vx * dnext)
    !         y = y + (vy * dnext)
    !         z = z + (vz * dnext)

    !         ! Step 7 - Backscatter/Traverse/Absorb check
    !         if (z<0) then 
    !             backct = backct + 1
    !             if (E < 5e-4) then
    !                 opbacktravct = opbacktravct + 1
    !             endif
    !             exit
    !         elseif (z>D) then
    !             travct = travct + 1
    !             write(1,*) E, j
    !             if (E < 5e-4) then ! Since E is in MeV. Check if E beneath 500eV
    !                 opbacktravct = opbacktravct + 1
    !             endif
    !             exit
    !         elseif (0<z .and. z<D) then
    !             ! There are two possibilities when within the graphite slab, since it interacts with the carbon nuclei: 
    !             ! either the neutron was absorbed or elastic collision. The probability of absorbtion is given by P=xabsor/sigma (0<P<1).
    !             ! So, we can generate a random number, rn4. If rn4 < P, then absorbed
    !             call RANDM(rn4)
    !             if (rn4 < (xabsor/sigma)) then
    !                 absct = absct + 1
    !                 exit
    !             endif
    !         endif

    !         ! Step 8 - Call ELOSS(ENE,ANGL,ENEAFT) to find energy loss and scattering angle
    !         call ELOSS(E,angl,Ef)

    !         ! Step 9 - Call EULER(EX,EY,EZ,ANGL,SX,SY,SZ) to find new trajectory
    !         call EULER(vx,vy,vz,angl,sx,sy,sz)

    !         ! Step 10 - Loop back
    !         E = Ef
    !         vx = sx 
    !         vy = sy 
    !         vz = sz
    !     end do
    ! end do

    







    ! open (unit=1, file='findOptimalD.out', status='unknown')
    ! do D = 1, 250 ! Varying the thickness from 1cm to 250cm
    !     backct = 0
    !     travct = 0
    !     absct = 0
    !     opbacktravct = 0
    !     do j = 1, n ! Doing this loop for n neutrons per D
    !         x = 0
    !         y = 0
    !         z = 0
    !         ! Setup per neutron
    !         ! ************************************************
    !         ! Step 2 - Initial Energy
    !         call ENERGY(E)

    !         ! Step 3 - Randomize Entry Angles
    !         call RANDM(rn1)
    !         call RANDM(rn2)
    !         phi = rn1 * (2 * pi)  ! Azimuthal angle
    !         theta = acos(rn2)     ! Polar angle 

    !         ! Step 4 - Build Velocity Unit Vector
    !         vx = sin(theta) * cos(phi)
    !         vy = sin(theta) * sin(phi)
    !         vz = cos(theta)
    !         ! ************************************************
    !         do while (.true.)
    !             ! Step 5 - Call XSECT(ENE,XELAST,XABSOR) and determine dnext (distance to next interaction), formula given in reactor2.pdf
    !             call XSECT(E, xelast, xabsor)
    !             call RANDM(rn3)
    !             sigma = xelast + xabsor ! Total cross sectional area
    !             dnext = - ( log(rn3) * anumbe ) / ( sigma * rho * N_a)

    !             ! Step 6 - Calculate new positions
    !             x = x + (vx * dnext)
    !             y = y + (vy * dnext)
    !             z = z + (vz * dnext)

    !             ! Step 7 - Backscatter/Traverse/Absorb check
    !             if (z<0) then 
    !                 backct = backct + 1
    !                 if (E < 5e-4) then
    !                     opbacktravct = opbacktravct + 1
    !                 endif
    !                 exit
    !             elseif (z>D) then
    !                 travct = travct + 1
    !                 if (E < 5e-4) then ! Since E is in MeV. Check if E beneath 500eV
    !                     opbacktravct = opbacktravct + 1
    !                 endif
    !                 exit
    !             elseif (0<z .and. z<D) then
    !                 ! There are two possibilities when within the graphite slab, since it interacts with the carbon nuclei: 
    !                 ! either the neutron was absorbed or elastic collision. The probability of absorbtion is given by P=xabsor/sigma (0<P<1).
    !                 ! So, we can generate a random number, rn4. If rn4 < P, then absorbed
    !                 call RANDM(rn4)
    !                 if (rn4 < (xabsor/sigma)) then
    !                     absct = absct + 1
    !                     exit
    !                 endif
    !             endif

    !             ! Step 8 - Call ELOSS(ENE,ANGL,ENEAFT) to find energy loss and scattering angle
    !             call ELOSS(E,angl,Ef)

    !             ! Step 9 - Call EULER(EX,EY,EZ,ANGL,SX,SY,SZ) to find new trajectory
    !             call EULER(vx,vy,vz,angl,sx,sy,sz)

    !             ! Step 10 - Loop back
    !             E = Ef
    !             vx = sx 
    !             vy = sy 
    !             vz = sz
    !         end do
    !     end do
    !     Pback = backct / n
    !     Pabsorb = absct / n
    !     Ptrav = travct / n
    !     Popbacktrav = opbacktravct / n
    !     write(1,*) Pback, Pabsorb, Ptrav, Popbacktrav, D
    ! end do

        ! ! For Thermal, E = 0.0253 eV, which is 2.53e-8 MeV - found in The Physics of the Manhattan Project Book or via google search
    ! open (unit=1, file='findOptimalDThermal.out', status='unknown')
    ! do D = 1, 250 ! Varying the thickness from 1cm to 250cm
    !     backct = 0
    !     travct = 0
    !     absct = 0
    !     opbacktravct = 0
    !     do j = 1, n ! Doing this loop for n neutrons per D
    !         x = 0
    !         y = 0
    !         z = 0
    !         ! Setup per neutron
    !         ! ************************************************
    !         ! Step 2 - Initial Energy
    !         call ENERGY(E)

    !         ! Step 3 - Randomize Entry Angles
    !         call RANDM(rn1)
    !         call RANDM(rn2)
    !         phi = rn1 * (2 * pi)  ! Azimuthal angle
    !         theta = acos(rn2)     ! Polar angle 

    !         ! Step 4 - Build Velocity Unit Vector
    !         vx = sin(theta) * cos(phi)
    !         vy = sin(theta) * sin(phi)
    !         vz = cos(theta)
    !         ! ************************************************
    !         do while (.true.)
    !             ! Step 5 - Call XSECT(ENE,XELAST,XABSOR) and determine dnext (distance to next interaction), formula given in reactor2.pdf
    !             call XSECT(E, xelast, xabsor)
    !             call RANDM(rn3)
    !             sigma = xelast + xabsor ! Total cross sectional area
    !             dnext = - ( log(rn3) * anumbe ) / ( sigma * rho * N_a)

    !             ! Step 6 - Calculate new positions
    !             x = x + (vx * dnext)
    !             y = y + (vy * dnext)
    !             z = z + (vz * dnext)

    !             ! Step 7 - Backscatter/Traverse/Absorb check
    !             if (z<0) then 
    !                 backct = backct + 1
    !                 if (E < 2.53e-8) then
    !                     opbacktravct = opbacktravct + 1
    !                 endif
    !                 exit
    !             elseif (z>D) then
    !                 travct = travct + 1
    !                 if (E < 2.53e-8) then ! Since E is in MeV. Check if E beneath 500eV
    !                     opbacktravct = opbacktravct + 1
    !                 endif
    !                 exit
    !             elseif (0<z .and. z<D) then
    !                 ! There are two possibilities when within the graphite slab, since it interacts with the carbon nuclei: 
    !                 ! either the neutron was absorbed or elastic collision. The probability of absorbtion is given by P=xabsor/sigma (0<P<1).
    !                 ! So, we can generate a random number, rn4. If rn4 < P, then absorbed
    !                 call RANDM(rn4)
    !                 if (rn4 < (xabsor/sigma)) then
    !                     absct = absct + 1
    !                     exit
    !                 endif
    !             endif

    !             ! Step 8 - Call ELOSS(ENE,ANGL,ENEAFT) to find energy loss and scattering angle
    !             call ELOSS(E,angl,Ef)

    !             ! Step 9 - Call EULER(EX,EY,EZ,ANGL,SX,SY,SZ) to find new trajectory
    !             call EULER(vx,vy,vz,angl,sx,sy,sz)

    !             ! Step 10 - Loop back
    !             E = Ef
    !             vx = sx 
    !             vy = sy 
    !             vz = sz
    !         end do
    !     end do
    !     Pback = backct / n
    !     Pabsorb = absct / n
    !     Ptrav = travct / n
    !     Popbacktrav = opbacktravct / n
    !     write(1,*) Pback, Pabsorb, Ptrav, Popbacktrav, D
    ! end do



    stop
end program oppenheimer

! ************************************************
    subroutine closestE(curE, CrossSect, Earray, XSarray, n_row)
        integer :: kbest ! k value keeping track of smallest difference, starts at the first value
        real :: diff ! the difference between energies
        real :: Earray(n_row), XSarray(n_row)

        kbest = 1
        do k = 1, n_row
            diff = abs(curE - Earray(k))
            if (diff < abs(curE - Earray(kbest)) ) then 
                kbest = k
            endif
        end do
        CrossSect = XSarray(kbest)
    return 
    end 
! ************************************************
      SUBROUTINE ELOSS(ENE,ANGL,ENEAFT)
      COMMON IX,ANUMBE
! *** CALCULATE ENERGY LOSS IN COLLISION, USE ISOTROPIC (S-WAVE) 
! *** APPROXIMATION. ROUND UP ANY ENERGY BELOW 0.1 EV TO 0.02 EV (THERMAL)
      IF(ENE.LT.1.E-7)THEN
      ENEAFT=2.E-8
      ELSE
! *** THIS IS THE MAXIMUM RECOIL ENERGY THAT CAN BE IMPARTED
      EREMAX=((4.*ANUMBE)/((1.+ANUMBE)**2.))*ENE
      CALL RANDM(RN1)
! *** THE PROBABILITY DISTRIBUTION FOR RECOIL ENERGIES IS FLAT
! *** FROM ZERO UP TO THE MAXIMUM 
      EREMAX=EREMAX*RN1
      ENEAFT=ENE-EREMAX
      ENDIF

      IF(ENE.LT.1.E-7)THEN
      CALL RANDM(RN1)
      ANGL=ACOS((2.*RN1)-1.)
      ELSE
      ETA=ACOS(SQRT((EREMAX/ENE)*(((1.+ANUMBE)**2.)/(4.*ANUMBE))))
      ANGL=ATAN((SIN(2.*ETA))/((1./ANUMBE)-COS(2.*ETA)))
      ENDIF
      
      RETURN
      END
! ************************************************
      SUBROUTINE ENERGY(ENE)
      COMMON IX
! *** USE VON NEUMANN'S METHOD ("HIT AND MISS") TO CALCULATE THE 
! *** ENERGY OF THE NEUTRON EMITED FROM A FISSION SOURCE.
   7  CALL RANDM(RN1)
! *** P=0 ABOVE ~10 MEV
      RN1=RN1*9.999
! *** APPLY MAXWELL SPECTRUM
      PROB=SQRT(RN1)*EXP(-RN1/1.4)
      CALL RANDM(RN2)
! *** THE MAXIMUM OF THE DISTRIBUTION AS WRITTEN IS LESS THAN 0.5 
      RN2=RN2*0.5
      IF(RN2.GT.PROB)GOTO 7    
      ENE=RN1   
      RETURN
      END
! ************************************************
      SUBROUTINE RANDM(RN1)
      COMMON IX
      IY=IX*6539
      IF(IY)5,6,6
    5 IY=IY+2147483647+1
    6 RN1=IY
      RN1=RN1*.4656613E-9
      IX=IY
      RETURN
      END
! ************************************************
      SUBROUTINE XSECT(ENE,XELAST,XABSOR)
! *** RETURNS THE APPROXIMATE CROSS SECTIONS (BARNS) FOR ABSORPTION AND 
! *** ELASTIC SCATTERING IN CARBON.
! *** HERE WE NEED THE ENERGY IN EV, NOT MEV
      X=ENE*1.E6

! *** CHECK THESE APPROXIMATIONS VS THE PLOTS IN THE HANDOUTS
      IF(X.LT.1.E4)THEN
      XELAST=5.
      ELSE
      XELAST=10.5-(1.346*LOG10(X))
      ENDIF
      XELAST=XELAST*1.E-24

      IF(X.LT.1.E3)THEN
      XABSOR=(6.442E-4)*(X**(-0.49421))
      ELSE IF(X.LT.1.E5) THEN
      XABSOR=1.5E-5
      ELSE IF(X.LT.5.E6) THEN
      XABSOR=2.E-5
      ELSE
      XABSOR=(4.E-06)*EXP(X*3.2189E-07) 
      ENDIF
      XABSOR=XABSOR*1.E-24
      RETURN
      END
!*************************************************
      SUBROUTINE EULER(EX,EY,EZ,ANGL,SX,SY,SZ)
!     THIS SUBROUTINE TAKES THE ORIGINAL LINEAR TRAJECTORY,
!     ROTATES IT TO LIE ALONG THE Z-AXIS, GENERATES A VECTOR
!     AT ZENITH ANGLE THETA = SCATTERING ANGLE 
!     AND AZIMUTHAL ANGLE FI = RANDOM * 2PI. THE
!     ORIGINAL AXIS IS NOW ROTATED BACK TAKING THE SCATTERING
!     VECTOR WITH IT. NOW WE HAVE THE SCATTERED
!     DIRECTION VECTOR (SX,SY,SZ).
!     WE USE EULER ANGLES TO PERFORM THE TRANSFORMATION.
      COMMON IX
! *** NORMALIZE THE DIRECTION TO A UNIT VECTOR (IN CASE IT WASN'T)
      S=SQRT(EX**2+EY**2+EZ**2)
      EX=EX/S
      EY=EY/S
      EZ=EZ/S
      BET=ACOS(EZ)
! *** THESE APPROXIMATIONS ARE ONLY NEEDED FOR COMPTON SCATTERING 
! *** FOR GAMMAS (BUT THEY WILL NOT HURT HERE)
      IF(ABS(BET).LT.0.027)ALF=0.0
      IF(ABS(BET).LT.0.027)GO TO 44
      ARG=EY/SIN(BET)
      AARG=ABS(ARG)
      IF(AARG.LT.1.0)GOTO 344
      ARG=ARG/(1.0001*AARG)
344   ALF=ASIN(ARG)
 44   CONTINUE
      SCO1=COS(ALF)*SIN(BET)+EX
      SCO1=ABS(SCO1)
      SCO2=ABS(EX)
      IF(SCO1.LT.SCO2)BET=-BET
      IF(SCO1.LT.SCO2)ALF=-ALF
      GAM=0.0
!     WE NOW HAVE THE EULER ANGLES OF ROTATION BETWEEN
!     Z-AXIS TO DIRECTION OF INITIAL PARTICLE.
      THET = ANGL
      CALL RANDM(RN1)
      FI = 6.2831853 * RN1
!     WE NOW HAVE SCATTERED THE PARTICLE FROM THE
!     Z-AXIS AND MUST ROTATE IT TO THE ORIGINAL UNSCATTERED
!     PARTICLE DIRECTION. CACULATE THE ROTATION MATRIX.
      R11 = COS(ALF)*COS(BET)*COS(GAM)-SIN(ALF)*SIN(GAM)
      R12 = COS(BET)*SIN(ALF)*COS(GAM)+COS(ALF)*SIN(GAM)
      R13 =-SIN(BET)*COS(GAM)
      R21 =-SIN(GAM)*COS(BET)*COS(ALF)-SIN(ALF)*COS(GAM)
      R22 =-SIN(GAM)*COS(BET)*SIN(ALF)+COS(ALF)*COS(GAM)
      R23 = SIN(BET)*SIN(GAM)
      R31 = SIN(BET)*COS(ALF)
      R32 = SIN(ALF)*SIN(BET)
      R33 = COS(BET)
      SOX = SIN(THET)*COS(FI)
      SOY = SIN(THET)*SIN(FI)
      SOZ = COS(THET)
      SX =  R11*SOX+R21*SOY+R31*SOZ
      SY =  R12*SOX+R22*SOY+R32*SOZ
      SZ =  R13*SOX+R23*SOY+R33*SOZ
!     WE NOW HAVE THE UNIT PROPAGATION VECTOR OF THE
!     SCATTERED PARTICLE IN THE *ORIGINAL* FRAME.
      RETURN
      END
! ************************************************