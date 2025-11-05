        program brushes
c
        implicit none
        include "global.h"
c
        real*8 NN(0:binmax)
        real*8 NN_new(0:binmax), NN_old(0:binmax), NN_ext(0:binmax)
        real*8 zz(0:binmax)
        real*8 dsdU(0:binmax), dsdU_diff(0:binmax)
        real*8 sigmac(0:binmax), sigma
c       --- dsdU=dsigma_c/dU
        real*8 lambda(0:binmax), lambda_diff(0:binmax)
        real*8 Pc(0:npmax), length_distribution ,dump(0:npmax)
        real*8 Phi_solvent, Phi_melt, temp , perc
        logical q_eez, qread
        integer eez(0:binmax), eez_new(0:binmax)
c
        external Phi_solvent, Phi_melt
c
        real*8 RR, HH_max
c
        real*8 mixing_parameter_planar
        real*8 mixing_parameter, target_accuracy
c
        real*8 U,z, accuracy, small, factor
        integer i,j,iter, itermax, Hstep, Hsteps, step, inside,num_rows
        real*8 lambda_old(0:binmax), lambda_new(0:binmax)
c         real*8 sigmac_new(0:binmax), sigma_new
        real*8 zz_old(0:binmax), zz_new(0:binmax) 
        real*8 dsdU_old(0:binmax), dsdU_new(0:binmax)
    
        character(100) :: line
c
c
c------------------------------------------------------------
c
        qread = .false.
c
        RR = 0.2
c       ---------- spherical geometry ------------
        HH = 1./RR
        KK = 1./RR**2
c
        N_mean = 1.
c
        mixing_parameter_planar = 0.1
        mixing_parameter = 0.01
        target_accuracy = 0.000001
        itermax = 1000
c
        lam00 = 0.005
        lammin = 0.
        lammax = 0.5
        ncoeff = 100
c
        small = 0.01
c
c---------------------------- Initialize --------------------
c
!        call calculate_cumulative_distribution(Pc)
          ! Open the file
      OPEN(UNIT=10, FILE='cumulative.dat', STATUS='OLD')

      num_rows = 0
      DO
        READ(10, '(A50)', END=100) line
        
        ! Parse the two columns from the line using tab as the delimiter
        READ(line, *) x_max, Pc(num_rows)
!        print*,dump(num_rows+1), Pc(num_rows+1)
        ! Increment the row counter
        num_rows = num_rows + 1
      END DO

100   continue

      ! Close the file
      CLOSE(UNIT=10)
c
!        open(10,file='distribution.dat')
!        do i = 0,npmax
!          z = i/float(npmax)*x_max
!          write(10,*) z, length_distribution(z), Pc(i)
!        end do
!        close(10)
c
c        call Initialize_zz_parabolic(zz)
c        call Initialize_zz_linear(zz)
         call Initialize_NN_monodisperse(NN)
c
        j = 0
        do i = 0,binmax
          j = j+1
          var(j,0) = NN(i)
          eez(i) = 0
        end do

c---------------- First consider planar brush ---------------

       do iter = 1,itermax/100
          do i = 0, binmax
            NN_old(i) = NN(i)
          end do
          call calculate_zz(zz,NN)
          call evaluate_lambda_planar(lambda,zz,Phi_melt)
          call calculate_sigmac(sigmac,sigma,lambda)
c            call calculate_dsdU(dsdU,lambda,eez,q_eez)
c            call integrate_sigmac(sigmac,sigma,dsdU)
          call extract_NN(NN_new,Pc,sigmac,sigma)

          accuracy = 0.
          do i = 0,binmax
            accuracy = accuracy + (NN_new(i)-NN_old(i))**2
          end do
          if ((iter/100).eq.iter) then
            print*, iter, sigma, accuracy , perc
          end if
          if (accuracy. le. target_accuracy) then
            print*, 'Planar brush: Converged'
            print*, 'Final accuracy:', accuracy, ' Iterations:' , iter
            print*
            goto 200
          else
c             do i = 0,binmax
c               NN(i) = NN_old(i)*(1.-mixing_parameter_planar)
c     +               + mixing_parameter_planar*NN_new(i)
c             end do
            j = 0
            do i = 0,binmax
              j = j+1
              dvar(j,0) = NN_new(i) - NN_old(i)
            end do
            call mymet(var,dvar,ncoeff,ncmax,nvmax,nvmax,lam0,lam00)
            j = 0
            do i = 0,binmax
              j = j+1
              NN(i) = var(j,0) 
            end do
c
         end if
       end do

       print*, 'Planar brush: No convergence'
       print*, 'Final accuracy:', accuracy


200     continue
c
        call calculate_dsdU(dsdU,lambda,eez,q_eez)
        open(10, file='planar.dat')
        write(10,*) '# Sigma = ', sigma
        write(10,*) '# '
        write(10,*) '# -- U -- N_old -- N_new - z - sigmac - eps'
        i = 0
          U = float(i)*dbin
          write(10,*) U, NN_old(i), NN_new(i), zz(i), sigmac(i)
     +               ,dsdU(i), "0."
        do i = 1,binmax-1
          U = float(i)*dbin
          write(10,*) U, NN_old(i), NN_new(i), zz(i), sigmac(i)
     +      ,dsdU(i), dsdU(i)*dbin/(zz(i+1)-zz(i)) 
        end do
        i = binmax 
          U = float(i)*dbin
          write(10,*) U, NN_old(i), NN_new(i), zz(i), sigmac(i)
     +               ,dsdU(i), "0."
        close(10)
c
c        Unused procedures
c        call calculate_NN(NN_old,zz)
c        call calculate_lambda(lambda,dsdU)
c
c---------------- Now brush on curved substrate -------------
c
        itermax = 500000
        lammax = 0.005
c       lammax = 0.1

        if (qread) then
          read (33,*) NN
        end if

       
        do step = 0,1

           if ((RR. gt. 0).and.(step .gt. 0)) then
             j = 0
             do i = 0,binmax
               j = j+1
               NN(i) = NN_ext(i)
               var(j,0) = NN(i)
             end do
           end if
           
!!!!!!!LOOP

        do iter = 1,itermax
           do i = 0, binmax
             NN_old(i) = NN(i)
             NN_ext(i) = NN(i)
           end do
           call calculate_zz(zz,NN)
           call evaluate_lambda(lambda,zz,Phi_melt)
           q_eez = .false.
c
           if (RR .gt. 0) then
             call calculate_dsdU(dsdU,lambda,eez,q_eez)
             if (q_eez) then
               do i = 0,binmax
                 if (eez(i).eq.1) then
                   dsdU_diff(i) = - dsdU(i)
                   dsdU(i) = 0.
                 else
                   dsdU_diff(i) = 0.
                 end if
               end do
               call calculate_lambda(lambda_diff,dsdU_diff)
               factor = 1./(lambda(0)+lambda_diff(0))
               do i = 0,binmax
                 lambda(i) = (lambda(i) + lambda_diff(i))*factor
                 dsdU(i) = dsdU(i)*factor
               end do
     !!!!EXTRA CODE FOR TESTING START
!               call calculate_lambda(lambda_diff,dsdU)
!                do i = 0,binmax
!                 if (eez(i).eq.1) then
!                  lambda(i)=lambda_diff(i)
!                 end if
!               end do
     !!!!EXTRA CODE FOR TESTING END
               call evaluate_zz(zz,lambda,Phi_melt)
               call calculate_NN(NN_ext,zz)
c
             end if
             call integrate_sigmac(sigmac,sigma,dsdU)
           else
             call calculate_sigmac(sigmac,sigma,lambda)
           end if
           call extract_NN(NN_new,Pc,sigmac,sigma)
c
           j = 0
           do i = 0,binmax
             j = j+1
             if (eez(i).eq.0) then
               dvar(j,0) = NN_new(i) - NN_old(i)
             else
               dvar(j,0) = (NN_ext(i) - NN_old(i))*0.1
             end if
           end do
           call mymet(var,dvar,ncoeff,ncmax,nvmax,nvmax,lam0,lam00)
           j = 0
           do i = 0,binmax
             j = j+1
               NN(i) = var(j,0) 
           end do
c
           accuracy = 0.
           do i = 0,binmax
              if (i.eq.0) then
                 inside = (1-eez(i))*(1-eez(i+1)) ! 1
               else if (i .eq. binmax) then
                 inside = (1-eez(i))*(1-eez(i-1)) !1
               else
                 inside = (1-eez(i))*(1-eez(i+1))*(1-eez(i-1)) ! 0 in and at an extra point at the boundaries
               end if
               if (inside.eq.1) then 
                  accuracy = accuracy + (NN_new(i)-NN_old(i))**2
               else 
                  accuracy = accuracy + (NN_ext(i)-NN_old(i))**2
               end if
           end do
           accuracy=accuracy
           if ((iter/100)*100 .eq. iter) then

            temp=0.0d0
            do i=0,binmax-1
            temp= temp+(lambda(i+1)+lambda(i))*(zz(i+1)-zz(i))/2
            end do
            perc=(temp/(sigma)-1)*100;
            if (perc.lt.0) then 
            perc=-perc
            end if



             print*, iter, sigma, accuracy,perc
        open(10, file='temp.dat')
        write(10,*) '# Sigma = ', sigma
        write(10,*) '# '
        write(10,*) '# -- U -- N_old -- N_new -- N_ext ' //
     +      ' - z - sigmac  -- dsdU -- zero -- eez'
        i = 0
          U = float(i)*dbin
          write(10,*) U, NN_old(i), NN_new(i),NN_ext(i), zz(i) 
     +               ,sigmac(i) ,dsdU(i), "0.", eez(i)
        do i = 1,binmax-1
          U = float(i)*dbin
          write(10,*) U, NN_old(i), NN_new(i),NN_ext(i), zz(i)  
     +     ,sigmac(i),dsdU(i),dsdU(i)*dbin/(zz(i+1)-zz(i)),eez(i)
        end do
        i = binmax 
          U = float(i)*dbin
          write(10,*) U, NN_old(i), NN_new(i),NN_ext(i), zz(i) 
     +               ,sigmac(i),dsdU(i), "0.", eez(i)
        close(10)
           end if
           if (accuracy. le. target_accuracy) then
             print*, 'Curved brush: Converged'
             print*, 'Final accuracy:', accuracy, ' Iterations:' , iter
             print*
             goto 400
           end if
c
        end do

!!!!!!!END LOOP
c
        print*, 'Curved brush: No convergence'
        print*, 'Final accuracy:', accuracy
c
        end do
c
400     continue
        call calculate_dsdU(dsdU,lambda,eez_new,q_eez)
        open(10, file='curved.dat')
        write(10,*) '# Sigma = ', sigma
        write(10,*) '# '
        write(10,*) '# -- U -- N_old -- N_new - z - sigmac - eps'
        i = 0
          U = float(i)*dbin
          write(10,*) U, NN_old(i), NN_new(i), zz(i), sigmac(i)
     +               ,dsdU(i), "0.", eez(i)
        do i = 1,binmax-1
          U = float(i)*dbin
          write(10,*) U, NN_old(i), NN_new(i), zz(i), sigmac(i)
     +      ,dsdU(i), dsdU(i)*dbin/(zz(i+1)-zz(i)) , eez(i)
        end do
        i = binmax 
          U = float(i)*dbin
          write(10,*) U, NN_old(i), NN_new(i), zz(i), sigmac(i)
     +               ,dsdU(i), "0.", eez(i)
        close(10)
c
         do i = 0, binmax
            NN_old(i) = NN(i)
         end do
         call calculate_zz(zz_old,NN_old)
         call evaluate_lambda(lambda_old,zz_old,Phi_melt)
         call calculate_dsdU(dsdU_old,lambda_old,eez,q_eez)
c
         if (q_eez) then
             do i = 0,binmax
               if (eez(i).eq.1) then
                 dsdU_diff(i) = - dsdU_old(i)
                 dsdU(i) = 0.
               end if
               if (dsdU_old(i) .lt. small) then
                 eez(i) = 1
               end if
             end do
         end if
         call calculate_lambda(lambda_diff,dsdU_diff)
             factor = 1./(lambda_old(0)+lambda_diff(0))
             do i = 0,binmax
               lambda(i) = (lambda_old(i) + lambda_diff(i))*factor
               dsdU(i) = (dsdU_old(i)+dsdU_diff(i))*factor
             end do
         call evaluate_zz(zz,lambda,Phi_melt)
         call calculate_NN(NN_ext,zz)
c
         call calculate_zz(zz_new,NN_ext)
         call evaluate_lambda(lambda_new,zz_new,Phi_melt)
         call calculate_dsdU(dsdU_new,lambda_new,eez_new,q_eez)
c
c         call integrate_sigmac(sigmac,sigma,dsdU)
         call calculate_sigmac(sigmac,sigma,lambda_new)
         call extract_NN(NN_new,Pc,sigmac,sigma)
c
        open(10, file='test.dat')
        write(10,*) '# Sigma = ', sigma, ' R = ', RR
        write(10,*) '# '
        write(10,*) '# -- U -- N_old -- N_new - z - sigmac - eps'
        i = 0
          U = float(i)*dbin
          write(10,*) U, NN_old(i),NN_ext(i),NN_new(i)
     +            ,zz_old(i), zz(i), zz_new(i)
     +            ,dsdU_old(i), dsdU(i), dsdU_new(i)
     +            ,lambda_old(i), lambda(i), lambda_new(i)
     +            ,sigmac(i), "0.", eez(i)
        do i = 1,binmax-1
            U = float(i)*dbin
            write(10,*) U,NN_old(i),NN_ext(i),NN_new(i)
     +            ,zz_old(i), zz(i), zz_new(i)
     +            ,dsdU_old(i), dsdU(i), dsdU_new(i)
     +            ,lambda_old(i), lambda(i), lambda_new(i)
     +            ,sigmac(i), dsdU(i)*dbin/(zz(i+1)-zz(i)), eez(i)
        end do
        i = binmax
          U = float(i)*dbin
          write(10,*) U, NN_old(i),NN_ext(i),NN_new(i)
     +       ,zz_old(i), zz(i), zz_new(i)
     +       ,dsdU_old(i), dsdU(i), dsdU_new(i)
     +       ,lambda_old(i), lambda(i), lambda_new(i)
     +       ,sigmac(i), "0."
     +       ,dsdU(i), "0.", eez(i)
        close(10)
c
        write(33,*) NN
c
        end
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        real*8 function Phi_solvent(U)
c   
        implicit none
        include "global.h"
c
        real*8 U
c
        Phi_solvent = (1.-U)
c
        end 
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        real*8 function Phi_melt(U)
c   
        implicit none
        include "global.h"
c
        real*8 U
c
        Phi_melt = 1.
c
        end 
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        subroutine calculate_NN(NN,zz)
c
c
        implicit none
        include "global.h"
c
        real*8 NN(0:binmax), zz(0:binmax)
c
        real*8 summe,UU,Up,xx,factor0,factor1,alpha
        integer i,j
c
c------------------------------------------------------------
c
        factor0 = sqrt(3./2.)
        factor1 = factor0/2.*dbin
c
        do i = 1,binmax
          UU = float(i)*dbin
c
          alpha = (zz(i)-zz(i-1))/dbin
c           alpha = 0.
          summe = factor0*( (zz(i)-zz(0))/sqrt(UU)
     +                       + alpha*sqrt(UU) )
          do j = 1,i-1
            Up = float(j)*dbin
            xx = factor1/sqrt(UU-Up)**3
            summe = summe - xx*( zz(j)-zz(i)
     +                          - alpha*(Up-UU) )
          end do
          NN(i) = summe
        end do
c
       NN(1) = NN(1)*pi/4.
c       --- corrects for numerical error if N jumps at zero.
        NN(0) = NN(1)
c
        end 
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        subroutine calculate_zz(zz,NN)
c
c
        implicit none
        include "global.h"
c
        real*8 NN(0:binmax), zz(0:binmax)
c
        real*8 summe,UU,Up,xx,factor0,factor1
        integer i,j
c
c------------------------------------------------------------
c
        factor0 = 2.*sqrt(2./3.)/pi
        factor1 = factor0/2.*dbin
c
        zz(0) = 0.
c
        do i = 1,binmax
          UU = float(i)*dbin
c
          summe = factor0*nn(i)*sqrt(UU)
          do j = 1,i-1
            Up = float(j)*dbin
            xx = factor1/sqrt(UU-Up)
            summe = summe + xx*(nn(j)-nn(i))
          end do
          zz(i) = summe
        end do
c
        end 
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        subroutine calculate_sigmac(sigmac,sigma,lambda)
c
        implicit none
        include "global.h"
c
        real*8 sigmac(0:binmax), sigma, lambda(0:binmax)
c
        real*8 summe,UU,Up,xx,factor0,factor1
        integer i,j
c
c------------------------------------------------------------
c
        factor0 = 2.*sqrt(2./3.)/pi
        factor1 = factor0*dbin/2.
c
c       -- First calculate sigma 
c
        summe = factor0*lambda(0)
c
        do j = 1, binmax
          Up = float(j)*dbin
          xx = factor1/sqrt(Up)
          summe = summe + xx*(lambda(j)-lambda(0))
        end do
        sigma = summe
c
c       -- Now calculate sigmac
c
        sigmac(binmax) = sigma
        sigmac(0) = 0.
c
        do i = 1,binmax-1
          UU = float(i)*dbin
          summe = sigma - factor0*lambda(i)*sqrt(1.-UU)
          do j = i+1,binmax-1
            Up = float(j)*dbin
            xx = factor1/sqrt(Up-UU)
            summe = summe - xx*(lambda(j)-lambda(i))
          end do
          sigmac(i) = summe
        end do
c

        end 
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
         subroutine integrate_sigmac(sigmac,sigma,dsdU)
c
c        Forward integration 
c
         implicit none
         include "global.h"
c
         real*8 sigmac(0:binmax), dsdU(0:binmax), sigma
c
         real*8 summe,U,factor
         integer i,j
c
c------------------------------------------------------------
c
         factor = dbin
c
         sigmac(0) = 0.
c
         summe = 0.5*factor*dsdU(0)
         do i = 1,binmax
           summe = summe + 0.5*factor*(dsdU(i)+dsdU(i-1))
           sigmac(i) = summe
         end do
c
         sigma = sigmac(binmax)
c
         end
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        subroutine calculate_dsdU(dsdU,lambda,eez,q_eez)
c
        implicit none
        include "global.h"
c
        real*8 dsdU(0:binmax), lambda(0:binmax)
        logical q_eez 
        integer eez(0:binmax)
c
        real*8 summe,UU,Up,xx,factor0,factor1,alpha
        integer i,j
c
c------------------------------------------------------------
c
        factor0 = sqrt(2./3.)/pi
        factor1 = factor0*dbin /2.
c
        q_eez = .false.
c
!        dsdU(binmax) = 0.
c
        do i = 0,binmax-1
          UU = float(i)*dbin
          if (i.eq.0) then
            alpha = (lambda(1)-lambda(0))/dbin
          else
            alpha = (lambda(i+1)-lambda(i-1))/2./dbin
          end if
          summe = factor0*(lambda(i)/sqrt(1.-UU)
     +                       - alpha*sqrt(1.-UU))
          do j = i+1,binmax-1
            Up = float(j)*dbin
            xx = factor1/sqrt(Up-UU)**3
            summe = summe - xx*(lambda(j)-lambda(i)
     +                             - alpha*(Up-UU))
          end do
          dsdU(i) = summe
          eez(i) = 0
          if (dsdU(i).le.0.) then
c            write(31,*) 'Warning: Negative value for dsdU(i)!'
c            write(31,*) HH, i, dsdU(i)
             q_eez = .true.
             eez(i) = 1
          end if

          dsdU(binmax) = 2*dsdU(binmax-1)-dsdU(binmax-2)
        end do
c
        end 
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        subroutine calculate_lambda(lambda,dsdU)
c
        implicit none
        include "global.h"
c
        real*8 dsdU(0:binmax), lambda(0:binmax)
c
        real*8 summe,UU,Up,xx,factor0, factor1
        integer i,j
c
c------------------------------------------------------------
c
        factor0 = sqrt(3./2.)*2.
        factor1 = factor0/2. *dbin
c
        do i = 0,binmax-1
          UU = float(i)*dbin
          summe = factor0*dsdU(i)*sqrt(1.-UU)
          do j = i+1,binmax-1
            Up = float(j)*dbin
            xx = factor1/sqrt(Up-UU)
            summe = summe + xx*(dsdU(j)-dsdU(i))
          end do
          j = binmax
          Up = float(j)*dbin
          xx = factor1/sqrt(Up-UU)
          summe = summe + 0.5*xx*(dsdU(j)-dsdU(i))
c
          lambda(i) = summe
        end do
        lambda(binmax) = 0.

!        lambda(binmax)=lambda(binmax-1)
c
        end 
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        subroutine extract_NN(NN,Pc,sigmac,sigma)
c
        implicit none
        include "global.h"
c
        real*8 NN(0:binmax)
        real*8 sigmac(0:binmax), sigma, Pc(0:npmax)
c
        real*8 xx(0:binmax)
        real*8 dPc, yy, factor
        integer i,np,nx
c
        logical qset
c
c------------------------------------------------------------
c
        factor = x_max/float(npmax)
c
        np=0
        xx(0) = 0.
c
        do i = 1,binmax
          qset = .false.
          yy = sigmac(i)/sigma
          if (yy .lt. 0.) then
c            write(31,*) 'Warning: sigmac < 0', i, yy 
            yy = 0.
          end if
          if (yy .gt. 0.) then
            do nx = np,npmax 
              if (Pc(nx) .ge. yy) then
                dPc = Pc(nx)-Pc(nx-1)
                xx(i) = float(nx-1)
     +                  + (yy-Pc(nx-1))/dPc
                np = nx
                qset = .true.
                exit
              end if
            end do
            if (.not.qset) then
              xx(i) = float(npmax)
            end if
          else
            xx(i) = 0.
          end if
        end do
c
        do i = 0,binmax
          NN(i) = N_mean*factor*xx(i)
        end do
c
        end 
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        subroutine evaluate_lambda_planar(lambda,zz,Phi)
c
c
        implicit none
        include "global.h"
c
        real*8 lambda(0:binmax), zz(0:binmax)
        real*8 Phi
c
        real*8 UU, z0 
        integer i
c
c------------------------------------------------------------
c
c
        do i = 0,binmax
          UU = float(i)*dbin
          z0 = zz(i)
c
          lambda(i) = Phi(UU)
        end do
c
        end 
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        subroutine evaluate_lambda(lambda,zz,Phi)
c
c
        implicit none
        include "global.h"
c
        real*8 lambda(0:binmax), zz(0:binmax)
        real*8 Phi
c
        real*8 UU, gg, z0 
        integer i
c
c------------------------------------------------------------
c
c
        do i = 0,binmax
          UU = float(i)*dbin
          z0 = zz(i)
          gg = 1. + 2*HH*z0 + KK*z0*z0
c
          lambda(i) = Phi(UU) *gg
        end do
c
        end 
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        subroutine evaluate_zz(zz,lambda,Phi)
c
c
        implicit none
        include "global.h"
c
        real*8 lambda(0:binmax), zz(0:binmax)
        real*8 Phi
c
        real*8 UU, xx, factor, f2
        integer i
c
c------------------------------------------------------------
c
c
        zz(0) = 0.
c
        if (KK .eq. 0) then
          if (HH .eq. 0) then
             stop 'planar surface: evaluate_zz cannot be used!'
          end if
          factor = 1./2./HH
          do i = 1,binmax-1
            UU = float(i)*dbin
            xx = lambda(i)/Phi(UU)
            zz(i) = factor*(xx-1)
          end do
        else
          factor = 1./KK
          if (HH .eq. 0) then
            do i = 1,binmax-1
              UU = float(i)*dbin
              xx = lambda(i)/Phi(UU)
              zz(i) = sqrt(factor*(xx-1))
            end do
          else
            f2 = HH*factor
            do i = 1,binmax-1
              UU = float(i)*dbin
              xx = lambda(i)/Phi(UU)
              zz(i) = - f2 + sqrt(f2**2+(xx-1)*factor)
            end do         
          end if
        end if
c
        zz(binmax) = 2.*zz(binmax-1) -zz(binmax-2)
c
        end 
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        subroutine initialize_NN_monodisperse(NN)
c
        implicit none
        include "global.h"
c
        real*8 NN(0:binmax)
c
        real*8 UU,factor
        integer i
c
c------------------------------------------------------------
c
        factor = N_mean
c
        NN(0) = 0.
        do i = 1,binmax
          UU = float(i)*dbin 
          NN(i) = factor
        end do
c
        end 
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        subroutine initialize_zz_parabolic(zz)
c
        implicit none
        include "global.h"
c
        real*8 zz(0:binmax)
c
        real*8 UU,factor
        integer i
c
c------------------------------------------------------------
c
        factor = sqrt(8./3.)/pi
c
        do i = 1,binmax
          UU = float(i)*dbin 
          zz(i) = factor*sqrt(UU)
        end do
c
        end 
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        subroutine initialize_zz_linear(zz)
c
        implicit none
        include "global.h"
c
        real*8 zz(0:binmax)
c
        real*8 UU,factor
        integer i
c
c------------------------------------------------------------
c
        factor = 1.
c
        zz(0) = 0.
        do i = 1,binmax
          UU = float(i)*dbin 
          zz(i) = factor*UU
        end do
c
        end 
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        subroutine calculate_cumulative_distribution(Pc)
c
        implicit none
        include "global.h"
c
        real*8 length_distribution, Pc(0:npmax)
c
        integer nmax
c        
        integer i
        real*8 dy, summe, f_upper, f_lower
c
c------------------------------------------------------------
c
        p_norm = 1.
c       ---- need to call length_distribution to set x_max --
        f_lower = length_distribution(0.d0)
c
        dy = x_max/float(npmax)
c
        summe = 0.
        Pc(0) = 0.
        do i = 1,npmax
          f_lower = length_distribution((i-1)*dy)
          f_upper = length_distribution(i*dy)
          summe = summe + 0.5*dy*(f_lower+f_upper)
          Pc(i) = summe
        end do
        p_norm = 1./summe
        do i = 0,npmax
          Pc(i)= Pc(i)*p_norm
          write(11,*) i, Pc(i)
        end do
c
        end 
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        real*8 function monodisperse(x)
c
c       ---- Unnormalized uniform distribution --
c
        implicit none
        include "global.h"
c
        real*8 x,dx
c
c------------------------------------------------------------
c
        x_max = 1.
        dx = x_max/float(npmax)
c
c       monodisperse = 0.000000001
         monodisperse = 0.
        if ((x.ge.1.-dx*0.50001).and.(x .le.1.+dx*0.50001)) then
          monodisperse = 1.
        end if
c
        end 
c
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        real*8 function uniform(x,x1,x2)
c
c       ---- Unnormalized uniform distribution --
c
        implicit none
        include "global.h"
c
        real*8 x,x1,x2,small
c
c------------------------------------------------------------
c
        x_max = x2
        small = 0.001
c
        uniform = 0.
        if ((x.ge.x1).and.(x .le.x2)) then
          uniform = 1.
        else if (x.le.x1) then
          uniform = small
        end if
c
        end 
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        real*8 function threesteps(x,x1,x2,x3)
c
c       ---- Unnormalized uniform distribution --
c
        implicit none
        include "global.h"
c
        real*8 x,x1,x2,x3,small
c
c------------------------------------------------------------
c
        x_max = x3
c       small = 0.001
        small = 0.
c
        threesteps = 0.
        if ((x.le.x1)) then
          threesteps = 1.
        else if ((x.ge.x1).and.(x .le.x2)) then
          threesteps = small
        else if ((x.ge.x2).and.(x .le.x3)) then
          threesteps = 4.
        end if
c
        end 
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        real*8 function Schulz_Zimm(x,k)
c
c       ---- Unnormalized Schulz-Zimm distribution --
c
        implicit none
        include "global.h"
c
        real*8 x,k
c
c------------------------------------------------------------
c
        x_max = 10.
c
        Schulz_Zimm = x**(k-1)*exp(-k*x)
c
        end 
c
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
        real*8 function length_distribution(x)
c
        implicit none
        include "global.h"
c
        real*8 x,k
        real*8 Schulz_Zimm, uniform, monodisperse, threesteps
c        
        integer i
c
c------------------------------------------------------------
c
c       k = 10.
c       length_distribution = p_norm*Schulz_Zimm(x,k)
       length_distribution = p_norm*threesteps(x,0.1d0,1.d0,1.2d0)
c       length_distribution = p_norm*uniform(x,0.9d0,1.1d0)
c       length_distribution = p_norm*monodisperse(x)
c
        end 
cccccccccccccccccccccccccccccccccccccccccccccccccccccccccccccc
c
