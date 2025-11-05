	subroutine mymet(var,dvar,ncoeff,ncmax,nvar,nvmax,lam0,lam00)
c	
c -----------------------------------------------------------
c
c	iteration procedure by variable lambdas
c
c -----------------------------------------------------------
c
	implicit none
c
	integer ncmax,nvar,nvmax,ncoeff
	real*8 lam0,lam00
	real*8 var(nvmax,-1:ncmax),dvar(nvmax,0:ncmax)
c
	integer c0,c1,c2,nv
	real*8 sum1,sum2
c
	real*8 lammin,lammax
	common /cmymet/ lammin,lammax
c
c -----------------------------------------------------------
c
	data c0 /0/  
	ncoeff = 1
c
	if (c0.ge.ncoeff) then
c
	  sum1 = 0.
	  sum2 = 0.
	  do nv = 1,nvar
	    sum1 = sum1 + (var(nv,0)-var(nv,1))**2
	    sum2 = sum2 + (dvar(nv,1)-dvar(nv,0))**2
	  end do
	  lam0 = sqrt(sum1/sum2)
	  lam0 = min(lam0,lammax)
	  lam0 = max(lam0,lammin)
c
	else
c
	  c0 = c0 + 1
	  lam0 = lam00
c
	end if 
c
	do nv = 1,nvar
	  var(nv,1) = var(nv,0)
	  dvar(nv,1) = dvar(nv,0)
	  var(nv,0) = var(nv,0) + lam0*dvar(nv,0)
	end do
c
	end
