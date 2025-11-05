c
        real*8 pi
        parameter (pi=3.1415927)
c
        integer binmax
        parameter (binmax=1000)
        real*8 dbin
        parameter (dbin=1./binmax)
c
        real*8 KK,HH
        common /global/ KK,HH
c
        integer npmax
        parameter(npmax=12800)
        real*8 x_max, p_norm, N_mean
        common /distribution/ x_max, p_norm, N_mean
c
        integer nvmax,ncmax,ncoeff
        parameter(nvmax=binmax+1,ncmax=100)
        real*8 var(nvmax,-1:ncmax),dvar(nvmax,0:ncmax),lam0,lam00
c
        real*8 lammin,lammax
        common /cmymet/ lammin,lammax

