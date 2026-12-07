        subroutine ocspotlongrange(roc,rcs,ang,v)
        implicit real*8 (a-h,o-z)

        dimension coe(1000),icoe(1000,3)
        dimension icoeopt(400),iopttmp(3)

        common/ocspes/coe,emin
        common/iocspes/icoe,Ncoe

        common/DeList/De1,De_1,De2,De_2,De3,De_3
        common/edamp/edp1,edp2,edp3,edp4,edp5,edp6
        common/pesref/rocref,rcsref,alpha1,alpha1b,alpha2,alpha2b

        common/pcorcm/ ipcor
        common/ipcorcm/ icoeopt

        data ipcoropt/0/
        save

	pi=dacos(-1.d0)

! now we use scaling factor to calc sumstr
        rrefa=rocref; rrefb=rcsref
        rocd=1.85d0*(roc-rrefa); rocd2=rocd*rocd
        rcsd=rcs-rrefb; rcsd2=rcsd*rcsd
        sumstr2=rocd2+rcsd2
        sumstr4=rocd2*rocd2+rcsd2*rcsd2

        r1=roc-rocref
        r2=rcs-rcsref
        !a3=dsin(ang*dacos(-1.d0)/180.d0)
        a3=dsin((180.d0-ang)*dacos(-1.d0)/360.d0)
	a3=a3*a3

        v0=0.d0
        do i=1,Ncoe
          v0=v0+coe(i)*r1**icoe(i,1)*r2**icoe(i,2)*a3**(icoe(i,3))
        end do

        ang2=dacos(-1.d0)-ang*dacos(-1.d0)/180.d0
        angref=150.d0*pi/180.d0-pi
        angx=min(-dabs(ang2)-angref,0.d0)
        bdamp2=angx**2;  bdamp4=angx**4
        etmp2=dexp(edp1*sumstr2+edp2*sumstr4+edp3*bdamp2+edp4*bdamp4)

	sumx0=V0
        V0=V0*etmp2

! calc etmp1
          enetmp1=De1*(1-dexp(-alpha1*(roc-rocref)))**2 + De_1*(1-dexp(-alpha1*(roc-rocref)))**4
          enetmp2=De2*(1-dexp(-alpha2*(rcs-rcsref)))**2 + De_2*(1-dexp(-alpha2*(rcs-rcsref)))**4

          aocs=ang; ax=dacos(-1.d0)*(180.d0-aocs)/360.d0
          enetmp3=De3*dsin(ax)**2 + De_3*dsin(ax)**4  !bending simulation
          edamp1=dexp(edp5*sumstr2+1.d0*edp6*sumstr4)
          enetmp3=edamp1*enetmp3

          etmp1=enetmp1+enetmp2+enetmp3 

        V0=V0+etmp1
	
        V=V0/219474.63067d0-emin

        return
        end

        subroutine setupocslongrange
        implicit real*8 (a-h,o-z)
        dimension coe(1000),icoe(1000,3)

        common/ocspes/coe,emin
        common/iocspes/icoe,Ncoe

        common/DeList/De1,De_1,De2,De_2,De3,De_3
        common/edamp/edp1,edp2,edp3,edp4,edp5,edp6
        common/pesref/rocref,rcsref,alpha1,alpha1b,alpha2,alpha2b

        common/iocspositive/icoe22,Ncoe22

        open(20,file='./ocspeslongrange.coeff.dat',status='old')
	read(20,*); read(20,*)emin
        read(20,*); read(20,*)rocref,rcsref,alpha1,alpha2
        read(20,*); read(20,*)De1,De_1,De2,De_2,De3,De_3
        read(20,*); read(20,*)edp1,edp2,edp3,edp4,edp5,edp6
        read(20,*)Ncoe
        do i=1,Ncoe
          read(20,*)icoe(i,1:3),coe(i)
        end do
        close(20)

        return
        end


