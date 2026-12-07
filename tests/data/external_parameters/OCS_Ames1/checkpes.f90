! testing subroutine for OCS Ames-1 PES (internal version H06)
! --- prepared by xhuang@seti.org --- 10/27/2024
! gfortran & ifort test output: 
!V=          35.34484 cm-1
!V=       10638.97459 cm-1
   
       program checkocspes
       implicit double precision (a-h,o-z)
       implicit integer (i-n)

       dimension cart(3,3)

! initilize to read in pes data file "ocspeslongrange.coeff.dat"         
       call setupocslongrange()

       b2a=0.529177249d0
       pi=dacos(-1.d0)

! cart(3,3) contains cartesian coordinates of O C S atoms, in bohr,
! C atom is at center
       cart=0.d0
       cart(1,3)=-1.162d0/b2a
       cart(3,3)= 1.572d0/b2a

       roc=dsqrt(sum((cart(1,:)-cart(2,:))**2))
       rcs=dsqrt(sum((cart(2,:)-cart(3,:))**2))
       ros=sum((cart(1,:)-cart(3,:))**2)

       ang=(roc**2+rcs**2-ros**2)/(2.d0*roc*rcs)
       ang=dacos(min(1.d0,max(-1.d0,ang)))*180.d0/pi

! use angstrom and degrees as input r1, r2, and bond angle
! V is output in hartree       
       call ocspotlongrange(roc*b2a,rcs*b2a,ang,V)       

       write(*,'(A,F18.5,A)')'V=',V*219474.63067d0,' cm-1'

! check 1 point from DMS dipole file
!  8793   1.03955500   1.67513700 159.55280400   10638.990  -1.039555000 0.000 0.000 0.000 0.000 0.000   1.569594229   0.585199047 0.000  -0.31712273  -0.31925556  -0.31863900  -0.31731066  -0.14139941  -0.14443966  -0.14510135  -0.14544276  0.01800364  0.04609347  0.17045423
       roc=1.039555d0/b2a; rcs=1.6751370d0/b2a; ang=159.552804d0
       call ocspotlongrange(roc*b2a,rcs*b2a,ang,V)
       write(*,'(A,F18.5,A)')'V=',V*219474.63067d0,' cm-1'

       end

       

