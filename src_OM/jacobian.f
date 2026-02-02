c      
c     SUBROUTINE jacobian
c      
      subroutine jacobian(pd,j)
        include 'common_geo.inc'
        include 'common.inc'
        dimension pd(ncomp,ncomp)
        call switches(j)
         pd(2,5) = -41.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*s
     +p(1,j)*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02
     +-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05
     +*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw0
     +2)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-s
     +w06)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3-12.D0/53.D0*(-1+por(j))
     +/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw09*sw07*(0.1D1-sw02-(0.1D1-s
     +w02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw0
     +4+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw
     +04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(0.1D1-sw0
     +8)/kmfeoh3*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)+12.D0/53.D0*(-1+por(j
     +))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-sw07*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*
     +(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp
     +(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D
     +1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(0.1D1
     +-sw08)/kmfeoh3+sw09*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw0
     +3*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j
     +)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(
     +sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3*(sw10+(0.1
     +D1-sw10)*sp(6,j)/kmso4))
         pd(3,11) = 0
         pd(5,31) = 0
         pd(7,27) = (1+por(j))/(-1+por(j))*kdi*sw19+(-1+6*por(j))/(-1+po
     +r(j))/delt
         pd(9,9) = kspo4*por(j)
         pd(15,16) = sp(20,j)
         pd(23,5) = 6.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw07*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)
     +)*(0.1D1-sw08)/kmfeoh3-6.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw09
     +*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*s
     +p(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3*(sw10+(0.1D1-sw10)*sp(6,j)/km
     +so4)+6.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-sw07*(0.1D1-sw0
     +2-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/
     +kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw
     +02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04
     ++(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*
     +(0.1D1-sw08)/kmfeoh3+sw09*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/km
     +o2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*
     +sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmn
     +o3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3*(sw1
     +0+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(7,4) = -12.D0/53.D0*(-1+4*por(j))/por(j)*nu/(inita+sp(32,j))
     +*sp(1,j)*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(
     +0.1D1-sw06)/kmmno2+12.D0/53.D0*(-1+4*por(j))/por(j)*nu/(inita+sp(3
     +2,j))*sp(1,j)*sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03
     +*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)
     +/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-(
     +29+43*por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw09*(-sw05*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2+
     +sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(
     +0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D
     +1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-s
     +w10)*sp(6,j)/kmso4)/106-12.D0/53.D0*(-1+4*por(j))/por(j)*nu/(inita
     ++sp(32,j))*sp(1,j)*sw11*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/km
     +o2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*
     +sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-s
     +w02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw0
     +4+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw
     +08)*sp(5,j)/kmfeoh3)-sw09*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/
     +kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04
     +)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(s
     +w04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-
     +sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(8,2) = 0
         pd(14,6) = 0
         pd(2,28) = 4*(-1+por(j))/por(j)/delt
         pd(3,30) = 0
         pd(9,27) = 0
         pd(25,20) = kfesprecip*sw13*sp(11,j)*sp(13,j)/sp(20,j)**2/KsFeS
     +/2+kfesdiss*(0.1D1-sw13)*sp(25,j)*sp(11,j)*sp(13,j)/sp(20,j)**2/Ks
     +FeS/2+3.D0/2.D0*por(j)/(-1+por(j))/delt
         pd(33,27) = 0
         pd(6,2) = (-1+por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw05*(
     +-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,
     +j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)/4-689.D0/1104.D0*kni
     +t*sp(8,j)+kmnox*sp(10,j)/8
         pd(12,1) = 0
         pd(24,6) = 0
         pd(26,2) = 0
         pd(32,14) = 0
         pd(3,5) = 0
         pd(7,21) = 2*(-1+4*por(j))/por(j)/delt
         pd(15,12) = 0
         pd(23,10) = 0
         pd(6,31) = (5*por(j)-4)/por(j)**2*(-1+por(j))/delt/16
         pd(14,12) = 0
         pd(17,33) = 0
         pd(19,1) = 0
         pd(27,6) = 24.D0/265.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*
     +sp(1,j)*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw0
     +2-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw0
     +5*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw
     +02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-
     +sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-s
     +w03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3
     +,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))
     +*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/km
     +feoh3))*(0.1D1-sw10)/kmso4-24.D0/265.D0*(-1+por(j))/por(j)*nu/(ini
     +ta+sp(32,j))*sp(1,j)*sw11*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/km
     +o2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*
     +sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmn
     +o3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw
     +02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04
     ++(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)
     +/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw0
     +4)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D
     +1-sw08)*sp(5,j)/kmfeoh3))*(0.1D1-sw10)/kmso4
         pd(32,1) = 0
         pd(3,24) = 0
         pd(17,19) = 0
         pd(21,28) = 0
         pd(6,8) = -689.D0/1104.D0*knit*sp(2,j)-53.D0/96.D0/delt
         pd(32,20) = 0
         pd(35,8) = 0
         pd(5,19) = 0
         pd(11,8) = 0
         pd(11,13) = 0
         pd(12,27) = 0
         pd(27,31) = (-1+por(j))**2/por(j)**2/delt/5
         pd(33,18) = 0
         pd(13,5) = 60.D0/53.D0*(-1+4*por(j))/por(j)*nu/(inita+sp(32,j))
     +*sp(1,j)*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw
     +05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-s
     +w02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1
     +-sw06)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3-5.D0/106.D0*(29+43*po
     +r(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw09*sw07*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)
     +*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1
     +D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(0.1D
     +1-sw08)/kmfeoh3*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)+5.D0/106.D0*(29+
     +43*por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-sw07*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)
     +)*(0.1D1-sw08)/kmfeoh3+sw09*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/
     +kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04
     +)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(
     +0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/k
     +mno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3*(s
     +w10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(21,9) = 0
         pd(24,15) = 0
         pd(28,30) = 0
         pd(31,32) = 0
         pd(35,31) = 0
         pd(1,1) = 1
         pd(3,18) = 0
         pd(4,31) = (5*por(j)-4)/por(j)/delt/2
         pd(8,20) = 0
         pd(13,26) = 0
         pd(17,5) = (-2+2*por(j))/por(j)*kh2sfeoh3*(sp(12,j)+sp(13,j))+(
     +-1+por(j))/por(j)*kfeage+48.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+
     +sp(32,j))*sp(1,j)*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*
     +(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/
     +kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02
     +-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw
     +06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3-48.D0/53.D0*
     +(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw09*sw07*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)
     +/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-s
     +w02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw0
     +4+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))
     +*(0.1D1-sw08)/kmfeoh3*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)+48.D0/53.D
     +0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-sw07*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*
     +(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmn
     +o2))*(0.1D1-sw08)/kmfeoh3+sw09*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-s
     +w04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw0
     +3*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j
     +)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3
     +*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))+(-1+por(j))/por(j)/delt
         pd(25,3) = 18.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw05*sw03*(0
     +.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1
     +D1-sw06)*sp(4,j)/kmmno2)-18.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*s
     +w07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmn
     +o3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/k
     +mno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j
     +)/kmfeoh3)-18.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw09*(-sw03*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(
     +0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.
     +1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)
     +)*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/
     +kmso4)-18.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-sw03*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-
     +sw06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)
     +/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(s
     +w08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(-sw03*(0.1D1-sw02-(0.1D1-s
     +w02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)
     +/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1
     +-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1
     +D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw
     +08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))-135.D0/92
     +.D0*por(j)/(-1+por(j))/delt
         pd(34,31) = 0
         pd(2,26) = 0
         pd(14,15) = 0
         pd(18,18) = sp(20,j)
         pd(34,7) = 0
         pd(5,25) = 16/delt
         pd(7,10) = 2*(-1+4*por(j))/(-1+por(j))/delt
         pd(10,21) = 0
         pd(15,1) = 0
         pd(23,32) = -6.D0/53.D0*nu/(inita+sp(32,j))**2*sp(1,j)*(sw02+(0
     +.1D1-sw02)*sp(2,j)/kmo2)-6.D0/53.D0*nu/(inita+sp(32,j))**2*sp(1,j)
     +*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.
     +1D1-sw06)*sp(4,j)/kmmno2)-6.D0/53.D0*nu/(inita+sp(32,j))**2*sp(1,j
     +)*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1
     +D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp
     +(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*
     +sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-6.D0/53.D0*nu
     +/(inita+sp(32,j))**2*sp(1,j)*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)
     +/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw0
     +4)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*
     +(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/
     +kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(s
     +w04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-
     +sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0
     +.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)-6.D
     +0/53.D0*nu/(inita+sp(32,j))**2*sp(1,j)*sw11*(0.1D1-sw02-(0.1D1-sw0
     +2)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+
     +(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/
     +kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04
     +)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)
     +)*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(0.1D1-sw02-(0.1D1-sw02
     +)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(
     +0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/k
     +mo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)
     +*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)
     +/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-s
     +w02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw0
     +4+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))
     +*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/k
     +mso4))
         pd(13,11) = 5*(-1+2*por(j))/por(j)*kfesdiss*(0.1D1-sw13)*sp(25,
     +j)*sp(13,j)/sp(20,j)/KsFeS-(10-40*por(j))/(1-por(j))/delt
         pd(24,9) = ksfp*(sp(5,j)+feohmr+sp(35,j))
         pd(24,33) = 0
         pd(3,12) = 0
         pd(13,32) = -60.D0/53.D0*(-1+4*por(j))/por(j)*nu/(inita+sp(32,j
     +))**2*sp(1,j)*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1
     +D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno
     +3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-60.D0/53.D0*(-1+4*por(j))/p
     +or(j)*nu/(inita+sp(32,j))**2*sp(1,j)*sw07*(0.1D1-sw02-(0.1D1-sw02)
     +*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0
     +.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/km
     +o2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*
     +sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-s
     +w08)*sp(5,j)/kmfeoh3)-5.D0/106.D0*(29+43*por(j))/por(j)*nu/(inita+
     +sp(32,j))**2*sp(1,j)*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw
     +03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,
     +j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*
     +(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1
     +D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2
     +-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp
     +(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw0
     +8)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)-5.D0/106.D0
     +*(29+43*por(j))/por(j)*nu/(inita+sp(32,j))**2*sp(1,j)*sw11*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(s
     +w04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2
     +)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1
     +D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp
     +(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*
     +sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)
     +-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*s
     +p(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-
     +sw10)*sp(6,j)/kmso4))
         pd(16,30) = 0
         pd(27,19) = 0
         pd(9,31) = 0
         pd(14,21) = 0
         pd(26,8) = 0
         pd(27,28) = 3.D0/2.D0*(-1+por(j))/por(j)/delt
         pd(31,19) = 0
         pd(10,34) = 0
         pd(12,12) = -keq3
         pd(15,35) = 0
         pd(16,7) = 0
         pd(17,14) = 7/delt
         pd(19,23) = 0
         pd(29,3) = 0
         pd(31,14) = 0
         pd(1,16) = 0
         pd(10,3) = 0
         pd(16,33) = 0
         pd(18,9) = 0
         pd(21,21) = -sw15*kcaldiss*(0.1D1-sp(22,j)*sp(17,j)/kspcal)-1/d
     +elt
         pd(27,14) = 4.D0/5.D0/delt
         pd(33,35) = 0
         pd(35,3) = 0
         pd(30,12) = 0
         pd(15,7) = 0
         pd(22,4) = 0
         pd(28,22) = 0
         pd(35,22) = 0
         pd(3,35) = 0
         pd(20,14) = 0
         pd(28,4) = -24.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw05*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2+2
     +4.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw07*sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1
     +-sw08)*sp(5,j)/kmfeoh3)-24.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw
     +09*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(
     +0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D
     +1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw0
     +3*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j
     +)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))
     +*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)-24.D0/53.D0*nu/(inita+sp(32,j))
     +*sp(1,j)*sw11*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0
     +.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/km
     +no3))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-s
     +w04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j
     +)/kmfeoh3)-sw09*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*
     +(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/
     +kmno3))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1
     +-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5
     +,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(34,26) = -(1-por(j))/por(j)/delt
         pd(5,3) = -192.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw05*sw03*(
     +0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.
     +1D1-sw06)*sp(4,j)/kmmno2)+192.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)
     +*sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/k
     +mno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)
     +/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5
     +,j)/kmfeoh3)+192.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw09*(-sw03*
     +(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw0
     +3*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+
     +(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02
     +)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmn
     +o2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,
     +j)/kmso4)+192.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-sw03*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(
     +0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.
     +1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)
     +)*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(-sw03*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(
     +4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0
     +.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*
     +(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D
     +1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))+360.D
     +0/23.D0*por(j)/(-1+por(j))/delt
         pd(9,14) = 0
         pd(10,13) = 0
         pd(11,1) = 0
         pd(30,6) = 0
         pd(33,13) = 0
         pd(4,8) = -689.D0/138.D0*por(j)/(-1+por(j))*knit*sp(2,j)-53.D0/
     +12.D0*por(j)/(-1+por(j))/delt
         pd(11,17) = 0
         pd(12,23) = 0
         pd(16,15) = 0
         pd(18,32) = 0
         pd(22,10) = 0
         pd(26,30) = 0
         pd(28,27) = 5*por(j)/(-1+por(j))/delt
         pd(2,16) = 2/delt
         pd(11,34) = 0
         pd(15,25) = 0
         pd(22,27) = 0
         pd(23,21) = 0
         pd(30,21) = 0
         pd(1,28) = 0
         pd(32,23) = 0
         pd(5,9) = 0
         pd(9,1) = 0
         pd(10,26) = 0
         pd(29,12) = 2*kh2sfeoh3mr*sp(34,j)
         pd(4,25) = 0
         pd(10,17) = (-1+por(j))/por(j)*kmnco3precip*sw12*sp(10,j)/KsMnC
     +O3
         pd(16,26) = 0
         pd(26,24) = 0
         pd(13,2) = -5*kaomo2*sp(7,j)+60.D0/53.D0*(-1+4*por(j))/por(j)*n
     +u/(inita+sp(32,j))*sp(1,j)*sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw
     +02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(
     +4,j)/kmmno2)+60.D0/53.D0*(-1+4*por(j))/por(j)*nu/(inita+sp(32,j))*
     +sp(1,j)*sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1
     +D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)
     +/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j
     +)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+5.D0/106.D0*(29+43*
     +por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw09*(-(0.1D1-sw02)/kmo
     +2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-
     +(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j
     +)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/k
     +mo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*
     +(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3
     +,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)
     +*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)+5.D0/106.D0*(
     +29+43*por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-(0.1D1-sw0
     +2)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-s
     +w05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*
     +sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-(0.1D1-s
     +w02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)
     +-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04
     +)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1
     +-sw08)*sp(5,j)/kmfeoh3)-sw09*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)
     +/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+s
     +w03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.
     +1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw0
     +2)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2
     ++sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(
     +0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*
     +(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))+755.D0/69.D0*(-1+4*por(j))/(-1+
     +por(j))*knit*sp(8,j)
         pd(20,26) = 0
         pd(30,15) = 0
         pd(18,23) = 0
         pd(29,30) = 0
         pd(32,29) = 0
         pd(34,12) = 2*kh2sfeoh3pr*sp(35,j)
         pd(35,17) = 0
         pd(5,14) = 0
         pd(13,19) = 0
         pd(19,34) = 0
         pd(29,6) = 0
         pd(1,5) = 0
         pd(4,19) = 0
         pd(11,27) = 0
         pd(17,1) = -164.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))
     +*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.
     +1D1-sw06)*sp(4,j)/kmmno2)+48.D0/53.D0*(-1+por(j))/por(j)*nu/(inita
     ++sp(32,j))*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-
     +sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1
     +D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+48.D
     +0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sw09*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2
     +)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.
     +1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*
     +(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02
     +)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02
     +-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/k
     +mo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)
     +/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*
     +sp(6,j)/kmso4)+48.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*
     +sw11*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp
     +(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1
     +D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno
     +3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(
     +0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-s
     +w09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(
     +4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3
     +)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0
     +.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(
     +sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(5,2) = 8*por(j)/(-1+por(j))*kh2so2*(sp(12,j)+sp(13,j))+192.D
     +0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw05*(-(0.1D1-sw02)/kmo2+sw03*
     +(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-
     +sw06)*sp(4,j)/kmmno2)+192.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw0
     +7*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp
     +(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04
     ++(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*
     +(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+192.D0/53.D0*nu/(inita+sp(32,j
     +))*sp(1,j)*sw09*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(
     +0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw
     +02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(
     +4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04
     ++(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-
     +sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*s
     +p(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-
     +sw10)*sp(6,j)/kmso4)+192.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw11
     +*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(
     +3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+
     +(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw
     +07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*s
     +p(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw0
     +4+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))
     +*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(-(0.1D1-sw02)/kmo2+sw03
     +*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1
     +-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno
     +3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+sw
     +03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1
     +D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/km
     +no3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,
     +j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))+2416.D0/69.D0*por(
     +j)/(-1+por(j))*knit*sp(8,j)
         pd(8,19) = 0
         pd(10,12) = 0
         pd(20,32) = 72.D0/53.D0*nu/(inita+sp(32,j))**2*sp(1,j)*sw05*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)
     +*sp(4,j)/kmmno2)+72.D0/53.D0*nu/(inita+sp(32,j))**2*sp(1,j)*sw07*(
     +0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)
     +*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-
     +(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/km
     +o2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/
     +kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+72.D0/53.D0*nu/(inita
     ++sp(32,j))**2*sp(1,j)*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-s
     +w03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3
     +,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))
     +*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.
     +1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo
     +2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*s
     +p(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw
     +08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)+72.D0/53.D
     +0*nu/(inita+sp(32,j))**2*sp(1,j)*sw11*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1
     +-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-s
     +w03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3
     +,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2
     +)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.
     +1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw0
     +8+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-
     +sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw
     +03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,
     +j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)
     +*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1
     +D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08
     ++(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(26,19) = 0
         pd(33,14) = 0
         pd(4,9) = 0
         pd(12,22) = 0
         pd(18,33) = 0
         pd(20,3) = 72.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw05*sw03*(0
     +.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1
     +D1-sw06)*sp(4,j)/kmmno2)-72.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*s
     +w07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmn
     +o3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/k
     +mno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j
     +)/kmfeoh3)-72.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw09*(-sw03*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(
     +0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.
     +1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)
     +)*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/
     +kmso4)-72.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-sw03*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-
     +sw06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)
     +/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(s
     +w08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(-sw03*(0.1D1-sw02-(0.1D1-s
     +w02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)
     +/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1
     +-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1
     +D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw
     +08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))-135.D0/23
     +.D0*por(j)/(-1+por(j))/delt
         pd(22,9) = 0
         pd(24,19) = 0
         pd(28,26) = -(-1+por(j))/por(j)/delt/2
         pd(31,28) = 0
         pd(35,27) = 0
         pd(10,30) = 0
         pd(12,7) = 0
         pd(12,33) = 0
         pd(15,31) = 0
         pd(19,28) = 0
         pd(20,13) = -2*(-1+2*por(j))/por(j)*kfesdiss*(0.1D1-sw13)*sp(25
     +,j)*sp(11,j)/sp(20,j)/KsFeS+2*por(j)/(-1+por(j))/delt
         pd(25,7) = 0
         pd(34,27) = 0
         pd(1,11) = 0
         pd(18,14) = 0
         pd(21,16) = 0
         pd(25,33) = 0
         pd(34,3) = 0
         pd(29,21) = 0
         pd(30,11) = 0
         pd(33,8) = 0
         pd(13,14) = -5/delt
         pd(15,6) = 0
         pd(16,19) = 0
         pd(18,27) = 0
         pd(19,2) = 0
         pd(23,29) = 0
         pd(26,35) = 0
         pd(35,21) = 0
         pd(16,8) = 0
         pd(19,22) = 0
         pd(20,19) = 0
         pd(27,23) = 17.D0/5.D0*(-1+por(j))/por(j)/delt
         pd(29,2) = 0
         pd(30,30) = -1/delt
         pd(34,21) = 0
         pd(1,17) = 0
         pd(6,18) = 0
         pd(10,4) = 0
         pd(14,25) = 0
         pd(16,34) = 0
         pd(18,8) = 0
         pd(21,22) = sw15*kcaldiss*sp(21,j)*sp(17,j)/kspcal+1/(1-por(j))
     +*por(j)*sw20*kcalppt*sp(17,j)/kspcal
         pd(33,34) = 0
         pd(5,13) = 8*por(j)/(-1+por(j))*kh2so2*sp(2,j)
         pd(8,7) = 0
         pd(13,18) = 5*(-1+4*por(j))/(-1+por(j))/delt
         pd(19,35) = 0
         pd(29,7) = 0
         pd(1,4) = 0
         pd(4,20) = 0
         pd(11,28) = 0
         pd(14,2) = 0
         pd(15,21) = 0
         pd(20,25) = 2*(-1+por(j))/por(j)*kfeso2*sp(2,j)+2*(-1+2*por(j))
     +/por(j)*kfesdiss*(0.1D1-sw13)*(0.1D1-sp(11,j)*sp(13,j)/sp(20,j)/Ks
     +FeS)-2*(3*por(j)+1)/por(j)/delt
         pd(23,24) = 0
         pd(24,1) = 0
         pd(28,13) = kpyr*sp(25,j)
         pd(30,16) = 0
         pd(1,23) = 0
         pd(4,2) = -689.D0/138.D0*por(j)/(-1+por(j))*knit*sp(8,j)
         pd(22,24) = 0
         pd(35,18) = 0
         pd(19,29) = 0
         pd(23,12) = 0
         pd(1,10) = 0
         pd(12,17) = 0
         pd(19,9) = 0
         pd(26,23) = 0
         pd(32,5) = 0
         pd(9,18) = 0
         pd(11,33) = 0
         pd(20,31) = 0
         pd(22,28) = 0
         pd(31,5) = 0
         pd(1,29) = 0
         pd(6,30) = 0
         pd(8,32) = 0
         pd(29,35) = 0
         pd(32,24) = 0
         pd(35,12) = 0
         pd(2,33) = 0
         pd(21,27) = 0
         pd(23,19) = 0
         pd(25,24) = 0
         pd(30,25) = 0
         pd(6,14) = 1/delt/16
         pd(7,28) = -(-1+10*por(j))/por(j)/delt
         pd(8,25) = 0
         pd(9,23) = 0
         pd(14,29) = 0
         pd(19,19) = 1
         pd(22,32) = 0
         pd(32,19) = 0
         pd(3,6) = 0
         pd(12,13) = sp(20,j)
         pd(19,12) = 0
         pd(29,16) = 0
         pd(1,35) = 0
         pd(6,32) = -(-1+por(j))/por(j)*nu/(inita+sp(32,j))**2*sp(1,j)*s
     +w05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D
     +1-sw06)*sp(4,j)/kmmno2)/4
         pd(14,11) = 0
         pd(17,34) = 0
         pd(27,5) = 24.D0/265.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*
     +sp(1,j)*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw0
     +2-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw0
     +5*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw
     +02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-
     +sw06)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3-24.D0/265.D0*(-1+por(j
     +))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw09*sw07*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(s
     +w04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-
     +sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(0.1D1-s
     +w08)/kmfeoh3*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)+24.D0/265.D0*(-1+po
     +r(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-sw07*(0.1D1-sw02-(
     +0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo
     +2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)
     +*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0
     +.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(0.
     +1D1-sw08)/kmfeoh3+sw09*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-
     +sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(
     +3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)
     +)*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3*(sw10+(
     +0.1D1-sw10)*sp(6,j)/kmso4))
         pd(2,27) = 2*kdi*sw19-2/delt
         pd(3,29) = 0
         pd(21,33) = 0
         pd(25,12) = 2*por(j)/(-1+por(j))/delt
         pd(6,3) = -(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw05*
     +sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw
     +06+(0.1D1-sw06)*sp(4,j)/kmmno2)/4+53.D0/736.D0/delt
         pd(24,5) = ksfp*sp(9,j)
         pd(25,28) = -9.D0/2.D0/delt
         pd(26,1) = 0
         pd(7,26) = 0
         pd(8,14) = 0
         pd(11,22) = 0
         pd(17,28) = 16*(-1+por(j))/por(j)/delt
         pd(24,24) = 0
         pd(31,23) = 0
         pd(4,35) = 0
         pd(13,31) = 0
         pd(17,10) = -2*kmnox*sp(2,j)-16/delt
         pd(31,10) = -por(j)**2/(-1+por(j))**2/delt
         pd(2,21) = -4*(-1+por(j))/por(j)/delt
         pd(6,25) = 0
         pd(33,32) = 0
         pd(5,24) = 0
         pd(19,5) = 0
         pd(21,34) = 0
         pd(33,23) = 0
         pd(21,4) = 0
         pd(24,10) = 0
         pd(32,10) = 0
         pd(3,17) = 0
         pd(7,32) = 12.D0/53.D0*(-1+4*por(j))/por(j)*nu/(inita+sp(32,j))
     +**2*sp(1,j)*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)
     +)*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)+12.D0/53.D0*(-1+4*por(j))/por
     +(j)*nu/(inita+sp(32,j))**2*sp(1,j)*sw07*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1
     +D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2
     +-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp
     +(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw0
     +8)*sp(5,j)/kmfeoh3)+(29+43*por(j))/por(j)*nu/(inita+sp(32,j))**2*s
     +p(1,j)*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02
     +-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05
     +*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw0
     +2)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-s
     +w06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw
     +03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,
     +j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*
     +(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmf
     +eoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)/106+12.D0/53.D0*(-1+4*por
     +(j))/por(j)*nu/(inita+sp(32,j))**2*sp(1,j)*sw11*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(s
     +w04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-
     +sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1
     +D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp
     +(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)
     +*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmm
     +no2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-s
     +w04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*
     +(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmn
     +o2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,
     +j)/kmso4))
         pd(17,4) = -164.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))
     +*sp(1,j)*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(
     +0.1D1-sw06)/kmmno2-48.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,
     +j))*sp(1,j)*sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(
     +0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/k
     +mno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+48.
     +D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw09*(-sw0
     +5*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw
     +02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/
     +kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)
     +)*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(
     +0.1D1-sw10)*sp(6,j)/kmso4)+48.D0/53.D0*(-1+por(j))/por(j)*nu/(init
     +a+sp(32,j))*sp(1,j)*sw11*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/k
     +mo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)
     +*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-s
     +w08)*sp(5,j)/kmfeoh3)-sw09*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)
     +/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw0
     +4)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1
     +-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(28,8) = 389.D0/23.D0*por(j)/(-1+por(j))*knit*sp(2,j)+17*por(
     +j)/(-1+por(j))/delt
         pd(34,30) = 0
         pd(4,7) = por(j)/(-1+por(j))/delt/2
         pd(13,35) = 0
         pd(14,16) = 0
         pd(22,19) = 0
         pd(26,13) = 0
         pd(4,13) = kh2smno2pr*sp(33,j)
         pd(7,15) = 0
         pd(11,12) = 0
         pd(12,28) = 0
         pd(20,7) = 0
         pd(30,2) = -13.D0/138.D0*por(j)/(-1+por(j))*knit*sp(8,j)
         pd(33,17) = 0
         pd(13,6) = 5.D0/106.D0*(29+43*por(j))/por(j)*nu/(inita+sp(32,j)
     +)*sp(1,j)*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-s
     +w05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D
     +1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2
     +-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp
     +(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3
     +))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/
     +kmfeoh3))*(0.1D1-sw10)/kmso4-5.D0/106.D0*(29+43*por(j))/por(j)*nu/
     +(inita+sp(32,j))*sp(1,j)*sw11*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw
     +04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03
     +*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)
     +/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1
     +-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(
     +0.1D1-sw08)*sp(5,j)/kmfeoh3))*(0.1D1-sw10)/kmso4+10*(-1+2*por(j))/
     +(-1+por(j))/delt
         pd(21,10) = 0
         pd(23,35) = 0
         pd(28,31) = -(-1+por(j))/por(j)/delt
         pd(10,27) = 0
         pd(19,31) = 0
         pd(29,11) = 0
         pd(30,1) = 0
         pd(1,8) = 0
         pd(4,24) = 0
         pd(16,27) = 0
         pd(26,25) = 0
         pd(11,35) = 0
         pd(20,29) = -12/delt
         pd(28,9) = 0
         pd(30,20) = 0
         pd(31,3) = 0
         pd(1,27) = 0
         pd(4,6) = 0
         pd(8,30) = 0
         pd(25,19) = 0
         pd(35,14) = 0
         pd(8,9) = 0
         pd(9,4) = 0
         pd(11,18) = 0
         pd(29,5) = -kfeage
         pd(33,24) = 0
         pd(4,18) = 0
         pd(11,26) = 0
         pd(12,14) = 0
         pd(17,2) = -164.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))
     +*sp(1,j)*sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.
     +1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)+48.D0
     +/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw07*(-(0.1D
     +1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmn
     +o3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-s
     +w04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.
     +1D1-sw08)*sp(5,j)/kmfeoh3)+48.D0/53.D0*(-1+por(j))/por(j)*nu/(init
     +a+sp(32,j))*sp(1,j)*sw09*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo
     +2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*
     +(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-
     +sw06)*sp(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/k
     +mo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw0
     +3*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D
     +1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw1
     +0+(0.1D1-sw10)*sp(6,j)/kmso4)+48.D0/53.D0*(-1+por(j))/por(j)*nu/(i
     +nita+sp(32,j))*sp(1,j)*sw11*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/
     +kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw
     +03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1
     +D1-sw06)*sp(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02
     +)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+
     +sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0
     +.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw
     +09*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*s
     +p(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw0
     +4+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-
     +sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)
     +*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(s
     +w04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2
     +))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)
     +/kmso4))-1645.D0/69.D0*knit*sp(8,j)-2*kmnox*sp(10,j)-4/delt
         pd(21,3) = 0
         pd(23,25) = 0
         pd(28,15) = 0
         pd(30,14) = 0
         pd(31,9) = 0
         pd(18,24) = 0
         pd(34,13) = 2*kh2sfeoh3pr*sp(35,j)
         pd(29,23) = 0
         pd(30,13) = 0
         pd(15,8) = 0
         pd(17,27) = 8*kdi*sw19-8/delt
         pd(19,3) = 0
         pd(20,6) = -72.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw09*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno
     +2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)
     +*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(0.1D1-sw10
     +)/kmso4+72.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw11*sw09*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)
     +-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*s
     +p(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(0.1D1-sw10)/
     +kmso4-4*por(j)/(-1+por(j))/delt
         pd(22,5) = 0
         pd(23,28) = 0
         pd(10,33) = 0
         pd(12,11) = 0
         pd(29,4) = 0
         pd(30,32) = 0
         pd(31,15) = 0
         pd(6,20) = 0
         pd(25,29) = -3/delt
         pd(35,2) = 0
         pd(5,4) = 192.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw05*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2-19
     +2.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw07*sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1
     +-sw08)*sp(5,j)/kmfeoh3)+192.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*s
     +w09*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-
     +(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1
     +D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw
     +03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,
     +j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)
     +)*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)+192.D0/53.D0*nu/(inita+sp(32,j
     +))*sp(1,j)*sw11*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*
     +(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/
     +kmno3))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1
     +-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5
     +,j)/kmfeoh3)-sw09*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw0
     +3*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j
     +)/kmno3))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1
     +D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp
     +(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(9,15) = 0
         pd(11,2) = 0
         pd(20,34) = 0
         pd(29,17) = 0
         pd(30,7) = 0
         pd(33,12) = 0
         pd(15,2) = 0
         pd(18,31) = 0
         pd(22,11) = 0
         pd(23,31) = 0
         pd(35,25) = 1
         pd(2,34) = 0
         pd(12,35) = 0
         pd(16,4) = 0
         pd(19,26) = 0
         pd(20,15) = 0
         pd(28,3) = 24.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw05*sw03*(0
     +.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1
     +D1-sw06)*sp(4,j)/kmmno2)-24.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*s
     +w07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmn
     +o3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/k
     +mno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j
     +)/kmfeoh3)-24.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw09*(-sw03*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(
     +0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.
     +1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)
     +)*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/
     +kmso4)-24.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-sw03*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-
     +sw06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)
     +/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(s
     +w08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(-sw03*(0.1D1-sw02-(0.1D1-s
     +w02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)
     +/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1
     +-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1
     +D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw
     +08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))-90.D0/23.
     +D0*por(j)/(-1+por(j))/delt
         pd(30,26) = 0
         pd(34,25) = -1/delt
         pd(1,13) = 0
         pd(6,15) = 1/delt/16
         pd(18,12) = 0
         pd(21,18) = 0
         pd(25,35) = 0
         pd(33,1) = 0
         pd(34,1) = 0
         pd(3,19) = 0
         pd(4,32) = 0
         pd(7,34) = 0
         pd(9,17) = 0
         pd(16,32) = 0
         pd(25,2) = -18.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw05*(-(0.1
     +D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/km
     +no3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-18.D0/53.D0*nu/(inita+sp(
     +32,j))*sp(1,j)*sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D
     +1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)
     +*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-18.D0/53.D0*
     +nu/(inita+sp(32,j))*sp(1,j)*sw09*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-s
     +w02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/km
     +o2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06
     ++(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1
     +-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/
     +kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw
     +06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh
     +3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)-18.D0/53.D0*nu/(inita+sp(32,
     +j))*sp(1,j)*sw11*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+
     +(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-s
     +w02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp
     +(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw0
     +4+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1
     +-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*
     +sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(-(0.1D1
     +-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno
     +3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw
     +04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-(0.1
     +D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/km
     +no3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-
     +sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0
     +.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))-15
     +1.D0/46.D0*por(j)/(-1+por(j))*knit*sp(8,j)
         pd(27,13) = 0
         pd(34,32) = 0
         pd(2,25) = 2*(-1+por(j))/por(j)/delt
         pd(6,29) = 0
         pd(14,14) = -(0.1D1-sw17)*kdis*sw18*(ch4eq-sp(7,j))-1/delt
         pd(22,17) = 0
         pd(5,20) = -16*por(j)/(-1+por(j))/delt
         pd(11,7) = 0
         pd(11,14) = 0
         pd(12,26) = 0
         pd(33,19) = 0
         pd(12,18) = 0
         pd(13,4) = 60.D0/53.D0*(-1+4*por(j))/por(j)*nu/(inita+sp(32,j))
     +*sp(1,j)*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(
     +0.1D1-sw06)/kmmno2-60.D0/53.D0*(-1+4*por(j))/por(j)*nu/(inita+sp(3
     +2,j))*sp(1,j)*sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03
     +*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)
     +/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+5
     +.D0/106.D0*(29+43*por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw09*
     +(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-s
     +w06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(
     +0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/k
     +mno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(s
     +w10+(0.1D1-sw10)*sp(6,j)/kmso4)+5.D0/106.D0*(29+43*por(j))/por(j)*
     +nu/(inita+sp(32,j))*sp(1,j)*sw11*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1
     +D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02
     +-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/k
     +mo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+
     +(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(-sw05*(0.1D1-sw02-(0.1D1-sw02)
     +*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0
     +.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)
     +/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw0
     +8+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)
     +)
         pd(21,8) = 0
         pd(24,14) = 0
         pd(31,33) = -por(j)/(-1+por(j))*kfemno2pr*sp(11,j)-por(j)/(-1+p
     +or(j))*kh2smno2pr*(sp(12,j)+sp(13,j))
         pd(32,6) = 0
         pd(3,13) = 0
         pd(17,8) = -1645.D0/69.D0*knit*sp(2,j)-151.D0/6.D0/delt
         pd(27,18) = 4.D0/5.D0/delt
         pd(1,22) = 0
         pd(6,23) = 53.D0/96.D0*(-1+por(j))/por(j)/delt
         pd(9,32) = 0
         pd(14,20) = 0
         pd(22,23) = 0
         pd(5,26) = 0
         pd(7,11) = -(-1+2*por(j))/por(j)*kfesdiss*(0.1D1-sw13)*sp(25,j)
     +*sp(13,j)/sp(20,j)/KsFeS-(-2+8*por(j))/(1-por(j))/delt
         pd(16,14) = 0
         pd(5,35) = 0
         pd(13,10) = -10*(-1+4*por(j))/(-1+por(j))/delt
         pd(14,1) = 0
         pd(24,8) = 0
         pd(32,12) = 0
         pd(2,29) = 4*(-1+por(j))/por(j)/delt
         pd(9,28) = 0
         pd(20,20) = 2*(-1+2*por(j))/por(j)*kfesdiss*(0.1D1-sw13)*sp(25,
     +j)*sp(11,j)*sp(13,j)/sp(20,j)**2/KsFeS+6*por(j)/(-1+por(j))/delt
         pd(21,31) = 0
         pd(25,14) = 0
         pd(27,24) = 0
         pd(33,26) = 0
         pd(34,20) = 0
         pd(6,1) = (-1+por(j))/por(j)*nu/(inita+sp(32,j))*sw05*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)
     +/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,
     +j)/kmmno2)/4
         pd(8,21) = 0
         pd(12,2) = 0
         pd(14,26) = 0
         pd(24,7) = 0
         pd(26,3) = 0
         pd(3,10) = 0
         pd(8,12) = 0
         pd(33,7) = 0
         pd(7,3) = 12.D0/53.D0*(-1+4*por(j))/por(j)*nu/(inita+sp(32,j))*
     +sp(1,j)*sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw
     +04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-12.D0/53.D0*(-1+4*por
     +(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw07*(-sw03*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-
     +(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*s
     +p(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-(29+43*por(j))
     +/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw09*(-sw03*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,
     +j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1
     +D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0
     +.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-
     +sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)/106-12.D
     +0/53.D0*(-1+4*por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-sw
     +03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*
     +sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw
     +06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw0
     +2)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-s
     +w02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/k
     +mmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(-sw03*(0.1D1-sw0
     +2-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw0
     +6)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/km
     +o2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/
     +kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08
     ++(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
     +-45.D0/46.D0*(-1+4*por(j))/(-1+por(j))/delt
         pd(8,3) = 0
         pd(14,7) = (0.1D1-sw17)*kdis*sw18*sp(14,j)+sw17*kgas
         pd(18,26) = 0
         pd(24,26) = 0
         pd(27,1) = 24.D0/265.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*
     +sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1
     +D1-sw06)*sp(4,j)/kmmno2)+24.D0/265.D0*(-1+por(j))/por(j)*nu/(inita
     ++sp(32,j))*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-
     +sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1
     +D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+24.D
     +0/265.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sw09*(0.1D1-sw02-(
     +0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo
     +2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)
     +*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0
     +.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07
     +*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw0
     +2)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw0
     +2-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/
     +kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j
     +)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)
     +*sp(6,j)/kmso4)+24.D0/265.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j)
     +)*sw11*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1
     +D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp
     +(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*
     +sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0
     +.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/km
     +no3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(
     +0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06
     ++(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)
     +-sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*s
     +p(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmn
     +o3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+
     +(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))
     +*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(31,21) = 0
         pd(10,29) = 0
         pd(12,6) = 0
         pd(17,20) = -8/delt
         pd(25,8) = -151.D0/46.D0*por(j)/(-1+por(j))*knit*sp(2,j)-7.D0/4
     +.D0*por(j)/(-1+por(j))/delt
         pd(6,7) = 1/delt/16
         pd(8,27) = 0
         pd(9,21) = 0
         pd(14,31) = 0
         pd(16,29) = 0
         pd(22,33) = 0
         pd(3,4) = 0
         pd(8,18) = 0
         pd(19,11) = 0
         pd(26,20) = 0
         pd(13,20) = -5*(-1+2*por(j))/por(j)*kfesdiss*(0.1D1-sw13)*sp(25
     +,j)*sp(11,j)*sp(13,j)/sp(20,j)**2/KsFeS-5*(-1+4*por(j))/(-1+por(j)
     +)/delt
         pd(14,13) = 0
         pd(17,32) = 164.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))
     +**2*sp(1,j)*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)
     +)*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-48.D0/53.D0*(-1+por(j))/por(j
     +)*nu/(inita+sp(32,j))**2*sp(1,j)*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1
     +-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-s
     +w03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3
     +,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)
     +*sp(5,j)/kmfeoh3)-48.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j
     +))**2*sp(1,j)*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1
     +D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno
     +3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(
     +0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/
     +kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04
     +)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(
     +0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/k
     +mno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5
     +,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)-48.D0/53.D0*(-1+po
     +r(j))/por(j)*nu/(inita+sp(32,j))**2*sp(1,j)*sw11*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1
     +-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2
     +)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/km
     +mno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(s
     +w04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-
     +sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1
     +D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp
     +(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)
     +*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmm
     +no2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6
     +,j)/kmso4))
         pd(24,20) = 0
         pd(27,7) = 4.D0/5.D0/delt
         pd(27,35) = 0
         pd(31,27) = 0
         pd(7,12) = (-1+5*por(j))/(-1+por(j))/delt
         pd(11,11) = ksfe*por(j)
         pd(20,2) = 2*(-1+por(j))/por(j)*kfeso2*sp(25,j)-72.D0/53.D0*nu/
     +(inita+sp(32,j))*sp(1,j)*sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02
     +)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,
     +j)/kmmno2)-72.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw07*(-(0.1D1-s
     +w02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)
     +-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04
     +)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1
     +-sw08)*sp(5,j)/kmfeoh3)-72.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw
     +09*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*s
     +p(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw0
     +4+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-
     +sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)
     +*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(s
     +w04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2
     +))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)
     +/kmso4)-72.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-(0.1D1-sw02
     +)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw
     +05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*s
     +p(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-(0.1D1-sw
     +02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-
     +sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)
     +*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-
     +sw08)*sp(5,j)/kmfeoh3)-sw09*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/
     +kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw
     +03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1
     +D1-sw06)*sp(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02
     +)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+
     +sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0
     +.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(
     +sw10+(0.1D1-sw10)*sp(6,j)/kmso4))-302.D0/23.D0*por(j)/(-1+por(j))*
     +knit*sp(8,j)
         pd(21,35) = 0
         pd(23,15) = 0
         pd(13,9) = 0
         pd(32,11) = 0
         pd(3,14) = 0
         pd(13,3) = -60.D0/53.D0*(-1+4*por(j))/por(j)*nu/(inita+sp(32,j)
     +)*sp(1,j)*sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-
     +sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)+60.D0/53.D0*(-1+4*p
     +or(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw07*(-sw03*(0.1D1-sw02-
     +(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw0
     +2-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)
     +*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+5.D0/106.D0*
     +(29+43*por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw09*(-sw03*(0.1
     +D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0
     +.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1
     +D1-sw06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp
     +(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))
     +*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/k
     +mso4)+5.D0/106.D0*(29+43*por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j
     +)*sw11*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/
     +kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04
     +)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02
     +-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06
     +)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(-sw03
     +*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw
     +03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06
     ++(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)
     +*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw0
     +2)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmm
     +no2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6
     +,j)/kmso4))+225.D0/46.D0*(-1+4*por(j))/(-1+por(j))/delt
         pd(13,30) = 0
         pd(17,9) = 0
         pd(27,17) = 8.D0/5.D0/delt
         pd(6,24) = 0
         pd(9,33) = 0
         pd(14,19) = 0
         pd(29,29) = 0
         pd(32,30) = 0
         pd(5,8) = 2416.D0/69.D0*por(j)/(-1+por(j))*knit*sp(2,j)+56.D0/3
     +.D0*por(j)/(-1+por(j))/delt
         pd(5,21) = -32/delt
         pd(11,6) = 0
         pd(16,18) = 0
         pd(10,16) = 0
         pd(24,13) = 0
         pd(28,32) = 24.D0/53.D0*nu/(inita+sp(32,j))**2*sp(1,j)*sw05*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)
     +*sp(4,j)/kmmno2)+24.D0/53.D0*nu/(inita+sp(32,j))**2*sp(1,j)*sw07*(
     +0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)
     +*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-
     +(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/km
     +o2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/
     +kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+24.D0/53.D0*nu/(inita
     ++sp(32,j))**2*sp(1,j)*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-s
     +w03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3
     +,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))
     +*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.
     +1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo
     +2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*s
     +p(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw
     +08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)+24.D0/53.D
     +0*nu/(inita+sp(32,j))**2*sp(1,j)*sw11*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1
     +-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-s
     +w03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3
     +,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2
     +)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.
     +1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw0
     +8+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-
     +sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw
     +03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,
     +j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)
     +*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1
     +D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08
     ++(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(31,34) = 0
         pd(4,33) = kh2smno2pr*(sp(12,j)+sp(13,j))
         pd(7,33) = 0
         pd(15,26) = 0
         pd(17,3) = 164.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*
     +sp(1,j)*sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw
     +04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)+48.D0/53.D0*(-1+por(j
     +))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw07*(-sw03*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(
     +4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+48.D0/53.D0*(-1+
     +por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw09*(-sw03*(0.1D1-sw02
     +-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06
     +)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo
     +2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/k
     +mo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+
     +(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)+4
     +8.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-s
     +w03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05
     +*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(s
     +w06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw
     +02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/
     +kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(-sw03*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw
     +06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/k
     +mo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)
     +/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw0
     +8+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)
     +)+307.D0/46.D0/delt
         pd(15,34) = 0
         pd(22,18) = 0
         pd(26,12) = 0
         pd(16,22) = 0
         pd(23,9) = 0
         pd(6,33) = (-1+por(j))/por(j)*kh2smno2pr*(sp(12,j)+sp(13,j))/8
         pd(26,29) = 0
         pd(2,20) = -2/delt
         pd(8,35) = 0
         pd(17,21) = -15*(-1+por(j))/por(j)/delt
         pd(21,26) = 0
         pd(33,31) = -(-1+por(j))/por(j)
         pd(2,12) = -2/delt
         pd(6,6) = 0
         pd(8,26) = 0
         pd(9,22) = 0
         pd(14,30) = 0
         pd(15,22) = 0
         pd(32,18) = 0
         pd(3,9) = 0
         pd(7,25) = (-1+2*por(j))/por(j)*kfesdiss*(0.1D1-sw13)*(0.1D1-sp
     +(11,j)*sp(13,j)/sp(20,j)/KsFeS)-4/delt
         pd(8,13) = 0
         pd(19,8) = 0
         pd(4,14) = por(j)/(-1+por(j))/delt/2
         pd(7,2) = -12.D0/53.D0*(-1+4*por(j))/por(j)*nu/(inita+sp(32,j))
     +*sp(1,j)*sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.
     +1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-12.D0
     +/53.D0*(-1+4*por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw07*(-(0.
     +1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/k
     +mno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1
     +-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(
     +0.1D1-sw08)*sp(5,j)/kmfeoh3)-(29+43*por(j))/por(j)*nu/(inita+sp(32
     +,j))*sp(1,j)*sw09*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04
     ++(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-
     +sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*s
     +p(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D
     +1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)
     +*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D
     +1-sw10)*sp(6,j)/kmso4)/106-12.D0/53.D0*(-1+4*por(j))/por(j)*nu/(in
     +ita+sp(32,j))*sp(1,j)*sw11*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/k
     +mo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw0
     +3*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D
     +1-sw06)*sp(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)
     +/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+s
     +w03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.
     +1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw0
     +9*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp
     +(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04
     ++(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-s
     +w07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*
     +sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)
     +)*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/
     +kmso4))-151.D0/69.D0*(-1+4*por(j))/(-1+por(j))*knit*sp(8,j)
         pd(8,4) = 0
         pd(14,8) = 0
         pd(24,25) = 0
         pd(27,2) = 24.D0/265.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*
     +sp(1,j)*sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1
     +D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)+24.D0/
     +265.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw07*(-(0.1D
     +1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmn
     +o3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-s
     +w04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.
     +1D1-sw08)*sp(5,j)/kmfeoh3)+24.D0/265.D0*(-1+por(j))/por(j)*nu/(ini
     +ta+sp(32,j))*sp(1,j)*sw09*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/km
     +o2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03
     +*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1
     +-sw06)*sp(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/
     +kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw
     +03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1
     +D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw
     +10+(0.1D1-sw10)*sp(6,j)/kmso4)+24.D0/265.D0*(-1+por(j))/por(j)*nu/
     +(inita+sp(32,j))*sp(1,j)*sw11*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02
     +)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+
     +sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0
     +.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw
     +02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo
     +2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+
     +(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-
     +sw09*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)
     +*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(s
     +w04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2
     +)-sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw0
     +4)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*
     +(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmn
     +o2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,
     +j)/kmso4))-389.D0/115.D0*knit*sp(8,j)-2.D0/5.D0/delt
         pd(28,21) = 8/delt
         pd(31,22) = 0
         pd(3,28) = 0
         pd(17,15) = -1/delt
         pd(21,32) = 0
         pd(25,13) = -kfesprecip*sw13*sp(11,j)/sp(20,j)/KsFeS/2-kfesdiss
     +*(0.1D1-sw13)*sp(25,j)*sp(11,j)/sp(20,j)/KsFeS/2+por(j)/(-1+por(j)
     +)/delt/2
         pd(33,25) = 0
         pd(2,17) = 4/delt
         pd(12,3) = 0
         pd(19,16) = 0
         pd(20,24) = 0
         pd(24,2) = 0
         pd(28,14) = -4*por(j)/(-1+por(j))/delt
         pd(4,1) = 0
         pd(15,30) = 0
         pd(18,25) = 0
         pd(25,23) = 7.D0/4.D0/delt
         pd(26,7) = 0
         pd(27,29) = 3.D0/2.D0*(-1+por(j))/por(j)/delt
         pd(31,20) = 0
         pd(34,14) = 0
         pd(35,19) = 0
         pd(5,12) = 8*por(j)/(-1+por(j))*kh2so2*sp(2,j)-16*por(j)/(-1+po
     +r(j))/delt
         pd(8,8) = ksnh4*por(j)
         pd(9,5) = 0
         pd(10,22) = 0
         pd(1,3) = 0
         pd(24,32) = 0
         pd(13,25) = -5*(-1+2*por(j))/por(j)*kfesdiss*(0.1D1-sw13)*(0.1D
     +1-sp(11,j)*sp(13,j)/sp(20,j)/KsFeS)+20/delt
         pd(20,30) = 0
         pd(22,29) = 0
         pd(23,22) = 0
         pd(30,19) = 0
         pd(31,4) = por(j)/(-1+por(j))*kmnage+por(j)/(-1+por(j))/delt
         pd(8,31) = 0
         pd(18,19) = -keq4
         pd(29,34) = 2*kh2sfeoh3mr*(sp(12,j)+sp(13,j))+1/delt
         pd(32,25) = 0
         pd(34,8) = 0
         pd(35,13) = 0
         pd(10,28) = 0
         pd(13,15) = 0
         pd(19,30) = 0
         pd(27,30) = 0
         pd(29,10) = 0
         pd(1,9) = 0
         pd(4,23) = 53.D0/12.D0/delt
         pd(15,15) = -keq1
         pd(16,28) = 0
         pd(35,32) = 0
         pd(3,23) = 0
         pd(12,34) = 0
         pd(16,3) = 0
         pd(19,27) = 0
         pd(28,2) = -24.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw05*(-(0.1
     +D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/km
     +no3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-24.D0/53.D0*nu/(inita+sp(
     +32,j))*sp(1,j)*sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D
     +1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)
     +*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-24.D0/53.D0*
     +nu/(inita+sp(32,j))*sp(1,j)*sw09*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-s
     +w02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/km
     +o2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06
     ++(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1
     +-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/
     +kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw
     +06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh
     +3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)-24.D0/53.D0*nu/(inita+sp(32,
     +j))*sp(1,j)*sw11*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+
     +(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-s
     +w02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp
     +(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw0
     +4+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1
     +-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*
     +sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(-(0.1D1
     +-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno
     +3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw
     +04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-(0.1
     +D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/km
     +no3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-
     +sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0
     +.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))+38
     +9.D0/23.D0*por(j)/(-1+por(j))*knit*sp(8,j)+2*por(j)/(-1+por(j))/de
     +lt
         pd(1,12) = 0
         pd(18,13) = 0
         pd(21,17) = sw15*kcaldiss*sp(21,j)*sp(22,j)/kspcal+1/(1-por(j))
     +*por(j)*sw20*kcalppt*sp(22,j)/kspcal
         pd(25,34) = 0
         pd(34,2) = 0
         pd(35,7) = 0
         pd(7,20) = (-1+2*por(j))/por(j)*kfesdiss*(0.1D1-sw13)*sp(25,j)*
     +sp(11,j)*sp(13,j)/sp(20,j)**2/KsFeS+(-1+4*por(j))/(-1+por(j))/delt
         pd(9,16) = 0
         pd(10,11) = 0
         pd(11,3) = 0
         pd(18,1) = 0
         pd(20,33) = 0
         pd(30,8) = -13.D0/138.D0*por(j)/(-1+por(j))*knit*sp(2,j)-por(j)
     +/(-1+por(j))/delt/12
         pd(4,10) = por(j)/(-1+por(j))/delt
         pd(15,3) = 0
         pd(19,6) = 0
         pd(28,25) = kpyr*(sp(12,j)+sp(13,j))-7.D0/2.D0/delt
         pd(35,26) = (1-por(j))/por(j)
         pd(16,9) = 0
         pd(23,16) = 0
         pd(30,31) = 0
         pd(31,16) = 0
         pd(1,18) = 0
         pd(6,19) = 0
         pd(10,5) = 0
         pd(18,7) = 0
         pd(21,23) = 0
         pd(32,13) = 0
         pd(35,1) = 0
         pd(2,4) = -41.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*s
     +p(1,j)*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02
     +-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.
     +1D1-sw06)/kmmno2+41.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j)
     +)*sp(1,j)*sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmn
     +o3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+12.D0
     +/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw09*(-sw05*
     +(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02
     +)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/km
     +mno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*
     +(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.
     +1D1-sw10)*sp(6,j)/kmso4)+12.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+
     +sp(32,j))*sp(1,j)*sw11*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo
     +2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*s
     +p(3,j)/kmno3))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw
     +02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04
     ++(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw0
     +8)*sp(5,j)/kmfeoh3)-sw09*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/k
     +mo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)
     +*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-s
     +w08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(5,30) = 0
         pd(9,10) = 0
         pd(22,34) = 0
         pd(23,4) = 6.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw05*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2-6.D
     +0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw07*sw05*(0.1D1-sw02-(0.1D1-s
     +w02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw0
     +4+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw
     +08)*sp(5,j)/kmfeoh3)+6.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw09*(
     +-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw
     +06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0
     +.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/km
     +no3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw
     +10+(0.1D1-sw10)*sp(6,j)/kmso4)+6.D0/53.D0*nu/(inita+sp(32,j))*sp(1
     +,j)*sw11*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))
     +*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/km
     +o2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*
     +sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j)/kmf
     +eoh3)-sw09*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3
     +))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/
     +kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04
     +)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j)/k
     +mfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(29,22) = 0
         pd(7,16) = -(-1+4*por(j))/(-1+por(j))/delt
         pd(22,6) = 0
         pd(26,34) = 0
         pd(35,20) = 0
         pd(20,16) = -6*por(j)/(-1+por(j))/delt
         pd(27,20) = -4.D0/5.D0/delt
         pd(30,33) = 0
         pd(33,30) = 0
         pd(6,5) = 0
         pd(22,25) = 0
         pd(5,28) = 32/delt
         pd(7,24) = 0
         pd(23,2) = 6.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*(0.1D1-sw02)/
     +kmo2+6.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw05*(-(0.1D1-sw02)/km
     +o2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06
     ++(0.1D1-sw06)*sp(4,j)/kmmno2)+6.D0/53.D0*nu/(inita+sp(32,j))*sp(1,
     +j)*sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw
     +04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2
     +*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmm
     +no2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+6.D0/53.D0*nu/(inita+sp(
     +32,j))*sp(1,j)*sw09*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D
     +1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)
     +*sp(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.
     +1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw0
     +6)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.
     +1D1-sw10)*sp(6,j)/kmso4)+6.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw
     +11*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*s
     +p(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw0
     +4+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-
     +sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)
     +*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(s
     +w04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2
     +))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(-(0.1D1-sw02)/kmo2+sw
     +03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1
     +D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/km
     +no3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+
     +sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0
     +.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/
     +kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(
     +5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))+por(j)/(-1+por(j
     +))*knit*sp(8,j)
         pd(26,22) = 0
         pd(29,24) = 0
         pd(5,11) = -32*por(j)/(-1+por(j))/delt
         pd(11,15) = 0
         pd(14,3) = 0
         pd(17,26) = -(3*por(j)-2)*(-1+por(j))/por(j)**2/delt
         pd(18,30) = 0
         pd(27,33) = 0
         pd(31,25) = 0
         pd(2,35) = 0
         pd(16,5) = 0
         pd(19,25) = 0
         pd(30,27) = 0
         pd(1,14) = 0
         pd(9,25) = 0
         pd(10,1) = 0
         pd(18,11) = 0
         pd(33,2) = 0
         pd(35,5) = 1
         pd(7,18) = -(-1+4*por(j))/(-1+por(j))/delt
         pd(15,14) = 0
         pd(16,20) = sp(17,j)
         pd(19,13) = 0
         pd(20,35) = 0
         pd(23,8) = por(j)/(-1+por(j))*knit*sp(2,j)-1/(1-por(j))*por(j)/
     +delt
         pd(26,16) = 0
         pd(29,18) = 0
         pd(1,33) = 0
         pd(6,34) = 0
         pd(7,1) = -12.D0/53.D0*(-1+4*por(j))/por(j)*nu/(inita+sp(32,j))
     +*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.
     +1D1-sw06)*sp(4,j)/kmmno2)-12.D0/53.D0*(-1+4*por(j))/por(j)*nu/(ini
     +ta+sp(32,j))*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3
     +)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0
     +.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-(2
     +9+43*por(j))/por(j)*nu/(inita+sp(32,j))*sw09*(0.1D1-sw02-(0.1D1-sw
     +02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04
     ++(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)
     +/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw0
     +4)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(s
     +w04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2
     +))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)
     +/kmso4)/106-12.D0/53.D0*(-1+4*por(j))/por(j)*nu/(inita+sp(32,j))*s
     +w11*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(
     +4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3
     +)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0
     +.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw
     +09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-s
     +w02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4
     +,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)
     +-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.
     +1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(s
     +w10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(8,5) = 0
         pd(14,9) = 0
         pd(20,5) = -72.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw07*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno
     +2))*(0.1D1-sw08)/kmfeoh3+72.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*s
     +w09*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0
     +.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06
     +)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3*(sw10+(0.1D1-sw10)*sp(6,j)
     +/kmso4)-72.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-sw07*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno
     +2))*(0.1D1-sw08)/kmfeoh3+sw09*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw
     +04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03
     +*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)
     +/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3*
     +(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(31,31) = -1/delt
         pd(4,28) = 0
         pd(6,16) = 1/delt/16
         pd(20,28) = -2*(8*por(j)+1)/por(j)/delt
         pd(25,6) = -18.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw09*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno
     +2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)
     +*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(0.1D1-sw10
     +)/kmso4+18.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw11*sw09*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)
     +-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*s
     +p(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(0.1D1-sw10)/
     +kmso4-por(j)/(-1+por(j))/delt
         pd(28,10) = 7*por(j)/(-1+por(j))/delt
         pd(31,2) = 0
         pd(34,28) = -1/delt
         pd(4,5) = 0
         pd(14,18) = 0
         pd(15,33) = 0
         pd(34,10) = 0
         pd(5,16) = 16*por(j)/(-1+por(j))/delt
         pd(7,13) = -(-1+2*por(j))/por(j)*kfesdiss*(0.1D1-sw13)*sp(25,j)
     +*sp(11,j)/sp(20,j)/KsFeS+por(j)/(-1+por(j))/delt
         pd(14,35) = 0
         pd(19,32) = 0
         pd(20,9) = 0
         pd(33,15) = 0
         pd(1,7) = 0
         pd(9,7) = 0
         pd(11,25) = 0
         pd(13,8) = 755.D0/69.D0*(-1+4*por(j))/(-1+por(j))*knit*sp(2,j)+
     +35.D0/6.D0*(-1+4*por(j))/(-1+por(j))/delt
         pd(21,12) = 0
         pd(24,18) = 0
         pd(32,2) = 0
         pd(35,34) = 1
         pd(6,11) = 0
         pd(13,29) = 10*(-1+4*por(j))/por(j)/delt
         pd(17,12) = (-2+2*por(j))/por(j)*kh2sfeoh3*sp(5,j)-8/delt
         pd(19,17) = 0
         pd(28,16) = -4*por(j)/(-1+por(j))/delt
         pd(31,8) = 0
         pd(1,26) = 0
         pd(12,31) = 0
         pd(14,24) = 0
         pd(5,22) = 0
         pd(7,7) = -kaom*sp(6,j)
         pd(9,3) = 0
         pd(11,19) = 0
         pd(24,12) = 0
         pd(24,30) = -1
         pd(32,8) = 0
         pd(8,11) = 0
         pd(30,9) = por(j)/(-1+por(j))*sw16*kapa+por(j)/(-1+por(j))/delt
         pd(33,6) = 0
         pd(4,16) = 1/(-2+2*por(j))*por(j)/delt
         pd(24,27) = 0
         pd(26,33) = 0
         pd(28,19) = 0
         pd(32,35) = 0
         pd(16,10) = 0
         pd(17,17) = 15/delt
         pd(19,21) = 0
         pd(21,30) = 0
         pd(25,15) = 0
         pd(28,1) = -24.D0/53.D0*nu/(inita+sp(32,j))*sw05*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2
     +)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/km
     +mno2)-24.D0/53.D0*nu/(inita+sp(32,j))*sw07*(0.1D1-sw02-(0.1D1-sw02
     +)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(
     +0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/k
     +mo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)
     +*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-
     +sw08)*sp(5,j)/kmfeoh3)-24.D0/53.D0*nu/(inita+sp(32,j))*sw09*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno
     +2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)
     +*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D
     +1-sw10)*sp(6,j)/kmso4)-24.D0/53.D0*nu/(inita+sp(32,j))*sw11*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno
     +2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)
     +*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(s
     +w04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2
     +)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1
     +D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp
     +(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*
     +sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1
     +-sw10)*sp(6,j)/kmso4))
         pd(31,11) = -por(j)/(-1+por(j))*kfemno2pr*sp(33,j)
         pd(34,19) = 0
         pd(1,19) = 0
         pd(8,22) = 0
         pd(10,6) = 0
         pd(14,27) = 0
         pd(16,35) = 0
         pd(18,6) = 0
         pd(25,25) = kfesdiss*(0.1D1-sw13)*(0.1D1-sp(11,j)*sp(13,j)/sp(2
     +0,j)/KsFeS)/2-2/delt
         pd(2,3) = 41.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sp
     +(1,j)*sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04
     +)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-41.D0/53.D0*(-1+por(j))
     +/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw07*(-sw03*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,
     +j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+12.D0/53.D0*(-1+po
     +r(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw09*(-sw03*(0.1D1-sw02-(
     +0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02
     +-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*
     +sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)
     +*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo
     +2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0
     +.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)+12.
     +D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-sw0
     +3*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*s
     +w03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw0
     +6+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02
     +)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw
     +02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/km
     +mno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(-sw03*(0.1D1-sw02
     +-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06
     +)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo
     +2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/k
     +mo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+
     +(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))+
     +45.D0/23.D0/delt
         pd(8,17) = 0
         pd(9,11) = 0
         pd(12,15) = 0
         pd(13,13) = 5*(-1+2*por(j))/por(j)*kfesdiss*(0.1D1-sw13)*sp(25,
     +j)*sp(11,j)/sp(20,j)/KsFeS-5*por(j)/(-1+por(j))/delt
         pd(18,2) = 0
         pd(30,3) = por(j)/(-1+por(j))/delt/92
         pd(13,21) = -10*(-1+4*por(j))/por(j)/delt
         pd(16,13) = 0
         pd(18,35) = 0
         pd(24,21) = 0
         pd(26,27) = 0
         pd(35,29) = 1
         pd(3,32) = -46.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*
     +*2*sp(1,j)*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D
     +1-sw04)*sp(3,j)/kmno3)
         pd(12,5) = 0
         pd(20,11) = -2*(-1+2*por(j))/por(j)*kfesdiss*(0.1D1-sw13)*sp(25
     +,j)*sp(13,j)/sp(20,j)/KsFeS+12*por(j)/(-1+por(j))/delt
         pd(25,9) = 0
         pd(28,7) = -4*por(j)/(-1+por(j))/delt
         pd(31,17) = 0
         pd(4,34) = 0
         pd(8,28) = 0
         pd(14,32) = 0
         pd(21,14) = 0
         pd(25,31) = 0
         pd(34,5) = -1/delt
         pd(10,23) = 0
         pd(16,16) = -keq2
         pd(29,15) = 0
         pd(10,14) = 0
         pd(12,19) = 0
         pd(16,23) = 0
         pd(17,35) = 0
         pd(2,13) = 0
         pd(7,35) = 0
         pd(19,14) = 0
         pd(30,24) = -1/delt
         pd(1,31) = 0
         pd(6,28) = 0
         pd(8,34) = 0
         pd(22,16) = 0
         pd(29,33) = 0
         pd(32,26) = 0
         pd(35,10) = 0
         pd(12,25) = 0
         pd(29,9) = 0
         pd(33,20) = 0
         pd(4,22) = 0
         pd(5,34) = 0
         pd(11,30) = 0
         pd(21,7) = 0
         pd(22,3) = 0
         pd(7,29) = -2*(-1+4*por(j))/por(j)/delt
         pd(20,23) = 7/delt
         pd(30,18) = 0
         pd(34,33) = 0
         pd(6,22) = 0
         pd(18,20) = sp(18,j)
         pd(22,22) = 1
         pd(29,27) = 0
         pd(32,32) = 1
         pd(2,19) = 0
         pd(3,27) = 0
         pd(3,33) = 0
         pd(12,4) = 0
         pd(15,29) = 0
         pd(17,22) = 0
         pd(25,10) = 3*por(j)/(-1+por(j))/delt
         pd(28,6) = -24.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw09*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno
     +2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)
     +*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(0.1D1-sw10
     +)/kmso4+24.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw11*sw09*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)
     +-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*s
     +p(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(0.1D1-sw10)/
     +kmso4
         pd(34,24) = 0
         pd(21,13) = 0
         pd(25,1) = -18.D0/53.D0*nu/(inita+sp(32,j))*sw05*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2
     +)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/km
     +mno2)-18.D0/53.D0*nu/(inita+sp(32,j))*sw07*(0.1D1-sw02-(0.1D1-sw02
     +)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(
     +0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/k
     +mo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)
     +*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-
     +sw08)*sp(5,j)/kmfeoh3)-18.D0/53.D0*nu/(inita+sp(32,j))*sw09*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno
     +2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)
     +*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D
     +1-sw10)*sp(6,j)/kmso4)-18.D0/53.D0*nu/(inita+sp(32,j))*sw11*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno
     +2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)
     +*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(s
     +w04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2
     +)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1
     +D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp
     +(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*
     +sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1
     +-sw10)*sp(6,j)/kmso4))
         pd(25,30) = 0
         pd(34,6) = 0
         pd(2,2) = -kfeo2*sp(11,j)/4-41.D0/53.D0*(-1+por(j))/por(j)*nu/(
     +inita+sp(32,j))*sp(1,j)*sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)
     +/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j
     +)/kmmno2)-41.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,
     +j)*sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw
     +04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2
     +*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmm
     +no2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+12.D0/53.D0*(-1+por(j))/
     +por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw09*(-(0.1D1-sw02)/kmo2+sw03*(
     +0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-s
     +w02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)
     +)*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+sw03
     +*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1
     +-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno
     +3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)
     +/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)+12.D0/53.D0*(-1+por(j
     +))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-(0.1D1-sw02)/kmo2+sw0
     +3*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D
     +1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmn
     +o3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+s
     +w03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.
     +1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/k
     +mno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5
     +,j)/kmfeoh3)-sw09*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw04
     ++(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-
     +sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*s
     +p(4,j)/kmmno2)-sw07*(-(0.1D1-sw02)/kmo2+sw03*(0.1D1-sw02)/kmo2*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(-(0.1D1-sw02)/kmo2+sw03*(0.1D
     +1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)
     +*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D
     +1-sw10)*sp(6,j)/kmso4))-389.D0/46.D0*knit*sp(8,j)-kmnox*sp(10,j)/2
     +-1/delt
         pd(5,5) = 192.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw07*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(s
     +w04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2
     +))*(0.1D1-sw08)/kmfeoh3-192.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*s
     +w09*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0
     +.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06
     +)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3*(sw10+(0.1D1-sw10)*sp(6,j)
     +/kmso4)+192.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-sw07*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*
     +(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmn
     +o2))*(0.1D1-sw08)/kmfeoh3+sw09*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-s
     +w04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw0
     +3*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j
     +)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3
     +*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(8,16) = 0
         pd(9,12) = 0
         pd(30,4) = 0
         pd(33,11) = 0
         pd(22,12) = 0
         pd(24,22) = 0
         pd(26,28) = 0
         pd(35,30) = 0
         pd(12,10) = 0
         pd(17,16) = 7/delt
         pd(23,18) = 0
         pd(26,15) = 0
         pd(31,12) = -por(j)/(-1+por(j))*kh2smno2pr*sp(33,j)
         pd(34,18) = 0
         pd(8,23) = -1.D0+por(j)
         pd(21,19) = 0
         pd(23,23) = -1/delt
         pd(32,17) = 0
         pd(2,8) = -389.D0/46.D0*knit*sp(2,j)-17.D0/2.D0/delt
         pd(3,8) = knit*sp(2,j)
         pd(33,5) = 0
         pd(4,15) = 1/(-2+2*por(j))*por(j)/delt
         pd(12,30) = 0
         pd(15,9) = 0
         pd(27,3) = -24.D0/265.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))
     +*sp(1,j)*sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-s
     +w04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)+24.D0/265.D0*(-1+por
     +(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw07*(-sw03*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-
     +(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*s
     +p(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+24.D0/265.D0*(
     +-1+por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw09*(-sw03*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-s
     +w06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/
     +kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw
     +08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4
     +)+24.D0/265.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw11
     +*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+
     +sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno
     +3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4
     +,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(-sw03*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D
     +1-sw06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*
     +(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/km
     +so4))+18.D0/23.D0/delt
         pd(28,20) = 4*por(j)/(-1+por(j))/delt
         pd(35,24) = 0
         pd(2,9) = 0
         pd(3,15) = 0
         pd(7,30) = 0
         pd(15,19) = 0
         pd(27,16) = 4.D0/5.D0/delt
         pd(9,34) = 0
         pd(18,21) = 0
         pd(21,25) = 0
         pd(22,21) = (1-por(j))/por(j)
         pd(26,11) = 1/(1-por(j))*por(j)*kfeco3precip*sw14*sp(17,j)/KsFe
     +CO3
         pd(27,25) = (-1+por(j))/por(j)*kfess0*sp(27,j)/5+7.D0/10.D0*(-1
     ++por(j))/por(j)/delt
         pd(29,28) = 0
         pd(32,31) = 0
         pd(35,15) = 0
         pd(4,11) = -kfemno2*sp(4,j)
         pd(28,24) = 0
         pd(5,33) = 0
         pd(10,10) = (-1+por(j))/por(j)*kmnco3precip*sw12*sp(17,j)/KsMnC
     +O3
         pd(28,33) = 0
         pd(2,14) = 2/delt
         pd(30,23) = 1/delt/12
         pd(3,31) = 0
         pd(6,27) = 0
         pd(18,15) = 0
         pd(25,18) = -3.D0/2.D0*por(j)/(-1+por(j))/delt
         pd(35,9) = 0
         pd(10,24) = 0
         pd(11,5) = 0
         pd(16,17) = sp(20,j)
         pd(29,14) = 0
         pd(4,27) = 0
         pd(10,15) = 0
         pd(15,18) = 0
         pd(16,24) = 0
         pd(31,35) = 0
         pd(3,3) = 46.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sp
     +(1,j)*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmn
     +o3-1/delt
         pd(7,19) = 0
         pd(29,19) = 0
         pd(1,32) = 0
         pd(5,15) = 0
         pd(10,18) = 0
         pd(11,10) = 0
         pd(15,4) = 0
         pd(17,31) = -(3*por(j)-2)*(-1+por(j))/por(j)**2/delt
         pd(23,30) = 0
         pd(27,8) = -389.D0/115.D0*knit*sp(2,j)-17.D0/5.D0/delt
         pd(30,28) = 0
         pd(1,2) = 0
         pd(6,10) = kmnox*sp(2,j)/8+1/delt/8
         pd(9,26) = 0
         pd(32,22) = 0
         pd(35,6) = 0
         pd(5,29) = 32/delt
         pd(23,3) = -6.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw05*sw03*(0
     +.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1
     +D1-sw06)*sp(4,j)/kmmno2)+6.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw
     +07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno
     +3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/km
     +no3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)
     +/kmfeoh3)+6.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw09*(-sw03*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D
     +1-sw06)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*
     +(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/km
     +so4)+6.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-sw03*(0.1D1-sw0
     +2-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw0
     +6)*sp(4,j)/kmmno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/km
     +o2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/
     +kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08
     ++(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(-sw03*(0.1D1-sw02-(0.1D1-sw02
     +)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw
     +02)*sp(2,j)/kmo2)*(0.1D1-sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/km
     +mno2)-sw07*(-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-sw
     +04)/kmno3+sw05*sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(0.1D1-
     +sw04)/kmno3*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)
     +*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(26,21) = 0
         pd(7,6) = -kaom*sp(7,j)-(29+43*por(j))/por(j)*nu/(inita+sp(32,j
     +))*sp(1,j)*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-
     +sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1
     +D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo
     +2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*s
     +p(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1
     +D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno
     +3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)
     +/kmfeoh3))*(0.1D1-sw10)/kmso4/106+12.D0/53.D0*(-1+4*por(j))/por(j)
     +*nu/(inita+sp(32,j))*sp(1,j)*sw11*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp
     +(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D
     +1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-
     +sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(
     +3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(
     +0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo
     +2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)
     +*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0
     +.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw
     +08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(0.1D1-sw10)/kmso4-2*(-1+2*por(j
     +))/(-1+por(j))/delt
         pd(14,4) = 0
         pd(22,7) = 0
         pd(27,34) = 0
         pd(31,26) = 0
         pd(2,30) = 0
         pd(9,29) = 0
         pd(33,29) = 0
         pd(11,31) = 0
         pd(16,2) = 0
         pd(26,4) = 0
         pd(7,8) = -151.D0/69.D0*(-1+4*por(j))/(-1+por(j))*knit*sp(2,j)-
     +7.D0/6.D0*(-1+4*por(j))/(-1+por(j))/delt
         pd(19,7) = 0
         pd(23,13) = 0
         pd(24,31) = 0
         pd(32,7) = 0
         pd(6,12) = (-1+por(j))/por(j)*kh2smno2*sp(4,j)/8+(-1+por(j))/po
     +r(j)*kh2smno2pr*sp(33,j)/8
         pd(17,13) = (-2+2*por(j))/por(j)*kh2sfeoh3*sp(5,j)
         pd(22,30) = 0
         pd(31,7) = 0
         pd(10,32) = 0
         pd(14,23) = 0
         pd(25,22) = 0
         pd(34,15) = 0
         pd(5,17) = 32*por(j)/(-1+por(j))/delt
         pd(13,16) = 5*(-1+4*por(j))/(-1+por(j))/delt
         pd(20,10) = 12*por(j)/(-1+por(j))/delt
         pd(9,6) = 0
         pd(24,17) = 0
         pd(28,28) = -17.D0/2.D0/delt
         pd(35,33) = 0
         pd(3,20) = 0
         pd(4,29) = 0
         pd(13,24) = 0
         pd(17,7) = 7/delt
         pd(24,3) = 0
         pd(25,5) = -18.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw07*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno
     +2))*(0.1D1-sw08)/kmfeoh3+18.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*s
     +w09*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0
     +.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06
     +)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3*(sw10+(0.1D1-sw10)*sp(6,j)
     +/kmso4)-18.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-sw07*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno
     +2))*(0.1D1-sw08)/kmfeoh3+sw09*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw
     +04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03
     +*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)
     +/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3*
     +(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(27,12) = -4.D0/5.D0/delt
         pd(28,11) = 15.D0/2.D0*por(j)/(-1+por(j))/delt
         pd(2,24) = 0
         pd(4,4) = -kfemno2*sp(11,j)-kmnage-1/delt
         pd(34,9) = 0
         pd(14,28) = 0
         pd(17,6) = 48.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*s
     +p(1,j)*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02
     +-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05
     +*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw0
     +2)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-s
     +w06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw
     +03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,
     +j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*
     +(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmf
     +eoh3))*(0.1D1-sw10)/kmso4-48.D0/53.D0*(-1+por(j))/por(j)*nu/(inita
     ++sp(32,j))*sp(1,j)*sw11*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2
     +-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp
     +(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3
     +))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02
     +)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(
     +0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/k
     +mo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)
     +*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-
     +sw08)*sp(5,j)/kmfeoh3))*(0.1D1-sw10)/kmso4
         pd(8,33) = 0
         pd(13,33) = 0
         pd(18,17) = 0
         pd(29,32) = 0
         pd(32,27) = 0
         pd(35,11) = 1/(1-por(j))*por(j)
         pd(13,17) = 10*(-1+4*por(j))/(-1+por(j))/delt
         pd(17,25) = 8*(-1+por(j))/por(j)/delt
         pd(27,32) = -24.D0/265.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j)
     +)**2*sp(1,j)*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3
     +))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-24.D0/265.D0*(-1+por(j))/por
     +(j)*nu/(inita+sp(32,j))**2*sp(1,j)*sw07*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1
     +D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2
     +-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp
     +(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw0
     +8)*sp(5,j)/kmfeoh3)-24.D0/265.D0*(-1+por(j))/por(j)*nu/(inita+sp(3
     +2,j))**2*sp(1,j)*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(
     +0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/k
     +mno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-
     +(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw0
     +6+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-s
     +w04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw0
     +3*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j
     +)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*s
     +p(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)-24.D0/265.D0*(-
     +1+por(j))/por(j)*nu/(inita+sp(32,j))**2*sp(1,j)*sw11*(0.1D1-sw02-(
     +0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo
     +2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)
     +*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0
     +.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07
     +*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw0
     +2)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw0
     +2-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/
     +kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j
     +)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2
     +)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.
     +1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*
     +(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02
     +)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02
     +-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/k
     +mo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)
     +/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*
     +sp(6,j)/kmso4))
         pd(20,1) = -72.D0/53.D0*nu/(inita+sp(32,j))*sw05*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2
     +)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/km
     +mno2)-72.D0/53.D0*nu/(inita+sp(32,j))*sw07*(0.1D1-sw02-(0.1D1-sw02
     +)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(
     +0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/k
     +mo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)
     +*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-
     +sw08)*sp(5,j)/kmfeoh3)-72.D0/53.D0*nu/(inita+sp(32,j))*sw09*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno
     +2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)
     +*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D
     +1-sw10)*sp(6,j)/kmso4)-72.D0/53.D0*nu/(inita+sp(32,j))*sw11*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno
     +2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)
     +*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(s
     +w04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2
     +)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1
     +D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp
     +(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*
     +sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1
     +-sw10)*sp(6,j)/kmso4))
         pd(23,33) = 0
         pd(28,29) = -15.D0/2.D0/delt
         pd(2,11) = -kfeo2*sp(2,j)/4-4/delt
         pd(20,22) = 0
         pd(34,34) = -1/delt
         pd(26,9) = 0
         pd(27,27) = (-1+por(j))/por(j)*kfess0*sp(25,j)/5-1/delt
         pd(29,26) = 0
         pd(32,33) = 0
         pd(34,16) = 0
         pd(10,20) = 0
         pd(12,24) = 0
         pd(20,4) = -72.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw05*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2+7
     +2.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw07*sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1
     +-sw08)*sp(5,j)/kmfeoh3)-72.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw
     +09*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(
     +0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D
     +1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw0
     +3*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j
     +)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))
     +*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)-72.D0/53.D0*nu/(inita+sp(32,j))
     +*sp(1,j)*sw11*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0
     +.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/km
     +no3))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-s
     +w04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j
     +)/kmfeoh3)-sw09*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*
     +(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/
     +kmno3))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1
     +-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5
     +,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(33,21) = 0
         pd(12,16) = 0
         pd(16,21) = 0
         pd(21,6) = 0
         pd(22,2) = 0
         pd(28,35) = 0
         pd(30,35) = 0
         pd(12,8) = 0
         pd(15,32) = 0
         pd(17,18) = 8/delt
         pd(23,17) = 0
         pd(1,20) = 0
         pd(10,7) = 0
         pd(13,22) = 0
         pd(18,5) = 0
         pd(25,26) = 0
         pd(32,15) = 0
         pd(2,6) = 12.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sp
     +(1,j)*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-
     +(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*
     +(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02
     +)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw
     +06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw0
     +3*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j
     +)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(
     +sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfe
     +oh3))*(0.1D1-sw10)/kmso4-12.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+
     +sp(32,j))*sp(1,j)*sw11*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-
     +sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(
     +3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)
     +)*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)
     +*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0
     +.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/km
     +o2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*
     +sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-s
     +w08)*sp(5,j)/kmfeoh3))*(0.1D1-sw10)/kmso4
         pd(5,1) = 192.D0/53.D0*nu/(inita+sp(32,j))*sw05*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)
     +*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmm
     +no2)+192.D0/53.D0*nu/(inita+sp(32,j))*sw07*(0.1D1-sw02-(0.1D1-sw02
     +)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(
     +0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/k
     +mo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)
     +*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-
     +sw08)*sp(5,j)/kmfeoh3)+192.D0/53.D0*nu/(inita+sp(32,j))*sw09*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*
     +(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmn
     +o2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0
     +.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06
     +)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1
     +D1-sw10)*sp(6,j)/kmso4)+192.D0/53.D0*nu/(inita+sp(32,j))*sw11*(0.1
     +D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp
     +(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)
     +*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmm
     +no2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(
     +0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(
     +0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)
     +*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw0
     +6)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*
     +(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmn
     +o2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0
     +.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06
     +)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1
     +D1-sw10)*sp(6,j)/kmso4))
         pd(9,8) = 0
         pd(19,10) = 0
         pd(22,35) = 0
         pd(4,17) = 1/(-2+2*por(j))*por(j)/delt
         pd(15,11) = 0
         pd(22,8) = 0
         pd(26,32) = 0
         pd(28,18) = -4*por(j)/(-1+por(j))/delt
         pd(32,34) = 0
         pd(3,25) = 0
         pd(15,27) = 0
         pd(23,20) = 0
         pd(34,22) = 0
         pd(19,18) = 1
         pd(21,15) = 0
         pd(25,32) = 18.D0/53.D0*nu/(inita+sp(32,j))**2*sp(1,j)*sw05*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)
     +*sp(4,j)/kmmno2)+18.D0/53.D0*nu/(inita+sp(32,j))**2*sp(1,j)*sw07*(
     +0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)
     +*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-
     +(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/km
     +o2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/
     +kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+18.D0/53.D0*nu/(inita
     ++sp(32,j))**2*sp(1,j)*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-s
     +w03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3
     +,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))
     +*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.
     +1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo
     +2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*s
     +p(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw
     +08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)+18.D0/53.D
     +0*nu/(inita+sp(32,j))**2*sp(1,j)*sw11*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1
     +-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-s
     +w03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3
     +,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2
     +)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.
     +1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw0
     +8+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-
     +sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw
     +03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,
     +j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)
     +*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*s
     +p(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1
     +D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08
     ++(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(32,21) = 0
         pd(34,4) = 0
         pd(5,7) = 0
         pd(18,3) = 0
         pd(33,9) = 0
         pd(11,20) = 0
         pd(15,5) = 0
         pd(22,14) = 0
         pd(26,26) = -1/delt
         pd(35,28) = 1
         pd(5,10) = -32*por(j)/(-1+por(j))/delt
         pd(11,4) = 0
         pd(14,34) = 0
         pd(20,8) = -302.D0/23.D0*por(j)/(-1+por(j))*knit*sp(2,j)-7*por(
     +j)/(-1+por(j))/delt
         pd(23,11) = 0
         pd(11,24) = 0
         pd(15,17) = 0
         pd(24,35) = ksfp*sp(9,j)
         pd(32,3) = 0
         pd(35,35) = 1
         pd(3,22) = 0
         pd(9,20) = 0
         pd(15,24) = 0
         pd(22,26) = 0
         pd(27,10) = -7.D0/5.D0/delt
         pd(2,22) = 0
         pd(10,35) = 0
         pd(16,11) = 0
         pd(34,11) = -1/(1-por(j))*por(j)/delt
         pd(2,1) = -41.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*s
     +w05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D
     +1-sw06)*sp(4,j)/kmmno2)-41.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+s
     +p(32,j))*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw
     +05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-s
     +w02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1
     +-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+12.D0/
     +53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sw09*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*
     +(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp
     +(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D
     +1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0
     +.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(
     +0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo
     +2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/k
     +mmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp
     +(6,j)/kmso4)+12.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sw
     +11*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-s
     +w02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4
     +,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)
     +-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.
     +1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw0
     +9*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw
     +02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)
     +/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,
     +j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-
     +sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1
     +D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw
     +10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(4,12) = kh2smno2pr*sp(33,j)
         pd(16,12) = 0
         pd(23,14) = 0
         pd(10,9) = 0
         pd(15,13) = 0
         pd(24,29) = 0
         pd(32,9) = 0
         pd(3,16) = 0
         pd(13,1) = 60.D0/53.D0*(-1+4*por(j))/por(j)*nu/(inita+sp(32,j))
     +*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.
     +1D1-sw06)*sp(4,j)/kmmno2)+60.D0/53.D0*(-1+4*por(j))/por(j)*nu/(ini
     +ta+sp(32,j))*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3
     +)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0
     +.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+5.
     +D0/106.D0*(29+43*por(j))/por(j)*nu/(inita+sp(32,j))*sw09*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)
     +/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-s
     +w02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw0
     +4+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-
     +sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp
     +(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-s
     +w10)*sp(6,j)/kmso4)+5.D0/106.D0*(29+43*por(j))/por(j)*nu/(inita+sp
     +(32,j))*sw11*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw0
     +2-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw0
     +5*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw
     +02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-
     +sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-s
     +w03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3
     +,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))
     +*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/km
     +feoh3)-sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02
     +-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05
     +*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw0
     +2)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-s
     +w06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw
     +03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,
     +j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*
     +(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmf
     +eoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(13,28) = 5*(-1+10*por(j))/por(j)/delt
         pd(17,11) = -16/delt
         pd(27,15) = 0
         pd(1,25) = 0
         pd(35,16) = 0
         pd(3,7) = 0
         pd(5,27) = 16*por(j)/(-1+por(j))*kdi*sw19-16*por(j)/(-1+por(j))
     +/delt
         pd(7,23) = 7.D0/6.D0*(-1+4*por(j))/por(j)/delt
         pd(12,20) = sp(13,j)
         pd(23,1) = 6.D0/53.D0*nu/(inita+sp(32,j))*(sw02+(0.1D1-sw02)*sp
     +(2,j)/kmo2)+6.D0/53.D0*nu/(inita+sp(32,j))*sw05*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(s
     +w04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2
     +)+6.D0/53.D0*nu/(inita+sp(32,j))*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1
     +-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-s
     +w03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3
     +,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)
     +*sp(5,j)/kmfeoh3)+6.D0/53.D0*nu/(inita+sp(32,j))*sw09*(0.1D1-sw02-
     +(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/km
     +o2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02
     +)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(
     +0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw0
     +7*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw
     +02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)
     +/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,
     +j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10
     +)*sp(6,j)/kmso4)+6.D0/53.D0*nu/(inita+sp(32,j))*sw11*(0.1D1-sw02-(
     +0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo
     +2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)
     +*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0
     +.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07
     +*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw0
     +2)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw0
     +2-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/
     +kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j
     +)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2
     +)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.
     +1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*
     +(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02
     +)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02
     +-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/k
     +mo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)
     +/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*
     +sp(6,j)/kmso4))
         pd(18,29) = 0
         pd(21,1) = 0
         pd(27,4) = 24.D0/265.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*
     +sp(1,j)*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw0
     +2-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0
     +.1D1-sw06)/kmmno2-24.D0/265.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,
     +j))*sp(1,j)*sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(
     +0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/k
     +mno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)+24.
     +D0/265.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw09*(-sw
     +05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-s
     +w02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)
     +/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3
     +))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+
     +(0.1D1-sw10)*sp(6,j)/kmso4)+24.D0/265.D0*(-1+por(j))/por(j)*nu/(in
     +ita+sp(32,j))*sp(1,j)*sw11*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)
     +/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw0
     +4)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1
     +-sw08)*sp(5,j)/kmfeoh3)-sw09*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-s
     +w04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.
     +1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)
     +*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1
     +D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(31,24) = 0
         pd(35,23) = 0
         pd(2,32) = 41.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))**
     +2*sp(1,j)*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*
     +(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)+41.D0/53.D0*(-1+por(j))/por(j)*
     +nu/(inita+sp(32,j))**2*sp(1,j)*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-s
     +w04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw0
     +3*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j
     +)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*s
     +p(5,j)/kmfeoh3)-12.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))
     +**2*sp(1,j)*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)
     +-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.
     +1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/km
     +o2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*
     +sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.
     +1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmn
     +o3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j
     +)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)-12.D0/53.D0*(-1+por(
     +j))/por(j)*nu/(inita+sp(32,j))**2*sp(1,j)*sw11*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-s
     +w04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*
     +(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmn
     +o2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(0.1D1-sw02-(0.1D1-s
     +w02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw0
     +4+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw
     +04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno
     +2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j
     +)/kmso4))
         pd(20,17) = -12*por(j)/(-1+por(j))/delt
         pd(25,17) = -3*por(j)/(-1+por(j))/delt
         pd(27,21) = -8.D0/5.D0*(-1+por(j))/por(j)/delt
         pd(19,15) = 0
         pd(21,20) = 0
         pd(26,6) = 0
         pd(3,1) = 46.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*sw
     +03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,
     +j)/kmno3)
         pd(7,17) = -2*(-1+4*por(j))/(-1+por(j))/delt
         pd(23,7) = 0
         pd(26,17) = 1/(1-por(j))*por(j)*kfeco3precip*sw14*sp(11,j)/KsFe
     +CO3
         pd(1,34) = 0
         pd(6,35) = 0
         pd(17,29) = 16*(-1+por(j))/por(j)/delt
         pd(31,30) = 0
         pd(2,18) = 2/delt
         pd(17,23) = 151.D0/6.D0*(-1+por(j))/por(j)/delt
         pd(9,24) = -1.D0+por(j)
         pd(16,31) = 0
         pd(35,4) = 0
         pd(13,27) = -5*(1+por(j))/(-1+por(j))*kdi*sw19-5*(-1+6*por(j))/
     +(-1+por(j))/delt
         pd(22,31) = 0
         pd(30,17) = 0
         pd(31,6) = 0
         pd(1,24) = 0
         pd(6,21) = -(-1+por(j))/por(j)/delt/16
         pd(14,22) = 0
         pd(7,9) = 0
         pd(29,8) = 0
         pd(4,21) = -1/delt/2
         pd(11,29) = -1.D0+por(j)
         pd(13,12) = -5*(-1+5*por(j))/(-1+por(j))/delt
         pd(3,21) = 0
         pd(4,30) = 0
         pd(9,19) = 0
         pd(11,32) = 0
         pd(15,23) = 0
         pd(24,4) = 0
         pd(25,4) = -18.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw05*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2+1
     +8.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw07*sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1
     +-sw08)*sp(5,j)/kmfeoh3)-18.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw
     +09*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(
     +0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D
     +1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw0
     +3*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j
     +)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))
     +*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)-18.D0/53.D0*nu/(inita+sp(32,j))
     +*sp(1,j)*sw11*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0
     +.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/km
     +no3))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-s
     +w04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5,j
     +)/kmfeoh3)-sw09*(-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*
     +(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/
     +kmno3))*(0.1D1-sw06)/kmmno2+sw07*sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1
     +-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2*(sw08+(0.1D1-sw08)*sp(5
     +,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(27,11) = -3.D0/2.D0/delt
         pd(28,12) = kpyr*sp(25,j)+4*por(j)/(-1+por(j))/delt
         pd(1,30) = 0
         pd(2,23) = 17.D0/2.D0*(-1+por(j))/por(j)/delt
         pd(4,3) = 53.D0/92.D0*por(j)/(-1+por(j))/delt
         pd(22,15) = 0
         pd(5,18) = 16*por(j)/(-1+por(j))/delt
         pd(19,4) = 0
         pd(11,23) = 0
         pd(24,16) = 0
         pd(24,34) = 0
         pd(32,4) = 0
         pd(9,35) = 0
         pd(10,31) = (-1+por(j))**2/por(j)**2/delt
         pd(20,12) = 8*por(j)/(-1+por(j))/delt
         pd(25,21) = 3/delt
         pd(30,29) = 0
         pd(31,18) = 0
         pd(33,33) = 1
         pd(6,9) = 0
         pd(8,29) = 0
         pd(14,33) = 0
         pd(15,20) = sp(16,j)
         pd(3,2) = -46.D0/53.D0*(-1+por(j))/por(j)*nu/(inita+sp(32,j))*s
     +p(1,j)*sw03*(0.1D1-sw02)/kmo2*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)+kn
     +it*sp(8,j)
         pd(23,6) = 6.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw09*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)
     +-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*s
     +p(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(0.1D1-sw10)/
     +kmso4-6.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw11*sw09*(0.1D1-sw02
     +-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/k
     +mo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw0
     +2)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+
     +(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw
     +07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-s
     +w02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4
     +,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(0.1D1-sw10)/kms
     +o4
         pd(26,18) = 0
         pd(29,20) = 0
         pd(11,9) = 0
         pd(17,30) = 0
         pd(18,34) = 0
         pd(27,9) = 0
         pd(31,29) = 0
         pd(2,31) = 0
         pd(9,30) = 0
         pd(20,18) = -6*por(j)/(-1+por(j))/delt
         pd(21,29) = 0
         pd(25,16) = -3.D0/2.D0*por(j)/(-1+por(j))/delt
         pd(27,22) = 0
         pd(29,1) = 0
         pd(33,28) = 0
         pd(26,5) = 0
         pd(7,22) = 0
         pd(8,10) = 0
         pd(12,21) = 0
         pd(30,10) = 0
         pd(7,5) = -12.D0/53.D0*(-1+4*por(j))/por(j)*nu/(inita+sp(32,j))
     +*sp(1,j)*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw
     +02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw
     +05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-s
     +w02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1
     +-sw06)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3+(29+43*por(j))/por(j)
     +*nu/(inita+sp(32,j))*sp(1,j)*sw09*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp
     +(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D
     +1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-
     +sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(
     +3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfe
     +oh3*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)/106-12.D0/53.D0*(-1+4*por(j)
     +)/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-sw07*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1
     +-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(0.1D1-
     +sw08)/kmfeoh3+sw09*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03
     +*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)
     +/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw0
     +2-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(s
     +w06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3*(sw10+(0.1D
     +1-sw10)*sp(6,j)/kmso4))
         pd(8,1) = 0
         pd(14,5) = 0
         pd(18,28) = 0
         pd(21,2) = 0
         pd(24,28) = 0
         pd(5,23) = -56.D0/3.D0/delt
         pd(9,2) = 0
         pd(10,19) = 0
         pd(33,22) = 0
         pd(5,32) = -192.D0/53.D0*nu/(inita+sp(32,j))**2*sp(1,j)*sw05*(0
     +.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06
     +)*sp(4,j)/kmmno2)-192.D0/53.D0*nu/(inita+sp(32,j))**2*sp(1,j)*sw07
     +*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw0
     +2)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw0
     +2-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/
     +kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j
     +)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-192.D0/53.D0*nu/(in
     +ita+sp(32,j))**2*sp(1,j)*sw09*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo
     +2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*s
     +p(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1
     +D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno
     +3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02-(0.1D1-sw0
     +2)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+
     +(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/
     +kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04
     +)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(sw08+(0.1D1
     +-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kmso4)-192.D0/
     +53.D0*nu/(inita+sp(32,j))**2*sp(1,j)*sw11*(0.1D1-sw02-(0.1D1-sw02)
     +*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0
     +.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/km
     +o2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*
     +sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw0
     +2-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/
     +kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw
     +02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04
     ++(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*
     +(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3)-sw09*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.
     +1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo
     +2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*s
     +p(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)-sw07*(0.1D1-sw02
     +-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/k
     +mo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw0
     +2)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+
     +(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(
     +sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(sw10+(0.1D1-sw10)*sp(6,j)/kms
     +o4))
         pd(21,5) = 0
         pd(22,1) = 0
         pd(24,11) = 0
         pd(28,34) = 0
         pd(2,10) = -kmnox*sp(2,j)/2-4/delt
         pd(7,31) = 0
         pd(20,21) = 12/delt
         pd(23,26) = 0
         pd(28,17) = -8*por(j)/(-1+por(j))/delt
         pd(34,35) = 2*kh2sfeoh3pr*(sp(12,j)+sp(13,j))
         pd(12,32) = 0
         pd(18,22) = 0
         pd(21,24) = 0
         pd(22,20) = 0
         pd(26,10) = 0
         pd(27,26) = (-1+por(j))**2/por(j)**2/delt/10
         pd(7,14) = 0
         pd(10,25) = 0
         pd(12,29) = 0
         pd(17,24) = 0
         pd(19,33) = 0
         pd(29,13) = 2*kh2sfeoh3mr*sp(34,j)
         pd(33,16) = 0
         pd(1,6) = 0
         pd(4,26) = (3*por(j)-2)/por(j)/delt/2
         pd(13,7) = -5*kaomo2*sp(2,j)-5/delt
         pd(16,25) = 0
         pd(21,11) = 0
         pd(23,34) = 0
         pd(2,15) = 0
         pd(6,17) = 1/delt/16
         pd(16,1) = 0
         pd(20,27) = 4*por(j)/(-1+por(j))*kdi*sw19+10*por(j)/(-1+por(j))
     +/delt
         pd(30,22) = 0
         pd(31,1) = 0
         pd(34,29) = -1/delt
         pd(6,26) = (3*por(j)-2)*(-1+por(j))/por(j)**2/delt/16
         pd(13,34) = 0
         pd(14,17) = 0
         pd(18,16) = 0
         pd(29,31) = 0
         pd(32,28) = 0
         pd(5,6) = 192.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw09*(0.1D1-
     +sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,
     +j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1
     +-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(s
     +w04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2
     +)-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1
     +D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1
     +D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp
     +(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*
     +sp(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(0.1D1-sw10)
     +/kmso4-192.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw11*sw09*(0.1D1-s
     +w02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-
     +sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw
     +04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2)
     +-sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D
     +1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(
     +2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*s
     +p(4,j)/kmmno2))*(sw08+(0.1D1-sw08)*sp(5,j)/kmfeoh3))*(0.1D1-sw10)/
     +kmso4+16*por(j)/(-1+por(j))/delt
         pd(8,15) = 0
         pd(9,13) = 0
         pd(18,4) = 0
         pd(30,5) = 0
         pd(33,10) = -por(j)/(-1+por(j))
         pd(8,6) = 0
         pd(11,21) = 0
         pd(14,10) = 0
         pd(22,13) = 0
         pd(24,23) = 0
         pd(28,23) = -17/delt
         pd(3,26) = 0
         pd(3,34) = 0
         pd(15,28) = 0
         pd(16,6) = 0
         pd(19,24) = 0
         pd(25,11) = -kfesprecip*sw13*sp(13,j)/sp(20,j)/KsFeS/2-kfesdiss
     +*(0.1D1-sw13)*sp(25,j)*sp(13,j)/sp(20,j)/KsFeS/2+3*por(j)/(-1+por(
     +j))/delt
         pd(28,5) = -24.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw07*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno
     +2))*(0.1D1-sw08)/kmfeoh3+24.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*s
     +w09*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0
     +.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0
     +.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*
     +sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06
     +)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3*(sw10+(0.1D1-sw10)*sp(6,j)
     +/kmso4)-24.D0/53.D0*nu/(inita+sp(32,j))*sp(1,j)*sw11*(-sw07*(0.1D1
     +-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2
     +,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno
     +2))*(0.1D1-sw08)/kmfeoh3+sw09*sw07*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j
     +)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw
     +04)*sp(3,j)/kmno3)-sw05*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2-sw03
     +*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(sw04+(0.1D1-sw04)*sp(3,j)
     +/kmno3))*(sw06+(0.1D1-sw06)*sp(4,j)/kmmno2))*(0.1D1-sw08)/kmfeoh3*
     +(sw10+(0.1D1-sw10)*sp(6,j)/kmso4))
         pd(34,23) = 0
         pd(1,15) = 0
         pd(6,13) = (-1+por(j))/por(j)*kh2smno2*sp(4,j)/8+(-1+por(j))/po
     +r(j)*kh2smno2pr*sp(33,j)/8
         pd(10,2) = 0
         pd(18,10) = 0
         pd(33,3) = 0
         pd(2,7) = 2/delt
         pd(29,25) = 0
         pd(33,4) = 1
         pd(11,16) = 0
         pd(15,10) = 0
         pd(23,27) = 0
         pd(26,31) = 0
         pd(12,9) = 0
         pd(19,20) = 0
         pd(26,14) = 0
         pd(30,34) = 0
         pd(31,13) = -por(j)/(-1+por(j))*kh2smno2pr*sp(33,j)
         pd(34,17) = 0
         pd(1,21) = 0
         pd(6,4) = (-1+por(j))/por(j)*kh2smno2*(sp(12,j)+sp(13,j))/8+(-1
     ++por(j))/por(j)*nu/(inita+sp(32,j))*sp(1,j)*sw05*(0.1D1-sw02-(0.1D
     +1-sw02)*sp(2,j)/kmo2-sw03*(0.1D1-sw02-(0.1D1-sw02)*sp(2,j)/kmo2)*(
     +sw04+(0.1D1-sw04)*sp(3,j)/kmno3))*(0.1D1-sw06)/kmmno2/4
         pd(8,24) = 0
         pd(10,8) = 0
         pd(13,23) = -35.D0/6.D0*(-1+4*por(j))/por(j)/delt
         pd(25,27) = por(j)/(-1+por(j))*kdi*sw19+5.D0/2.D0*por(j)/(-1+po
     +r(j))/delt
         pd(32,16) = 0
      end
