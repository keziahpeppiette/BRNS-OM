c      
c     SUBROUTINE switches
c      
      subroutine switches(j)
          include 'common_geo.inc'
          include 'common.inc'
          integer j
          real*8 x_pos
          real*8 y_pos
          real*8 z_pos
          x_pos = x(j)
            if (0.lt.xbiot-x_pos) then
              sw01 = 0.1D1
              else
              sw01 = 0.D0
            endif
            if (0.lt.sp(2,j)-kmo2) then
              sw02 = 0.1D1
              else
              sw02 = 0.D0
            endif
            if (0.lt.0.1D1-sw02) then
              sw03 = 0.1D1
              else
              sw03 = 0.D0
            endif
            if (0.lt.sw03*(sp(3,j)-kmno3)) then
              sw04 = 0.1D1
              else
              sw04 = 0.D0
            endif
            if (0.lt.-sw03*(sw04-0.1D1)) then
              sw05 = 0.1D1
              else
              sw05 = 0.D0
            endif
            if (0.lt.sw05*(sp(4,j)-kmmno2)) then
              sw06 = 0.1D1
              else
              sw06 = 0.D0
            endif
            if (0.lt.-sw05*(sw06-0.1D1)) then
              sw07 = 0.1D1
              else
              sw07 = 0.D0
            endif
            if (0.lt.sw07*(sp(5,j)-kmfeoh3)) then
              sw08 = 0.1D1
              else
              sw08 = 0.D0
            endif
            if (0.lt.-sw07*(sw08-0.1D1)) then
              sw09 = 0.1D1
              else
              sw09 = 0.D0
            endif
            if (0.lt.sw09*(sp(6,j)-kmso4)) then
              sw10 = 0.1D1
              else
              sw10 = 0.D0
            endif
            if (0.lt.-sw09*(sw10-0.1D1)) then
              sw11 = 0.1D1
              else
              sw11 = 0.D0
            endif
            if (0.lt.sp(10,j)*sp(17,j)/KsMnCO3-0.1D1) then
              sw12 = 0.1D1
              else
              sw12 = 0.D0
            endif
            if (0.lt.sp(11,j)*sp(13,j)/sp(20,j)/KsFeS-0.1D1) then
              sw13 = 0.1D1
              else
              sw13 = 0.D0
            endif
            if (0.lt.sp(11,j)*sp(17,j)/KsFeCO3-0.1D1) then
              sw14 = 0.1D1
              else
              sw14 = 0.D0
            endif
            if (0.lt.0.1D1-sp(22,j)*sp(17,j)/kspcal) then
              sw15 = 0.1D1
              else
              sw15 = 0.D0
            endif
            if (0.lt.sp(9,j)-po4_eq) then
              sw16 = 0.1D1
              else
              sw16 = 0.D0
            endif
            if (0.lt.sp(7,j)-ch4eq) then
              sw17 = 0.1D1
              else
              sw17 = 0.D0
            endif
            if (0.lt.sp(7,j)) then
              sw18 = 0.1D1
              else
              sw18 = 0.D0
            endif
            if (0.lt.h2sstar-sp(12,j)-sp(13,j)) then
              sw19 = 0.1D1
              else
              sw19 = 0.D0
            endif
            if (0.lt.sp(22,j)*sp(17,j)/kspcal-0.5D1) then
              sw20 = 0.1D1
              else
              sw20 = 0.D0
            endif
      end
