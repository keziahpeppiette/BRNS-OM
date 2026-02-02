c      
c     SUBROUTINE initialcond
c      
      subroutine initialcond()
          include 'common_geo.inc'
          include 'common.inc'
          include 'common_drive.inc'
        real*8 spi(ncomp)
          if (ic.eq.1) then
          open(unit=85,file='initialconc.txt',status='old')
c           
          do 1000, j=1,nx,2
            read(85,*) de,(sp(i,j),i=1,ncomp) 
 1000     continue
c         
          close(85)
          endif
          if (ic.eq.2) then
              spi(1) = 0.3019744D-4
              spi(2) = 0.D0
              spi(3) = 0.D0
              spi(4) = 0.D0
              spi(5) = 0.D0
              spi(6) = 0.28D-4
              spi(7) = 0.D0
              spi(8) = 0.D0
              spi(9) = 0.1D-8
              spi(10) = 0.D0
              spi(11) = 0.D0
              spi(12) = 0.D0
              spi(13) = 0.D0
              spi(14) = 0.D0
              spi(15) = 0.107D-7
              spi(16) = 0.191D-5
              spi(17) = 0.199D-6
              spi(18) = 0.137089492D-7
              spi(19) = 0.4112910508D-6
              spi(20) = 0.537D-11
              spi(21) = 0.97D-3
              spi(22) = 0.12D-4
              spi(23) = 0.D0
              spi(24) = 0.D0
              spi(25) = 0.D0
              spi(26) = 0.D0
              spi(27) = 0.D0
              spi(28) = 0.D0
              spi(29) = 0.D0
              spi(30) = 0.D0
              spi(31) = 0.D0
              spi(32) = 0.D0
              spi(33) = 0.D0
              spi(34) = 0.D0
              spi(35) = 0.D0
c             
            do 1001, i=1,ncomp
c               
              do 1002, j=1,nx,2
                sp(i,j) = spi(i)
 1002         continue
c             
 1001       continue
c           
          endif
          if (ic.eq.3) then
              open(unit=101,file='ch2o.inp',status='old')
              open(unit=102,file='zzo2.inp',status='old')
              open(unit=103,file='zno3.inp',status='old')
              open(unit=104,file='mno2.inp',status='old')
              open(unit=105,file='feoh3.inp',status='old')
              open(unit=106,file='zso4.inp',status='old')
              open(unit=107,file='zch4.inp',status='old')
              open(unit=108,file='znh4.inp',status='old')
              open(unit=109,file='zpo4.inp',status='old')
              open(unit=110,file='zzmn.inp',status='old')
              open(unit=111,file='zzfe.inp',status='old')
              open(unit=112,file='zh2s.inp',status='old')
              open(unit=113,file='zzhs.inp',status='old')
              open(unit=114,file='ch4g.inp',status='old')
              open(unit=115,file='h2co.inp',status='old')
              open(unit=116,file='hco3.inp',status='old')
              open(unit=117,file='zco3.inp',status='old')
              open(unit=118,file='boh4.inp',status='old')
              open(unit=119,file='boh3.inp',status='old')
              open(unit=120,file='zzph.inp',status='old')
              open(unit=121,file='caco.inp',status='old')
              open(unit=122,file='zzca.inp',status='old')
              open(unit=123,file='snh4.inp',status='old')
              open(unit=124,file='spo4.inp',status='old')
              open(unit=125,file='zfes.inp',status='old')
              open(unit=126,file='feco.inp',status='old')
              open(unit=127,file='zzs0.inp',status='old')
              open(unit=128,file='fes2.inp',status='old')
              open(unit=129,file='zsfe.inp',status='old')
              open(unit=130,file='zfp.inp',status='old')
              open(unit=131,file='mnco.inp',status='old')
              open(unit=132,file='age.inp',status='old')
              open(unit=133,file='mno2pr.inp',status='old')
              open(unit=134,file='feoh3mr.inp',status='old')
              open(unit=135,file='feoh3pr.inp',status='old')
c             
            do 1003, j=1,nx,2
                read(101,2000) sp(1,j),depth
 2000           format(1x,e14.7,2x,f8.4)
                read(102,2001) sp(2,j),depth
 2001           format(1x,e14.7,2x,f8.4)
                read(103,2002) sp(3,j),depth
 2002           format(1x,e14.7,2x,f8.4)
                read(104,2003) sp(4,j),depth
 2003           format(1x,e14.7,2x,f8.4)
                read(105,2004) sp(5,j),depth
 2004           format(1x,e14.7,2x,f8.4)
                read(106,2005) sp(6,j),depth
 2005           format(1x,e14.7,2x,f8.4)
                read(107,2006) sp(7,j),depth
 2006           format(1x,e14.7,2x,f8.4)
                read(108,2007) sp(8,j),depth
 2007           format(1x,e14.7,2x,f8.4)
                read(109,2008) sp(9,j),depth
 2008           format(1x,e14.7,2x,f8.4)
                read(110,2009) sp(10,j),depth
 2009           format(1x,e14.7,2x,f8.4)
                read(111,2010) sp(11,j),depth
 2010           format(1x,e14.7,2x,f8.4)
                read(112,2011) sp(12,j),depth
 2011           format(1x,e14.7,2x,f8.4)
                read(113,2012) sp(13,j),depth
 2012           format(1x,e14.7,2x,f8.4)
                read(114,2013) sp(14,j),depth
 2013           format(1x,e14.7,2x,f8.4)
                read(115,2014) sp(15,j),depth
 2014           format(1x,e14.7,2x,f8.4)
                read(116,2015) sp(16,j),depth
 2015           format(1x,e14.7,2x,f8.4)
                read(117,2016) sp(17,j),depth
 2016           format(1x,e14.7,2x,f8.4)
                read(118,2017) sp(18,j),depth
 2017           format(1x,e14.7,2x,f8.4)
                read(119,2018) sp(19,j),depth
 2018           format(1x,e14.7,2x,f8.4)
                read(120,2019) sp(20,j),depth
 2019           format(1x,e14.7,2x,f8.4)
                read(121,2020) sp(21,j),depth
 2020           format(1x,e14.7,2x,f8.4)
                read(122,2021) sp(22,j),depth
 2021           format(1x,e14.7,2x,f8.4)
                read(123,2022) sp(23,j),depth
 2022           format(1x,e14.7,2x,f8.4)
                read(124,2023) sp(24,j),depth
 2023           format(1x,e14.7,2x,f8.4)
                read(125,2024) sp(25,j),depth
 2024           format(1x,e14.7,2x,f8.4)
                read(126,2025) sp(26,j),depth
 2025           format(1x,e14.7,2x,f8.4)
                read(127,2026) sp(27,j),depth
 2026           format(1x,e14.7,2x,f8.4)
                read(128,2027) sp(28,j),depth
 2027           format(1x,e14.7,2x,f8.4)
                read(129,2028) sp(29,j),depth
 2028           format(1x,e14.7,2x,f8.4)
                read(130,2029) sp(30,j),depth
 2029           format(1x,e14.7,2x,f8.4)
                read(131,2030) sp(31,j),depth
 2030           format(1x,e14.7,2x,f8.4)
                read(132,2031) sp(32,j),depth
 2031           format(1x,e14.7,2x,f8.4)
                read(133,2032) sp(33,j),depth
 2032           format(1x,e14.7,2x,f8.4)
                read(134,2033) sp(34,j),depth
 2033           format(1x,e14.7,2x,f8.4)
                read(135,2034) sp(35,j),depth
 2034           format(1x,e14.7,2x,f8.4)
 1003       continue
c           
              close(101)
              close(102)
              close(103)
              close(104)
              close(105)
              close(106)
              close(107)
              close(108)
              close(109)
              close(110)
              close(111)
              close(112)
              close(113)
              close(114)
              close(115)
              close(116)
              close(117)
              close(118)
              close(119)
              close(120)
              close(121)
              close(122)
              close(123)
              close(124)
              close(125)
              close(126)
              close(127)
              close(128)
              close(129)
              close(130)
              close(131)
              close(132)
              close(133)
              close(134)
              close(135)
          endif
      end
