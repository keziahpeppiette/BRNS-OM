        implicit real*8(a-h,o-z) 
        parameter (nsolid=16,ndiss=19,ncomp=35,nreac=43,nx=481)
        common/kinetics/sw01,sw02,sw03,sw04,sw05,sw06,sw07,sw08,sw09,sw1
     +0,sw11,sw12,sw13,sw14,sw15,sw16,sw17,sw18,sw19,sw20,xbiot,inita,nu
     +,kmo2,kmno3,kmmno2,kmfeoh3,kmso4,knit,kmnox,kfemno2,kfeo2,kh2so2,k
     +h2smno2,kh2sfeoh3,kaom,kaomo2,kfeso2,kmnco3precip,KsMnCO3,kfesprec
     +ip,kfesdiss,KsFeS,kfeco3precip,KsFeCO3,kcalppt,kpyr,kfess0,kcaldis
     +s,kapa,po4_eq,kdis,h2sstar,ch4eq,kgas,kdi,ksnh4,kspo4,ksfp,ksfe,kf
     +1,kb1,kf2,kb2,kf3,kb3,kf4,kb4,kf5,kb5,kf6,kb6,kf7,kb7,kf8,kb8,kspc
     +al,keq1,keq2,keq3,keq4,kfemno2pr,kh2smno2pr,kmnage,kh2sfeoh3mr,kh2
     +sfeoh3pr,kfeage,keq5
        real*8 sw01,sw02,sw03,sw04,sw05,sw06,sw07,sw08,sw09,sw10,sw11,sw
     +12,sw13,sw14,sw15,sw16,sw17,sw18,sw19,sw20,xbiot,inita,nu,kmo2,kmn
     +o3,kmmno2,kmfeoh3,kmso4,knit,kmnox,kfemno2,kfeo2,kh2so2,kh2smno2,k
     +h2sfeoh3,kaom,kaomo2,kfeso2,kmnco3precip,KsMnCO3,kfesprecip,kfesdi
     +ss,KsFeS,kfeco3precip,KsFeCO3,kcalppt,kpyr,kfess0,kcaldiss,kapa,po
     +4_eq,kdis,h2sstar,ch4eq,kgas,kdi,ksnh4,kspo4,ksfp,ksfe,kf1,kb1,kf2
     +,kb2,kf3,kb3,kf4,kb4,kf5,kb5,kf6,kb6,kf7,kb7,kf8,kb8,kspcal,keq1,k
     +eq2,keq3,keq4,kfemno2pr,kh2smno2pr,kmnage,kh2sfeoh3mr,kh2sfeoh3pr,
     +kfeage,keq5
        common/physics/al,q0,w0,Db0,por0,area0,t_celsius,salin,delt,dept
     +hmax,endt
        real*8 al,q0,w0,Db0,por0,area0,t_celsius,salin,delt,depthmax,end
     +t
        common/physics2/iq,iw,iDb,ipor,igrid,iarea,ic
        integer iq,iw,iDb,ipor,igrid,iarea,ic
