      subroutine regulate_gg(ng,p1,p2,k1,k2,qph,reg)
      implicit double precision (a-h,k,o-z)
      integer ki
      real*8 csi(1)
      common/ggreg/ich
      dimension p1(0:3),p2(0:3),k1(0:3),k2(0:3),k3(0:3),qph(40,0:3)
      dimension tmp(0:3),qt(40,0:3),k4(0:3)
      reg     = 1.d0
      reg2    = 1.d0
      nphtrue = ng + 2
      call getrnd(csi,1)
      ich = 1 + csi(1)*nphtrue
      if (ich.gt.nphtrue) ich = nphtrue
*
      do i = 0,3
         qt(1,i) = k1(i)
         qt(2,i) = k2(i)
         do ki = 1,ng
            qt(2+ki,i) = qph(ki,i)
         enddo
      enddo
*
      den = 0.d0
      do ki = 1,nphtrue
         prod = 1.d0
         do i = 1,nphtrue
            if (i.ne.ki) prod = prod * dp1p2qtm1(p1,p2,qt,i)
         enddo
         if (ki.eq.2) an = prod
         den = den + prod
      enddo
      reg = nphtrue*an/den * reg2
      if (ich.eq.2) return
      if (ich.eq.1) then
         call exchange_mom(k1,k2)
      else if (ich.ge.3) then
         do i = 0,3
            tmp(i) = qph(ich-2,i)
         enddo
         call exchange_mom(k2,tmp)
         do i = 0,3
            qph(ich-2,i) = tmp(i)
         enddo
      endif
      return
      end
***************************************************************************
***************************************************************************
      function dp1p2km1(p1,p2,q)
      implicit double precision (a-h,o-z)
      dimension p1(0:3),p2(0:3),q(0:3)
      dp1p2km1 = 1.d0/dot(p1,q)/dot(p2,q)
      return
      end
***************************************************************************
*
*
***************************************************************************
      function dp1p2qtm1(p1,p2,q,i)
      implicit double precision (a-h,o-z)
      dimension p1(0:3),p2(0:3),q(40,0:3),tmp(0:3)
      do k = 0,3
         tmp(k) = q(i,k)
      enddo
      dp1p2qtm1 = dp1p2km1(p1,p2,tmp)
      return
      end
***************************************************************************
*
*
***************************************************************************
      subroutine photonenergygg(ep,a,b,omin,om,w)
! generates according to 1/(a-om*b)/om with omin < om < ep
      implicit double precision (a-h,o-z)
      real*8 rnd,csi(1),csib(1)
      character*2 fs
      logical boh
      integer*8 icount,ipippo
      common/finalstate/fs
      common/intphengg/ipippo,icount
      common/idebugging/idebug
      data icount /0/
      data ipippo /0/

      icount = icount + 1

      r = a/b

! not needed, the control is done outside...
      ! THIS RESOLVES THE g77 CRASH, EVEN I DID NOT UNDERSTAND COMPLETELY
      boh = (r-ep.eq.0.d0).or.((a/b-ep).le.0.d0)
      if (boh) then
         print*,'OOOPS in photonenergygg'
         om = omin
         w = 0.d0
         return
      endif

      an = 1.d0/a*log((r-omin)/(r-ep) * ep/omin )
      call getrnd(csi,1)
      ak = exp(an*a*csi(1))
      om = omin * r * ak /(r-omin+omin*ak)
      w  = (a-om*b)*om*an
      return
      end
***************************************************************************
***************************************************************************
      subroutine photon_energy(ibich,pflat,expgg,omax,om,w)
      implicit double precision (a-h,o-z)
      real*8 rnd,csi(1),csib(1)
      character*2 fs
      common/finalstate/fs
      common/epssoft/eps

      double precision omin,anir,anorm,eps

      integer ifirst
      data ifirst /0/

      save ifirst,omin,anir,anorm

      if (ibich.ne.0.and.ibich.ne.1) then
         stop
      endif

      psing = 1.d0 - pflat
      if (ifirst.eq.0) then
        ifirst = 1
        omin = eps*omax
        anir = dlog(omax/omin)
        anorm  = -2.d0*dlog(eps)-1.5d0+2.d0*eps-0.5d0*eps**2
      endif

      if (pflat.gt.0.d0) then
         call getrnd(csi,1)
      else
         csi(1) = 0.5
      endif

      if ((fs.eq.'ee'.or.fs.eq.'mm'
     +     .or.fs.eq.'pp'.or.fs.eq.'pi'
     +     .or.fs.eq.'mr'.or.fs.eq.'er'
     +	   .or.fs.eq.'pr').or.ibich.eq.0)
     +        then
         if (csi(1).lt.psing) then
            call ap_vertex(y,x)
            om = omax*x
            wi = 1.d0/anorm*(1d0 + y**2)/(1.d0-y)
            w = omax*1.d0/(psing*wi + pflat/(omax-omin))

         else
            call getrnd(csi,1)
            om = (omax - omin)*csi(1) + omin
            x = om/omax
            y = 1.d0 - x
            wsing = 1.d0/anorm*(1+y**2)/(1.d0-y)
            w = 1.d0/(psing*wsing + pflat/(omax-omin))
         endif

      elseif (fs.eq.'gg'.and.ibich.eq.1) then
         a = expgg
         b = -a
         upb = 1.d0 + b
         an = 1.d0/upb*(omax - omin)**upb
         call getrnd(csi,1)
         call getrnd(csib,1)
         if (csi(1).lt.0.5d0) then
            om = omax - (omax-omin)*(1.d0-csib(1))**(1.d0/upb)
            wnf = anir*an*om*(omax-om)**a/(anir*om+an*(omax-om)**a)
            w = wnf  * 2.d0
         else
            om = omin*dexp(anir*csib(1))
            wnf = anir*an*om*(omax-om)**a/(anir*om+an*(omax-om)**a)
            w = wnf * 2.d0
         endif

      endif

      return
      end
***************************************************
      subroutine sp_disp(spmin,spmax,sp,w)
      double complex sp
      double precision spmin,spmax,theta_min,theta_max
      double precision norm,mr,gr,w
      double precision csi(1)

      call getrnd(csi,1)
      gr = 1.39624775d-1
      mr = 7.55179041d-1


      norm = mr*gr*(atan((mr**2-spmin)/gr/mr)-atan((mr**2-spmax)
     >     /gr/mr))
      theta_min = atan((mr**2 - spmin)/(gr*mr))
      theta_max = atan((mr**2 - spmax)/(gr*mr))

      sp = (mr**2 - gr*mr * tan(theta_min + csi(1)*(theta_max
     >     - theta_min)))*(1.d0,0.d0)

      w = 1.d0/(1.d0 + ((mr**2 - sp)/(gr*mr))**2)/norm

      return
      end

      subroutine sp_pv(spmin,spmax,mxx2,sp,w)
      double complex sp, spgen
      double precision spmin,spmax,mxx2,w
      double precision norm,mr,gr,csi(1)
      double precision yminf,ymaxf,neff,i2x
      double precision r,sreal,salt,p1s,p1alt,ptot
      double precision p1
      external p1
      double precision norm3, p3s, r2
      double precision a1, a2, a3

      gr = 1.39624775d-1
      mr = 7.55179041d-1

c     pesi dei canali
      a1 = 1.d0 / 10.d0
      a2 = 1.d0 / 10.d0
      a3 = 4.d0 / 5.d0

c     calcolo della normalizzazione globale BW
      norm = mr*gr*(datan((mr**2-spmin)/gr/mr)-datan((mr**2-spmax)
     1      /gr/mr))

c     1. calcolo dell'efficienza i2x per il canale 2
      yminf = dmax1(spmin, 2.d0*mxx2 - spmax)
      ymaxf = dmin1(spmax, 2.d0*mxx2 - spmin)

      if (yminf .lt. ymaxf) then
         neff = mr*gr*(datan((mr**2-yminf)/gr/mr)
     1        - datan((mr**2-ymaxf)/gr/mr))
         i2x = neff / norm
      else
         i2x = 0.d0
      endif

c     normalizzazione per il canale 3 (1/s)
      norm3 = dlog(spmax/spmin)

c     2. ciclo multi-channel con rigetto interno
 10   continue
!      call getrnd(csi,1)
      call getrnd(csi,1)
      r = csi(1)

      if (r .lt. a1) then
c        --- canale 1: estrazione diretta BW ---
         call sp_disp(spmin, spmax, sp, p1s)
         sreal = dble(sp)

      else if (r .lt. a1+a2) then
c        --- canale 2: estrazione specchiata BW ---
         call sp_disp(spmin, spmax, spgen, p1alt)
         sreal = 2.d0*mxx2 - dble(spgen)

c        se il punto specchiato esce dai limiti, rigetta
         if (sreal .lt. spmin .or. sreal .gt. spmax) goto 10
         sp = dcmplx(sreal, 0.d0)

      else
c        --- canale 3: estrazione 1/s ---
         call sp_oosp(spmin,spmax,sp,w)
         sreal = dble(sp)
         sp = dcmplx(sreal, 0.d0)
      endif


c     Densità canale 1
      p1s = p1(sreal,norm,mr,gr)

c     Densità canale 2
      salt = 2.d0*mxx2 - sreal
      if (salt .ge. spmin .and. salt .le. spmax) then
         p1alt = p1(salt,norm,mr,gr)
      else
         p1alt = 0.d0
      endif

c     Densità canale 3 (1/s)
      p3s = 1.d0 / (sreal * norm3)

c     Efficienza Canale 1 = 1, Canale 2 = i2x, Canale 3 = 1
      ptot = (a1 * p1s + a2 * p1alt + a3 * p3s)
     1     / (a1 * 1.d0 + a2 * i2x + a3 * 1.d0)

c     restituiamo la probabilita totale in w
      w = ptot

      return
      end


      double precision function p1(sval,norm,mr,gr)
      double precision sval,norm,mr,gr

      p1 = 1.d0/(1.d0 + ((mr**2 - sval)/(gr*mr))**2)/norm

      return
      end






      subroutine sp_oosp(spmin,spmax,sp,w)
      double complex sp
      double precision spmin,spmax,theta_min,theta_max
      double precision norm,mr,gr,w
      double precision csi(1)

      call getrnd(csi,1)

!      csi(1)=1.d0
      norm = log(spmax/spmin)

      sp = spmin*exp(norm*csi(1))*(1.d0,0.d0)
      w = 1.d0/real(sp)/norm

      return
      end





*****
      subroutine get_pattern(ncharged,n,ep)
      integer n,ep(n),ncharged
      real*8 csi(1)
      do k = 1,n
         call getrnd(csi,1)
         ep(k) = int(ncharged*csi(1) + 1.d0)
         if (ep(k).gt.ncharged) ep(k) = ncharged ! to avoid round-offs...
         if (ep(k).eq.0) ep(k) = 1 ! to avoid round-offs...
      enddo
!      ep(k)=ep(k)+2
      return
      end
********************************************************
      subroutine photon_energy_new(ibich,pflat,expgg,omax,omin,
     .     ptld,v,om,w)
      implicit double precision (a-h,o-z)
      dimension ptld(0:3),v(0:3)
      real*8 rnd,csi(1),csib(1)
      common/idebugging/idebug
      character*2 fs
      common/finalstate/fs
      common/expcuts/thmin,thmax,emin,zmax,egmin,thgmin,thgmax
      common/parameters/ame,ammu,convfac,alpha,pi
      common/newomegasampling/smin,ifirst
      data ifirst /0/
      if (ibich.ne.0.and.ibich.ne.1) then
         print*,'WRONG IbICH in photon_energy!'
         stop
      endif
      psing = 1.d0 - pflat
      anir = log(omax/omin)
      if (pflat.gt.0.d0) then
         call getrnd(csi,1)
      else
         csi(1) = 0.5
      endif
      eps   = omin/omax
      if ((fs.eq.'ee'.or.fs.eq.'mm'
     +     .or.fs.eq.'pp'.or.fs.eq.'pi'
     +     .or.fs.eq.'mr'.or.fs.eq.'er'
     +     .or.fs.eq.'pr').or.ibich.eq.0) then
         if (ifirst.eq.0) then
            am = ame
            if (fs.eq.'mm'.or.fs.eq.'mr') am = ammu
            if (fs.eq.'pp'.or.fs.eq.'pi'.or.fs.eq.'pr') am = ampi
            e    = max(am,emin)
            be2  = 1.d0-am*am/e/e
            czmax = 1.d0 !cos(zmax)
            smin = 2.d0*am*am + 2.d0*e*e*(1.d0-be2*czmax)
            ifirst = 1
         endif
         a = dot(ptld,ptld)
         b = 2.d0*(ptld(0)-tridot(ptld,v))
         omi = omin
         oMA = (a-smin)/b

         r   = b/a
         q   = (1.d0-r*omi)/omi
         an  = 1.d0/a*log(oMA/(1.d0-r*oMA)*q)
         call getrnd(csib,1)

         z   = exp(an*a*csib(1))/q
         om  = z/(1.d0+r*z)
         w   = an * a*om*(1.d0-r*om)

c         al = 1.01d0
c         uma = 1.d0 - al
c         an = 1.d0/b/uma*((a-b*omi)**uma - (a-b*oMA)**uma)
c         call getrnd(csib,1)
c         q  = (a-b*omi)**uma - an*csib(1)*b*uma
c         om = (a-q**(1.d0/uma))/b
c         w  = an * (a-b*om)**al

c         print*,omi,om,oMA

c         print*,w,om
      elseif ((fs.eq.'gg'.or.fs.eq.'mr'
     >	       .or.fs.eq.'pr').and.
     +         ibich.eq.1) then
         a = expgg
         b = -a
         upb = 1.d0 + b
         an = 1.d0/upb*(omax - omin)**upb
         call getrnd(csi,1)
         call getrnd(csib,1)
         if (csi(1).lt.0.5d0) then
            om = omax - (omax-omin)*(1.d0-csib(1))**(1.d0/upb)
            wnf = anir*an*om*(omax-om)**a/(anir*om+an*(omax-om)**a)
            w = wnf  * 2.d0
         else
            om = omin*exp(anir*csib(1))
            wnf = anir*an*om*(omax-om)**a/(anir*om+an*(omax-om)**a)
            w = wnf * 2.d0
         endif
      endif
      return
      end
***************************************************
      subroutine ap_vertex(x,omx)
      implicit double precision (a-h,o-z)
*  x generation according to ap splitting function
*  (1+x^2)/(1-x), 0 <= x <= 1-eps
* added 15/10/2005, modified from babayaga, older releases by CMCC
      double precision eps
      common/epssoft/eps
      real*8 r(2)

      integer ifirst
      data ifirst /0/
      save ifirst

      double precision alne
      save alne

      if (ifirst.eq.0) then
        ifirst = 1
        alne = dlog(eps)
      endif

      irigenera = 1
      do while(irigenera.eq.1)
         call getrnd(r,2)
         cx  = r(1)
         omx = dexp(cx*alne)
         x   = 1.d0 - omx
         rx  = r(2)*2.d0/omx
         px  = (1.d0 + x**2)/omx
         if (rx.lt.px) irigenera = 0
      enddo
      return
      end
******************************************************************
******************************************************************
      subroutine multiplicity(eps,ecms,cth,n,w)
      implicit double precision (a-h,l,o-z)
      real*8 csi(1)
      dimension vect(0:8)
      character*6 ord
      character*2 fs
      common/finalstate/fs
      common/qedORDER/ord
      common/nphot_mode/nphotmode
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      common/coseni/cmax,cmin

      if (nphotmode.ge.0) then
         w = 1.d0
         n = nphotmode
         return
      endif



      if (ord.eq.'born') then
         w = 1.d0
         if(fs.eq.'mr'.or.fs.eq.'er'
     >		.or.fs.eq.'pr') then
            n = 1
         else
            n=0
         if (idarkon.eq.1) n = 1
         endif

         return
      endif

      if (ord.eq.'struct') then
         w = 1.d0
         n = 0
         if (idarkon.eq.1) n = 1
         return
      endif

      if (ord.eq.'alpha2') then
         call getrnd(csi,1)
         unte = 1.d0/3.d0
         dute = 2.d0/3.d0
         if (csi(1).lt.unte) n = 0
         if (csi(1).ge.unte.and.csi(1).lt.dute) n = 1
         if (csi(1).ge.dute) n = 2
         w = 1.d0/unte

         unte = 57.d0/100.d0
         dute = 64.d0/100.d0
         if (csi(1).lt.unte) then
            n = 0
            w = 1.d0/unte
         endif
         if (csi(1).ge.unte.and.csi(1).lt.dute) then
            n = 1
            w = 1.d0/(dute-unte)
         endif
         if (csi(1).ge.dute) then
            n = 2
            w = 1.d0/(1.d0 - dute)
         endif
         return
      endif

      if (fs.eq.'ee'.or.fs.eq.'er') then
         scale = ecms**2 * (1.d0 - cth)/(1.d0 + cth)
         aieps = -2.d0*log(eps)-1.5d0+2.d0*eps-0.5d0*eps**2
         lcoll = log(scale/ame**2) - 1.d0
         arg = 2.d0*alpha/pi * lcoll * aieps
      elseif (fs.eq.'mm'.or.fs.eq.'mr') then
         scale = ecms**2 * (1.d0 - cth)/(1.d0 + cth)
         aieps = -2.d0*log(eps)-1.5d0+2.d0*eps-0.5d0*eps**2
         lcoll = 0.5d0*log(scale/ame**2)+0.5d0*log(scale/ammu**2)-1.d0
         arg = 2.d0*alpha/pi * lcoll * aieps
      elseif (fs.eq.'pp'.or.fs.eq.'pr') then
         scale = ecms**2 * (1.d0 - cth)/(1.d0 + cth)
         aieps = -2.d0*log(eps)-1.5d0+2.d0*eps-0.5d0*eps**2
         aiepsp= -2.d0*log(eps)-2.d0+2.d0*eps
         lcoll = 0.5d0*log(scale/ame**2)-0.5d0       !FULVIO: CORRECT?????
         lcollp= 0.5d0*log(scale/ampi**2)-0.5d0      !FULVIO: CORRECT?????
         arg = 2.d0*alpha/pi * (lcoll * aieps + lcollp * aiepsp) !FULVIO: CORRETTO?????
      elseif (fs.eq.'pi') then
         scale = ecms*ecms !* (1.d0 - cth)/(1.d0 + cth)
         aieps = -2.d0*log(eps)-1.5d0+2.d0*eps-0.5d0*eps**2
         lcoll = log(scale/ame**2) - 1.d0
         arg = alpha/pi * lcoll * aieps

      elseif (fs.eq.'gg') then
         scale = ecms*ecms
         aieps = -2.d0*log(eps)-1.5d0+2.d0*eps-0.5d0*eps**2
         lcoll = log(scale/ame**2) - 1
         arg = alpha/pi * lcoll * aieps
      endif

      if (ord.eq.'alpha') then
         sffa = 1.d0 - arg
         if (sffa.lt.0.d0) then
            sffa = 0.1d0
         endif
         p0 = sffa
         p1 = 1.d0 - sffa
         ptot = p0 + p1
         call getrnd(csi,1)
         if (csi(1).lt.p0) then
            n = 0
            w = ptot / p0
         else
            n = 1
            w = ptot / p1
         endif

      endif


      if (ord.eq.'a_rad') then
         sffa = 1.d0 - arg
         if (sffa.lt.0.d0) then
            sffa = 0.1d0
         endif
         p0 = sffa
         p1 = 1.d0 - sffa
         ptot = p0 + p1
         call getrnd(csi,1)
         if (csi(1).lt.p0) then
            n = 1
            w = ptot / p0
         else
            n = 2
            w = ptot / p1
         endif
      endif

      if (ord.eq.'exp') then
         ffs = dexp(-arg)
         call getrnd(csi,1)
         cs   = 1.d0 * csi(1)
         ptot = ffs
         pn   = ptot
         n    = 0
         w    = 1.d0/pn
         do while(cs.gt.ptot)
            n    = n + 1
            pn   = pn*arg/n
            ptot = ptot + pn
         enddo
         w = 1.d0/pn

         return

      endif

******NEW FOLLOWING CARLO
      if (ord.eq.'exprad') then
         ffs = dexp(-arg)
         call getrnd(csi,1)
         cs   = 1.d0 * csi(1)
         ptot = ffs
         pn   = ptot
         n    = 0
         w    = 1.d0/pn
         do while(cs.gt.ptot)
            n    = n + 1
            pn   = pn*arg/n
            ptot = ptot + pn
         enddo
         w = 1.d0/pn
         n=n+1
         return

      endif

      return
      end
**************************************************************************
      subroutine get_cos_2g(c,w)
      implicit double precision (a-h,o-z)
      real*8 rnd,csi(1)
      common/coseni/cmax,cmin
      common/various/beta,betafs
      common/iwide/iwider,ntot  ! ntot is the number of photons
      common/ifirst_cos_2g/anorm,al1pb1mb,betah,ifirst
      common/enableifirst/ifrstenbld
      data ifirst /0/
      cmaxh = cmax
      cminh = cmin

      if (ifirst.eq.0.or.ifrstenbld.eq.0) then
         betah    = 1.d0*beta
         al1pb1mb = log((1.d0+betah)/(1.d0-betah))
         anorm    = 1.d0/betah * al1pb1mb
         ifirst   = 1
      endif
      pflat = 0.d0
      psing = 1.d0 - pflat
      if (pflat.gt.0.00000001d0) then
         call getrnd(csi,1)
         rnd = csi(1)
      else
         rnd = 0.5
      endif
      call getrnd(csi,1)
      if (rnd.lt.pflat) then
         c = 2.d0*csi(1) - 1.d0
      else
         abig = 2.d0*betah*anorm*csi(1) - al1pb1mb
         c    = 1.d0/betah * (exp(abig)-1.d0)/(exp(abig)+1.d0)
         if (c.ge. 1.d0) c =  1.d0
         if (c.le.-1.d0) c = -1.d0
      endif
      w = 1.d0 /(pflat/2.d0 + psing/anorm/(1.d0-betah**2*c**2))
      return
      end
*******************************************************************
      subroutine get_cos_2g_born(c,w)
      implicit double precision (a-h,o-z)
      real*8 rnd,csi(1)
      common/coseni/cmax,cmin
      common/various/beta,betafs
      common/iwide/iwider,ntot  ! ntot is the number of photons
      common/ifirstcos2gborn/anorm,al1pb1mb,ifirst
      common/enableifirst/ifrstenbld
      data ifirst /0/
      common/ecms/ecms,ecmsnom
      common/parameters/ame,ammu,convfac,alpha,pi

      if (ifirst.eq.0.or.ifrstenbld.eq.0) then
         al1pb1mb = log((1.d0-beta*cmin)/(1.d0+beta*cmin))
         pippo    = log((1.d0+beta*cmax)/(1.d0-beta*cmax))
         anorm    = 0.5d0/beta * (al1pb1mb+pippo)
         ifirst   = 1

c         eb = ecms * 0.5d0
c         xx  = -ame*ame/eb/eb
c         ombet = - 0.5d0*xx*(1.d0 - xx * 0.250d0 + xx*xx * 0.125d0
c     .              - 0.078125d0 * xx*xx*xx)
c         umb = 1.d0-beta

c         print*,ombet-umb,xx*xx * 0.125d0,0.078125d0 * xx*xx*xx

      endif
      call getrnd(csi,1)
      abig = 2.d0*beta*anorm*csi(1) - al1pb1mb
      c    = 1.d0/beta * (exp(abig)-1.d0)/(exp(abig)+1.d0)
      if (c.ge. 1.d0) c =  1.d0
      if (c.le.-1.d0) c = -1.d0
      w    = anorm*(1.d0-beta**2*c**2)
      return
      end


************************************************************************
      subroutine collinear(pflat,rnd1,rnd2,p,vers,w)
      implicit double precision (a-h,o-z)
      dimension p(0:3),vers(0:3)
      real*8 csi(1),r(2),rnd1,rnd2
      character*2 fs
      character*1 s
      common/finalstate/fs
      common/parameters/ame,ammu,convfac,alpha,pi
      common/hparam/ampi
      data ifirst /0/
      save ifirst,b1e,ane,b1m,anm,b1p,anp

      pflatl = pflat !! error??

      if (ifirst.eq.0) then
         ifirst = 1
         b1e   = dsqrt((1.d0 - ame/p(0))*(1.d0 + ame/p(0)))
         ane   = 1.d0/b1e*dlog((1.d0+b1e)/(1.d0-b1e))
         b1m   = dsqrt((1.d0 - ammu/p(0))*(1.d0 + ammu/p(0)))
         anm   = 1.d0/b1m*dlog((1.d0+b1m)/(1.d0-b1m))
         b1p   = dsqrt((1.d0 - ampi/p(0))*(1.d0 + ampi/p(0)))
         anp   = 1.d0/b1p*dlog((1.d0+b1p)/(1.d0-b1p))
      endif

      psing = 1.d0 - pflatl
      if (pflatl.gt.1.d-10) then
         call getrnd(csi,1)
      else
         csi(1) = 0.5
      endif
      vers(0) = 1.d0
      phph = 2.d0*pi*rnd1

      if (fs.eq.'ee'.or.fs.eq.'mm'
     +     .or.fs.eq.'pp'.or.fs.eq.'pi'
     +     .or.fs.eq.'er'.or.fs.eq.'mr'
     +     .or.fs.eq.'pr') then
*****
         diffe = dabs(dot(p,p) - ame*ame)
         diffm = dabs(dot(p,p) - ammu*ammu)
         diffp = dabs(dot(p,p) - ampi*ampi)
         if (diffe.lt.1.d-7) then
            s = 'e'
         elseif(diffm.lt.1.d-7) then
            s = 'm'
         elseif(diffp.lt.1.d-7) then
            s = 'p'
         endif
*****
         if (s.eq.'e') then
            b1 = b1e
            an = ane
         elseif(s.eq.'m') then
            b1 = b1m
            an = anm
         elseif(s.eq.'p') then
            b1 = b1p
            an = anp
         else
            print*,'This point in collinear should not be reached'
            stop
         endif
         if (csi(1).le.psing) then
            cth = (1.d0 - (1.d0+b1)*dexp(-b1*an*rnd2))/b1
            umcth2 = dabs((1.d0 + cth)*(1.d0 - cth)) ! abs to avoid prob.
            sth = dsqrt(umcth2)
            cph = dcos(phph)
            sph = dsin(phph)
            vers(1) = vers(0)*sph*sth
            vers(2) = vers(0)*cph*sth
            vers(3) = vers(0)*cth
            call rot(-1,p,vers,vers)
            wi = 1.d0/(1.d0 - b1*cth)/an
            wi = 1.d0/(psing*wi + pflatl/2.d0)
            w  = wi*2.d0*pi
         else
            cth = 2.d0*rnd2 - 1.d0
            sth = dsqrt(1.d0-cth*cth)
            cph = dcos(phph)
            sph = dsin(phph)
            vers(1) = vers(0)*sph*sth
            vers(2) = vers(0)*cph*sth
            vers(3) = vers(0)*cth
            cthp = tridot(p,vers)/b1/p(0)
            wi = 1.d0/(1.d0 - b1*cthp)/an
            wi = 1.d0/(psing*wi + pflatl/2.d0)
            w  = wi*2.d0*pi
         endif
      elseif (fs.eq.'gg') then
         call get_cos_2g(cth,wcos)
         w = wcos*2.d0*pi
         sth = dsqrt(1.d0 - cth**2)
         cph = dcos(phph)
         sph = dsin(phph)
         vers(1) = vers(0)*sph*sth
         vers(2) = vers(0)*cph*sth
         vers(3) = vers(0)*cth
      endif
      return
      end
