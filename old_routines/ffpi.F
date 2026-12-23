      subroutine ffpi_bern(q2,ff,ff2)

      implicit none

      double precision q2,ff2
      double complex ff

      double complex ffpi_table,ffpi_interpolate
      character*50 input_file

      integer nitems,interpol

      !! Input file location
      input_file = 'ffpi_bern_input.txt'

      !! Number of items in the input table (< 2000)
      nitems = 1000

      !! Flag to activate the linear interpolation of the input table
      interpol = 1

      !! Pion form factor
      if (interpol.eq.1) then
         ff = ffpi_interpolate(sqrt(q2),input_file,nitems)
      else
         ff = ffpi_table(sqrt(q2),input_file,nitems)
      endif

      !! Squared pion form factor
      ff2 = real(ff)**2 + aimag(ff)**2

      return
      end

      double complex function ffpi_table(sqs0,file_name,nitems)

      implicit none

      double precision sqs0
      character*50 file_name
      integer nitems

      !! Maximum number of items allowed in the input table
      integer nitems_max
      parameter (nitems_max = 2000)

      double precision sqs(1:nitems_max)
      double precision ffpi_re(1:nitems_max),ffpi_im(1:nitems_max)
      double precision ffpi_re_tmp(0:0),ffpi_im_tmp(0:0)
      integer i

      integer ifirst
      common/ffpitablecmn/sqs,ffpi_re,ffpi_im,ifirst
      data ifirst /0/

      if(nitems.gt.nitems_max) then
         print*, 'Error: Input table with too many items (nitems_max =',
     &           nitems_max, ')'
      endif

      !! The input table must have 3 columns:
      !!    1) Momentum (GeV)
      !!    2) Real part of the form factor
      !!    2) Imaginary part of the form factor
      if (ifirst.eq.0) then
         open(12,file=file_name,status='old')
         do i=1,nitems
            read(12,*) sqs(i),ffpi_re(i),ffpi_im(i)
         enddo
         close(12)
         ifirst = 1
      endif

      if (sqs0.lt.minval(sqs).or.sqs0.gt.maxval(sqs)) then
         print*, 'Error: Pion form factor out of energy range'
         stop
      endif

      !! Closest value
      ffpi_re_tmp = ffpi_re(minloc(abs(sqs-sqs0)))
      ffpi_im_tmp = ffpi_im(minloc(abs(sqs-sqs0)))

      ffpi_table = cmplx(ffpi_re_tmp(0),ffpi_im_tmp(0))

      return
      end

      double complex function ffpi_interpolate(sqs0,file_name,nitems)

      implicit none

      double precision sqs0
      character*50 file_name
      integer nitems

      !! Maximum number of items allowed in the input table
      integer nitems_max
      parameter (nitems_max = 2000)

      double precision sqs(1:nitems_max),sqs_loc,sqs_diff
      double precision ffpi_re(1:nitems_max),ffpi_im(1:nitems_max)
      double complex ffpi_t(1:nitems_max)
      double complex ffpi_tmp(0:0),ffpi_tmp2(0:0)
      double precision sqs_tmp(0:0),sqs_tmp2(0:0)
      double precision x1,x2
      double complex y1,y2
      integer i

      integer ifirst
      common/ffpiintcmn/sqs,ffpi_re,ffpi_im,ffpi_t,ifirst
      data ifirst /0/

      double complex im
      im = (0.d0,1.d0)

      if(nitems.gt.nitems_max) then
         print*, 'Error: Input table with too many items (nitems_max =',
     &           nitems_max, ')'
      endif

      !! The input table must have 3 columns:
      !!    1) Momentum (GeV)
      !!    2) Real part of the form factor
      !!    2) Imaginary part of the form factor
      if (ifirst.eq.0) then
         open(12,file=file_name,status='old')
         do i=1,nitems
            read(12,*) sqs(i),ffpi_re(i),ffpi_im(i)
            ffpi_t(i) = ffpi_re(i) + im*ffpi_im(i)
         enddo
         close(12)
         ifirst = 1
      endif

      if (sqs0.lt.minval(sqs).or.sqs0.gt.maxval(sqs)) then
         print*, 'Error: Pion form factor out of energy range'
         stop
      endif

      !! Closest value
      ffpi_tmp = ffpi_t(minloc(abs(sqs-sqs0)))
      sqs_tmp = sqs(minloc(abs(sqs-sqs0)))

      sqs_loc = sqs_tmp(0)
      sqs_diff = sqs0 - sqs_loc

      x1 = sqs_loc
      y1 = ffpi_tmp(0)

      !! Linear interpolation
      if(sqs_diff.gt.0) then
         sqs_tmp2 = sqs(minloc(abs(sqs-sqs0))+1)
         x2 = sqs_tmp2(0)
         ffpi_tmp2 = ffpi_t(minloc(abs(sqs-sqs0))+1)
         y2 = ffpi_tmp2(0)
         ffpi_interpolate = y1 + (sqs0-x1)*(y2-y1)/(x2-x1)
      else
         sqs_tmp2 = sqs(minloc(abs(sqs-sqs0))-1)
         x2 = sqs_tmp2(0)
         ffpi_tmp2 = ffpi_t(minloc(abs(sqs-sqs0))-1)
         y2 = ffpi_tmp2(0)
         ffpi_interpolate = y1 + (sqs0-x1)*(y2-y1)/(x2-x1)
      endif

      return
      end

      subroutine sum_rule(q2max,sum)

      implicit none

      double precision q2min,q2max,sum

      integer iffpi
      character*10 what_ffpi
      common/ffpioption/iffpi,what_ffpi

      double precision ampi
      common/hparam/ampi

      double complex ffx
      double precision x,ffx2,func
      integer j,nstep

      double precision pi
      double complex i

      pi = 4.d0*atan(1.d0)
      i = (0.d0,1.d0)

      !! Numerical integral with the Simpson rule from 4*mpi^2 to q2max
      nstep = int(100*q2max)
      sum = 0.d0
      q2min = 4.d0*ampi**2 + 1d-12 ! Add 1 keV^2 for safety

      do j=0,nstep

         x = q2min + j*(q2max - q2min)/nstep
         call ffpi(x,ffx,ffx2)
         func = aimag(ffx)/x/pi

         if (j.eq.0) then
            sum = sum + (q2max-q2min)/(3.d0*nstep)*func
         elseif (mod(j,2).ne.0) then
            sum = sum + 4.d0*(q2max-q2min)/(3.d0*nstep)*func
         elseif (mod(j,2).eq.0.and.j.ne.0) then
            sum = sum + 2.d0*(q2max-q2min)/(3.d0*nstep)*func
         endif

      enddo

      return
      end

