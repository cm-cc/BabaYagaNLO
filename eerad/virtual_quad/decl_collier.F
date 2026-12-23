c --- array di lavoro Collier: Xw = coefficienti, Xwuv = parti UV
c     dimensioni: A(0:r/2), B(0:r/2,0:r), C(0:r/2,0:r,0:r), ...  r = rmax del tipo
      double complex Aw(0:0)
      double complex Awuv(0:0)
      double complex Bw(0:0,0:0)
      double complex Bwuv(0:0,0:0)
      double complex Cw(0:1,0:2,0:2)
      double complex Cwuv(0:1,0:2,0:2)
      double complex Dw(0:1,0:3,0:3,0:3)
      double complex Dwuv(0:1,0:3,0:3,0:3)
      double complex Ew(0:1,0:3,0:3,0:3,0:3)
      double complex Ewuv(0:1,0:3,0:3,0:3,0:3)
c --- funzioni di loop (una variabile per coefficiente)
