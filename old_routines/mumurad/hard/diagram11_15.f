        elmat = (CONJG(alphaINTK)*alphaIS*5.D-1*
     &    (ame**4*amu**2*p1q + ame**2*amu**4*p1q +
     &      ame**2*amu**2*kp1*p1q + ame**2*amu**2*kp3*p1q +
     &      ame**2*amu**2*p1p4*p1q + amu**2*kp1*p1q*p2p3 +
     &      kp4*p1p2*p1q*p2p3 + kp4*p1q*p2p3**2 +
     &      amu**2*kp1*p1q*p2p4 + amu**2*kp2*p1q*p2p4 +
     &      amu**2*kp4*p1q*p2p4 + kp3*p1p2*p1q*p2p4 +
     &      ame**4*amu**2*p2q + ame**2*amu**2*kp2*p2q +
     &      amu**2*kp1*p1p2*p2q + amu**2*kp4*p1p4*p2q +
     &      ame**2*amu**2*p1q*p2q + ame**2*amu**2*p2p3*p2q +
     &      amu**2*p1p4*p2p3*p2q + amu**2*kp1*p2p4*p2q +
     &      ame**2*amu**2*p2q**2 + ame**4*p1q*p3p4 +
     &      ame**2*amu**2*p1q*p3p4 + ame**2*kp1*p1q*p3p4 +
     &      ame**2*kp3*p1q*p3p4 + ame**4*p2q*p3p4 +
     &      ame**2*kp2*p2q*p3p4 + kp1*p1p2*p2q*p3p4 +
     &      ame**2*p1q*p2q*p3p4 + kp1*p2p3*p2q*p3p4 +
     &      ame**2*p2p4*p2q*p3p4 + ame**2*p2q**2*p3p4 +
     &      ame**2*p2q*p3p4**2 + amu**2*kp2*p1p4*p3q +
     &      kp2*p1p2*p1p4*p3q + amu**2*kp2*p1q*p3q +
     &      kp1*p1p2*p2p4*p3q + ame**2*p1p4*p2p4*p3q +
     &      kp1*p2p3*p2p4*p3q + ame**2*p2p4**2*p3q +
     &      ame**2*p2p4*p3p4*p3q + kp3*p1p2**2*p4q +
     &      amu**2*kp2*p1q*p4q + ame**2*kp3*p1q*p4q +
     &      amu**2*kp1*p2p3*p4q + ame**2*kp4*p2p3*p4q +
     &      kp3*p1p2*p2p3*p4q + amu**2*p1p2*p2p4*p4q +
     &      ame**2*amu**2*p2q*p4q + ame**2*p2q*p3p4*p4q +
     &      ame**2*p2p4*p3q*p4q - amu**4*kp2*p1q*1D0 -
     &      amu**2*kp2*p1p4*p1q*1D0 -
     &      ame**2*amu**2*p1q*p2p4*1D0 -
     &      kp3*p1q*p2p3*p2p4*1D0 - amu**2*p1q*p2p4**2*1D0 -
     &      amu**4*kp1*p2q*1D0 - ame**2*amu**2*kp4*p2q*1D0 -
     &      kp3*p1p2*p1p4*p2q*1D0 - amu**2*kp3*p1q*p2q*1D0 -
     &      kp3*p1p4*p2p3*p2q*1D0 -
     &      amu**2*p1p4*p2p4*p2q*1D0 -
     &      amu**2*kp2*p1q*p3p4*1D0 -
     &      ame**2*p1q*p2p3*p3p4*1D0 -
     &      kp2*p1q*p2p3*p3p4*1D0 -
     &      ame**2*p1q*p2p4*p3p4*1D0 -
     &      amu**2*kp1*p2q*p3p4*1D0 -
     &      ame**2*kp4*p2q*p3p4*1D0 -
     &      ame**2*amu**2*kp1*p3q*1D0 - kp4*p1p2**2*p3q*1D0 -
     &      ame**4*p1p4*p3q*1D0 -
     &      ame**2*amu**2*p1p4*p3q*1D0 -
     &      ame**2*kp1*p1p4*p3q*1D0 -
     &      ame**2*amu**2*p1q*p3q*1D0 -
     &      ame**2*kp4*p1q*p3q*1D0 - kp4*p1p2*p2p3*p3q*1D0 -
     &      ame**2*p1p4*p2p3*p3q*1D0 -
     &      kp2*p1p4*p2p3*p3q*1D0 - ame**4*p2p4*p3q*1D0 -
     &      amu**2*kp1*p2p4*p3q*1D0 -
     &      ame**2*kp2*p2p4*p3q*1D0 -
     &      ame**2*kp4*p2p4*p3q*1D0 -
     &      ame**2*p1q*p2p4*p3q*1D0 -
     &      ame**2*p2p4*p2q*p3q*1D0 -
     &      ame**2*kp1*p3p4*p3q*1D0 -
     &      amu**2*kp4*p1p2*p4q*1D0 -
     &      ame**2*amu**2*p1q*p4q*1D0 - ame**4*p2p3*p4q*1D0 -
     &      ame**2*kp2*p2p3*p4q*1D0 -
     &      amu**2*p1p2*p2p3*p4q*1D0 -
     &      kp1*p1p2*p2p3*p4q*1D0 - ame**2*p1q*p2p3*p4q*1D0 -
     &      kp1*p2p3**2*p4q*1D0 - ame**2*p2p3*p2p4*p4q*1D0 -
     &      ame**2*p2p3*p2q*p4q*1D0 -
     &      ame**2*p2p3*p3p4*p4q*1D0 -
     &      ame**2*p2p3*p4q**2*1D0 -
     &      ame**2*amu**2*kp2*p1q*2D0 -
     &      ame**2*amu**2*p1p2*p1q*2D0 -
     &      amu**2*kp2*p1q*p2p3*2D0 +
     &      ame**2*kp4*p1q*p2p3*2D0 +
     &      amu**2*kp4*p1q*p2p3*2D0 +
     &      ame**2*p1p4*p1q*p2p3*2D0 +
     &      kp2*p1p4*p1q*p2p3*2D0 - kp4*p1p4*p1q*p2p3*2D0 +
     &      ame**2*kp3*p1q*p2p4*2D0 -
     &      ame**2*p1q*p2p3*p2p4*2D0 -
     &      amu**2*p1q*p2p3*p2p4*2D0 -
     &      kp1*p1q*p2p3*p2p4*2D0 + p1p4*p1q*p2p3*p2p4*2D0 +
     &      ame**2*amu**4*p2q*2D0 +
     &      ame**2*amu**2*kp1*p2q*2D0 -
     &      ame**2*kp3*p1p4*p2q*2D0 +
     &      amu**2*kp2*p1q*p2q*2D0 +
     &      amu**2*p1q*p2p3*p2q*2D0 +
     &      ame**2*amu**2*p2p4*p2q*2D0 -
     &      kp3*p1q*p2p4*p2q*2D0 - ame**2*kp2*p1q*p3p4*2D0 -
     &      ame**2*p1p2*p1q*p3p4*2D0 +
     &      kp3*p1p2*p1q*p3p4*2D0 + kp4*p1p2*p1q*p3p4*2D0 +
     &      kp3*p1q*p2p3*p3p4*2D0 - p1p2*p1q*p2p3*p3p4*2D0 -
     &      p1q*p2p3**2*p3p4*2D0 - p1p2*p1q*p2p4*p3p4*2D0 +
     &      ame**2*kp1*p2q*p3p4*2D0 + kp2*p1q*p2q*p3p4*2D0 -
     &      kp4*p1q*p2q*p3p4*2D0 + ame**2*p2p3*p2q*p3p4*2D0 +
     &      p1q*p2p4*p2q*p3p4*2D0 - ame**4*amu**2*p3q*2D0 +
     &      ame**2*amu**2*p1p2*p3q*2D0 -
     &      amu**2*kp1*p1p2*p3q*2D0 +
     &      amu**2*kp2*p1p2*p3q*2D0 -
     &      ame**2*kp4*p1p2*p3q*2D0 -
     &      amu**2*kp4*p1p2*p3q*2D0 +
     &      amu**2*p1p2**2*p3q*2D0 +
     &      ame**2*kp2*p1p4*p3q*2D0 +
     &      ame**2*amu**2*p2p4*p3q*2D0 -
     &      ame**2*kp1*p2p4*p3q*2D0 +
     &      ame**2*p1p2*p2p4*p3q*2D0 - kp4*p1q*p2p4*p3q*2D0 +
     &      ame**2*p2p3*p2p4*p3q*2D0 + p1q*p2p4**2*p3q*2D0 -
     &      ame**4*p3p4*p3q*2D0 + ame**2*p1p2*p3p4*p3q*2D0 -
     &      kp1*p1p2*p3p4*p3q*2D0 + kp2*p1p2*p3p4*p3q*2D0 -
     &      kp3*p1p2*p3p4*p3q*2D0 + p1p2**2*p3p4*p3q*2D0 +
     &      p1p2*p2p3*p3p4*p3q*2D0 +
     &      ame**2*kp3*p1p2*p4q*2D0 -
     &      ame**2*amu**2*p2p3*p4q*2D0 -
     &      ame**2*kp1*p2p3*p4q*2D0 - kp2*p1q*p2p3*p4q*2D0 +
     &      kp4*p1q*p2p3*p4q*2D0 - ame**2*p2p3**2*p4q*2D0 -
     &      p1q*p2p3*p2p4*p4q*2D0 +
     &      p1p3**2*(-(kp4*p2q*1D0) - ame**2*p4q*1D0 +
     &         ame**2*amu**2*2D0 - p2p4**2*2D0 +
     &         p2p4*(ame**2 + kp4 + p2p3 + p2q - kp3*1D0)*
     &          2D0 + kp2*(p4q - amu**2*2D0 + p2p4*2D0)) -
     &      amu**2*kp2*p1p2*p1q*3D0 +
     &      amu**2*kp3*p1p2*p1q*3D0 +
     &      amu**2*kp4*p1p2*p1q*3D0 -
     &      ame**2*amu**2*p1q*p2p3*3D0 +
     &      amu**2*kp3*p1q*p2p3*3D0 -
     &      amu**2*p1q*p2p3**2*3D0 -
     &      ame**2*amu**2*kp3*p2q*3D0 -
     &      amu**2*kp4*p1q*p2q*3D0 - kp2*p1p2*p1q*p3p4*3D0 +
     &      ame**2*amu**2*p2q*p3p4*3D0 -
     &      ame**2*kp3*p2q*p3p4*3D0 +
     &      ame**2*amu**2*kp2*p3q*3D0 -
     &      amu**2*kp3*p1p2*p3q*3D0 -
     &      ame**2*kp4*p2p3*p3q*3D0 +
     &      amu**2*p1p2*p2p3*p3q*3D0 +
     &      amu**2*p1p2*p2p4*p3q*3D0 +
     &      ame**2*kp2*p3p4*p3q*3D0 +
     &      ame**2*kp3*p2p3*p4q*3D0 -
     &      kq*1D0*(ame**2*amu**2*p1q + amu**2*p1p4*p2p3 +
     &         amu**2*p1q*p2p3 + p1p3**2*p2p4 +
     &         amu**2*p1q*p2p4 + ame**2*p1q*p3p4 +
     &         p1p2**2*(amu**2 + p3p4) - p1p4*p2p3**2*1D0 -
     &         ame**2*amu**2*p2p3*2D0 -
     &         ame**2*p1p4*p2p3*2D0 +
     &         ame**2*amu**2*p2p4*2D0 - p1q*p2p3*p2p4*2D0 +
     &         ame**2*amu**2*p2q*2D0 + ame**2*p2q*p3p4*2D0 -
     &         ame**2*p2p4*p3q*2D0 - ame**2*p2p3*p4q*2D0 +
     &         p1p2*(amu**2*p2p4 + p2p3*p3p4 - amu**4*1D0 -
     &            p1p4*p2p3*1D0 - amu**2*p3p4*1D0 -
     &            p1p3*(amu**2 + p2p4 + p3p4)*1D0 +
     &            ame**2*amu**2*2D0 + ame**2*p3p4*2D0) +
     &         p1p3*(ame**2*(amu**2 + p3p4) +
     &            p2p4*(amu**2 - ame**2*2D0) +
     &            p2p3*(-(p1p4*1D0) + amu**2*2D0 - p2p4*3D0)))
     &        - amu**2*p1p2*p1q*p2p3*4D0 -
     &      amu**2*p1p2*p1q*p2p4*4D0 +
     &      amu**2*p1q*p2p4*p2q*4D0 +
     &      p1p3*(kp4*p1q*p2p3 + kp4*p1p2*p2q +
     &         kp3*p1p4*p2q + ame**2*p1q*p3p4 +
     &         kp4*p1p2*p3q + ame**2*p1p4*p3q + ame**4*p4q -
     &         kp3*p1q*p2p4*1D0 - amu**2*kp3*p2q*1D0 -
     &         kp4*p2p3*p2q*1D0 - ame**2*amu**2*p4q*1D0 -
     &         kp3*p1p2*p4q*1D0 - ame**2*p2p3*p4q*1D0 -
     &         ame**2*p2p4*p4q*1D0 + ame**4*amu**2*2D0 -
     &         ame**2*amu**2*p1p2*2D0 +
     &         ame**2*amu**2*p1p4*2D0 +
     &         ame**2*amu**2*p1q*2D0 + kp4*p1p2*p2p3*2D0 +
     &         ame**2*p1p4*p2p3*2D0 + kp3*p1p4*p2p3*2D0 -
     &         kp4*p1p4*p2p3*2D0 - p1p4*p2p3**2*2D0 +
     &         kp3*p1p2*p2p4*2D0 + ame**2*p1q*p2p4*2D0 +
     &         kp4*p1q*p2p4*2D0 + p1p4*p2p3*p2p4*2D0 -
     &         p1q*p2p4**2*2D0 + ame**2*kp4*p2q*2D0 -
     &         amu**2*kp4*p2q*2D0 - amu**2*p1p2*p2q*2D0 -
     &         p1p4*p2p3*p2q*2D0 - ame**2*p2p4*p2q*2D0 -
     &         kp3*p2p4*p2q*2D0 + ame**4*p3p4*2D0 -
     &         ame**2*p1p2*p3p4*2D0 + kp3*p1p2*p3p4*2D0 +
     &         kp4*p1p2*p3p4*2D0 - ame**2*p2p3*p3p4*2D0 -
     &         p1p2*p2p3*p3p4*2D0 - ame**2*p2p4*p3p4*2D0 -
     &         p1p2*p2p4*p3p4*2D0 - kp4*p2q*p3p4*2D0 -
     &         p1p2*p2q*p3p4*2D0 + p2p4*p2q*p3p4*2D0 -
     &         ame**2*amu**2*p3q*2D0 - ame**2*p2p4*p3q*2D0 +
     &         kp3*p2p4*p3q*2D0 - kp4*p2p4*p3q*2D0 -
     &         p1p2*p2p4*p3q*2D0 - p2p3*p2p4*p3q*2D0 +
     &         p2p4**2*p3q*2D0 - kp3*p2p3*p4q*2D0 +
     &         kp4*p2p3*p4q*2D0 + p1p2*p2p3*p4q*2D0 +
     &         p2p3**2*p4q*2D0 - p2p3*p2p4*p4q*2D0 +
     &         amu**2*p2p3*p2q*3D0 + amu**2*p2p4*p2q*3D0 +
     &         amu**2*kp3*p1p2*4D0 + amu**2*kp4*p1p2*4D0 -
     &         ame**2*amu**2*p2p3*4D0 + ame**2*kp4*p2p3*4D0 -
     &         ame**2*amu**2*p2p4*4D0 + ame**2*kp3*p2p4*4D0 -
     &         ame**2*p2p3*p2p4*4D0 +
     &         kp1*(amu**2*p2q + p2q*p3p4 + ame**2*p4q +
     &            ame**2*amu**2*2D0 + ame**2*p3p4*2D0 +
     &            p2p4*(p3q + amu**2*2D0 - p2q*2D0) +
     &            p2p3*(-(p4q*1D0) + amu**2*2D0 - p2p4*4D0))
     &          - kp2*1D0*
     &          (p1q*p3p4 + p2p3*p4q - amu**2*p4q*1D0 +
     &            amu**2*p1q*2D0 - p1q*p2p4*2D0 -
     &            amu**2*p2q*2D0 - p2q*p3p4*2D0 -
     &            amu**2*p3q*2D0 + p2p4*p3q*2D0 +
     &            ame**2*p4q*2D0 +
     &            p1p4*(p3q + amu**2*2D0 - p2p3*2D0) +
     &            ame**2*amu**2*4D0 + ame**2*p3p4*4D0 +
     &            p1p2*(p4q + amu**2*4D0 + p3p4*4D0)) -
     &         amu**2*p1p2*p2p3*6D0 - amu**2*p1p2*p2p4*6D0))*
     &    1.d0)/
     &  (1.D0*kp2*p1q*(amu**2 + p3p4)*p3q*
     &    (amu**2 + p3p4 + p3q + p4q)*
     &    (amu**2 + p3p4 - p2p3*1D0 - p2p4*1D0))
