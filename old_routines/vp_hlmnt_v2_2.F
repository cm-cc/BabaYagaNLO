**********************************************


ctt
      subroutine vphlmntv2_original(energy,
     & vprehadsp,vprehadtm,vpimhad,vprelepsp,vpreleptm,vpimlep,
     & vpretopsp,vpretoptm,nrflag)
      implicit NONE
      real*8 w_input, a_sp_out, da_sp_out, a_tm_out, da_tm_out,
     &       r_out, dr_out, s,
     &       vprehadsp, vprehadtm, vpimhad,
     &       vprelepsp, vpreleptm, vpimlep,
     &       vpretopsp, vpretoptm, alpha, energy, pi,
     &       alf_lep, R_lepton, alf_top
      integer nrflag, gen_lep
      parameter (pi=3.141592653589793238d0,
     &           alpha=1.d0/137.035999710d0)
      external alf_lep, R_lepton, alf_top
c
      w_input=energy
c
      if (nrflag.ne.0.and.nrflag.ne.1) then
         write(*,*) 'Input for flag NRFLAG not set correctly. STOP.'
         stop
      endif
c
c Time- and space-like \Delta\alpha_{had}^{(5)} = Re\Pi_{had}^{(5)}
      if (nrflag.eq.0) call d_alpha_nores
     &       ( w_input, a_sp_out, da_sp_out, a_tm_out, da_tm_out )
      if (nrflag.eq.1) call d_alpha_reso
     &       ( w_input, a_sp_out, da_sp_out, a_tm_out, da_tm_out )
      vprehadsp=alpha*a_sp_out
      vprehadtm=alpha*a_tm_out
c
c Routines for imaginary parts give R_had and R_lep.
c Our normalisation for the VP includes the factor -e^2,
c  hence Im\Pi =- 4\pi\alpha/(12\pi) R.
c
c Im\Pi_{had}^{(5)}
      if (nrflag.eq.0) call r_intpl_nores( w_input, r_out, dr_out )
      if (nrflag.eq.1) call r_intpl_reso( w_input, r_out, dr_out )
      vpimhad=-alpha/3.d0*r_out
c
      s=energy**2
c Time-like \Delta\alpha_{lep}^{(5)} = Re\Pi_{lep}^{(5)}
      vpreleptm=alf_lep(1,s)+alf_lep(2,s)+alf_lep(3,s)
c Im\Pi_{lep}^{(5)}
      vpimlep=-alpha/3.d0*R_lepton(s)
c Time-like \Delta\alpha_{top} = Re\Pi_{top}
      vpretoptm=alf_top(s)
c
      s=-energy**2
c Space-like \Delta\alpha_{lep}^{(5)} = Re\Pi_{lep}^{(5)}
      vprelepsp=alf_lep(1,s)+alf_lep(2,s)+alf_lep(3,s)
c Space-like \Delta\alpha_{top} = Re\Pi_{top}
      vpretopsp=alf_top(s)
c
      return
c
      end

