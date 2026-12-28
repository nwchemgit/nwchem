      subroutine ccsd_qr_beta(rtdb,d_a0,d_b0,d_f1,d_v2,d_d1,
     1           d_t1,d_t2,d_y1,d_y2,d_yr1,d_yr2,d_tr1,d_tr2,
     2           k_a0_offset,k_b0_offset,
     3           k_f1_offset,k_v2_offset,k_d1_offset,
     4           k_t1_offset,k_t2_offset,k_y1_offset,k_y2_offset,
     5           k_tr1_offset,k_tr2_offset,k_yr1_offset,k_yr2_offset,
     6           size_tr1,size_tr2,size_yr1,size_yr2)
      implicit none
#include "rtdb.fh"
#include "global.fh"
#include "mafdecls.fh"
#include "util.fh"
#include "errquit.fh"
#include "stdio.fh"
#include "tce.fh"
#include "tce_main.fh"
#include "tce_prop.fh"
#include "tce_restart.fh"
c
c     CCSD quadratic response beta(-(w1+w2);w1,w2) for the frequency
c     pairs (betaw1(i),betaw2(i)) set in tce_init from tce:shgfreq,
c     tce:eopefreq and tce:orfreq (or from tce:afreq and tce:bfreq).  The first-order amplitudes T(1) and
c     Lambda(1) of every perturbation are needed at its own frequency:
c     -(w1+w2), w1 and w2 and, for the symmetrization C(+-w), at the
c     negatives of these.  They are solved here, once per distinct
c     frequency, and kept in d_tw1,d_tw2 (T) and d_yw1,d_yw2 (Lambda).
c
      integer rtdb
      integer i,axis,ifr,ipair,npair
      integer irrep_g
      parameter (irrep_g=0)
      integer maxf
      parameter (maxf=6)
      integer d_a0,d_b0,d_f1,d_v2,d_d1(3)
      integer d_t1,d_t2,d_y1,d_y2
      integer d_tr1(*),d_tr2(*),d_yr1(*),d_yr2(*)
      integer k_a0_offset,k_b0_offset
      integer k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset,k_y1_offset,k_y2_offset
      integer k_tr1_offset(3),k_tr2_offset(3)
      integer k_yr1_offset(3),k_yr2_offset(3)
      integer size_tr1(3),size_tr2(3),size_yr1(3),size_yr2(3)
      integer d_tw1(9,maxf),d_tw2(9,maxf)
      integer d_yw1(6,maxf),d_yw2(6,maxf)
      integer d_ta1(9),d_ta2(9),d_ya1(6),d_ya2(6)
      integer nf,iA,iB,iC,iAm,iBm,iCm,islot
      double precision fr(maxf)
      double precision w1,w2,ws,omega
      integer sym_abelian_axis
      external sym_abelian_axis
      logical nodezero,guess
      character*4 irrepname
      character*3 axisname(3)  ! Axis
      data axisname/'X','Y','Z'/
      character*8 tw1stub,tw2stub,yw1stub,yw2stub
      character*255 filename
c
      nodezero=(ga_nodeid().eq.0)
c
#ifdef DEBUG_PRINT
      if (nodezero) write(6,*) 'top of ccsd_qr_beta'
      call util_flush(6)
#endif
c
      if (skip_tr) call errquit(
     1   'ccsd_qr_beta: skip_tr is not supported',0,INPUT_ERR)
c
      npair = nbetapair
c
      do ipair=1,npair
        w1 = betaw1(ipair)
        w2 = betaw2(ipair)
        ws = w1 + w2
c
c       distinct frequencies needed: -ws, w1, w2 and their negatives
c
        nf = 0
        call ccsd_qr_addfreq(fr,maxf,nf,-ws,iA)
        call ccsd_qr_addfreq(fr,maxf,nf,w1,iB)
        call ccsd_qr_addfreq(fr,maxf,nf,w2,iC)
        call ccsd_qr_addfreq(fr,maxf,nf,ws,iAm)
        call ccsd_qr_addfreq(fr,maxf,nf,-w1,iBm)
        call ccsd_qr_addfreq(fr,maxf,nf,-w2,iCm)
c
        if (nodezero) write(LuOut,9702) w1,w2,-ws
c
        do ifr=1,nf
          omega = fr(ifr)
          do axis = 1, 3
            if (respaxis(axis)) then
              irrep_d=sym_abelian_axis(geom,axis)
              call sym_irrepname(geom,irrep_d+1,irrepname)
              if (nodezero.and.util_print('mod1',print_default)) then
                write(LuOut,*)
                write(LuOut,9440) axisname(axis),irrepname
              endif
              irrep_o=irrep_d
              irrep_x=irrep_d
c
              write(tw1stub,9800) 'q1',axis,ifr
              write(tw2stub,9800) 'q2',axis,ifr
              write(yw1stub,9800) 'l1',axis,ifr
              write(yw2stub,9800) 'l2',axis,ifr
              irrep_y=irrep_d
              call tce_filename(tw1stub,filename)
              call createfile(filename,d_tw1(axis,ifr),size_tr1(axis))
              call tce_zero(d_tw1(axis,ifr),size_tr1(axis))
              call tce_filename(tw2stub,filename)
              call createfile(filename,d_tw2(axis,ifr),size_tr2(axis))
              call tce_zero(d_tw2(axis,ifr),size_tr2(axis))
              call tce_filename(yw1stub,filename)
              call createfile(filename,d_yw1(axis,ifr),size_yr1(axis))
              call tce_zero(d_yw1(axis,ifr),size_yr1(axis))
              call tce_filename(yw2stub,filename)
              call createfile(filename,d_yw2(axis,ifr),size_yr2(axis))
              call tce_zero(d_yw2(axis,ifr),size_yr2(axis))
c
c             first-order T amplitudes at this frequency
c
              if (nodezero) write(LuOut,9431) omega
c             The CCSD-LR step keeps its converged T(1) for every
c             frequency of the omega vector (slots 6*(k-1)+axis for
c             +omega and 6*(k-1)+3+axis for -omega); copy them instead
c             of solving again.
c
              islot = 0
              do i = 1, anumfreq
                if (abs(omega-afreq(i)).lt.1.0d-12) then
                  islot = 6*(i-1)+axis
                elseif ((afreq(i).ne.0.0d0).and.
     1                  (abs(omega+afreq(i)).lt.1.0d-12)) then
                  islot = 6*(i-1)+3+axis
                endif
              enddo
              if (lineresp.and.(islot.gt.0)) then
                if (nodezero) write(LuOut,9432)
                call copyfile(d_tr1(islot),d_tw1(axis,ifr),
     1               size_tr1(axis))
                call copyfile(d_tr2(islot),d_tw2(axis,ifr),
     2               size_tr2(axis))
              else
                call ccsd_lr_guess(d_f1,d_v2,d_d1,d_t1,d_t2,
     1             d_tw1(1,ifr),d_tw2(1,ifr),
     2             k_f1_offset,k_v2_offset,k_d1_offset,
     3             k_t1_offset,k_t2_offset,k_tr1_offset,k_tr2_offset,
     4             size_tr1,size_tr2,axis,0)
                call ccsd_lr_iter(axis,0,omega,
     1             d_f1,d_v2,d_d1,d_t1,d_t2,d_tw1(1,ifr),d_tw2(1,ifr),
     2             k_f1_offset,k_v2_offset,k_d1_offset,
     3             k_t1_offset,k_t2_offset,k_tr1_offset,k_tr2_offset,
     4             size_tr1,size_tr2)
              endif
c
c             first-order Lambda amplitudes at this frequency
c
              irrep_o=irrep_d
              irrep_x=irrep_d
              guess = .true.
              call ccsd_qr_iter(guess,axis,0,omega,
     1             d_f1,d_v2,d_d1,d_t1,d_t2,d_y1,d_y2,
     2             d_tw1(1,ifr),d_tw2(1,ifr),
     3             d_yw1(1,ifr),d_yw2(1,ifr),
     4             k_f1_offset,k_v2_offset,
     5             k_d1_offset,k_t1_offset,k_t2_offset,
     6             k_y1_offset,k_y2_offset,k_tr1_offset,k_tr2_offset,
     7             k_yr1_offset,k_yr2_offset,size_yr1,size_yr2)
            endif ! respaxis(axis)
          enddo ! axis loop
        enddo ! frequency loop
c
c       polarizability at w2, from the same amplitudes
c
        do axis = 1, 3
          d_ta1(axis)   = d_tw1(axis,iC)
          d_ta2(axis)   = d_tw2(axis,iC)
          d_ta1(axis+3) = d_tw1(axis,iCm)
          d_ta2(axis+3) = d_tw2(axis,iCm)
          d_ya1(axis)   = d_yw1(axis,iC)
          d_ya2(axis)   = d_yw2(axis,iC)
          d_ya1(axis+3) = d_yw1(axis,iCm)
          d_ya2(axis+3) = d_yw2(axis,iCm)
        enddo
#ifdef DEBUG_PRINT
        if (nodezero) write(6,*) 'calling ccsd_qr_alpha_eval'
        call util_flush(6)
#endif
        call ccsd_qr_alpha_eval(w2,d_a0,d_f1,d_v2,d_d1,
     1       d_t1,d_t2,d_y1,d_y2,d_ta1,d_ta2,d_ya1,d_ya2,
     2       k_a0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     4       k_t1_offset,k_t2_offset,k_y1_offset,k_y2_offset,
     5       k_tr1_offset,k_tr2_offset,k_yr1_offset,k_yr2_offset)
c
#ifdef DEBUG_PRINT
        if (nodezero) write(6,*) 'calling ccsd_qr_beta_eval'
        call util_flush(6)
#endif
c
        if (nopolar) then
          if (nodezero) write(LuOut,9701)
        else
          call ccsd_qr_beta_eval(w1,w2,iA,iB,iC,iAm,iBm,iCm,maxf,
     1         d_b0,d_f1,d_v2,d_d1,
     2         d_t1,d_t2,d_y1,d_y2,d_tw1,d_tw2,d_yw1,d_yw2,
     3         k_b0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     4         k_t1_offset,k_t2_offset,k_y1_offset,k_y2_offset,
     5         k_tr1_offset,k_tr2_offset,k_yr1_offset,k_yr2_offset)
        endif
c
c       free the amplitudes of this frequency pair
c
        do ifr=nf,1,-1
          do axis = 3, 1, -1
            if (respaxis(axis)) then
              call deletefile(d_yw2(axis,ifr))
              call deletefile(d_yw1(axis,ifr))
              call deletefile(d_tw2(axis,ifr))
              call deletefile(d_tw1(axis,ifr))
            endif
          enddo
        enddo
c
      enddo ! frequency pair loop
c
 9431 format(/,1x,'Frequency = ',f15.7,' / au')
 9432 format(1x,'Reusing converged CCSD-LR T(1) amplitudes')
 9440 format(1x,A3,' axis ( ',A4,'symmetry)')
 9701 format(1x,'Skipping evaluation of hyperpolarizability by request')
 9702 format(/,1x,'CCSD quadratic response: omega1 = ',f12.7,
     1         ', omega2 = ',f12.7,', -omega_sigma = ',f12.7)
 9800 format(A2,i1,'_',i1,'  ')
      return
      end
c
c
      subroutine ccsd_qr_addfreq(fr,maxf,nf,w,idx)
      implicit none
#include "errquit.fh"
      integer maxf,nf,idx,i
      double precision fr(maxf),w
      double precision tol
      parameter (tol=1.0d-12)
      do i=1,nf
        if (dabs(fr(i)-w).lt.tol) then
          idx = i
          return
        endif
      enddo
      if (nf.ge.maxf) call errquit('ccsd_qr_addfreq: too many',nf,
     1   UNKNOWN_ERR)
      nf = nf + 1
      fr(nf) = w
      idx = nf
      return
      end


      subroutine ccsd_qr_iter(guess,axis,dynaxis,omega,
     1           d_f1,d_v2,d_d1,d_t1,d_t2,d_y1,d_y2,
     2           d_tr1,d_tr2,d_yr1,d_yr2,
     3           k_f1_offset,k_v2_offset,k_d1_offset,
     4           k_t1_offset,k_t2_offset,k_y1_offset,k_y2_offset,
     5           k_tr1_offset,k_tr2_offset,k_yr1_offset,k_yr2_offset,
     6           size_yr1,size_yr2)
      implicit none
#include "global.fh"
#include "mafdecls.fh"
#include "util.fh"
#include "errquit.fh"
#include "stdio.fh"
#include "tce.fh"
#include "tce_main.fh"
c#include "tce_diis.fh"
#include "tce_prop.fh"
#include "tce_restart.fh"
c
      integer i,j,dummy,axis,dynaxis,iter
      integer irrep_g
      parameter (irrep_g=0)
      integer d_f1,d_v2,d_d1(3)
      integer d_t1,d_t2,d_y1,d_y2,d_b1(3),d_b2(3)
      integer d_tr1(*),d_tr2(*),d_yr1(6),d_yr2(6)
      integer d_yrr1(3),d_yrr2(3)
      integer k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset
      integer k_y1_offset,k_y2_offset
      integer k_tr1_offset(3),k_tr2_offset(3)
      integer k_yr1_offset(3),k_yr2_offset(3)
      integer size_yr1(3),size_yr2(3)
      integer sym_abelian_axis
      external sym_abelian_axis
      double precision omega
      double precision cpu, wall
      double precision residual
      double precision rr1            ! Residual tr1
      double precision rr2            ! Residual tr2
      double precision ddotfile
      external ddotfile
      logical nodezero,guess
      character*4 irrepname
      character*255 filename
      integer dc1
      character*5 yrr1filename(3) ! File name stub
      data yrr1filename/'yrr1x','yrr1y','yrr1z'/
      character*5 yrr2filename(3) ! File name stub
      data yrr2filename/'yrr2x','yrr2y','yrr2z'/
      character*3 b1filename(3) ! File name stub
      data b1filename/'b1x','b1y','b1z'/
      character*3 b2filename(3) ! File name stub
      data b2filename/'b2x','b2y','b2z'/
c
      nodezero=(ga_nodeid().eq.0)
c
c     form and store constant RHS of linear equations
c
      if (nodezero) write(LuOut,9120) 'Forming RHS'
      cpu=-util_cpusec()
      wall=-util_wallsec()
c
      call tce_filename(b1filename(axis),filename)
      call createfile(filename,d_b1(axis),size_yr1(axis))
      call tce_zero(d_b1(axis),size_yr1(axis))
c
      call tce_filename(b2filename(axis),filename)
      call createfile(filename,d_b2(axis),size_yr2(axis))
      call tce_zero(d_b2(axis),size_yr2(axis))
c
      if (save_lr(1)) then
        if(nodezero) then
          write(LuOut,*) 'Saving QR-B1 now...'
        endif
        call yr1_restart_save(d_b1(axis),k_yr1_offset(axis),
     1       size_yr1(axis),axis,handle_qb1(axis),irrep_d)
      endif
      if (save_lr(2)) then
        if(nodezero) then
          write(LuOut,*) 'Saving QR-B2 now...'
        endif
        call yr2_restart_save(d_b2(axis),k_yr2_offset(axis),
     1       size_yr2(axis),axis,handle_qb2(axis),irrep_d)
      endif
c
      irrep_y=irrep_g ! using Lambda(0) amplitudes
      call ccsd_y_o1(d_b1(axis),d_d1(axis),d_t1,d_t2,
     1     d_y1,d_y2,k_yr1_offset(axis),
     2     k_d1_offset(axis),k_t1_offset,k_t2_offset,
     3     k_y1_offset,k_y2_offset)
      call ccsd_y_tr1(d_f1,d_b1(axis),d_t1,d_t2,d_v2,
     1     d_tr1(axis+dynaxis),d_tr2(axis+dynaxis),d_y1,
     2     d_y2,k_f1_offset,k_yr1_offset(axis),
     3     k_t1_offset,k_t2_offset,k_v2_offset,
     4     k_tr1_offset(axis),k_tr2_offset(axis),
     5     k_y1_offset,k_y2_offset)
      call ccsd_y_o2(d_b2(axis),d_d1(axis),d_t1,
     1     d_y1,d_y2,k_yr2_offset(axis),
     2     k_d1_offset(axis),k_t1_offset,
     3     k_y1_offset,k_y2_offset)
      call ccsd_y_tr2(d_f1,d_b2(axis),d_t1,d_v2,
     1     d_tr1(axis+dynaxis),d_tr2(axis+dynaxis),d_y1,
     2     d_y2,k_f1_offset,k_yr2_offset(axis),
     3     k_t1_offset,k_v2_offset,
     4     k_tr1_offset(axis),k_tr2_offset(axis),
     5     k_y1_offset,k_y2_offset)
c
      call reconcilefile(d_b1(axis),size_yr1(axis))
      call reconcilefile(d_b2(axis),size_yr2(axis))
c
c     The Lambda(1) equations are the derivative of the CCSD Lambda(0)
c     equations with respect to the T amplitudes, and the Lambda(0)
c     equations were simplified by dropping terms proportional to the
c     singles residual of T.  That residual vanishes for the unperturbed
c     amplitudes and, in a static field, for the first-order response, so
c     ccsd_y_tr1 is complete at omega=0.  At omega.ne.0 the first-order
c     residual is (A-omega)X + xi = 0, i.e. the singles residual
c     derivative is omega*X1, which leaves the term
c         -omega * sum_{jb} Lambda0(ij,ab) X1(jb)
c     in the singles right-hand side (Lambda0 doubles contracted with the
c     first-order singles).  Without it the multipliers, and hence
c     beta(omega), are in error at O(omega**2).
c
      if (omega.ne.0.0d0) then
        call tce_filename('lamc1',filename)
        call createfile(filename,dc1,size_yr1(axis))
        call tce_zero(dc1,size_yr1(axis))
        call ccsd_qr_ly2x1(d_y2,k_y2_offset,d_tr1(axis+dynaxis),
     1       k_tr1_offset(axis),dc1,k_yr1_offset(axis),irrep_d)
        call reconcilefile(dc1,size_yr1(axis))
        call daxpyfile(1,-omega,dc1,d_b1(axis),size_yr1(axis))
        call deletefile(dc1)
      endif
c
      if (guess) then
        if (nodezero) write(6,9121) 'Initial guess y = b/Adiag'
c
        call tce_zero(d_yr1(axis),size_yr1(axis))
        call tce_zero(d_yr2(axis),size_yr2(axis))
c
        irrep_y = irrep_d
        call tce_jacobi_lr1(d_b1(axis),d_yr1(axis),k_yr1_offset(axis),
     1                      0.0d0,0.0d0)
        call tce_jacobi_lr2(d_b2(axis),d_yr2(axis),k_yr2_offset(axis),
     1                      0.0d0,0.0d0)
      endif
c
      cpu=cpu+util_cpusec()
      wall=wall+util_wallsec()
      if (nodezero) write(LuOut,9020) cpu,wall
c
      call tce_diis_init()
      do iter=1,maxiter
        cpu=-util_cpusec()
        wall=-util_wallsec()
        if (nodezero.and.(iter.eq.1)) write(LuOut,9400) "CCSD-YR"
c
        call tce_filename(yrr1filename(axis),filename)
        call createfile(filename,d_yrr1(axis),size_yr1(axis))
        call copyfile(d_b1(axis),d_yrr1(axis),size_yr1(axis))
        call daxpyfile(1,omega,d_yr1(axis+dynaxis),
     1       d_yrr1(axis),size_yr1(axis))
c
        irrep_y=irrep_d ! using Lambda(1) amplitudes
        call eomccsd_y1(d_f1,d_yrr1(axis),d_t1,d_t2,d_v2,
     1       d_yr1(axis+dynaxis),d_yr2(axis+dynaxis),k_f1_offset,
     2       k_yr1_offset(axis),k_t1_offset,k_t2_offset,
     3       k_v2_offset,k_yr1_offset(axis),k_yr2_offset(axis))
c
        call tce_filename(yrr2filename(axis),filename)
        call createfile(filename,d_yrr2(axis),size_yr2(axis))
        call copyfile(d_b2(axis),d_yrr2(axis),size_yr2(axis))
        call daxpyfile(1,omega,d_yr2(axis+dynaxis),
     1       d_yrr2(axis),size_yr2(axis))
c
        irrep_y=irrep_d ! using Lambda(1) amplitudes
        call eomccsd_y2(d_f1,d_yrr2(axis),d_t1,d_t2,d_v2,
     1       d_yr1(axis+dynaxis),d_yr2(axis+dynaxis),k_f1_offset,
     2       k_yr2_offset(axis),k_t1_offset,k_t2_offset,
     3       k_v2_offset,k_yr1_offset(axis),k_yr2_offset(axis))
c
        call reconcilefile(d_yrr1(axis),size_yr1(axis))
        call reconcilefile(d_yrr2(axis),size_yr2(axis))
c
        rr1 = ddotfile(d_yrr1(axis),d_yrr1(axis),size_yr1(axis))
        rr2 = ddotfile(d_yrr2(axis),d_yrr2(axis),size_yr2(axis))
c
        residual = dsqrt(max(rr1,rr2))
        cpu=cpu+util_cpusec()
        wall=wall+util_wallsec()
        if (nodezero) write(LuOut,9420) iter,residual,cpu,wall
        if (residual .lt. thresh) then
          if (nodezero) then
            write(LuOut,9410)
          endif
          if (ampnorms) then
            rr1 = ddotfile(d_yr1(axis+dynaxis),d_yr1(axis+dynaxis),
     1                     size_yr1(axis))
            rr2 = ddotfile(d_yr2(axis+dynaxis),d_yr2(axis+dynaxis),
     1                     size_yr2(axis))
            if (nodezero) then
              write(LuOut,9082) "Lambda(1) singles",rr1
              write(LuOut,9082) "Lambda(1) doubles",rr2
            endif
          endif
c
          call deletefile(d_yrr2(axis))
          call deletefile(d_yrr1(axis))
          call tce_diis_tidy()
          if (save_lr(1)) then
            if(nodezero) then
              write(LuOut,*) 'Saving L1(1) now...'
            endif
            call yr1_restart_save(d_yr1(axis),k_yr1_offset(axis),
     1           size_yr1(axis),axis,handle_yr1(axis),irrep_d)
          endif
          if (save_lr(2)) then
            if(nodezero) then
              write(LuOut,*) 'Saving L2(1) now...'
            endif
            call yr2_restart_save(d_yr2(axis),k_yr2_offset(axis),
     1           size_yr2(axis),axis,handle_yr2(axis),irrep_d)
          endif
          call deletefile(d_b2(axis))
          call deletefile(d_b1(axis))
          return
        endif
        if (save_lr(1).and.(mod(iter,save_interval).eq.0)) then
          if(nodezero) then
            write(LuOut,*) 'Saving L1(1) now...'
          endif
          call yr1_restart_save(d_yr1(axis),k_yr1_offset(axis),
     1         size_yr1(axis),axis,handle_yr1(axis),irrep_d)
        endif
        if (save_lr(2).and.(mod(iter,save_interval).eq.0)) then
          if(nodezero) then
            write(LuOut,*) 'Saving L2(1) now...'
          endif
          call yr2_restart_save(d_yr2(axis),k_yr2_offset(axis),
     1   size_yr2(axis),axis,handle_yr2(axis),irrep_d)
        endif
c        write(LuOut,*) "before tce_diis2"
        irrep_y=irrep_d
        call tce_diis2(.true.,iter,.true.,.true.,.false.,.false.,
     1       d_yrr1(axis),d_yr1(axis+dynaxis),k_yr1_offset(axis),
     2       size_yr1(axis),
     3       d_yrr2(axis),d_yr2(axis+dynaxis),k_yr2_offset(axis),
     4       size_yr2(axis),
     5       dummy,dummy,dummy,dummy,
     6       dummy,dummy,dummy,dummy,omega)
c       write(LuOut,*) "after tce_diis2"
        call deletefile(d_yrr2(axis))
        call deletefile(d_yrr1(axis))
        if (nodezero) call util_flush(LuOut)
      enddo ! iter loop
      call deletefile(d_b2(axis))
      call deletefile(d_b1(axis))
      call errquit('ccsd_qr_iter: maxiter exceeded',iter,CALC_ERR)
c
 9020 format(1x,'Cpu & wall time / sec',2f15.1)
 9082 format(1x,'amplitude norm of ',A9,' = ',f25.15)
 9100 format(1x,i4,2f18.13,2f8.1)
 9120 format(1x,A)
 9121 format(1x,A)
 9122 format(1x,A,i4)
 9400 format(/,1x,A,' iterations',/,
     1  1x,'---------------------------------------------',/
     2  1x,'Iter          Residuum            Cpu    Wall',/
     3  1x,'---------------------------------------------')
 9410 format(
     1  1x,'---------------------------------------------',/
     2  1x,'Iterations converged')
 9420 format(1x,i4,f25.13,2f8.1)
 9431 format(/,1x,'Frequency = ',f15.7,' / au')
 9440 format(1x,A3,' axis ( ',A4,'symmetry)')
      return
      end


      subroutine ccsd_qr_alpha_eval(omega,d_a0,d_f1,d_v2,d_d1,
     1           d_t1,d_t2,d_y1,d_y2,d_tr1,d_tr2,d_yr1,d_yr2,
     2           k_a0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     3           k_t1_offset,k_t2_offset,k_y1_offset,k_y2_offset,
     4           k_tr1_offset,k_tr2_offset,k_yr1_offset,k_yr2_offset)
      implicit none
#include "global.fh"
#include "mafdecls.fh"
#include "util.fh"
#include "errquit.fh"
#include "stdio.fh"
#include "tce.fh"
#include "tce_main.fh"
#include "tce_prop.fh"
c
      integer i,j,dummy,axis,axisA,axisB
      integer irrep_g
      parameter (irrep_g=0)
      integer d_a0,d_f1,d_v2,d_d1(3)
      integer d_t1,d_t2,d_y1,d_y2
      integer k_a0_offset
      integer k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset,k_y1_offset,k_y2_offset
      integer d_tr1(*),d_tr2(*),d_yr1(6),d_yr2(6)
      integer k_tr1_offset(3),k_tr2_offset(3)
      integer k_yr1_offset(3),k_yr2_offset(3)
      integer sym_abelian_axis
      external sym_abelian_axis
      double precision omega
      double precision cpu, wall
      double precision residual
      double precision alpha1,alpha2,alpha3,alpha4
      double precision au2ang   ! Conversion factor from bohr to Angstrom
      double precision au2ang3  ! Conversion factor from bohr^3 to Angstrom^3
      double precision auXnm    ! Conversion factor from a.u. (frequency) to nm (wavelength)
      double precision alpha(3,3)       ! Dipole polarizability tensor
      double precision alphacopy(3,3)   ! Dipole polarizability tensor copy
      double precision alphaiso         ! Isotropic dipole polarizability
      double precision alphaani         ! Anisotropic dipole polarizability
      double precision alphaevr(3)      ! Dipole polarizability tensor eigenvalues (real)
      double precision alphaevi(3)      ! Dipole polarizability tensor eigenvalues (imag)
      double precision aeigvec(3,3)     ! dummy dgeev eigenvectors
      double precision ddotfile
      external ddotfile
      parameter (auXnm=45.563353d0)
      parameter (au2ang=5.29177249d-01)
      parameter (au2ang3=au2ang*au2ang*au2ang)
      logical nodezero
      character*4 irrepname
      character*3 axisname(3)  ! Axis
      data axisname/'X','Y','Z'/
      character*255 filename
c
      nodezero=(ga_nodeid().eq.0)
c
#ifdef DEBUG_PRINT
      if (nodezero) write(6,*) 'top of ccsd_qr_alpha_eval'
      call util_flush(6)
#endif
c
c CCSD-QR evaluation step
c
      cpu=-util_cpusec()
      wall=-util_wallsec()
      do axisA = 1, 3
        irrep_a=sym_abelian_axis(geom,axisA)
        do axisB = 1, axisA
          irrep_b=sym_abelian_axis(geom,axisB)
          alpha(axisA,axisB)=0.0d0
          if ( respaxis(axisA).and.respaxis(axisB) ) then
c
#ifdef DEBUG_PRINT
            if (nodezero) then
              write(LuOut,*) "axisA = ",axisA
              write(LuOut,*) "axisB = ",axisB
              call util_flush(6)
            endif
#endif
c
            alpha1=0.0d0
            alpha2=0.0d0
            alpha3=0.0d0
            alpha4=0.0d0
            call tce_filename('a0',filename)
            call createfile(filename,d_a0,1)
            call tce_zero(d_a0,1)
c
            irrep_y=irrep_g
            irrep_d=irrep_a
            irrep_tr=irrep_b
c
            call alpha_1(d_d1(axisA),d_a0,d_t1,d_t2,
     1           d_tr1(axisB),d_tr2(axisB),
     2           d_y1,d_y2,k_d1_offset(axisA),k_a0_offset,
     4           k_t1_offset,k_t2_offset,k_tr1_offset(axisB),
     5           k_tr2_offset(axisB),k_y1_offset,k_y2_offset)
            call reconcilefile(d_a0,1)
            call get_block(d_a0,alpha1,1,0)
            call tce_zero(d_a0,1)
c
            if (omega.eq.0.0d0) then
              alpha2=alpha1
            else
              call alpha_1(d_d1(axisA),d_a0,d_t1,d_t2,
     1             d_tr1(axisB+3),d_tr2(axisB+3),
     2             d_y1,d_y2,k_d1_offset(axisA),k_a0_offset,
     4             k_t1_offset,k_t2_offset,k_tr1_offset(axisB),
     5             k_tr2_offset(axisB),k_y1_offset,k_y2_offset)
              call reconcilefile(d_a0,1)
              call get_block(d_a0,alpha2,1,0)
              call tce_zero(d_a0,1)
            endif
c
            irrep_o=irrep_a
            irrep_y=irrep_b
c
            call alpha_2_yr(d_a0,d_d1(axisA),d_t1,d_t2,
     1           d_yr1(axisB),d_yr2(axisB),
     2           k_a0_offset,k_d1_offset(axisA),k_t1_offset,
     3           k_t2_offset,k_yr1_offset(axisB),k_yr2_offset(axisB))
            call reconcilefile(d_a0,1)
            call get_block(d_a0,alpha3,1,0)
            call tce_zero(d_a0,1)
c
            if (omega.eq.0.0d0) then
              alpha4=alpha3
            else
              call alpha_2_yr(d_a0,d_d1(axisA),d_t1,d_t2,
     1             d_yr1(axisB+3),d_yr2(axisB+3),
     2             k_a0_offset,k_d1_offset(axisA),k_t1_offset,
     3             k_t2_offset,k_yr1_offset(axisB),k_yr2_offset(axisB))
              call reconcilefile(d_a0,1)
              call get_block(d_a0,alpha4,1,0)
              call tce_zero(d_a0,1)
            endif
c
            alpha(axisA,axisB)=(-0.5d0)*(alpha1+alpha2+alpha3+alpha4)
            call deletefile(d_a0)
c
#ifdef DEBUG_PRINT
            if (nodezero) then
              write(LuOut,*) "alpha1 = ",alpha1
              write(LuOut,*) "alpha2 = ",alpha2
              write(LuOut,*) "alpha3 = ",alpha3
              write(LuOut,*) "alpha4 = ",alpha4
              write(LuOut,*) "alpha(axisA,axisB) = ",alpha(axisA,axisB)
              call util_flush(LuOut)
            endif
#endif
c
          endif ! respaxis(axisA,axisB)
        enddo ! axisB loop
      enddo ! axisA loop
      cpu=cpu+util_cpusec()
      wall=wall+util_wallsec()
c
      do i = 1, 3
        do j = 1, i
          alphacopy(i,j)=alpha(i,j)
          alphacopy(j,i)=alpha(i,j)
        enddo
      enddo
c
      call hnd_diag(alphacopy,alphaevr,3,.false.,.false.)
c
      alphaiso = (alphaevr(1)+alphaevr(2)+alphaevr(3))/3.0d0
      alphaani = (alphaevr(1)-alphaevr(2))*(alphaevr(1)-alphaevr(2))
     1         + (alphaevr(1)-alphaevr(3))*(alphaevr(1)-alphaevr(3))
     2         + (alphaevr(2)-alphaevr(3))*(alphaevr(2)-alphaevr(3))
      alphaani = dsqrt(0.5d0*alphaani)
c
      if ((.not.(respaxis(1).and.respaxis(2).and.respaxis(3)))
     1    .and.nodezero) write(LuOut,9911)
c
      if (omega.ne.0.0d0) then
        if (nodezero) write(LuOut,9434) "CCSD Lambda Response",
     1    omega,auXnm/omega,
     2    alpha(1,1),alpha(2,1),alpha(3,1),
     3    au2ang3*alpha(1,1),au2ang3*alpha(2,1),au2ang3*alpha(3,1),
     4    alpha(2,1),alpha(2,2),alpha(3,2),
     5    au2ang3*alpha(2,1),au2ang3*alpha(2,2),au2ang3*alpha(3,2),
     6    alpha(3,1),alpha(3,2),alpha(3,3),
     7    au2ang3*alpha(3,1),au2ang3*alpha(3,2),au2ang3*alpha(3,3),
     8    alphaevr(1),alphaevr(2),alphaevr(3),
     9    au2ang3*alphaevr(1),au2ang3*alphaevr(2),au2ang3*alphaevr(3),
     1    alphaiso,au2ang3*alphaiso,alphaani,au2ang3*alphaani
      else
        if (nodezero) write(LuOut,9435) "CCSD Lambda Response",
     1    omega,
     2    alpha(1,1),alpha(2,1),alpha(3,1),
     3    au2ang3*alpha(1,1),au2ang3*alpha(2,1),au2ang3*alpha(3,1),
     4    alpha(2,1),alpha(2,2),alpha(3,2),
     5    au2ang3*alpha(2,1),au2ang3*alpha(2,2),au2ang3*alpha(3,2),
     6    alpha(3,1),alpha(3,2),alpha(3,3),
     7    au2ang3*alpha(3,1),au2ang3*alpha(3,2),au2ang3*alpha(3,3),
     8    alphaevr(1),alphaevr(2),alphaevr(3),
     9    au2ang3*alphaevr(1),au2ang3*alphaevr(2),au2ang3*alphaevr(3),
     1    alphaiso,au2ang3*alphaiso,alphaani,au2ang3*alphaani
      endif
      if (nodezero) write(LuOut,9020) cpu, wall
      call util_flush(LuOut)
c
 9020 format(1x,'Cpu & wall time / sec',2f15.1)
 9082 format(1x,'amplitude norm of ',A9,' = ',f25.15)
 9100 format(1x,i4,2f18.13,2f8.1)
 9120 format(1x,A)
 9121 format(/,1x,A)
 9122 format(1x,A,i4)
 9420 format(1x,i4,f25.13,2f8.1)
 9431 format(/,1x,'Frequency = ',f15.7,' / au')
 9434 format(/,1x,A,' polarizability / au ',/
     1  1x,'Frequency  = ',f15.7,' / au',/
     1  1x,'Wavelength = ',f15.7,' / nm',/
     3  1x,'-----------------------------------------------'
     3    ,'--------|-----------------------------------------------',/
     2  1x,'                    atomic units (bohr^3)       '
     2    ,'       |                   angstroms^3           ',/
     2  1x,'                 X              Y              Z',
     2  1x,'      |             X              Y              Z',/
     3  1x,'-----------------------------------------------'
     3    ,'--------|-----------------------------------------------',/
     4  1x,'X      ',3f15.7,3x,'|',3f15.7,/
     5  1x,'Y      ',3f15.7,3x,'|',3f15.7,/
     6  1x,'Z      ',3f15.7,3x,'|',3f15.7,/
     3  1x,'-----------------------------------------------'
     3    ,'--------|-----------------------------------------------',/
     6  1x,'Eigs = ',3f15.7,3x,'|',3f15.7,/
     6  1x,'Isotropic   = ',8x,1f15.7,3x,15x,'|',15x,1f15.7,/
     6  1x,'Anisotropic = ',8x,1f15.7,3x,15x,'|',15x,1f15.7,/
     3  1x,'-----------------------------------------------'
     3    ,'--------|-----------------------------------------------')
 9435 format(/,1x,A,' polarizability / au ',/
     1  1x,'Frequency  = ',f15.7,' / au',/
     1  1x,'Wavelength =        Infinity / nm',/
     3  1x,'-----------------------------------------------'
     3    ,'--------|-----------------------------------------------',/
     2  1x,'                    atomic units (bohr^3)       '
     2    ,'       |                   angstroms^3           ',/
     2  1x,'                 X              Y              Z',
     2  1x,'      |             X              Y              Z',/
     3  1x,'-----------------------------------------------'
     3    ,'--------|-----------------------------------------------',/
     4  1x,'X      ',3f15.7,3x,'|',3f15.7,/
     5  1x,'Y      ',3f15.7,3x,'|',3f15.7,/
     6  1x,'Z      ',3f15.7,3x,'|',3f15.7,/
     3  1x,'-----------------------------------------------'
     3    ,'--------|-----------------------------------------------',/
     6  1x,'Eigs = ',3f15.7,3x,'|',3f15.7,/
     6  1x,'Isotropic   = ',8x,1f15.7,3x,15x,'|',15x,1f15.7,/
     6  1x,'Anisotropic = ',8x,1f15.7,3x,15x,'|',15x,1f15.7,/
     3  1x,'-----------------------------------------------'
     3    ,'--------|-----------------------------------------------')
 9911 format(/,1x,'Warning: you have not solved ',
     1            'the response equations for all axes.  ',
     2            'Please analyze the results carefully as ',
     3            'the average and anisotropic polarizabilities ',
     4            'are surely wrong.',/)
 9440 format(1x,A3,' axis ( ',A4,'symmetry)')
      return
      end


      subroutine ccsd_qr_beta_eval(w1,w2,iA,iB,iC,iAm,iBm,iCm,maxf,
     1           d_b0,d_f1,d_v2,d_d1,
     2           d_t1,d_t2,d_y1,d_y2,d_tw1,d_tw2,d_yw1,d_yw2,
     3           k_b0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     4           k_t1_offset,k_t2_offset,k_y1_offset,k_y2_offset,
     5           k_tr1_offset,k_tr2_offset,k_yr1_offset,k_yr2_offset)
      implicit none
#include "global.fh"
#include "mafdecls.fh"
#include "util.fh"
#include "errquit.fh"
#include "stdio.fh"
#include "tce.fh"
#include "tce_main.fh"
#include "tce_prop.fh"
c
c     beta(-(w1+w2);w1,w2) = -1/2 [ F(-ws,w1,w2) + F(ws,-w1,-w2) ]
c
c     where F(fA,fB,fC) for the index triple (a,b,c) is the third
c     derivative of the CC Lagrangian with T(1)/Lambda(1) amplitudes
c     at the frequency of their own perturbation:
c       F = beta_1(Ta,Tb,Tc)
c         + sum_cyclic  beta_2(d_X;T_Y,T_Z)
c         + sum_cyclic  beta_3(L_X;T_Y,T_Z)
c         + sum_perm    beta_4(L_X;d_Y;T_Z)
c     with a frequency index for each of the three perturbations.
c     For the static case both halves are identical.
c
      integer maxf
      integer iA,iB,iC,iAm,iBm,iCm
      integer i,j,axisA,axisB,axisC
      integer d_b0,d_f1,d_v2,d_d1(3)
      integer d_t1,d_t2,d_y1,d_y2
      integer d_tw1(9,maxf),d_tw2(9,maxf)
      integer d_yw1(6,maxf),d_yw2(6,maxf)
      integer k_b0_offset,k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset,k_y1_offset,k_y2_offset
      integer k_tr1_offset(3),k_tr2_offset(3)
      integer k_yr1_offset(3),k_yr2_offset(3)
      integer ifp(3),ifm(3),ifpl(3),ifml(3)
      double precision w1,w2
      double precision cpu, wall
      double precision beta(3,3,3)      ! Dipole hyperpolarizability tensor
      double precision fplus(3,3,3),fminus(3,3,3)
      logical nodezero,allzero
      character*3 axisname(3)  ! Axis
      data axisname/'X','Y','Z'/
c
      nodezero=(ga_nodeid().eq.0)
c
#ifdef DEBUG_PRINT
      if (nodezero) write(6,*) 'top of ccsd_qr_beta_eval'
      call util_flush(6)
#endif
c
      cpu=-util_cpusec()
      wall=-util_wallsec()
      allzero = ((w1.eq.0.0d0).and.(w2.eq.0.0d0))
c
      ifp(1) = iA
      ifp(2) = iB
      ifp(3) = iC
      ifpl(1) = iA
      ifpl(2) = iB
      ifpl(3) = iC
      call ccsd_qr_beta_F(ifp,ifpl,maxf,fplus,
     1     d_b0,d_f1,d_v2,d_d1,
     2     d_t1,d_t2,d_y1,d_y2,d_tw1,d_tw2,d_yw1,d_yw2,
     3     k_b0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     4     k_t1_offset,k_t2_offset,k_y1_offset,k_y2_offset,
     5     k_tr1_offset,k_tr2_offset,k_yr1_offset,k_yr2_offset)
      if (allzero) then
        do axisC = 1, 3
          do axisB = 1, 3
            do axisA = 1, 3
              beta(axisA,axisB,axisC) = -fplus(axisA,axisB,axisC)
            enddo
          enddo
        enddo
      else
        ifm(1) = iAm
        ifm(2) = iBm
        ifm(3) = iCm
        ifml(1) = iAm
        ifml(2) = iBm
        ifml(3) = iCm
        call ccsd_qr_beta_F(ifm,ifml,maxf,fminus,
     1       d_b0,d_f1,d_v2,d_d1,
     2       d_t1,d_t2,d_y1,d_y2,d_tw1,d_tw2,d_yw1,d_yw2,
     3       k_b0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     4       k_t1_offset,k_t2_offset,k_y1_offset,k_y2_offset,
     5       k_tr1_offset,k_tr2_offset,k_yr1_offset,k_yr2_offset)
        do axisC = 1, 3
          do axisB = 1, 3
            do axisA = 1, 3
              beta(axisA,axisB,axisC) = (-0.5d0)*
     1          (fplus(axisA,axisB,axisC)+fminus(axisA,axisB,axisC))
            enddo
          enddo
        enddo
      endif
c
      if (nodezero) then
        write(LuOut,*)
        write(LuOut,9120) "CCSD Quadratic Response"
        if (allzero) then
          write(LuOut,9504)
        else
          write(LuOut,9505) -(w1+w2),w1,w2
        endif
        write(LuOut,9502)
        do axisA = 1, 3
          do axisB = 1, 3
            do axisC = 1, 3
              if (dabs(beta(axisA,axisB,axisC)).gt.1.0d-6)
     1        write(LuOut,9503) axisname(axisA),axisname(axisB),
     2                          axisname(axisC),beta(axisA,axisB,axisC),
     3                          ' / au'
            enddo
          enddo
        enddo
        write(LuOut,9502)
      endif
      cpu=cpu+util_cpusec()
      wall=wall+util_wallsec()
      if (nodezero) write(LuOut,9020) cpu, wall
      call util_flush(LuOut)
c
 9020 format(1x,'Cpu & wall time / sec',2f15.1)
 9120 format(1x,A)
 9502 format(1x,'-----------------------------------------------')
 9503 format(1x,'beta(',a1,',',a1,',',a1,') = ',f18.9,a)
 9504 format(1x,'Static Hyperpolarizability')
 9505 format(1x,'Hyperpolarizability beta(',f10.7,';',f10.7,',',
     1  f10.7,')')
      return
      end
c
c
      subroutine ccsd_qr_beta_F(ifr,ifl,maxf,fval,
     1           d_b0,d_f1,d_v2,d_d1,
     2           d_t1,d_t2,d_y1,d_y2,d_tw1,d_tw2,d_yw1,d_yw2,
     3           k_b0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     4           k_t1_offset,k_t2_offset,k_y1_offset,k_y2_offset,
     5           k_tr1_offset,k_tr2_offset,k_yr1_offset,k_yr2_offset)
      implicit none
#include "global.fh"
#include "mafdecls.fh"
#include "util.fh"
#include "errquit.fh"
#include "stdio.fh"
#include "tce.fh"
#include "tce_main.fh"
#include "tce_prop.fh"
c
      integer maxf
      integer ifr(3),ifl(3)
      double precision fval(3,3,3)
      integer d_b0,d_f1,d_v2,d_d1(3)
      integer d_t1,d_t2,d_y1,d_y2
      integer d_tw1(9,maxf),d_tw2(9,maxf)
      integer d_yw1(6,maxf),d_yw2(6,maxf)
      integer k_b0_offset,k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset,k_y1_offset,k_y2_offset
      integer k_tr1_offset(3),k_tr2_offset(3)
      integer k_yr1_offset(3),k_yr2_offset(3)
      integer irrep_g
      parameter (irrep_g=0)
      integer ax(3),ir(3),p,X,Y,Z
      integer axisA,axisB,axisC
      integer perm(3,6)
      data perm/1,2,3, 2,3,1, 3,1,2, 1,3,2, 2,1,3, 3,2,1/
      integer sym_abelian_axis
      external sym_abelian_axis
      double precision v,total
      character*255 filename
c
      do axisC = 1, 3
        do axisB = 1, 3
          do axisA = 1, 3
            fval(axisA,axisB,axisC)=0.0d0
          enddo
        enddo
      enddo
c
      do axisA = 1, 3
        do axisB = 1, 3
          do axisC = 1, 3
            if ( ( respaxis(axisA).and.respaxis(axisB) )
     &                          .and.respaxis(axisC) ) then
              ax(1) = axisA
              ax(2) = axisB
              ax(3) = axisC
              do p = 1, 3
                ir(p) = sym_abelian_axis(geom,ax(p))
              enddo
              irrep_a = ir(1)
              irrep_b = ir(2)
              irrep_c = ir(3)
              total = 0.0d0
              call tce_filename('b0',filename)
              call createfile(filename,d_b0,1)
              call tce_zero(d_b0,1)
c
c             F t t t  (average over the 6 orderings of the amplitudes)
c
              do p = 1, 6
                X = perm(1,p)
                Y = perm(2,p)
                Z = perm(3,p)
                irrep_y=irrep_g
                irrep_tra=ir(X)
                irrep_trb=ir(Y)
                irrep_trc=ir(Z)
                call beta_1(d_b0,d_t1,
     1               d_tw1(ax(X),ifr(X)),d_tw2(ax(X),ifr(X)),
     2               d_tw1(ax(Y),ifr(Y)),d_tw2(ax(Y),ifr(Y)),
     3               d_tw1(ax(Z),ifr(Z)),d_tw2(ax(Z),ifr(Z)),
     4               d_v2,d_y1,d_y2,k_b0_offset,k_t1_offset,
     5               k_tr1_offset(ax(X)),k_tr2_offset(ax(X)),
     6               k_tr1_offset(ax(Y)),k_tr2_offset(ax(Y)),
     7               k_tr1_offset(ax(Z)),k_tr2_offset(ax(Z)),
     8               k_v2_offset,k_y1_offset,k_y2_offset)
                call reconcilefile(d_b0,1)
                call get_block(d_b0,v,1,0)
                call tce_zero(d_b0,1)
                total = total + v/6.0d0
              enddo
c
c             Lambda(0) [[d_X,T_Y],T_Z], cyclic
c
              do p = 1, 6
                X = perm(1,p)
                Y = perm(2,p)
                Z = perm(3,p)
                irrep_y=irrep_g
                irrep_d=ir(X)
                irrep_tra=ir(Y)
                irrep_trb=ir(Z)
                call beta_2(d_d1(ax(X)),d_b0,
     1               d_tw1(ax(Y),ifr(Y)),d_tw2(ax(Y),ifr(Y)),
     2               d_tw1(ax(Z),ifr(Z)),d_tw2(ax(Z),ifr(Z)),
     3               d_y1,d_y2,
     4               k_d1_offset(ax(X)),k_b0_offset,
     5               k_tr1_offset(ax(Y)),k_tr2_offset(ax(Y)),
     6               k_tr1_offset(ax(Z)),k_tr2_offset(ax(Z)),
     7               k_y1_offset,k_y2_offset)
                call reconcilefile(d_b0,1)
                call get_block(d_b0,v,1,0)
                call tce_zero(d_b0,1)
                total = total + 0.5d0*v
              enddo
c
c             Lambda(1)_X [[F,T_Y],T_Z], cyclic
c
              do p = 1, 6
                X = perm(1,p)
                Y = perm(2,p)
                Z = perm(3,p)
                irrep_y=ir(X)
                irrep_tra=ir(Y)
                irrep_trb=ir(Z)
                call beta_3(d_f1,d_b0,d_t1,d_t2,
     1               d_tw1(ax(Y),ifr(Y)),d_tw2(ax(Y),ifr(Y)),
     2               d_tw1(ax(Z),ifr(Z)),d_tw2(ax(Z),ifr(Z)),d_v2,
     3               d_yw1(ax(X),ifl(X)),d_yw2(ax(X),ifl(X)),
     4               k_f1_offset,k_b0_offset,k_t1_offset,k_t2_offset,
     5               k_tr1_offset(ax(Y)),k_tr2_offset(ax(Y)),
     6               k_tr1_offset(ax(Z)),k_tr2_offset(ax(Z)),
     7               k_v2_offset,
     8               k_yr1_offset(ax(X)),k_yr2_offset(ax(X)))
                call reconcilefile(d_b0,1)
                call get_block(d_b0,v,1,0)
                call tce_zero(d_b0,1)
                total = total + 0.5d0*v
              enddo
c
c             Lambda(1)_X [d_Y,T_Z], all permutations
c
              do p = 1, 6
                X = perm(1,p)
                Y = perm(2,p)
                Z = perm(3,p)
                irrep_y=ir(X)
                irrep_d=ir(Y)
                irrep_tr=ir(Z)
                call beta_4(d_d1(ax(Y)),d_b0,d_t1,d_t2,
     1               d_tw1(ax(Z),ifr(Z)),d_tw2(ax(Z),ifr(Z)),
     2               d_yw1(ax(X),ifl(X)),d_yw2(ax(X),ifl(X)),
     3               k_d1_offset(ax(Y)),k_b0_offset,
     4               k_t1_offset,k_t2_offset,
     5               k_tr1_offset(ax(Z)),k_tr2_offset(ax(Z)),
     6               k_yr1_offset(ax(X)),k_yr2_offset(ax(X)))
                call reconcilefile(d_b0,1)
                call get_block(d_b0,v,1,0)
                call tce_zero(d_b0,1)
                total = total + v
              enddo
c
              call deletefile(d_b0)
              fval(axisA,axisB,axisC) = total
            endif ! respaxis(axisA,axisB,axisC)
          enddo ! axisC loop
        enddo ! axisB loop
      enddo ! axisA loop
      return
      end



      subroutine ccsd_lr_d1_build(omega,d_rho1,d_a0,d_f1,d_v2,d_d1,
     1           d_t1,d_t2,d_y1,d_y2,d_tr1,d_tr2,d_yr1,d_yr2,
     2           k_rho1_offset,
     3           k_a0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     4           k_t1_offset,k_t2_offset,k_y1_offset,k_y2_offset,
     5           k_tr1_offset,k_tr2_offset,k_yr1_offset,k_yr2_offset)
      implicit none
#include "global.fh"
#include "mafdecls.fh"
#include "util.fh"
#include "errquit.fh"
#include "stdio.fh"
#include "tce.fh"
#include "tce_main.fh"
#include "tce_prop.fh"
c
      integer i,j,dummy,axis,axisA
      integer irrep_g
      parameter (irrep_g=0)
      integer d_rho1(3)
      integer d_a0,d_f1,d_v2,d_d1(3)
      integer d_t1,d_t2,d_y1,d_y2
      integer k_rho1_offset(3)
      integer k_a0_offset
      integer k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset,k_y1_offset,k_y2_offset
      integer d_tr1(*),d_tr2(*),d_yr1(6),d_yr2(6)
      integer k_tr1_offset(3),k_tr2_offset(3)
      integer k_yr1_offset(3),k_yr2_offset(3)
      integer sym_abelian_axis
      external sym_abelian_axis
      double precision omega
      double precision cpu, wall
      logical nodezero
      character*4 irrepname
      character*3 axisname(3)  ! Axis
      data axisname/'X','Y','Z'/
      character*255 filename
c
      nodezero=(ga_nodeid().eq.0)
c
#ifdef DEBUG_PRINT
      if (nodezero) write(6,*) 'top of ccsd_lr_d1_build'
      call util_flush(6)
#endif
c
c CCSD-QR evaluation step
c
      cpu=-util_cpusec()
      wall=-util_wallsec()
      do axisA = 1, 3
        irrep_a=sym_abelian_axis(geom,axisA)
        if (respaxis(axisA)) then
c
#ifdef DEBUG_PRINT
            if (nodezero) then
              write(LuOut,*) "axisA = ",axisA
              call util_flush(6)
            endif
#endif
c
c           irrep_t=irrep_g
            irrep_y=irrep_g
            irrep_tr=irrep_a
            irrep_yr=irrep_a
c
c           irrep_tr symmetry
c
            call ccsd_lr_d1_hh(d_rho1(axisA),
     1           d_t1,d_tr1(axisA),d_tr2(axisA),
     2           d_y1,d_y2,d_yr1(axisA),
     3           k_rho1_offset(axisA),
     4           k_t1_offset,k_tr1_offset(axisA),k_tr2_offset(axisA),
     5           k_y1_offset,k_y2_offset,k_yr1_offset(axisA))
c
c           irrep_tr symmetry
c
            call ccsd_lr_d1_hp(d_rho1(axisA),
     1           d_t1,d_t2,d_tr1(axisA),d_tr2(axisA),
     2           d_y1,d_y2,d_yr1(axisA),d_yr2(axisA),
     3           k_rho1_offset(axisA),
     4           k_t1_offset,k_t2_offset,
     5           k_tr1_offset(axisA),k_tr2_offset(axisA),
     6           k_y1_offset,k_y2_offset,
     7           k_yr1_offset(axisA),k_yr2_offset(axisA))
c
c           irrep_tr symmetry
c
            call ccsd_lr_d1_pp(d_rho1(axisA),
     1           d_t1,d_t2,d_tr1(axisA),d_tr2(axisA),
     2           d_y1,d_y2,d_yr1(axisA),d_yr2(axisA),
     3           k_rho1_offset(axisA),
     4           k_t1_offset,k_t2_offset,
     5           k_tr1_offset(axisA),k_tr2_offset(axisA),
     6           k_y1_offset,k_y2_offset,
     7           k_yr1_offset(axisA),k_yr2_offset(axisA))
c
c           irrep_yr symmetry
c
            call ccsd_lr_d1_ph(d_rho1(axisA),
     1           d_t1,d_yr1(axisA),
     2           k_rho1_offset(axisA),
     3           k_t1_offset,k_yr1_offset(axisA))
c
        endif ! respaxis(axisA)
      enddo ! axisA loop
      cpu=cpu+util_cpusec()
      wall=wall+util_wallsec()
c
      if (nodezero) write(LuOut,9020) cpu, wall
      call util_flush(LuOut)
c
 9020 format(1x,'Cpu & wall time / sec',2f15.1)
 9082 format(1x,'amplitude norm of ',A9,' = ',f25.15)
 9100 format(1x,i4,2f18.13,2f8.1)
 9120 format(1x,A)
 9121 format(/,1x,A)
 9122 format(1x,A,i4)
 9420 format(1x,i4,f25.13,2f8.1)
 9431 format(/,1x,'Frequency = ',f15.7,' / au')
 9440 format(1x,A3,' axis ( ',A4,'symmetry)')
      return
      end
c $Id$

      SUBROUTINE ccsd_qr_ly2x1(d_a,k_a_offset,d_b,k_b_offset,d_c,
     &k_c_offset,irrep_xx)
C     Copy of ccsd_qr_ly2x1 with the irrep of the ph vector (d_b) passed
C     in; d_a is the totally symmetric Lambda(0) doubles.
C     This is a Fortran77 program generated by Tensor Contraction Engine v.1.0
C     Copyright (c) Battelle & Pacific Northwest National Laboratory (2002)
C     i0 ( h2 p1 )_yf + = 1 * Sum ( h11 p9 ) * y ( h2 h11 p1 p9 )_y * i1 ( p9 h11 )_f
      IMPLICIT NONE
#include "global.fh"
#include "mafdecls.fh"
#include "sym.fh"
#include "errquit.fh"
#include "tce.fh"
      INTEGER d_a
      INTEGER k_a_offset
      INTEGER d_b
      INTEGER k_b_offset
      INTEGER d_c
      INTEGER irrep_xx
      INTEGER k_c_offset
      INTEGER NXTASK
      INTEGER next
      INTEGER nprocs
      INTEGER count
      INTEGER h2b
      INTEGER p1b
      INTEGER dimc
      INTEGER l_c_sort
      INTEGER k_c_sort
      INTEGER h11b
      INTEGER p9b
      INTEGER h2b_1
      INTEGER h11b_1
      INTEGER p1b_1
      INTEGER p9b_1
      INTEGER p9b_2
      INTEGER h11b_2
      INTEGER dim_common
      INTEGER dima_sort
      INTEGER dima
      INTEGER dimb_sort
      INTEGER dimb
      INTEGER l_a_sort
      INTEGER k_a_sort
      INTEGER l_a
      INTEGER k_a
      INTEGER l_b_sort
      INTEGER k_b_sort
      INTEGER l_b
      INTEGER k_b
      INTEGER l_c
      INTEGER k_c
      EXTERNAL NXTASK
      nprocs = GA_NNODES()
      count = 0
      next = NXTASK(nprocs,1)
      DO h2b = 1,noab
      DO p1b = noab+1,noab+nvab
      IF (next.eq.count) THEN
      IF ((.not.restricted).or.(int_mb(k_spin+h2b-1)+int_mb(k_spin+p1b-1
     &).ne.4)) THEN
      IF (int_mb(k_spin+h2b-1) .eq. int_mb(k_spin+p1b-1)) THEN
      IF (ieor(int_mb(k_sym+h2b-1),int_mb(k_sym+p1b-1)) .eq.
     &irrep_xx) THEN
      dimc = int_mb(k_range+h2b-1) * int_mb(k_range+p1b-1)
      IF (.not.MA_PUSH_GET(mt_dbl,dimc,'noname',l_c_sort,k_c_sort)) CALL
     & ERRQUIT('ccsd_qr_ly2x1',0,MA_ERR)
      CALL DFILL(dimc,0.0d0,dbl_mb(k_c_sort),1)
      DO h11b = 1,noab
      DO p9b = noab+1,noab+nvab
      IF (int_mb(k_spin+h2b-1)+int_mb(k_spin+h11b-1) .eq. int_mb(k_spin+
     &p1b-1)+int_mb(k_spin+p9b-1)) THEN
      IF (ieor(int_mb(k_sym+h2b-1),ieor(int_mb(k_sym+h11b-1),ieor(int_mb
     &(k_sym+p1b-1),int_mb(k_sym+p9b-1)))) .eq. 0) THEN
      CALL TCE_RESTRICTED_4(h2b,h11b,p1b,p9b,h2b_1,h11b_1,p1b_1,p9b_1)
      CALL TCE_RESTRICTED_2(p9b,h11b,p9b_2,h11b_2)
      dim_common = int_mb(k_range+h11b-1) * int_mb(k_range+p9b-1)
      dima_sort = int_mb(k_range+h2b-1) * int_mb(k_range+p1b-1)
      dima = dim_common * dima_sort
      dimb_sort = 1
      dimb = dim_common * dimb_sort
      IF ((dima .gt. 0) .and. (dimb .gt. 0)) THEN
      IF (.not.MA_PUSH_GET(mt_dbl,dima,'noname',l_a_sort,k_a_sort)) CALL
     & ERRQUIT('ccsd_qr_ly2x1',1,MA_ERR)
      IF (.not.MA_PUSH_GET(mt_dbl,dima,'noname',l_a,k_a)) CALL ERRQUIT('
     &ccsd_qr_ly2x1',2,MA_ERR)
      IF ((h11b .lt. h2b) .and. (p9b .lt. p1b)) THEN
      CALL GET_HASH_BLOCK(d_a,dbl_mb(k_a),dima,int_mb(k_a_offset),(p1b_1
     & - noab - 1 + nvab * (p9b_1 - noab - 1 + nvab * (h2b_1 - 1 + noab 
     &* (h11b_1 - 1)))))
      CALL TCE_SORT_4(dbl_mb(k_a),dbl_mb(k_a_sort),int_mb(k_range+h11b-1
     &),int_mb(k_range+h2b-1),int_mb(k_range+p9b-1),int_mb(k_range+p1b-1
     &),4,2,3,1,1.0d0)
      END IF
      IF ((h11b .lt. h2b) .and. (p1b .le. p9b)) THEN
      CALL GET_HASH_BLOCK(d_a,dbl_mb(k_a),dima,int_mb(k_a_offset),(p9b_1
     & - noab - 1 + nvab * (p1b_1 - noab - 1 + nvab * (h2b_1 - 1 + noab 
     &* (h11b_1 - 1)))))
      CALL TCE_SORT_4(dbl_mb(k_a),dbl_mb(k_a_sort),int_mb(k_range+h11b-1
     &),int_mb(k_range+h2b-1),int_mb(k_range+p1b-1),int_mb(k_range+p9b-1
     &),3,2,4,1,-1.0d0)
      END IF
      IF ((h2b .le. h11b) .and. (p9b .lt. p1b)) THEN
      CALL GET_HASH_BLOCK(d_a,dbl_mb(k_a),dima,int_mb(k_a_offset),(p1b_1
     & - noab - 1 + nvab * (p9b_1 - noab - 1 + nvab * (h11b_1 - 1 + noab
     & * (h2b_1 - 1)))))
      CALL TCE_SORT_4(dbl_mb(k_a),dbl_mb(k_a_sort),int_mb(k_range+h2b-1)
     &,int_mb(k_range+h11b-1),int_mb(k_range+p9b-1),int_mb(k_range+p1b-1
     &),4,1,3,2,-1.0d0)
      END IF
      IF ((h2b .le. h11b) .and. (p1b .le. p9b)) THEN
      CALL GET_HASH_BLOCK(d_a,dbl_mb(k_a),dima,int_mb(k_a_offset),(p9b_1
     & - noab - 1 + nvab * (p1b_1 - noab - 1 + nvab * (h11b_1 - 1 + noab
     & * (h2b_1 - 1)))))
      CALL TCE_SORT_4(dbl_mb(k_a),dbl_mb(k_a_sort),int_mb(k_range+h2b-1)
     &,int_mb(k_range+h11b-1),int_mb(k_range+p1b-1),int_mb(k_range+p9b-1
     &),3,1,4,2,1.0d0)
      END IF
      IF (.not.MA_POP_STACK(l_a)) CALL ERRQUIT('ccsd_qr_ly2x1',3,MA_ERR
     &)
      IF (.not.MA_PUSH_GET(mt_dbl,dimb,'noname',l_b_sort,k_b_sort)) CALL
     & ERRQUIT('ccsd_qr_ly2x1',4,MA_ERR)
      IF (.not.MA_PUSH_GET(mt_dbl,dimb,'noname',l_b,k_b)) CALL ERRQUIT('
     &ccsd_qr_ly2x1',5,MA_ERR)
      CALL GET_HASH_BLOCK(d_b,dbl_mb(k_b),dimb,int_mb(k_b_offset),(h11b_
     &2 - 1 + noab * (p9b_2 - noab - 1)))
      CALL TCE_SORT_2(dbl_mb(k_b),dbl_mb(k_b_sort),int_mb(k_range+p9b-1)
     &,int_mb(k_range+h11b-1),1,2,1.0d0)
      IF (.not.MA_POP_STACK(l_b)) CALL ERRQUIT('ccsd_qr_ly2x1',6,MA_ERR
     &)
      CALL DGEMM('T','N',dima_sort,dimb_sort,dim_common,1.0d0,dbl_mb(k_a
     &_sort),dim_common,dbl_mb(k_b_sort),dim_common,1.0d0,dbl_mb(k_c_sor
     &t),dima_sort)
      IF (.not.MA_POP_STACK(l_b_sort)) CALL ERRQUIT('ccsd_qr_ly2x1',7,M
     &A_ERR)
      IF (.not.MA_POP_STACK(l_a_sort)) CALL ERRQUIT('ccsd_qr_ly2x1',8,M
     &A_ERR)
      END IF
      END IF
      END IF
      END DO
      END DO
      IF (.not.MA_PUSH_GET(mt_dbl,dimc,'noname',l_c,k_c)) CALL ERRQUIT('
     &ccsd_qr_ly2x1',9,MA_ERR)
      CALL TCE_SORT_2(dbl_mb(k_c_sort),dbl_mb(k_c),int_mb(k_range+p1b-1)
     &,int_mb(k_range+h2b-1),2,1,1.0d0)
      CALL ADD_HASH_BLOCK(d_c,dbl_mb(k_c),dimc,int_mb(k_c_offset),(p1b -
     & noab - 1 + nvab * (h2b - 1)))
      IF (.not.MA_POP_STACK(l_c)) CALL ERRQUIT('ccsd_qr_ly2x1',10,MA_ER
     &R)
      IF (.not.MA_POP_STACK(l_c_sort)) CALL ERRQUIT('ccsd_qr_ly2x1',11,
     &MA_ERR)
      END IF
      END IF
      END IF
      next = NXTASK(nprocs,1)
      END IF
      count = count + 1
      END DO
      END DO
      next = NXTASK(-nprocs,1)
      call GA_SYNC()
      RETURN
      END