      subroutine ccsdt_qr_beta(rtdb,d_b0,d_f1,d_v2,d_d1,
     1           d_t1,d_t2,d_t3,d_y1,d_y2,d_y3,d_tr1,d_tr2,d_tr3,
     2           k_b0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     3           k_t1_offset,k_t2_offset,k_t3_offset,
     4           k_y1_offset,k_y2_offset,k_y3_offset,
     5           k_tr1_offset,k_tr2_offset,k_tr3_offset,
     6           k_yr1_offset,k_yr2_offset,k_yr3_offset,
     7           size_tr1,size_tr2,size_tr3,
     8           size_yr1,size_yr2,size_yr3)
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
c     CCSDT quadratic response beta(-(w1+w2);w1,w2) for the frequency
c     pairs (betaw1(i),betaw2(i)).  This is the CCSDT counterpart of
c     ccsd_qr_beta: the first-order amplitudes T(1) and Lambda(1) of
c     every perturbation are solved at the frequency of that
c     perturbation, -(w1+w2), w1 and w2 and, for the symmetrization
c     C(+-w), at their negatives, and then the four contributions to
c     the third derivative of the Lagrangian are summed.
c
      integer rtdb
      integer axis,ifr,ipair,npair
      integer maxf
      parameter (maxf=6)
      integer d_b0,d_f1,d_v2,d_d1(3)
      integer d_t1,d_t2,d_t3,d_y1,d_y2,d_y3
      integer k_b0_offset,k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset,k_t3_offset
      integer k_y1_offset,k_y2_offset,k_y3_offset
      integer k_tr1_offset(3),k_tr2_offset(3),k_tr3_offset(3)
      integer k_yr1_offset(3),k_yr2_offset(3),k_yr3_offset(3)
      integer size_tr1(3),size_tr2(3),size_tr3(3)
      integer size_yr1(3),size_yr2(3),size_yr3(3)
      integer d_tw1(3,maxf),d_tw2(3,maxf),d_tw3(3,maxf)
      integer d_yw1(3,maxf),d_yw2(3,maxf),d_yw3(3,maxf)
      integer nf,iA,iB,iC,iAm,iBm,iCm,islot,i
      integer d_tr1(*),d_tr2(*),d_tr3(*)
      double precision fr(maxf)
      double precision w1,w2,ws,omega
      integer sym_abelian_axis
      external sym_abelian_axis
      logical nodezero
      character*4 irrepname
      character*3 axisname(3)  ! Axis
      data axisname/'X','Y','Z'/
      character*8 stub
      character*255 filename
c
      nodezero=(ga_nodeid().eq.0)
c
c     finite-difference Lagrangian evaluation of F (default) or the
c     generated ccsdt_lr_beta_n routines (tce:qr_analytic)
      if (skip_tr) call errquit(
     1   'ccsdt_qr_beta: skip_tr is not supported',0,INPUT_ERR)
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
              irrep_y=irrep_d
c
              write(stub,9800) 'q1',axis,ifr
              call tce_filename(stub,filename)
              call createfile(filename,d_tw1(axis,ifr),size_tr1(axis))
              call tce_zero(d_tw1(axis,ifr),size_tr1(axis))
              write(stub,9800) 'q2',axis,ifr
              call tce_filename(stub,filename)
              call createfile(filename,d_tw2(axis,ifr),size_tr2(axis))
              call tce_zero(d_tw2(axis,ifr),size_tr2(axis))
              write(stub,9800) 'q3',axis,ifr
              call tce_filename(stub,filename)
              call createfile(filename,d_tw3(axis,ifr),size_tr3(axis))
              call tce_zero(d_tw3(axis,ifr),size_tr3(axis))
              write(stub,9800) 'l1',axis,ifr
              call tce_filename(stub,filename)
              call createfile(filename,d_yw1(axis,ifr),size_yr1(axis))
              call tce_zero(d_yw1(axis,ifr),size_yr1(axis))
              write(stub,9800) 'l2',axis,ifr
              call tce_filename(stub,filename)
              call createfile(filename,d_yw2(axis,ifr),size_yr2(axis))
              call tce_zero(d_yw2(axis,ifr),size_yr2(axis))
              write(stub,9800) 'l3',axis,ifr
              call tce_filename(stub,filename)
              call createfile(filename,d_yw3(axis,ifr),size_yr3(axis))
              call tce_zero(d_yw3(axis,ifr),size_yr3(axis))
c
c             first-order T amplitudes at this frequency
c
              if (nodezero) write(LuOut,9431) omega
c             The CCSDT-LR step keeps its converged T(1) for every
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
                call copyfile(d_tr3(islot),d_tw3(axis,ifr),
     3               size_tr3(axis))
              else
                call ccsdt_qr_titer(axis,omega,
     1             d_f1,d_v2,d_d1,d_t1,d_t2,d_t3,
     2             d_tw1(1,ifr),d_tw2(1,ifr),d_tw3(1,ifr),
     3             k_f1_offset,k_v2_offset,k_d1_offset,
     4             k_t1_offset,k_t2_offset,k_t3_offset,
     5             k_tr1_offset,k_tr2_offset,k_tr3_offset,
     6             size_tr1,size_tr2,size_tr3)
              endif
c
c             first-order Lambda amplitudes at this frequency
c
              irrep_o=irrep_d
              irrep_x=irrep_d
              call ccsdt_qr_liter(axis,omega,
     1             d_f1,d_v2,d_d1,d_t1,d_t2,d_t3,d_y1,d_y2,d_y3,
     2             d_tw1(1,ifr),d_tw2(1,ifr),d_tw3(1,ifr),
     3             d_yw1(1,ifr),d_yw2(1,ifr),d_yw3(1,ifr),
     4             k_f1_offset,k_v2_offset,k_d1_offset,
     5             k_t1_offset,k_t2_offset,k_t3_offset,
     6             k_y1_offset,k_y2_offset,k_y3_offset,
     7             k_tr1_offset,k_tr2_offset,k_tr3_offset,
     8             k_yr1_offset,k_yr2_offset,k_yr3_offset,
     9             size_yr1,size_yr2,size_yr3)
            endif ! respaxis(axis)
          enddo ! axis loop
        enddo ! frequency loop
c
        if (nopolar) then
          if (nodezero) write(LuOut,9701)
        else
          call ccsdt_qr_beta_eval(w1,w2,iA,iB,iC,iAm,iBm,iCm,maxf,
     1         d_b0,d_f1,d_v2,d_d1,
     2         d_t1,d_t2,d_t3,d_y1,d_y2,d_y3,
     3         d_tw1,d_tw2,d_tw3,d_yw1,d_yw2,d_yw3,
     4         k_b0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     5         k_t1_offset,k_t2_offset,k_t3_offset,
     6         k_y1_offset,k_y2_offset,k_y3_offset,
     7         k_tr1_offset,k_tr2_offset,k_tr3_offset,
     8         k_yr1_offset,k_yr2_offset,k_yr3_offset)
        endif
c
c       free the amplitudes of this frequency pair
c
        do ifr=nf,1,-1
          do axis = 3, 1, -1
            if (respaxis(axis)) then
              call deletefile(d_yw3(axis,ifr))
              call deletefile(d_yw2(axis,ifr))
              call deletefile(d_yw1(axis,ifr))
              call deletefile(d_tw3(axis,ifr))
              call deletefile(d_tw2(axis,ifr))
              call deletefile(d_tw1(axis,ifr))
            endif
          enddo
        enddo
c
      enddo ! frequency pair loop
c
 9431 format(/,1x,'Frequency = ',f15.7,' / au')
 9432 format(1x,'Reusing converged CCSDT-LR T(1) amplitudes')
 9440 format(1x,A3,' axis ( ',A4,'symmetry)')
 9701 format(1x,'Skipping evaluation of hyperpolarizability by request')
 9702 format(/,1x,'CCSDT quadratic response: omega1 = ',f12.7,
     1         ', omega2 = ',f12.7,', -omega_sigma = ',f12.7)
 9800 format(A2,i1,'_',i1,'  ')
      return
      end
c
c
      subroutine ccsdt_qr_titer(axis,omega,
     1           d_f1,d_v2,d_d1,d_t1,d_t2,d_t3,
     2           d_tr1,d_tr2,d_tr3,
     3           k_f1_offset,k_v2_offset,k_d1_offset,
     4           k_t1_offset,k_t2_offset,k_t3_offset,
     5           k_tr1_offset,k_tr2_offset,k_tr3_offset,
     6           size_tr1,size_tr2,size_tr3)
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
c     Solve (A-omega) X = -xi for the CCSDT first-order amplitudes of
c     the dipole perturbation along axis.  The amplitudes are stored in
c     d_tr1(axis),d_tr2(axis),d_tr3(axis).
c
      integer axis,iter,dummy
      integer d_f1,d_v2,d_d1(3)
      integer d_t1,d_t2,d_t3
      integer d_tr1(3),d_tr2(3),d_tr3(3)
      integer d_rr1(3),d_rr2(3),d_rr3(3)
      integer k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset,k_t3_offset
      integer k_tr1_offset(3),k_tr2_offset(3),k_tr3_offset(3)
      integer size_tr1(3),size_tr2(3),size_tr3(3)
      double precision omega,cpu,wall,residual,rr1,rr2,rr3
      logical nodezero
      character*255 filename
      character*5 rr1filename(3),rr2filename(3),rr3filename(3)
      data rr1filename/'qrr1x','qrr1y','qrr1z'/
      data rr2filename/'qrr2x','qrr2y','qrr2z'/
      data rr3filename/'qrr3x','qrr3y','qrr3z'/
c
      nodezero=(ga_nodeid().eq.0)
c
      call tce_diis_init()
      do iter=1,maxiter
        cpu=-util_cpusec()
        wall=-util_wallsec()
        if (nodezero.and.(iter.eq.1)) write(LuOut,9400) "CCSDT-LR"
c
        call tce_filename(rr1filename(axis),filename)
        call createfile(filename,d_rr1(axis),size_tr1(axis))
        call tce_zero(d_rr1(axis),size_tr1(axis))
        call daxpyfile(1,(-1.0d0)*omega,d_tr1(axis),
     1       d_rr1(axis),size_tr1(axis))
        call eomccsdt_x1(d_f1,d_rr1(axis),d_t1,d_t2,d_v2,
     1       d_tr1(axis),d_tr2(axis),d_tr3(axis),
     2       k_f1_offset,k_tr1_offset(axis),
     3       k_t1_offset,k_t2_offset,k_v2_offset,
     4       k_tr1_offset(axis),k_tr2_offset(axis),k_tr3_offset(axis))
        call ccsdt_o1(d_rr1(axis),d_d1(axis),d_t1,d_t2,
     1       k_tr1_offset(axis),k_d1_offset(axis),
     2       k_t1_offset,k_t2_offset)
c
        call tce_filename(rr2filename(axis),filename)
        call createfile(filename,d_rr2(axis),size_tr2(axis))
        call tce_zero(d_rr2(axis),size_tr2(axis))
        call daxpyfile(1,(-1.0d0)*omega,d_tr2(axis),
     1       d_rr2(axis),size_tr2(axis))
        call eomccsdt_x2(d_f1,d_rr2(axis),d_t1,d_t2,d_t3,d_v2,
     1       d_tr1(axis),d_tr2(axis),d_tr3(axis),
     2       k_f1_offset,k_tr2_offset(axis),
     3       k_t1_offset,k_t2_offset,k_t3_offset,k_v2_offset,
     4       k_tr1_offset(axis),k_tr2_offset(axis),k_tr3_offset(axis))
        call ccsdt_o2(d_rr2(axis),d_d1(axis),d_t1,d_t2,d_t3,
     1       k_tr2_offset(axis),k_d1_offset(axis),
     2       k_t1_offset,k_t2_offset,k_t3_offset)
c
        call tce_filename(rr3filename(axis),filename)
        call createfile(filename,d_rr3(axis),size_tr3(axis))
        call tce_zero(d_rr3(axis),size_tr3(axis))
        call daxpyfile(1,(-1.0d0)*omega,d_tr3(axis),
     1       d_rr3(axis),size_tr3(axis))
        call eomccsdt_x3(d_f1,d_rr3(axis),d_t1,d_t2,d_t3,d_v2,
     1       d_tr1(axis),d_tr2(axis),d_tr3(axis),
     2       k_f1_offset,k_tr3_offset(axis),
     3       k_t1_offset,k_t2_offset,k_t3_offset,k_v2_offset,
     4       k_tr1_offset(axis),k_tr2_offset(axis),k_tr3_offset(axis))
        call ccsdt_o3(d_rr3(axis),d_d1(axis),d_t1,d_t2,d_t3,
     1       k_tr3_offset(axis),k_d1_offset(axis),
     2       k_t1_offset,k_t2_offset,k_t3_offset)
c
        call reconcilefile(d_rr1(axis),size_tr1(axis))
        call reconcilefile(d_rr2(axis),size_tr2(axis))
        call reconcilefile(d_rr3(axis),size_tr3(axis))
        call tce_residual_tr1(d_rr1(axis),k_tr1_offset(axis),rr1)
        call tce_residual_tr2(d_rr2(axis),k_tr2_offset(axis),rr2)
        call tce_residual_tr3(d_rr3(axis),k_tr3_offset(axis),rr3)
        residual = max(rr1,rr2,rr3)
        cpu=cpu+util_cpusec()
        wall=wall+util_wallsec()
        if (nodezero) write(LuOut,9420) iter,residual,cpu,wall
        if (residual .lt. thresh) then
          if (nodezero) write(LuOut,9410)
          call deletefile(d_rr3(axis))
          call deletefile(d_rr2(axis))
          call deletefile(d_rr1(axis))
          call tce_diis_tidy()
          return
        endif
        call tce_diis2(.false.,iter,.true.,.true.,.true.,.false.,
     1       d_rr1(axis),d_tr1(axis),k_tr1_offset(axis),
     2       size_tr1(axis),
     3       d_rr2(axis),d_tr2(axis),k_tr2_offset(axis),
     4       size_tr2(axis),
     5       d_rr3(axis),d_tr3(axis),k_tr3_offset(axis),
     6       size_tr3(axis),
     7       dummy,dummy,dummy,dummy,omega)
        call deletefile(d_rr3(axis))
        call deletefile(d_rr2(axis))
        call deletefile(d_rr1(axis))
        if (nodezero) call util_flush(LuOut)
      enddo ! iter loop
      call errquit('ccsdt_qr_titer: maxiter exceeded',iter,CALC_ERR)
c
 9400 format(/,1x,A,' iterations',/,
     1  1x,'---------------------------------------------',/
     2  1x,'Iter          Residuum            Cpu    Wall',/
     3  1x,'---------------------------------------------')
 9410 format(
     1  1x,'---------------------------------------------',/
     2  1x,'Iterations converged')
 9420 format(1x,i4,f25.13,2f8.1)
      return
      end
c
c
      subroutine ccsdt_qr_liter(axis,omega,
     1           d_f1,d_v2,d_d1,d_t1,d_t2,d_t3,d_y1,d_y2,d_y3,
     2           d_tr1,d_tr2,d_tr3,d_yr1,d_yr2,d_yr3,
     3           k_f1_offset,k_v2_offset,k_d1_offset,
     4           k_t1_offset,k_t2_offset,k_t3_offset,
     5           k_y1_offset,k_y2_offset,k_y3_offset,
     6           k_tr1_offset,k_tr2_offset,k_tr3_offset,
     7           k_yr1_offset,k_yr2_offset,k_yr3_offset,
     8           size_yr1,size_yr2,size_yr3)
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
c     Solve  omega*L(1) + L(1) A + eta + L(0) F X = 0  for the CCSDT
c     first-order multipliers of the dipole perturbation along axis.
c     The right-hand side b = eta + L(0) F X is built once.  At
c     omega.ne.0 it needs the terms
c         -omega * sum Lambda0(mu,sigma) X(sigma)
c     (singles mu: Lambda0 doubles with X singles and Lambda0 triples
c     with X doubles; doubles mu: Lambda0 triples with X singles)
c     which the connected Lambda(0) equations drop because they are
c     proportional to the T residual (see ccsd_qr_iter).
c
      integer axis,iter,dummy
      integer d_f1,d_v2,d_d1(3)
      integer d_t1,d_t2,d_t3,d_y1,d_y2,d_y3
      integer d_tr1(3),d_tr2(3),d_tr3(3)
      integer d_yr1(3),d_yr2(3),d_yr3(3)
      integer d_b1(3),d_b2(3),d_b3(3)
      integer d_yrr1(3),d_yrr2(3),d_yrr3(3)
      integer k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset,k_t3_offset
      integer k_y1_offset,k_y2_offset,k_y3_offset
      integer k_tr1_offset(3),k_tr2_offset(3),k_tr3_offset(3)
      integer k_yr1_offset(3),k_yr2_offset(3),k_yr3_offset(3)
      integer size_yr1(3),size_yr2(3),size_yr3(3)
      integer irrep_g
      parameter (irrep_g=0)
      integer d_v0,nv2,l_v0o,k_v0o
      integer dc
      double precision omega,cpu,wall,residual,rr1,rr2,rr3
      double precision ddotfile
      external ddotfile
      logical nodezero
      character*255 filename
      character*5 yrr1filename(3),yrr2filename(3),yrr3filename(3)
      data yrr1filename/'qyr1x','qyr1y','qyr1z'/
      data yrr2filename/'qyr2x','qyr2y','qyr2z'/
      data yrr3filename/'qyr3x','qyr3y','qyr3z'/
      character*3 b1filename(3),b2filename(3),b3filename(3)
      data b1filename/'qb1','qb1','qb1'/
      data b2filename/'qb2','qb2','qb2'/
      data b3filename/'qb3','qb3','qb3'/
c
      nodezero=(ga_nodeid().eq.0)
c
      if (nodezero) write(LuOut,9120) 'Forming RHS'
      cpu=-util_cpusec()
      wall=-util_wallsec()
c
      call tce_filename(b1filename(axis),filename)
      call createfile(filename,d_b1(axis),size_yr1(axis))
      call tce_zero(d_b1(axis),size_yr1(axis))
      call tce_filename(b2filename(axis),filename)
      call createfile(filename,d_b2(axis),size_yr2(axis))
      call tce_zero(d_b2(axis),size_yr2(axis))
      call tce_filename(b3filename(axis),filename)
      call createfile(filename,d_b3(axis),size_yr3(axis))
      call tce_zero(d_b3(axis),size_yr3(axis))
      irrep_tr=irrep_d
      irrep_y=irrep_g ! using Lambda(0) amplitudes
c
c     eta(1): the part of the Lambda(0) residual that is linear in the
c     one-body operator, with the dipole in place of the Fock matrix
c     and no two-electron integrals.
c     perturbation of any symmetry (ccsdt_eta* are copies of the
c     ccsdt_lambda* routines with irrep_f replaced by irrep_o).
c
      irrep_o=irrep_d
      call ccsdt_qr_voffset(l_v0o,k_v0o,nv2)
      call tce_filename('qv0',filename)
      call createfile(filename,d_v0,nv2)
      call tce_zero(d_v0,nv2)
      call ccsdt_eta1(d_d1(axis),d_b1(axis),d_t1,d_t2,d_t3,d_v0,
     1     d_y1,d_y2,d_y3,k_d1_offset(axis),k_yr1_offset(axis),
     2     k_t1_offset,k_t2_offset,k_t3_offset,k_v0o,
     3     k_y1_offset,k_y2_offset,k_y3_offset)
      call ccsdt_eta2(d_d1(axis),d_b2(axis),d_t1,d_t2,d_t3,d_v0,
     1     d_y1,d_y2,d_y3,k_d1_offset(axis),k_yr2_offset(axis),
     2     k_t1_offset,k_t2_offset,k_t3_offset,k_v0o,
     3     k_y1_offset,k_y2_offset,k_y3_offset)
      call ccsdt_eta3(d_d1(axis),d_b3(axis),d_t1,d_t2,d_v0,
     1     d_y1,d_y2,d_y3,k_d1_offset(axis),k_yr3_offset(axis),
     2     k_t1_offset,k_t2_offset,k_v0o,
     3     k_y1_offset,k_y2_offset,k_y3_offset)
      call reconcilefile(d_b1(axis),size_yr1(axis))
      call reconcilefile(d_b2(axis),size_yr2(axis))
      call reconcilefile(d_b3(axis),size_yr3(axis))
      call deletefile(d_v0)
      if (.not.ma_pop_stack(l_v0o))
     1  call errquit('ccsdt_qr_liter: ma',0,MA_ERR)
      irrep_y=irrep_g
      call ccsdt_y_tr1(d_f1,d_b1(axis),d_t1,d_t2,d_t3,
     1     d_tr1(axis),d_tr2(axis),d_tr3(axis),d_v2,
     2     d_y1,d_y2,d_y3,
     3     k_f1_offset,k_yr1_offset(axis),k_t1_offset,k_t2_offset,
     4     k_t3_offset,k_tr1_offset(axis),k_tr2_offset(axis),
     5     k_tr3_offset(axis),k_v2_offset,
     6     k_y1_offset,k_y2_offset,k_y3_offset)
      call ccsdt_qr_y_tr1x(d_f1,d_b1(axis),d_t1,d_t2,d_v2,
     1     d_tr1(axis),d_tr2(axis),d_y1,d_y2,
     2     k_f1_offset,k_yr1_offset(axis),k_t1_offset,k_t2_offset,
     3     k_v2_offset,k_tr1_offset(axis),k_tr2_offset(axis),
     4     k_y1_offset,k_y2_offset)
      irrep_y=irrep_g
      call ccsdt_y_tr2(d_f1,d_b2(axis),d_t1,d_t2,
     1     d_tr1(axis),d_tr2(axis),d_tr3(axis),d_v2,
     2     d_y1,d_y2,d_y3,
     3     k_f1_offset,k_yr2_offset(axis),k_t1_offset,k_t2_offset,
     4     k_tr1_offset(axis),k_tr2_offset(axis),k_tr3_offset(axis),
     5     k_v2_offset,k_y1_offset,k_y2_offset,k_y3_offset)
      irrep_y=irrep_g
      call ccsdt_qr_y_tr2x(d_f1,d_b2(axis),d_t1,d_t2,d_v2,
     1     d_tr1(axis),d_tr2(axis),d_tr3(axis),d_y2,d_y3,d_b1(axis),
     1     d_t3,
     2     k_f1_offset,k_yr2_offset(axis),k_t1_offset,k_t2_offset,
     3     k_v2_offset,k_tr1_offset(axis),k_tr2_offset(axis),
     4     k_tr3_offset(axis),k_y2_offset,k_y3_offset,
     5     k_yr1_offset(axis),k_t3_offset,size_yr1(axis),
     6     size_yr2(axis),irrep_d)
      call ccsdt_y_tr3(d_f1,d_b3(axis),d_t1,
     1     d_tr1(axis),d_tr2(axis),d_v2,d_y2,d_y3,
     2     k_f1_offset,k_yr3_offset(axis),k_t1_offset,
     3     k_tr1_offset(axis),k_tr2_offset(axis),k_v2_offset,
     4     k_y2_offset,k_y3_offset)
c
      call reconcilefile(d_b1(axis),size_yr1(axis))
      call reconcilefile(d_b2(axis),size_yr2(axis))
      call reconcilefile(d_b3(axis),size_yr3(axis))
c
      if (omega.ne.0.0d0) then
c       singles: Lambda0 doubles . X singles
        call tce_filename('lamc1',filename)
        call createfile(filename,dc,size_yr1(axis))
        call tce_zero(dc,size_yr1(axis))
        call ccsd_qr_ly2x1(d_y2,k_y2_offset,d_tr1(axis),
     1       k_tr1_offset(axis),dc,k_yr1_offset(axis),irrep_d)
c       singles: Lambda0 triples . X doubles
        call ccsdt_qr_ly3x2(d_y3,k_y3_offset,d_tr2(axis),
     1       k_tr2_offset(axis),dc,k_yr1_offset(axis),irrep_d)
        call reconcilefile(dc,size_yr1(axis))
        call daxpyfile(1,-omega,dc,d_b1(axis),size_yr1(axis))
        call deletefile(dc)
c       doubles: Lambda0 triples . X singles
        call tce_filename('lamc2',filename)
        call createfile(filename,dc,size_yr2(axis))
        call tce_zero(dc,size_yr2(axis))
        call ccsdt_qr_ly3x1(d_y3,k_y3_offset,d_tr1(axis),
     1       k_tr1_offset(axis),dc,k_yr2_offset(axis),irrep_d)
        call reconcilefile(dc,size_yr2(axis))
        call daxpyfile(1,-omega,dc,d_b2(axis),size_yr2(axis))
        call deletefile(dc)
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
        if (nodezero.and.(iter.eq.1)) write(LuOut,9400) "CCSDT-YR"
c
        call tce_filename(yrr1filename(axis),filename)
        call createfile(filename,d_yrr1(axis),size_yr1(axis))
        call copyfile(d_b1(axis),d_yrr1(axis),size_yr1(axis))
        call daxpyfile(1,omega,d_yr1(axis),
     1       d_yrr1(axis),size_yr1(axis))
        irrep_y=irrep_d ! using Lambda(1) amplitudes
        call eomccsdt_y1(d_f1,d_yrr1(axis),d_t1,d_t2,d_t3,d_v2,
     1       d_yr1(axis),d_yr2(axis),d_yr3(axis),
     2       k_f1_offset,k_yr1_offset(axis),
     3       k_t1_offset,k_t2_offset,k_t3_offset,k_v2_offset,
     4       k_yr1_offset(axis),k_yr2_offset(axis),k_yr3_offset(axis))
c
        call tce_filename(yrr2filename(axis),filename)
        call createfile(filename,d_yrr2(axis),size_yr2(axis))
        call copyfile(d_b2(axis),d_yrr2(axis),size_yr2(axis))
        call daxpyfile(1,omega,d_yr2(axis),
     1       d_yrr2(axis),size_yr2(axis))
        irrep_y=irrep_d ! using Lambda(1) amplitudes
        call eomccsdt_y2(d_f1,d_yrr2(axis),d_t1,d_t2,d_t3,d_v2,
     1       d_yr1(axis),d_yr2(axis),d_yr3(axis),
     2       k_f1_offset,k_yr2_offset(axis),
     3       k_t1_offset,k_t2_offset,k_t3_offset,k_v2_offset,
     4       k_yr1_offset(axis),k_yr2_offset(axis),k_yr3_offset(axis))
c
        call tce_filename(yrr3filename(axis),filename)
        call createfile(filename,d_yrr3(axis),size_yr3(axis))
        call copyfile(d_b3(axis),d_yrr3(axis),size_yr3(axis))
        call daxpyfile(1,omega,d_yr3(axis),
     1       d_yrr3(axis),size_yr3(axis))
        irrep_y=irrep_d ! using Lambda(1) amplitudes
        call eomccsdt_y3(d_f1,d_yrr3(axis),d_t1,d_t2,d_v2,
     1       d_yr1(axis),d_yr2(axis),d_yr3(axis),
     2       k_f1_offset,k_yr3_offset(axis),
     3       k_t1_offset,k_t2_offset,k_v2_offset,
     4       k_yr1_offset(axis),k_yr2_offset(axis),k_yr3_offset(axis))
c
        call reconcilefile(d_yrr1(axis),size_yr1(axis))
        call reconcilefile(d_yrr2(axis),size_yr2(axis))
        call reconcilefile(d_yrr3(axis),size_yr3(axis))
        rr1 = ddotfile(d_yrr1(axis),d_yrr1(axis),size_yr1(axis))
        rr2 = ddotfile(d_yrr2(axis),d_yrr2(axis),size_yr2(axis))
        rr3 = ddotfile(d_yrr3(axis),d_yrr3(axis),size_yr3(axis))
        residual = dsqrt(max(rr1,rr2,rr3))
        cpu=cpu+util_cpusec()
        wall=wall+util_wallsec()
        if (nodezero) write(LuOut,9420) iter,residual,cpu,wall
        if (residual .lt. thresh) then
          if (nodezero) write(LuOut,9410)
          call deletefile(d_yrr3(axis))
          call deletefile(d_yrr2(axis))
          call deletefile(d_yrr1(axis))
          call tce_diis_tidy()
          call deletefile(d_b3(axis))
          call deletefile(d_b2(axis))
          call deletefile(d_b1(axis))
          return
        endif
        irrep_y=irrep_d
        call tce_diis2(.true.,iter,.true.,.true.,.true.,.false.,
     1       d_yrr1(axis),d_yr1(axis),k_yr1_offset(axis),
     2       size_yr1(axis),
     3       d_yrr2(axis),d_yr2(axis),k_yr2_offset(axis),
     4       size_yr2(axis),
     5       d_yrr3(axis),d_yr3(axis),k_yr3_offset(axis),
     6       size_yr3(axis),
     7       dummy,dummy,dummy,dummy,omega)
        call deletefile(d_yrr3(axis))
        call deletefile(d_yrr2(axis))
        call deletefile(d_yrr1(axis))
        if (nodezero) call util_flush(LuOut)
      enddo ! iter loop
      call deletefile(d_b3(axis))
      call deletefile(d_b2(axis))
      call deletefile(d_b1(axis))
      call errquit('ccsdt_qr_liter: maxiter exceeded',iter,CALC_ERR)
c
 9020 format(1x,'Cpu & wall time / sec',2f15.1)
 9120 format(1x,A)
 9400 format(/,1x,A,' iterations',/,
     1  1x,'---------------------------------------------',/
     2  1x,'Iter          Residuum            Cpu    Wall',/
     3  1x,'---------------------------------------------')
 9410 format(
     1  1x,'---------------------------------------------',/
     2  1x,'Iterations converged')
 9420 format(1x,i4,f25.13,2f8.1)
      return
      end
c
c
      subroutine ccsdt_qr_beta_eval(w1,w2,iA,iB,iC,iAm,iBm,iCm,maxf,
     1           d_b0,d_f1,d_v2,d_d1,
     2           d_t1,d_t2,d_t3,d_y1,d_y2,d_y3,
     3           d_tw1,d_tw2,d_tw3,d_yw1,d_yw2,d_yw3,
     4           k_b0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     5           k_t1_offset,k_t2_offset,k_t3_offset,
     6           k_y1_offset,k_y2_offset,k_y3_offset,
     7           k_tr1_offset,k_tr2_offset,k_tr3_offset,
     8           k_yr1_offset,k_yr2_offset,k_yr3_offset)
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
c     (see ccsd_qr_beta_eval); static: beta = -F.
c
      integer maxf
      integer iA,iB,iC,iAm,iBm,iCm
      integer axisA,axisB,axisC
      integer d_b0,d_f1,d_v2,d_d1(3)
      integer d_t1,d_t2,d_t3,d_y1,d_y2,d_y3
      integer d_tw1(3,maxf),d_tw2(3,maxf),d_tw3(3,maxf)
      integer d_yw1(3,maxf),d_yw2(3,maxf),d_yw3(3,maxf)
      integer k_b0_offset,k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset,k_t3_offset
      integer k_y1_offset,k_y2_offset,k_y3_offset
      integer k_tr1_offset(3),k_tr2_offset(3),k_tr3_offset(3)
      integer k_yr1_offset(3),k_yr2_offset(3),k_yr3_offset(3)
      integer ifp(3),ifm(3)
      double precision w1,w2
      double precision cpu, wall
      double precision beta(3,3,3)
      double precision fplus(3,3,3),fminus(3,3,3)
      logical nodezero,allzero
      character*3 axisname(3)  ! Axis
      data axisname/'X','Y','Z'/
c
      nodezero=(ga_nodeid().eq.0)
      cpu=-util_cpusec()
      wall=-util_wallsec()
      allzero = ((w1.eq.0.0d0).and.(w2.eq.0.0d0))
c
      ifp(1) = iA
      ifp(2) = iB
      ifp(3) = iC
      call ccsdt_qr_beta_F(ifp,maxf,fplus,
     1     d_b0,d_f1,d_v2,d_d1,
     2     d_t1,d_t2,d_t3,d_y1,d_y2,d_y3,
     3     d_tw1,d_tw2,d_tw3,d_yw1,d_yw2,d_yw3,
     4     k_b0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     5     k_t1_offset,k_t2_offset,k_t3_offset,
     6     k_y1_offset,k_y2_offset,k_y3_offset,
     7     k_tr1_offset,k_tr2_offset,k_tr3_offset,
     8     k_yr1_offset,k_yr2_offset,k_yr3_offset)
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
        call ccsdt_qr_beta_F(ifm,maxf,fminus,
     1       d_b0,d_f1,d_v2,d_d1,
     2       d_t1,d_t2,d_t3,d_y1,d_y2,d_y3,
     3       d_tw1,d_tw2,d_tw3,d_yw1,d_yw2,d_yw3,
     4       k_b0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     5       k_t1_offset,k_t2_offset,k_t3_offset,
     6       k_y1_offset,k_y2_offset,k_y3_offset,
     7       k_tr1_offset,k_tr2_offset,k_tr3_offset,
     8       k_yr1_offset,k_yr2_offset,k_yr3_offset)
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
        write(LuOut,9120) "CCSDT Quadratic Response"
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
      subroutine ccsdt_qr_beta_F(ifr,maxf,fval,
     1           d_b0,d_f1,d_v2,d_d1,
     2           d_t1,d_t2,d_t3,d_y1,d_y2,d_y3,
     3           d_tw1,d_tw2,d_tw3,d_yw1,d_yw2,d_yw3,
     4           k_b0_offset,k_f1_offset,k_v2_offset,k_d1_offset,
     5           k_t1_offset,k_t2_offset,k_t3_offset,
     6           k_y1_offset,k_y2_offset,k_y3_offset,
     7           k_tr1_offset,k_tr2_offset,k_tr3_offset,
     8           k_yr1_offset,k_yr2_offset,k_yr3_offset)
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
c     F(a,b,c) for the three perturbations whose first-order amplitudes
c     are at the frequencies with indices ifr(1:3).  The terms are
c       Lambda(0)  [[[V,T_X],T_Y],T_Z]            ccsdt_lr_beta_4
c       Lambda(0)  [[d_X,T_Y],T_Z]                ccsdt_lr_beta_3
c       Lambda(1)_X [[H,T_Y],T_Z]                 ccsdt_lr_beta_2
c       Lambda(1)_X [d_Y,T_Z]                     ccsdt_lr_beta_1
c     summed with the weights of ccsd_qr_beta_F.
c
      integer maxf
      integer ifr(3)
      double precision fval(3,3,3)
      integer d_b0,d_f1,d_v2,d_d1(3)
      integer d_t1,d_t2,d_t3,d_y1,d_y2,d_y3
      integer d_tw1(3,maxf),d_tw2(3,maxf),d_tw3(3,maxf)
      integer d_yw1(3,maxf),d_yw2(3,maxf),d_yw3(3,maxf)
      integer k_b0_offset,k_f1_offset,k_v2_offset,k_d1_offset(3)
      integer k_t1_offset,k_t2_offset,k_t3_offset
      integer k_y1_offset,k_y2_offset,k_y3_offset
      integer k_tr1_offset(3),k_tr2_offset(3),k_tr3_offset(3)
      integer k_yr1_offset(3),k_yr2_offset(3),k_yr3_offset(3)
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
c             Lambda(0) [[[V,T],T],T], symmetrized over the orderings
c             of the three perturbations
c
              do p = 1, 6
              X = perm(1,p)
              Y = perm(2,p)
              Z = perm(3,p)
              irrep_y=irrep_g
              irrep_tra=ir(X)
              irrep_trb=ir(Y)
              irrep_trc=ir(Z)
              call ccsdt_lr_beta_4(d_b0,d_t1,d_t2,
     1             d_tw1(ax(X),ifr(X)),d_tw2(ax(X),ifr(X)),
     2             d_tw3(ax(X),ifr(X)),
     3             d_tw1(ax(Y),ifr(Y)),d_tw2(ax(Y),ifr(Y)),
     4             d_tw3(ax(Y),ifr(Y)),
     5             d_tw1(ax(Z),ifr(Z)),d_tw2(ax(Z),ifr(Z)),
     6             d_tw3(ax(Z),ifr(Z)),
     7             d_v2,d_y1,d_y2,d_y3,k_b0_offset,
     8             k_t1_offset,k_t2_offset,
     9             k_tr1_offset(ax(X)),k_tr2_offset(ax(X)),
     1             k_tr3_offset(ax(X)),
     2             k_tr1_offset(ax(Y)),k_tr2_offset(ax(Y)),
     3             k_tr3_offset(ax(Y)),
     4             k_tr1_offset(ax(Z)),k_tr2_offset(ax(Z)),
     5             k_tr3_offset(ax(Z)),
     6             k_v2_offset,k_y1_offset,k_y2_offset,k_y3_offset)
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
                irrep_o=ir(X)
                irrep_tra=ir(Y)
                irrep_trb=ir(Z)
                call ccsdt_lr_beta_3(d_b0,d_d1(ax(X)),
     1               d_tw1(ax(Y),ifr(Y)),d_tw2(ax(Y),ifr(Y)),
     2               d_tw3(ax(Y),ifr(Y)),
     3               d_tw1(ax(Z),ifr(Z)),d_tw2(ax(Z),ifr(Z)),
     4               d_tw3(ax(Z),ifr(Z)),
     5               d_y1,d_y2,d_y3,
     6               k_b0_offset,k_d1_offset(ax(X)),
     7               k_tr1_offset(ax(Y)),k_tr2_offset(ax(Y)),
     8               k_tr3_offset(ax(Y)),
     9               k_tr1_offset(ax(Z)),k_tr2_offset(ax(Z)),
     1               k_tr3_offset(ax(Z)),
     2               k_y1_offset,k_y2_offset,k_y3_offset)
                call reconcilefile(d_b0,1)
                call get_block(d_b0,v,1,0)
                call tce_zero(d_b0,1)
                total = total + 0.5d0*v
              enddo
c
c             Lambda(1)_X [[H,T_Y],T_Z], cyclic
c
              do p = 1, 6
                X = perm(1,p)
                Y = perm(2,p)
                Z = perm(3,p)
                irrep_y=ir(X)
                irrep_tra=ir(Y)
                irrep_trb=ir(Z)
                call ccsdt_lr_beta_2(d_f1,d_b0,d_t1,d_t2,d_t3,
     1               d_tw1(ax(Y),ifr(Y)),d_tw2(ax(Y),ifr(Y)),
     2               d_tw3(ax(Y),ifr(Y)),
     3               d_tw1(ax(Z),ifr(Z)),d_tw2(ax(Z),ifr(Z)),
     4               d_tw3(ax(Z),ifr(Z)),d_v2,
     5               d_yw1(ax(X),ifr(X)),d_yw2(ax(X),ifr(X)),
     6               d_yw3(ax(X),ifr(X)),
     7               k_f1_offset,k_b0_offset,k_t1_offset,k_t2_offset,
     8               k_t3_offset,
     9               k_tr1_offset(ax(Y)),k_tr2_offset(ax(Y)),
     1               k_tr3_offset(ax(Y)),
     2               k_tr1_offset(ax(Z)),k_tr2_offset(ax(Z)),
     3               k_tr3_offset(ax(Z)),
     4               k_v2_offset,
     5               k_yr1_offset(ax(X)),k_yr2_offset(ax(X)),
     6               k_yr3_offset(ax(X)))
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
                irrep_o=ir(Y)
                irrep_tr=ir(Z)
                call ccsdt_lr_beta_1(d_b0,d_d1(ax(Y)),d_t1,d_t2,d_t3,
     1               d_tw1(ax(Z),ifr(Z)),d_tw2(ax(Z),ifr(Z)),
     2               d_tw3(ax(Z),ifr(Z)),
     3               d_yw1(ax(X),ifr(X)),d_yw2(ax(X),ifr(X)),
     4               d_yw3(ax(X),ifr(X)),
     5               k_b0_offset,k_d1_offset(ax(Y)),
     6               k_t1_offset,k_t2_offset,k_t3_offset,
     7               k_tr1_offset(ax(Z)),k_tr2_offset(ax(Z)),
     8               k_tr3_offset(ax(Z)),
     9               k_yr1_offset(ax(X)),k_yr2_offset(ax(X)),
     1               k_yr3_offset(ax(X)))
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
c
      return
      end
