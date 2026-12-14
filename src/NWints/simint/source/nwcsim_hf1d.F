#ifdef USE_SIMINT
      logical function nwcsim_1eh1d_ok(ibas,ish,jbas,jsh)
c     true if the 1e derivative integrals of this shell pair can be
c     built from Simint's (needs the l+1 ladder shells, no general
c     contraction)
      use nwcsim_shell
      implicit none
      integer ibas,ish,jbas,jsh
      nwcsim_1eh1d_ok = nwcsim_hasup(ish,ibas) .and.
     &     nwcsim_hasup(jsh,jbas) .and.
     &     nwcsim_ngen(ish,ibas).eq.1 .and. nwcsim_ngen(jsh,jbas).eq.1
      return
      end
      integer function nwcsim_cidx(a,b,c)
c     position (1-based) of the cartesian monomial x^a y^b z^c inside a
c     shell of l=a+b+c, in NWChem/Simint order xx xy xz yy yz zz ...
      implicit none
      integer a,b,c,m
      m = b+c
      nwcsim_cidx = m*(m+1)/2 + (m-b) + 1
      return
      end
      subroutine nwcsim_1e_blk(ibas,ish,jbas,jsh,iwh,iop,nch,q,x,y,z,
     &     blk)
c     one Simint 1e block (kinetic energy iop=1, or potential of nch
c     point charges) for a ladder shell pair:
c     iwh 1: (i+1,j)  2: (i-1,j)  3: (i,j+1)  4: (i,j-1)
      use nwcsim_shell
      implicit none
      integer ibas,ish,jbas,jsh,iwh,iop,nch
      double precision q(*),x(*),y(*),z(*),blk(*)
      integer ncmp
      if (iwh.eq.1) then
         if (iop.eq.1) then
            ncmp = simint_compute_ke(smnt_up(ish,ibas),
     &           smnt_sh(jsh,jbas),blk)
         else
            ncmp = simint_compute_potential(nch,q,x,y,z,
     &           smnt_up(ish,ibas),smnt_sh(jsh,jbas),blk)
         endif
      elseif (iwh.eq.2) then
         if (iop.eq.1) then
            ncmp = simint_compute_ke(smnt_dn(ish,ibas),
     &           smnt_sh(jsh,jbas),blk)
         else
            ncmp = simint_compute_potential(nch,q,x,y,z,
     &           smnt_dn(ish,ibas),smnt_sh(jsh,jbas),blk)
         endif
      elseif (iwh.eq.3) then
         if (iop.eq.1) then
            ncmp = simint_compute_ke(smnt_sh(ish,ibas),
     &           smnt_up(jsh,jbas),blk)
         else
            ncmp = simint_compute_potential(nch,q,x,y,z,
     &           smnt_sh(ish,ibas),smnt_up(jsh,jbas),blk)
         endif
      else
         if (iop.eq.1) then
            ncmp = simint_compute_ke(smnt_sh(ish,ibas),
     &           smnt_dn(jsh,jbas),blk)
         else
            ncmp = simint_compute_potential(nch,q,x,y,z,
     &           smnt_sh(ish,ibas),smnt_dn(jsh,jbas),blk)
         endif
      endif
      return
      end
      subroutine nwcsim_1eh1d(ibas,ish,jbas,jsh,nat,xyz,zq,
     &     iatom,jatom,dot,nint,H1a,Ta)
c     Derivative 1e Hamiltonian integrals for intd_1eh1 from Simint 1e
c     integrals:
c        d/dA_d (x^l e^{-a r^2}) = 2a (l+1)_d  -  l_d (l-1)_d
c     (the l+1 shell carries 2*alpha*c).  The nuclear-position
c     derivative of each point-charge potential follows from
c     translational invariance, dC = -(dA+dB).
c     H1a(nint,3,nat): d(V)/dR of every atom; Ta(nint,3,2): d(T)/dA, dB.
c     block layout (j,i), j fastest.
      use nwcsim_shell
      implicit none
#include "errquit.fh"
      integer ibas,ish,jbas,jsh,nat,iatom,jatom,nint
      double precision xyz(3,nat), zq(nat)
      logical dot
      double precision H1a(nint,3,*), Ta(nint,3,2)
      integer li,lj,nci,ncj,ncu_i,ncu_j,ncd_i,ncd_j
      integer ic,jc,d,k,ia,ib,ic1,ni,nj
      integer lx,ly,lz,mx,my,mz
      integer iu,idn,ju,jdn,ii
      double precision, allocatable, target :: wk(:)
      double precision, pointer :: bu(:),bd(:),cu(:),cd(:)
      integer o1,o2,o3,o4,ntot,s0
      integer*8 addr
      double precision, allocatable :: dA(:,:),dB(:,:)
      double precision xs(1),ys(1),zs(1),qs(1)
      integer nwcsim_cidx
      external nwcsim_cidx
      integer pw(3), pwu(3)
      integer iop, c
      li = smnt_sh(ish,ibas)%am
      lj = smnt_sh(jsh,jbas)%am
      nci = (li+1)*(li+2)/2
      ncj = (lj+1)*(lj+2)/2
      ncu_i = (li+2)*(li+3)/2
      ncu_j = (lj+2)*(lj+3)/2
      ncd_i = li*(li+1)/2
      ncd_j = lj*(lj+1)/2
      if (nci*ncj.ne.nint) call errquit('nwcsim_1eh1d: nint',nint,
     &     INT_ERR)
c     four blocks in one buffer, each starting 64-byte aligned
      o1 = 0
      o2 = o1 + 8*((ncu_i*ncj+7)/8) + 8
      o3 = o2 + 8*((ncd_i*ncj+7)/8) + 8
      o4 = o3 + 8*((nci*ncu_j+7)/8) + 8
      ntot = o4 + 8*((nci*ncd_j+7)/8) + 8
      allocate(wk(ntot+8))
      addr = loc(wk(1))
      s0 = mod(64-int(mod(addr,64_8)),64)/8
      bu => wk(s0+o1+1:s0+o1+ncu_i*ncj)
      bd => wk(s0+o2+1:s0+o2+ncd_i*ncj+1)
      cu => wk(s0+o3+1:s0+o3+nci*ncu_j)
      cd => wk(s0+o4+1:s0+o4+nci*ncd_j+1)
      allocate(dA(nint,3),dB(nint,3))
      call dcopy(nint*3*nat,0.0d0,0,H1a,1)
      call dcopy(nint*3*2,0.0d0,0,Ta,1)
c
c     iop=1: kinetic (only if dot); iop=2: potential, one charge at a
c     time (needed for the nuclear-position derivative)
      do iop=1,2
         if (iop.eq.1 .and. .not.dot) cycle
         do c=1,nat
            if (iop.eq.1 .and. c.gt.1) exit
            if (iop.eq.2) then
               if (zq(c).eq.0.0d0) cycle
               qs(1) = zq(c)
               xs(1) = xyz(1,c)
               ys(1) = xyz(2,c)
               zs(1) = xyz(3,c)
            endif
c           i-ladder blocks:  (i+1,j) and (i-1,j)
            call nwcsim_1e_blk(ibas,ish,jbas,jsh,1,iop,1,qs,xs,ys,zs,bu)
            if (li.ge.1) call nwcsim_1e_blk(ibas,ish,jbas,jsh,2,iop,1,
     &           qs,xs,ys,zs,bd)
c           j-ladder blocks:  (i,j+1) and (i,j-1)
            call nwcsim_1e_blk(ibas,ish,jbas,jsh,3,iop,1,qs,xs,ys,zs,cu)
            if (lj.ge.1) call nwcsim_1e_blk(ibas,ish,jbas,jsh,4,iop,1,
     &           qs,xs,ys,zs,cd)
            call dcopy(nint*3,0.0d0,0,dA,1)
            call dcopy(nint*3,0.0d0,0,dB,1)
c           component loops: i components (lx,ly,lz), j components
            ia = 0
            do mx=li,0,-1
             do my=li-mx,0,-1
              mz = li-mx-my
              ia = ia+1
              ib = 0
              do lx=lj,0,-1
               do ly=lj-lx,0,-1
                lz = lj-lx-ly
                ib = ib+1
                ii = ib + ncj*(ia-1)
c               derivative wrt A: i raised/lowered, j fixed
                pw(1)=mx; pw(2)=my; pw(3)=mz
                do d=1,3
                   pwu = pw
                   pwu(d) = pwu(d)+1
                   iu = nwcsim_cidx(pwu(1),pwu(2),pwu(3))
                   dA(ii,d) = dA(ii,d) + bu(ib + ncj*(iu-1))
                   if (pw(d).gt.0) then
                      pwu = pw
                      pwu(d) = pwu(d)-1
                      idn = nwcsim_cidx(pwu(1),pwu(2),pwu(3))
                      dA(ii,d) = dA(ii,d) - pw(d)*bd(ib + ncj*(idn-1))
                   endif
                enddo
c               derivative wrt B: j raised/lowered, i fixed
                pw(1)=lx; pw(2)=ly; pw(3)=lz
                do d=1,3
                   pwu = pw
                   pwu(d) = pwu(d)+1
                   ju = nwcsim_cidx(pwu(1),pwu(2),pwu(3))
                   dB(ii,d) = dB(ii,d) + cu(ju + ncu_j*(ia-1))
                   if (pw(d).gt.0) then
                      pwu = pw
                      pwu(d) = pwu(d)-1
                      jdn = nwcsim_cidx(pwu(1),pwu(2),pwu(3))
                      dB(ii,d) = dB(ii,d) - pw(d)*cd(jdn + ncd_j*(ia-1))
                   endif
                enddo
               enddo
              enddo
             enddo
            enddo
            if (iop.eq.1) then
               call daxpy(nint*3,1.0d0,dA,1,Ta(1,1,1),1)
               call daxpy(nint*3,1.0d0,dB,1,Ta(1,1,2),1)
            else
               call daxpy(nint*3,1.0d0,dA,1,H1a(1,1,iatom),1)
               call daxpy(nint*3,1.0d0,dB,1,H1a(1,1,jatom),1)
               call daxpy(nint*3,-1.0d0,dA,1,H1a(1,1,c),1)
               call daxpy(nint*3,-1.0d0,dB,1,H1a(1,1,c),1)
            endif
         enddo
      enddo
      deallocate(wk,dA,dB)
      return
      end
#else
      logical function nwcsim_1eh1d_ok(ibas,ish,jbas,jsh)
      implicit none
      integer ibas,ish,jbas,jsh
      nwcsim_1eh1d_ok = .false.
      return
      end
      subroutine nwcsim_1eh1d()
      implicit none
#include "errquit.fh"
      call errquit('simint is not in this build of NWChem',0,CAPMIS_ERR)
      return
      end
#endif
