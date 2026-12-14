C#define DEBUG 1
#ifdef USE_SIMINT
      subroutine nwcsim_gen_1e(ncenters,charges,x,y,z,
     I     i_basis,i_sh,j_basis,j_sh,s,t,v,leri,dos,dok,dov)
c     overlap/kinetic/potential blocks for shells with general
c     contractions: ngen segmented Simint shells per shell; layout
c     (j,i) with function index (g-1)*ncart+c, see nwcsim_gen_4c.
      use nwcsim_shell
      implicit none
#include "errquit.fh"
      integer m
      integer ncenters, i_basis,i_sh,j_basis,j_sh,leri
      double precision charges(*),x(*),y(*),z(*)
      double precision s(*),t(*),v(*)
      logical dos,dok,dov
      type(c_simint_shell), target :: shi, shj
      integer ngi,ngj,gi,gj,nci,ncj,li,lj,nblk,nout,ci,cj,io,ib,ncmp
      integer nwcsim_ngen_of
      external nwcsim_ngen_of
      ngi = nwcsim_ngen_of(i_basis,i_sh)
      ngj = nwcsim_ngen_of(j_basis,j_sh)
      li = smnt_sh(i_sh,i_basis)%am
      lj = smnt_sh(j_sh,j_basis)%am
      nci = (li+1)*(li+2)/2
      ncj = (lj+1)*(lj+2)/2
      nblk = nci*ncj
      nout = nblk*ngi*ngj
      if (nout.gt.leri) call errquit('nwcsim_gen_1e: buffer too small',
     &     nout,BASIS_ERR)
      call nwcsim_gblk_get(nblk)
      do gi=1,ngi
       if (gi.eq.1) then
          shi = smnt_sh(i_sh,i_basis)
       else
          shi = smnt_gsh(nwcsim_goff(i_sh,i_basis)+gi-2)
       endif
       do gj=1,ngj
        if (gj.eq.1) then
           shj = smnt_sh(j_sh,j_basis)
        else
           shj = smnt_gsh(nwcsim_goff(j_sh,j_basis)+gj-2)
        endif
        do m=1,3
         if (m.eq.1) then
            if (.not.dos) cycle
            ncmp = simint_compute_overlap(shi,shj,
     &           nwcsim_gblk(1+nwcsim_gshift))
         elseif (m.eq.2) then
            if (.not.dok) cycle
            ncmp = simint_compute_ke(shi,shj,
     &           nwcsim_gblk(1+nwcsim_gshift))
         else
            if (.not.dov) cycle
            ncmp = simint_compute_potential(ncenters,charges,x,y,z,
     &           shi,shj,nwcsim_gblk(1+nwcsim_gshift))
         endif
         if (ncmp.le.0) call dcopy(nblk,0.0d0,0,
     &        nwcsim_gblk(1+nwcsim_gshift),1)
         do ci=0,nci-1
          do cj=0,ncj-1
           ib = cj + ncj*ci + 1
           io = (gj-1)*ncj+cj + ncj*ngj*((gi-1)*nci+ci) + 1
           if (m.eq.1) s(io) = nwcsim_gblk(nwcsim_gshift+ib)
           if (m.eq.2) t(io) = nwcsim_gblk(nwcsim_gshift+ib)
           if (m.eq.3) v(io) = nwcsim_gblk(nwcsim_gshift+ib)
          enddo
         enddo
        enddo
       enddo
      enddo
      return
      end
      subroutine nwcsim_1cg(i_basis,i_sh,g,lg)
c     integral of the gaussians of shell i_sh over all space, as the
c     overlap with the dummy exponent-0 s shell (int_1cg).  Cartesian
c     block, function index (g-1)*ncart+c for general contractions.
      use nwcsim_shell
      implicit none
#include "errquit.fh"
      integer i_basis,i_sh,lg
      double precision g(lg)
      type(c_simint_shell), target :: shi
      integer ngi,gi,l,nc,ncmp,c
      integer nwcsim_ngen_of
      external nwcsim_ngen_of
      ngi = nwcsim_ngen_of(i_basis,i_sh)
      l = smnt_sh(i_sh,i_basis)%am
      nc = (l+1)*(l+2)/2
      if (nc*ngi.gt.lg) call errquit('nwcsim_1cg: buffer too small',
     &     nc*ngi,BASIS_ERR)
      call nwcsim_gblk_get(nc)
      do gi=1,ngi
         if (gi.eq.1) then
            shi = smnt_sh(i_sh,i_basis)
         else
            shi = smnt_gsh(nwcsim_goff(i_sh,i_basis)+gi-2)
         endif
         ncmp = simint_compute_overlap(shi,zero_sh(i_sh,i_basis),
     &        nwcsim_gblk(1+nwcsim_gshift))
         if (ncmp.le.0) call dcopy(nc,0.0d0,0,
     &        nwcsim_gblk(1+nwcsim_gshift),1)
         do c=1,nc
            g((gi-1)*nc+c) = nwcsim_gblk(nwcsim_gshift+c)
         enddo
      enddo
      return
      end
      subroutine nwcsim_aa_diag(z,cc,l,np,diag)
c     diagonal of the two-center Coulomb self-repulsion (a|a) of one
c     contracted shell at the origin (components 1..ncart), computed
c     with Simint; used by nmcoef2c to normalise fitting bases.
      use nwcsim_shell
      implicit none
#include "errquit.fh"
      integer l,np
      double precision z(np),cc(np),diag(*)
      type(c_simint_shell), target :: sh(1), zsh(1)
      type(c_simint_multi_shellpair), target :: msh
      double precision, allocatable :: blk(:), work(:)
      double precision zex(1),zcf(1)
      integer nc,ncmp,i,sb,sw
      nc = (l+1)*(l+2)/2
      allocate(blk(nc*nc+64))
      allocate(work(4*simint_eri_worksize(0,l)+4096))
      sb = mod(64-int(mod(loc(blk(1)),64_8)),64)/8
      sw = mod(64-int(mod(loc(work(1)),64_8)),64)/8
      zex(1) = 0.0d0
      zcf(1) = 1.0d0
      call simint_initialize_shell(sh(1))
      call simint_initialize_shell(zsh(1))
      call simint_create_shell(np,l,0.0d0,0.0d0,0.0d0,z,cc,sh(1))
      call simint_create_shell(1,0,0.0d0,0.0d0,0.0d0,zex,zcf,zsh(1))
      call simint_initialize_multi_shellpair(msh)
      call simint_create_multi_shellpair(1,sh(1),1,zsh(1),msh,
     &     smnt_screen_method)
      ncmp = simint_compute_eri(msh,msh,smnt_screen_tol,work(1+sw),
     &     blk(1+sb))
c     (the count returned for 2-center blocks is not the number of
c     integrals; only a screened block (<=0) needs special care)
      if (ncmp.le.0) blk = 0.0d0
      do i=1,nc
         diag(i) = blk(sb+i+nc*(i-1))
      enddo
      call simint_free_multi_shellpair(msh)
      call simint_free_shell(sh(1))
      call simint_free_shell(zsh(1))
      deallocate(blk,work)
      return
      end
      subroutine nwcsim_hf1(
     n     ncenters,
     c     charges,
     x     x, y, z,
     I     i_basis,i_sh,
     J     j_basis,j_sh,
     S     s, t, v, leri,
     L     dos, dok, dov)
c      use SimintFortran
      use nwcsim_shell
      implicit none
      integer ncenters
      double precision charges(*),x(*),y(*),z(*)
      integer i_basis        ! basis for bra [in]
      integer j_basis       ! basis for ket [in]
      integer i_sh,j_sh
      logical dos, dok, dov
      integer ncomputed
      double precision s(*)
      double precision t(*)
      double precision v(*)
      integer leri
#include "errquit.fh"
#include "mafdecls.fh"
      integer i
      integer nwcsim_ngen_of
      external nwcsim_ngen_of
      character*10 pname
      parameter(pname="nwcsim_hf1")
#ifdef USE_OPENMP
      integer omp_get_max_threads
      external omp_get_max_threads
#ifdef DEBUG      
      i=omp_get_max_threads()
      write(6,*) 'nwcsim_hf1: omp_get_max_thread=',i
#endif      
#endif      

      if (nwcsim_ngen_of(i_basis,i_sh)*nwcsim_ngen_of(j_basis,j_sh)
     &    .gt.1) then
         call nwcsim_gen_1e(ncenters,charges,x,y,z,i_basis,i_sh,
     &        j_basis,j_sh,s,t,v,leri,dos,dok,dov)
         return
      endif
      ncomputed = 1
      if( dos) then
         ncomputed = simint_compute_overlap(
     I        smnt_sh(i_sh,i_basis),
     J        smnt_sh(j_sh,j_basis),
     C        s)
      endif
      
      if( dok) then
         ncomputed = simint_compute_ke(
     I        smnt_sh(i_sh,i_basis),
     J        smnt_sh(j_sh,j_basis),
     C        t)
      endif
      
      if( dov ) then
         ncomputed = simint_compute_potential(
     N        ncenters,
     C        charges,
     X        x, y, z,
     I        smnt_sh(i_sh,i_basis),
     J        smnt_sh(j_sh,j_basis),
     C        v)
      endif
      
#ifdef DEBUG
      if(dos) then
         write(6,*) ncomputed,' seri ', s(1),s(ncomputed)
         endif
      if(dok) then
         write(6,*) ncomputed,' teri ', t(1),t(ncomputed)
         endif
      if(dov) then
         write(6,*) ncomputed,' veri ', v(1),v(ncomputed)
         endif
#endif
      if(ncomputed.gt.leri)  then
         write(6,*) ' simint: neri=',ncomputed, ' leri=',leri
          call errquit(
     P        pname//'wrong simint buffer size ',ncomputed, BASIS_ERR)
          endif
      if(ncomputed.le.0) call errquit(
     P     pname//'return value from simint ',ncomputed, BASIS_ERR)
cwrong      if(ncomputed.gt.leri) call errquit(
c     P     pname//'ncomputed gt leri ',ncomputed*10000+leri, BASIS_ERR)
 
      return
      end
#else
      subroutine nwcsim_aa_diag()
      implicit none
#include "errquit.fh"
      call errquit('simint is not in this build of NWChem',0,CAPMIS_ERR)
      return
      end
      subroutine nwcsim_1cg()
      implicit none
#include "errquit.fh"
      call errquit('simint is not in this build of NWChem',0,CAPMIS_ERR)
      return
      end
      subroutine nwcsim_hf1()
      implicit none
#include "errquit.fh"
      call errquit(
     $   'simint is not in this build of NWChem',
     $    0, CAPMIS_ERR)
      return
      end
#endif
