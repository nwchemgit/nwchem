C>
C> \ingroup cosmo
C> @{
C>
C> \file moist_host.F
C> NWChem as a host program of the MOIST solvation toolkit
C>
C> MOIST (https://github.com/lukaswittmann/moist) discretises the
C> solute cavity (DROP cavities with SvdW or CFC level sets, iSwiG)
C> with Gaussian surface charges and solves the conductor-like
C> models (CPCM, COSMO) on it. NWChem supplies the potential of the
C> electrons and nuclei on the surface charges and contracts the
C> energy derivatives returned by MOIST with its own quantities.
C> The integrals and the protocol live in moist_ints.c and moist_nw.c.
C>
C> Input (COSMO block):
C>
C>     moist svdw|cfc|iswig [cpcm|cosmo] [nleb N] [prune N] [eps X]
C>
C> The conductor limit is the default (eps = infinity).
C>
c
c     ------------------------------------------------------------------
c     helpers called from moist_nw.c
c     ------------------------------------------------------------------
      subroutine moist_host_errquit(code)
      implicit none
#include "errquit.fh"
      integer code
      call errquit('moist_host: a MOIST call failed (see above)',
     &             code, UNKNOWN_ERR)
      end
c
      subroutine moist_host_dgop(n, x)
      implicit none
#include "global.fh"
      integer n
      double precision x(n)
      integer msg_moist
      parameter (msg_moist = 31337)
      call ga_dgop(msg_moist, x, n, '+')
      end
c
      integer function moist_host_nodeid()
      implicit none
#include "global.fh"
      moist_host_nodeid = ga_nodeid()
      end
c
      integer function moist_host_nnodes()
      implicit none
#include "global.fh"
      moist_host_nnodes = ga_nnodes()
      end
c
c     ------------------------------------------------------------------
c     export of the AO basis: Cartesian shells + the transformation to
c     the AO basis of NWChem (spherical or Cartesian)
c     ------------------------------------------------------------------
      subroutine moist_host_export(basis, primnorm)
      implicit none
#include "errquit.fh"
#include "mafdecls.fh"
#include "global.fh"
#include "bas.fh"
#include "stdio.fh"
      integer basis
      logical primnorm
c
      integer nc, ic, ltype, nprim, ngen, sphcart, iat, ibflo, ibfhi
      integer nsh, ntotp, nct, ntt, nbf, lmax, nfun, ncl, nsph, g, i, k
      integer ish, ip, ic0, it0
      integer l_l, k_l, l_np, k_np, l_po, k_po, l_at, k_at
      integer l_co, k_co, l_ao, k_ao, l_na, k_na, l_to, k_to
      integer l_ex, k_ex, l_cf, k_cf, l_tm, k_tm, l_bf, k_bf
      integer l_sc, k_sc, l_ce, k_ce, l_cc, k_cc
      logical spcart_init
      external spcart_init
      double precision alpha, fn, pi, dfact
      parameter (pi = 3.14159265358979323846d0)
      logical status
c
      if (ma_sizeof(mt_int,1,mt_byte).ne.8) call errquit
     &   ('moist_host: MOIST needs 8-byte default integers',0,0)
c
      status = bas_numcont(basis, nc)
      status = bas_numbf(basis, nbf)
c
c     ----- pass 1: sizes -----
c
      nsh = 0
      ntotp = 0
      nct = 0
      ntt = 0
      lmax = 0
      do ic = 1, nc
         if (.not.bas_continfo(basis, ic, ltype, nprim, ngen, sphcart))
     &      call errquit('moist_host: bas_continfo',ic,BASIS_ERR)
         if (ltype.lt.0) call errquit
     &      ('moist_host: sp shells are not supported',ic,BASIS_ERR)
         ncl = (ltype+1)*(ltype+2)/2
         if (sphcart.eq.1) then
            nfun = 2*ltype+1
         else
            nfun = ncl
         endif
         nsh = nsh + ngen
         ntotp = ntotp + ngen*nprim
         nct = nct + ngen*ncl
         ntt = ntt + ngen*nfun*ncl
         lmax = max(lmax,ltype)
      enddo
c
      if (.not.ma_push_get(mt_int,nsh,'mh l',l_l,k_l)) goto 9000
      if (.not.ma_push_get(mt_int,nsh,'mh nprim',l_np,k_np)) goto 9000
      if (.not.ma_push_get(mt_int,nsh,'mh poff',l_po,k_po)) goto 9000
      if (.not.ma_push_get(mt_int,nsh,'mh atom',l_at,k_at)) goto 9000
      if (.not.ma_push_get(mt_int,nsh,'mh coff',l_co,k_co)) goto 9000
      if (.not.ma_push_get(mt_int,nsh,'mh aoff',l_ao,k_ao)) goto 9000
      if (.not.ma_push_get(mt_int,nsh,'mh nao',l_na,k_na)) goto 9000
      if (.not.ma_push_get(mt_int,nsh,'mh toff',l_to,k_to)) goto 9000
      if (.not.ma_push_get(mt_dbl,ntotp,'mh exps',l_ex,k_ex)) goto 9000
      if (.not.ma_push_get(mt_dbl,ntotp,'mh coef',l_cf,k_cf)) goto 9000
      if (.not.ma_push_get(mt_dbl,ntt,'mh tmat',l_tm,k_tm)) goto 9000
      if (.not.ma_push_get(mt_dbl,400,'mh coefg',l_cc,k_cc)) goto 9000
      call dfill(ntt,0.0d0,dbl_mb(k_tm),1)
c
c     ----- pass 2: shells -----
c
      if (.not.spcart_init(lmax,.true.,.false.)) call errquit
     &   ('moist_host: spcart_init failed',lmax,BASIS_ERR)
      ish = 0
      ip = 0
      ic0 = 0
      it0 = 0
      do ic = 1, nc
         status = bas_continfo(basis, ic, ltype, nprim, ngen, sphcart)
         status = bas_cn2ce(basis, ic, iat)
         status = bas_cn2bfr(basis, ic, ibflo, ibfhi)
         ncl = (ltype+1)*(ltype+2)/2
         if (sphcart.eq.1) then
            nfun = 2*ltype+1
         else
            nfun = ncl
         endif
         nsph = nfun
         if ((ibfhi-ibflo+1).ne.ngen*nfun) call errquit
     &      ('moist_host: unexpected number of functions',ic,BASIS_ERR)
         if (nprim*ngen.gt.400) call errquit
     &      ('moist_host: contraction too long',ic,BASIS_ERR)
c
c        exponents and coefficients (nprim, ngen)
c
         if (.not.ma_push_get(mt_dbl,nprim,'mh e1',l_sc,k_sc)) goto 9000
         status = bas_get_exponent(basis, ic, dbl_mb(k_sc))
         status = bas_get_coeff(basis, ic, dbl_mb(k_cc))
c
c        Cartesian -> AO transformation of this angular momentum
c
         if (.not.ma_push_get(mt_dbl,ncl*ncl,'mh buf',l_bf,k_bf))
     &      goto 9000
         if (.not.ma_push_get(mt_dbl,ncl*ncl,'mh scr',l_ce,k_ce))
     &      goto 9000
         call dfill(ncl*ncl,0.0d0,dbl_mb(k_bf),1)
         do i = 1, ncl
            dbl_mb(k_bf+(i-1)*ncl+i-1) = 1.0d0
         enddo
         if (sphcart.eq.1 .and. ltype.ge.2) then
            call spcart_tran1e(dbl_mb(k_bf), dbl_mb(k_ce),
     &           ncl, ncl, ltype, 1, nsph, ncl, 0, 1, .false.)
         endif
c
         do g = 1, ngen
            int_mb(k_l+ish) = ltype
            int_mb(k_np+ish) = nprim
            int_mb(k_po+ish) = ip
            int_mb(k_at+ish) = iat-1
            int_mb(k_co+ish) = ic0
            int_mb(k_ao+ish) = ibflo-1+(g-1)*nfun
            int_mb(k_na+ish) = nfun
            int_mb(k_to+ish) = it0
            do k = 1, nprim
               alpha = dbl_mb(k_sc+k-1)
               dbl_mb(k_ex+ip+k-1) = alpha
               fn = dbl_mb(k_cc+(g-1)*nprim+k-1)
               if (primnorm) then
c                 (2 alpha/pi)^(3/4) (4 alpha)^(l/2) / sqrt((2l-1)!!)
                  dfact = 1.0d0
                  do i = 1, 2*ltype-1, 2
                     dfact = dfact*i
                  enddo
                  fn = fn*(2.0d0*alpha/pi)**0.75d0
     &                   *(4.0d0*alpha)**(0.5d0*ltype)/sqrt(dfact)
               endif
               dbl_mb(k_cf+ip+k-1) = fn
            enddo
            do k = 1, nfun*ncl
               dbl_mb(k_tm+it0+k-1) = dbl_mb(k_bf+k-1)
            enddo
            ish = ish + 1
            ip = ip + nprim
            ic0 = ic0 + ncl
            it0 = it0 + nfun*ncl
         enddo
         if (.not.ma_pop_stack(l_ce)) goto 9000
         if (.not.ma_pop_stack(l_bf)) goto 9000
         if (.not.ma_pop_stack(l_sc)) goto 9000
      enddo
c
      call moist_nw_set_basis(nsh, nbf, nct, lmax, int_mb(k_l),
     &     int_mb(k_np), int_mb(k_po), dbl_mb(k_ex), dbl_mb(k_cf),
     &     int_mb(k_at), int_mb(k_co), int_mb(k_ao), int_mb(k_na),
     &     int_mb(k_to), dbl_mb(k_tm))
c
      if (.not.ma_chop_stack(l_l)) goto 9000
      return
 9000 call errquit('moist_host_export: memory',0,MA_ERR)
      end
c
c     ------------------------------------------------------------------
c     compare the exported basis with the overlap matrix of NWChem
c     ------------------------------------------------------------------
      subroutine moist_host_overlap_diff(basis, diff)
      implicit none
#include "errquit.fh"
#include "mafdecls.fh"
#include "global.fh"
#include "bas.fh"
#include "stdio.fh"
      integer basis
      double precision diff
      integer nbf, g_s, l_s, k_s, l_m, k_m, i
      logical status
      status = bas_numbf(basis, nbf)
      if (.not.ga_create(mt_dbl,nbf,nbf,'moist S',nbf,0,g_s))
     &   call errquit('moist_host: ga_create S',nbf,GA_ERR)
      call ga_zero(g_s)
      call int_1e_ga(basis, basis, g_s, 'overlap', .false.)
      if (.not.ma_push_get(mt_dbl,nbf*nbf,'mh s1',l_s,k_s))
     &   call errquit('moist_host: ma s1',0,MA_ERR)
      if (.not.ma_push_get(mt_dbl,nbf*nbf,'mh s2',l_m,k_m))
     &   call errquit('moist_host: ma s2',0,MA_ERR)
      call ga_get(g_s, 1, nbf, 1, nbf, dbl_mb(k_s), nbf)
      call moist_nw_overlap(dbl_mb(k_m))
      diff = 0.0d0
      do i = 0, nbf*nbf-1
         diff = max(diff, abs(dbl_mb(k_s+i)-dbl_mb(k_m+i)))
      enddo
      if (diff.gt.1.0d-7 .and. ga_nodeid().eq.0) then
         write(luout,'(a,2i6,1p,2e14.5)') ' moist ovl dbg: nbf,diag1/2',
     &      nbf, 0, dbl_mb(k_s), dbl_mb(k_m)
         write(luout,'(a,1p,4e14.5)') ' moist ovl dbg: S(1,1..2) nw/mo',
     &      dbl_mb(k_s), dbl_mb(k_s+nbf), dbl_mb(k_m), dbl_mb(k_m+nbf)
         write(luout,'(a,1p,2e14.5)') ' moist ovl dbg: last diag',
     &      dbl_mb(k_s+nbf*nbf-1), dbl_mb(k_m+nbf*nbf-1)
      endif
      if (.not.ma_chop_stack(l_s))
     &   call errquit('moist_host: ma_chop',0,MA_ERR)
      if (.not.ga_destroy(g_s))
     &   call errquit('moist_host: ga_destroy',0,GA_ERR)
      end
c
      subroutine moist_host_verify(basis)
      implicit none
#include "errquit.fh"
#include "global.fh"
#include "stdio.fh"
#include "moist_nw.fh"
      integer basis
      double precision diff
c     the scf module initialises COSMO before the integral package has
c     normalised the contractions: export again now that it has
      call moist_host_export(basis, moist_primnorm)
      call moist_host_overlap_diff(basis, diff)
      if (diff.gt.1.0d-7 .and. .not.moist_primnorm) then
         moist_primnorm = .true.
         call moist_host_export(basis, .true.)
         call moist_host_overlap_diff(basis, diff)
      endif
      if (ga_nodeid().eq.0) then
         write(luout,9000) diff, moist_primnorm
      endif
      if (diff.gt.1.0d-7) call errquit
     &   ('moist_host: exported basis does not reproduce overlap',
     &    0, BASIS_ERR)
      moist_checked = .true.
 9000 format(/,2x,'MOIST host: overlap check  max|dS| =',1p,e10.2,
     &       '  (primitive normalisation applied: ',l1,')')
      end
c
c     ------------------------------------------------------------------
c     setup at the start of every calculation (called by
c     cosmo_initialize): returns without effect if MOIST is not asked
c     ------------------------------------------------------------------
      subroutine moist_host_setup(rtdb, geom, basis)
      implicit none
#include "errquit.fh"
#include "mafdecls.fh"
#include "global.fh"
#include "geom.fh"
#include "bas.fh"
#include "rtdb.fh"
#include "stdio.fh"
#include "nwc_const.fh"
#include "moist_nw.fh"
      integer rtdb, geom, basis
c
      integer icav, imodel, nleb, nprune, nat, i, atn
      double precision eps, charge, rho
      integer l_tag, k_tag, l_c, k_c, l_q, k_q, l_z, k_z, l_r, k_r
      integer one, zero_i
      character*2 symb
      character*16 elem
      logical status
c
      moist_on = .false.
      icav = 0
      if (.not.rtdb_get(rtdb,'cosmo:moist',mt_int,1,icav)) icav = 0
      if (icav.le.0) return
c
      imodel = 1
      nleb = 0
      nprune = -1
      eps = 0.0d0
      status = rtdb_get(rtdb,'cosmo:moist_model',mt_int,1,imodel)
      status = rtdb_get(rtdb,'cosmo:moist_nleb',mt_int,1,nleb)
      status = rtdb_get(rtdb,'cosmo:moist_prune',mt_int,1,nprune)
      status = rtdb_get(rtdb,'cosmo:moist_eps',mt_dbl,1,eps)
      charge = 0.0d0
      status = rtdb_get(rtdb,'charge',mt_dbl,1,charge)
c
      if (.not.geom_ncent(geom,nat))
     &   call errquit('moist_host: geom_ncent',0,GEOM_ERR)
      if (.not.ma_push_get(mt_byte,16*nat,'mh tag',l_tag,k_tag))
     &   call errquit('moist_host: ma tag',0,MA_ERR)
      if (.not.ma_push_get(mt_dbl,3*nat,'mh xyz',l_c,k_c))
     &   call errquit('moist_host: ma xyz',0,MA_ERR)
      if (.not.ma_push_get(mt_dbl,nat,'mh q',l_q,k_q))
     &   call errquit('moist_host: ma q',0,MA_ERR)
      if (.not.ma_push_get(mt_int,nat,'mh z',l_z,k_z))
     &   call errquit('moist_host: ma z',0,MA_ERR)
      if (.not.ma_push_get(mt_dbl,nat,'mh rad',l_r,k_r))
     &   call errquit('moist_host: ma rad',0,MA_ERR)
      if (.not.geom_cart_get(geom,nat,byte_mb(k_tag),dbl_mb(k_c),
     &                       dbl_mb(k_q)))
     &   call errquit('moist_host: geom_cart_get',0,GEOM_ERR)
      do i = 1, nat
         if (.not.geom_tag_to_element(byte_mb(k_tag+16*(i-1)),
     &                                symb,elem,atn))
     &      call errquit('moist_host: unknown element',i,GEOM_ERR)
         if (atn.le.0) call errquit
     &      ('moist_host: point charges/ghost atoms are not supported',
     &       i,GEOM_ERR)
         int_mb(k_z+i-1) = atn
         dbl_mb(k_r+i-1) = 0.0d0
      enddo
c
      one = 6
      status = rtdb_get(rtdb,'cosmo:moist_radii',mt_int,1,one)
      rho = 0.0d0
      status = rtdb_get(rtdb,'cosmo:moist_rho',mt_dbl,1,rho)
      moist_primnorm = .false.
      moist_checked = .false.
      call moist_host_export(basis, .false.)
      call moist_nw_init(nat, int_mb(k_z), dbl_mb(k_c), charge,
     &     dbl_mb(k_q), icav, imodel, one, dbl_mb(k_r), nleb, nprune,
     &     eps, rho)
c
      if (.not.ma_chop_stack(l_tag))
     &   call errquit('moist_host: ma_chop',0,MA_ERR)
      moist_on = .true.
      if (ga_nodeid().eq.0) write(luout,9000) icav, imodel, nleb
 9000 format(/,2x,'MOIST cavity ',i2,' model ',i2,' nleb ',i5,
     &       ' (replaces the COSMO charges)')
      end
c
c     ------------------------------------------------------------------
c     total AO density from the density matrices of the SCF
c     ------------------------------------------------------------------
      subroutine moist_host_density(basis, ipol, g_dens_in, k_d, l_d)
      implicit none
#include "errquit.fh"
#include "mafdecls.fh"
#include "global.fh"
#include "bas.fh"
      integer basis, ipol, g_dens_in(*), k_d, l_d
      integer nbf, l_t, k_t, i
      logical status
      status = bas_numbf(basis, nbf)
      if (.not.ma_push_get(mt_dbl,nbf*nbf,'mh dens',l_d,k_d))
     &   call errquit('moist_host: ma dens',0,MA_ERR)
      call ga_get(g_dens_in(1), 1, nbf, 1, nbf, dbl_mb(k_d), nbf)
      if (ipol.eq.2) then
         if (.not.ma_push_get(mt_dbl,nbf*nbf,'mh dens2',l_t,k_t))
     &      call errquit('moist_host: ma dens2',0,MA_ERR)
         call ga_get(g_dens_in(2), 1, nbf, 1, nbf, dbl_mb(k_t), nbf)
         do i = 0, nbf*nbf-1
            dbl_mb(k_d+i) = dbl_mb(k_d+i) + dbl_mb(k_t+i)
         enddo
         if (.not.ma_pop_stack(l_t))
     &      call errquit('moist_host: ma pop',0,MA_ERR)
      endif
      end
c
c     ------------------------------------------------------------------
c     solvation energy: replaces cosmo_charges_from_dmat
c     ------------------------------------------------------------------
      subroutine moist_host_energy(basis, ecos, ipol, g_dens_in)
      implicit none
#include "errquit.fh"
#include "mafdecls.fh"
#include "global.fh"
#include "stdio.fh"
#include "moist_nw.fh"
      integer basis, ipol, g_dens_in(*)
      double precision ecos
      integer l_d, k_d
      if (.not.moist_checked) call moist_host_verify(basis)
      call moist_host_density(basis, ipol, g_dens_in, k_d, l_d)
      call moist_nw_energy(dbl_mb(k_d), ecos)
      if (.not.ma_pop_stack(l_d))
     &   call errquit('moist_host: ma pop',0,MA_ERR)
      end
c
c     ------------------------------------------------------------------
c     Fock contribution of the last evaluation: replaces cosmo_fock
c     ------------------------------------------------------------------
      subroutine moist_host_fock(basis, g)
      implicit none
#include "errquit.fh"
#include "mafdecls.fh"
#include "global.fh"
#include "bas.fh"
      integer basis, g
      integer nbf, l_f, k_f
      logical status
      status = bas_numbf(basis, nbf)
      if (.not.ma_push_get(mt_dbl,nbf*nbf,'mh fock',l_f,k_f))
     &   call errquit('moist_host: ma fock',0,MA_ERR)
      call dfill(nbf*nbf,0.0d0,dbl_mb(k_f),1)
      call ga_sync()
      call moist_nw_fock(dbl_mb(k_f))
      if (ga_nodeid().eq.0)
     &   call ga_acc(g, 1, nbf, 1, nbf, dbl_mb(k_f), nbf, 1.0d0)
      call ga_sync()
      if (.not.ma_pop_stack(l_f))
     &   call errquit('moist_host: ma pop',0,MA_ERR)
      end
c
c     ------------------------------------------------------------------
c     gradient of the solvation energy at the density g_dens (total):
c     frc(3,nat) receives the complete result on process 0 (zero on the
c     others, the caller sums over the processes)
c     ------------------------------------------------------------------
      subroutine moist_host_gradient(basis, g_dens, nat, frc)
      implicit none
#include "errquit.fh"
#include "mafdecls.fh"
#include "global.fh"
      integer basis, g_dens, nat
      double precision frc(3,nat)
      integer l_d, k_d, l_g, k_g, i
      integer gd(1)
      gd(1) = g_dens
      call moist_host_density(basis, 1, gd, k_d, l_d)
      if (.not.ma_push_get(mt_dbl,3*nat,'mh grad',l_g,k_g))
     &   call errquit('moist_host: ma grad',0,MA_ERR)
      call moist_nw_gradient(dbl_mb(k_d), dbl_mb(k_g))
      if (ga_nodeid().eq.0) then
         do i = 1, nat
            frc(1,i) = frc(1,i) + dbl_mb(k_g+3*(i-1))
            frc(2,i) = frc(2,i) + dbl_mb(k_g+3*(i-1)+1)
            frc(3,i) = frc(3,i) + dbl_mb(k_g+3*(i-1)+2)
         enddo
      endif
      if (.not.ma_chop_stack(l_d))
     &   call errquit('moist_host: ma chop',0,MA_ERR)
      end
C>
C> @}
c
c     ------------------------------------------------------------------
c     input:  moist svdw|cfc|iswig|iso [cpcm|cosmo] [nleb N] [prune N]
c                   [eps X] [radii gauss|cpcm|smd|d3|cosmo|bondi]
c     ------------------------------------------------------------------
      subroutine moist_input(rtdb)
      implicit none
#include "errquit.fh"
#include "inp.fh"
#include "rtdb.fh"
#include "mafdecls.fh"
      integer rtdb
      character*32 token
      integer icav, imodel, ival
      double precision x
      icav = 0
      imodel = 1
 10   if (.not.inp_a(token)) goto 20
      if (inp_compare(.false.,'svdw',token)) then
         icav = 1
      else if (inp_compare(.false.,'cfc',token)) then
         icav = 2
      else if (inp_compare(.false.,'iswig',token)) then
         icav = 3
      else if (inp_compare(.false.,'iso',token)) then
         icav = 4
      else if (inp_compare(.false.,'rho',token)) then
         if (.not.inp_f(x)) call errquit('moist: rho',0,INPUT_ERR)
         if (.not.rtdb_put(rtdb,'cosmo:moist_rho',mt_dbl,1,x))
     &      call errquit('moist: rtdb put',0,RTDB_ERR)
      else if (inp_compare(.false.,'radii',token)) then
         if (.not.inp_a(token)) call errquit('moist: radii',0,INPUT_ERR)
         ival = 0
         if (inp_compare(.false.,'cpcm',token)) ival = 1
         if (inp_compare(.false.,'smd',token)) ival = 2
         if (inp_compare(.false.,'d3',token)) ival = 3
         if (inp_compare(.false.,'cosmo',token)) ival = 4
         if (inp_compare(.false.,'bondi',token)) ival = 5
         if (inp_compare(.false.,'gauss',token)) ival = 6
         if (ival.eq.0) call errquit('moist: unknown radii '//token,0,
     &      INPUT_ERR)
         if (.not.rtdb_put(rtdb,'cosmo:moist_radii',mt_int,1,ival))
     &      call errquit('moist: rtdb put',0,RTDB_ERR)
      else if (inp_compare(.false.,'cpcm',token)) then
         imodel = 1
      else if (inp_compare(.false.,'cosmo',token)) then
         imodel = 2
      else if (inp_compare(.false.,'nleb',token)) then
         if (.not.inp_i(ival)) call errquit('moist: nleb',0,INPUT_ERR)
         if (.not.rtdb_put(rtdb,'cosmo:moist_nleb',mt_int,1,ival))
     &      call errquit('moist: rtdb put',0,RTDB_ERR)
      else if (inp_compare(.false.,'prune',token)) then
         if (.not.inp_i(ival)) call errquit('moist: prune',0,INPUT_ERR)
         if (.not.rtdb_put(rtdb,'cosmo:moist_prune',mt_int,1,ival))
     &      call errquit('moist: rtdb put',0,RTDB_ERR)
      else if (inp_compare(.false.,'eps',token)) then
         if (.not.inp_f(x)) call errquit('moist: eps',0,INPUT_ERR)
         if (.not.rtdb_put(rtdb,'cosmo:moist_eps',mt_dbl,1,x))
     &      call errquit('moist: rtdb put',0,RTDB_ERR)
      else
         call errquit('moist: unknown option '//token,0,INPUT_ERR)
      endif
      goto 10
 20   if (icav.eq.0) call errquit
     &   ('moist: give svdw, cfc or iswig',0,INPUT_ERR)
      if (.not.rtdb_put(rtdb,'cosmo:moist',mt_int,1,icav))
     &   call errquit('moist: rtdb put',0,RTDB_ERR)
      if (.not.rtdb_put(rtdb,'cosmo:moist_model',mt_int,1,imodel))
     &   call errquit('moist: rtdb put',0,RTDB_ERR)
      end
