      block data nwcsim_shpair
*
* $Id$
*
      implicit none
c#include "nwcsim_hf.fh"
      integer cache1,cache2,cache3,cache4
      common/nwcsim_shpair_cache/ cache1,cache2,cache3,cache4
      data  cache1,cache2,cache3,cache4/-1,-1,-1,-1/
      end

#ifdef USE_SIMINT
      subroutine nwcsim_hf2(ij_basis,i_sh,j_sh,
     J     kl_basis,k_sh,l_sh,
     O     ncomputed, eri,leri,scr,lscr)
c      use SimintFortran
      use nwcsim_shell
      implicit none
      integer ij_basis        ! basis for bra [in]
      integer kl_basis       ! basis for ket [in]
      integer i_sh,j_sh,k_sh,l_sh
      integer ncomputed
      double precision eri(*)
      integer leri
      double precision scr(*)
      integer lscr
#include "errquit.fh"
#include "mafdecls.fh"
#include "global.fh"
#define DEBUG_ 1
#ifdef DEBUG
      double precision, pointer :: p1(:), p2(:),p3(:),p4(:)
#endif
      integer i
      character*10 pname
      integer*4 zerod
      parameter(zerod=0)
      integer gbas(4), gsh(4)
      logical nwcsim_gen_4c
      external nwcsim_gen_4c
#include "nwcsim_hf.fh"
      pname="nwcsim_hf2"
      gbas = (/ij_basis,ij_basis,kl_basis,kl_basis/)
      gsh = (/i_sh,j_sh,k_sh,l_sh/)
      if (nwcsim_gen_4c(0,gbas,gsh,0,0,ncomputed,eri,leri,scr))
     &    return
c
c      match  ijkl shell to simint shell

c
      if(nwcsim_cache(ij_basis,i_sh).ne.cache1.or.
     O     nwcsim_cache(ij_basis,j_sh).ne.cache2) then
         call simint_create_multi_shellpair(1, smnt_sh(i_sh,ij_basis),1, 
     S        smnt_sh(j_sh,ij_basis), bra_msh, smnt_screen_method)
         cache1=nwcsim_cache(ij_basis,i_sh)
         cache2=nwcsim_cache(ij_basis,j_sh)
      endif
      if(nwcsim_cache(kl_basis,k_sh).ne.cache3.or.
     O     nwcsim_cache(kl_basis,l_sh).ne.cache4) then
         call simint_create_multi_shellpair(1,smnt_sh(k_sh,kl_basis),
     S        1,smnt_sh(l_sh,kl_basis), ket_msh, smnt_screen_method)
         cache3=nwcsim_cache(kl_basis,k_sh)
         cache4=nwcsim_cache(kl_basis,l_sh)
      endif
#ifdef DEBUG
      write(6,'(a,2i10)') ' basis tags ',ij_basis,kl_basis
      write(6,'(4i10)') i_sh,j_sh,k_sh,l_sh
      call C_F_POINTER(bra_msh%alpha, p1, shape=[bra_msh%nprim])
      call C_F_POINTER(bra_msh%prefac, p2, shape=[bra_msh%nprim])
      call C_F_POINTER(bra_msh%ab_x, p3, shape=[bra_msh%nprim])
      call C_F_POINTER(bra_msh%pa_x, p4, shape=[bra_msh%nprim])
      
      write(*,*) "Shell Pair info"
      do i = 1, bra_msh%nprim
        write(*,*) p1(i), p2(i),p3(i),p4(i)
      end do
#endif

c#ifdef SIMINT_GRADIENT
c      ncomputed = simint_compute_eri_deriv(zerod,bra_msh, ket_msh,
c     c     smnt_screen_tol,
c     C     scr, eri)
c#else
      ncomputed = simint_compute_eri(bra_msh, ket_msh,
     C     smnt_screen_tol,
     C     scr, eri)
c#endif

#ifdef DEBUG
      write(6,*) ncomputed,' eri ', eri(1),eri(ncomputed)
      if (.not.ma_verify_allocator_stuff()) stop ' ma ck 2b'
#endif
c     Simint returns -1 when its screening (int:smnt_screen_tol) drops the
c     whole quartet: that is a block of zeros, not an error
      if(ncomputed.le.0) call nwcsim_zero_block(ncomputed,eri,leri,1)
cwrong      if(ncomputed.gt.leri) call errquit(
c     P     pname//'ncomputed gt leri ',ncomputed*10000+leri, BASIS_ERR)
 
      return
      end
      subroutine nwcsim_hf2_3c(i_basis,i_sh,jk_basis,j_sh,k_sh,
     O     ncomputed, eri,leri,scr,lscr)
c      use SimintFortran
      use nwcsim_shell
      implicit none
      integer i_basis        ! basis for bra [in]
      integer jk_basis       ! basis for ket [in]
      integer i_sh,j_sh,k_sh ! [in]
      integer ncomputed
      double precision eri(*)
      integer leri
      double precision scr(*)
      integer lscr
#include "errquit.fh"
#include "mafdecls.fh"
#include "global.fh"
      integer i
      character*10 pname
      integer gbas(4), gsh(4)
      logical nwcsim_gen_4c
      external nwcsim_gen_4c
#include "nwcsim_hf.fh"
      pname="nwcsim_hf2_3c"
      gbas = (/i_basis,i_basis,jk_basis,jk_basis/)
      gsh = (/i_sh,i_sh,j_sh,k_sh/)
      if (nwcsim_gen_4c(0,gbas,gsh,1,0,ncomputed,eri,leri,scr))
     &    return
c
c      match  ijkl shell to simint shell

c
      if(nwcsim_cache(i_basis,i_sh).ne.cache1.or.cache2.ne.0) then
         call simint_create_multi_shellpair(1,smnt_sh(i_sh,i_basis),
     S        1,zero_sh(i_sh,i_basis), bra_msh, smnt_screen_method)
         cache1=nwcsim_cache(i_basis,i_sh)
         cache2=0
      endif
      if(nwcsim_cache(jk_basis,j_sh).ne.cache3.or.
     O     nwcsim_cache(jk_basis,k_sh).ne.cache4) then
      call simint_create_multi_shellpair(1, smnt_sh(j_sh,jk_basis), 1, 
     S     smnt_sh(k_sh,jk_basis), ket_msh, smnt_screen_method)
         cache3=nwcsim_cache(jk_basis,j_sh)
         cache4=nwcsim_cache(jk_basis,k_sh)
      endif
      ncomputed = simint_compute_eri(bra_msh, ket_msh, smnt_screen_tol, 
     C     scr, eri)
#ifdef DEBUG
      write(6,*) ' eri ', eri(1),eri(ncomputed)
      if (.not.ma_verify_allocator_stuff()) stop ' ma ck 2b'
#endif
      if(ncomputed.le.0) call nwcsim_zero_block(ncomputed,eri,leri,1)
      if(ncomputed.gt.leri) call errquit(
     P     pname//'ncomputed gt leri ',ncomputed*10000+leri, BASIS_ERR)
 
      return
      end
      subroutine nwcsim_hf2_2c(i_basis,i_sh,j_basis,j_sh,
     O     ncomputed, eri,leri,scr,lscr)
c      use SimintFortran
      use nwcsim_shell
      implicit none
      integer i_basis        ! basis for bra [in]
      integer j_basis       ! basis for ket [in]
      integer i_sh,j_sh ! [in]
      integer ncomputed
      double precision eri(*)
      integer leri
      double precision scr(*)
      integer lscr
#include "errquit.fh"
#include "mafdecls.fh"
#define DEBUG_ 1
      integer i
       character*10 pname
      integer gbas(4), gsh(4)
      logical nwcsim_gen_4c
      external nwcsim_gen_4c
#include "nwcsim_hf.fh"
      pname="nwcsim_hf2_2c"
      gbas = (/i_basis,i_basis,j_basis,j_basis/)
      gsh = (/i_sh,i_sh,j_sh,j_sh/)
      if (nwcsim_gen_4c(0,gbas,gsh,1,1,ncomputed,eri,leri,scr))
     &    return
c
c      match  ijkl shell to simint shell

c
      if(nwcsim_cache(i_basis,i_sh).ne.cache1.or.cache2.ne.0) then
         call simint_create_multi_shellpair(1,smnt_sh(i_sh,i_basis),
     S        1,zero_sh(i_sh,i_basis), bra_msh, smnt_screen_method)
         cache1=nwcsim_cache(i_basis,i_sh)
         cache2=0
      endif
      if(nwcsim_cache(j_basis,j_sh).ne.cache3.or.cache4.ne.0) then
         call simint_create_multi_shellpair(1, smnt_sh(j_sh,j_basis), 1, 
     S        zero_sh(j_sh,j_basis), ket_msh, smnt_screen_method)
         cache3=nwcsim_cache(j_basis,j_sh)
         cache4=0
      endif
      ncomputed = simint_compute_eri(bra_msh, ket_msh,
     S     smnt_screen_tol,
     C     scr, eri)
c     Simint returns -1 when its screening (int:smnt_screen_tol) drops the
c     whole quartet: that is a block of zeros, not an error
      if(ncomputed.le.0) call nwcsim_zero_block(ncomputed,eri,leri,1)
c      if(ncomputed.gt.leri) call errquit(
c     P     pname//'ncomputed gt leri ',ncomputed*10000+leri, BASIS_ERR)
 
      return
      end
#ifdef SIMINT_GRADIENT
      subroutine nwcsim_hf2d(ij_basis,i_sh,j_sh,
     J     kl_basis,k_sh,l_sh,
     O     ncomputed, eri,leri,scr,lscr)
c      use SimintFortran
      use nwcsim_shell
      implicit none
      integer ij_basis        ! basis for bra [in]
      integer kl_basis       ! basis for ket [in]
      integer i_sh,j_sh,k_sh,l_sh
      integer ncomputed
      double precision eri(*)
      integer leri
      double precision scr(*)
      integer lscr
#include "errquit.fh"
#include "mafdecls.fh"
c      use iso_c_binding
c      type(c_simint_multi_shellpair), target :: bra_msh, ket_msh
      integer i
       character*10 pname
      integer gbas(4), gsh(4)
      logical nwcsim_gen_4c
      external nwcsim_gen_4c
#include "nwcsim_hf.fh"
      pname="nwcsim_hf2d"
      gbas = (/ij_basis,ij_basis,kl_basis,kl_basis/)
      gsh = (/i_sh,j_sh,k_sh,l_sh/)
      if (nwcsim_gen_4c(1,gbas,gsh,0,0,ncomputed,eri,leri,scr))
     &    return
c
c      match  ijkl shell to simint shell

c
c      call simint_initialize_multi_shellpair(bra_msh)
c      call simint_initialize_multi_shellpair(ket_msh)

      if(nwcsim_cache(ij_basis,i_sh).ne.cache1.or.
     O     nwcsim_cache(ij_basis,j_sh).ne.cache2) then
         call simint_create_multi_shellpair(1, smnt_sh(i_sh,ij_basis),1, 
     S        smnt_sh(j_sh,ij_basis), bra_msh, smnt_screen_method)
         cache1=nwcsim_cache(ij_basis,i_sh)
         cache2=nwcsim_cache(ij_basis,j_sh)
      endif
      if(nwcsim_cache(kl_basis,k_sh).ne.cache3.or.
     O     nwcsim_cache(kl_basis,l_sh).ne.cache4) then
         call simint_create_multi_shellpair(1,smnt_sh(k_sh,kl_basis),
     S        1,smnt_sh(l_sh,kl_basis), ket_msh, smnt_screen_method)
         cache3=nwcsim_cache(kl_basis,k_sh)
         cache4=nwcsim_cache(kl_basis,l_sh)
      endif

      ncomputed = simint_compute_eri_deriv(smnt_deriv,bra_msh, ket_msh,
     S     smnt_screen_tol,
     C     scr, eri)
c      call simint_free_multi_shellpair(bra_msh)
c      call simint_free_multi_shellpair(ket_msh)
      if(ncomputed.le.0) call nwcsim_zero_block(ncomputed,eri,leri,12)
      if(ncomputed.gt.leri) call errquit(
     P     pname//'ncomputed gt leri ',ncomputed*10000+leri, BASIS_ERR)
 
      return
      end
      subroutine nwcsim_hf2d_2c(i_basis,i_sh,
     J     j_basis,j_sh,
     O     ncomputed, eri,leri,scr,lscr)
c      use SimintFortran
      use nwcsim_shell
      implicit none
      integer i_basis        ! basis for bra [in]
      integer j_basis       ! basis for ket [in]
      integer i_sh,j_sh
      integer ncomputed
      double precision eri(*)
      integer leri
      double precision scr(*)
      integer lscr
#include "errquit.fh"
#include "mafdecls.fh"
c      use iso_c_binding
c      type(c_simint_multi_shellpair), target :: bra_msh, ket_msh
      integer i
       character*10 pname
      integer gbas(4), gsh(4)
      logical nwcsim_gen_4c
      external nwcsim_gen_4c
#include "nwcsim_hf.fh"
      pname="nwcsim_hf2d_2c"
      gbas = (/i_basis,i_basis,j_basis,j_basis/)
      gsh = (/i_sh,i_sh,j_sh,j_sh/)
      if (nwcsim_gen_4c(1,gbas,gsh,1,1,ncomputed,eri,leri,scr))
     &    return
c
c      match  ijkl shell to simint shell

c
c      call simint_initialize_multi_shellpair(bra_msh)
c      call simint_initialize_multi_shellpair(ket_msh)

      if(nwcsim_cache(i_basis,i_sh).ne.cache1.or.cache2.ne.0) then
         call simint_create_multi_shellpair(1,smnt_sh(i_sh,i_basis),
     S        1,zero_sh(i_sh,i_basis), bra_msh, smnt_screen_method)
         cache1=nwcsim_cache(i_basis,i_sh)
         cache2=0
      endif
      if(nwcsim_cache(j_basis,j_sh).ne.cache3.or.cache4.ne.0) then
         call simint_create_multi_shellpair(1, smnt_sh(j_sh,j_basis), 1, 
     S        zero_sh(j_sh,j_basis), ket_msh, smnt_screen_method)
         cache3=nwcsim_cache(j_basis,j_sh)
         cache4=0
      endif

      ncomputed = simint_compute_eri_deriv(smnt_deriv,bra_msh, ket_msh,
     S     smnt_screen_tol,
     C     scr, eri)
c      call simint_free_multi_shellpair(bra_msh)
c      call simint_free_multi_shellpair(ket_msh)
      if(ncomputed.le.0) call nwcsim_zero_block(ncomputed,eri,leri,12)
      if(ncomputed.gt.leri) call errquit(
     P     pname//'ncomputed gt leri ',ncomputed*10000+leri, BASIS_ERR)
 
      return
      end
      subroutine nwcsim_hf2d_3c(i_basis,i_sh,
     J     jk_basis,j_sh,k_sh,
     O     ncomputed, eri,leri,scr,lscr)
c      use SimintFortran
      use nwcsim_shell
      implicit none
      integer i_basis        ! basis for bra [in]
      integer jk_basis       ! basis for ket [in]
      integer i_sh,j_sh,k_sh
      integer ncomputed
      double precision eri(*)
      integer leri
      double precision scr(*)
      integer lscr
#include "errquit.fh"
#include "mafdecls.fh"
c      use iso_c_binding
c      type(c_simint_multi_shellpair), target :: bra_msh, ket_msh
      integer i
       character*10 pname
      integer gbas(4), gsh(4)
      logical nwcsim_gen_4c
      external nwcsim_gen_4c
#include "nwcsim_hf.fh"
      pname="nwcsim_hf2d_3c"
      gbas = (/i_basis,i_basis,jk_basis,jk_basis/)
      gsh = (/i_sh,i_sh,j_sh,k_sh/)
      if (nwcsim_gen_4c(1,gbas,gsh,1,0,ncomputed,eri,leri,scr))
     &    return
c
c      match  ijkl shell to simint shell

      if(nwcsim_cache(i_basis,i_sh).ne.cache1.or.cache2.ne.0) then
         call simint_create_multi_shellpair(1,smnt_sh(i_sh,i_basis),
     S        1,zero_sh(i_sh,i_basis), bra_msh, smnt_screen_method)
         cache1=nwcsim_cache(i_basis,i_sh)
         cache2=0
      endif
      if(nwcsim_cache(jk_basis,j_sh).ne.cache3.or.
     O     nwcsim_cache(jk_basis,k_sh).ne.cache4) then
      call simint_create_multi_shellpair(1, smnt_sh(j_sh,jk_basis), 1, 
     S     smnt_sh(k_sh,jk_basis), ket_msh, smnt_screen_method)
         cache3=nwcsim_cache(jk_basis,j_sh)
         cache4=nwcsim_cache(jk_basis,k_sh)
      endif

      ncomputed = simint_compute_eri_deriv(smnt_deriv,bra_msh, ket_msh,
     s     smnt_screen_tol,
     C     scr, eri)
      if(ncomputed.le.0) call nwcsim_zero_block(ncomputed,eri,leri,12)
      if(ncomputed.gt.leri) call errquit(
     P     pname//'ncomputed gt leri ',ncomputed*10000+leri, BASIS_ERR)
 
      return
      end
      subroutine nwcsim_gblk_get(n)
c     make nwcsim_gblk hold n doubles starting at a 64-byte aligned
c     element nwcsim_gblk(1+nwcsim_gshift) (Simint vector kernels need
c     aligned buffers, like the MA ones NWChem normally passes)
      use nwcsim_shell
      implicit none
      integer n
      integer*8 addr
      if (allocated(nwcsim_gblk)) then
         if (size(nwcsim_gblk).lt.n+8) deallocate(nwcsim_gblk)
      endif
      if (.not.allocated(nwcsim_gblk)) allocate(nwcsim_gblk(n+8))
      addr = loc(nwcsim_gblk(1))
      nwcsim_gshift = mod(64-int(mod(addr,64_8)),64)/8
      return
      end
      integer function nwcsim_ngen_of(bas,sh)
c     number of contracted functions of a shell (1 = segmented)
      use nwcsim_shell
      implicit none
      integer bas,sh
      nwcsim_ngen_of = max(1,nwcsim_ngen(sh,bas))
      return
      end
      subroutine nwcsim_mkpair(b1,s1,g1,b2,s2,g2,izero,which)
c     build the Simint shell pair of contractions g1 of (b1,s1) and g2 of
c     (b2,s2); izero: the second member is the dummy s shell of (b1,s1)
      use nwcsim_shell
      implicit none
      integer b1,s1,g1,b2,s2,g2,izero,which
      integer o1,o2
      if (which.eq.1) then
      o1 = nwcsim_goff(s1,b1)+g1-2
      o2 = nwcsim_goff(s2,b2)+g2-2
      if (izero.ne.0) then
         if (g1.eq.1) then
            call simint_create_multi_shellpair(1,smnt_sh(s1,b1),1,
     S           zero_sh(s1,b1),bra_msh,smnt_screen_method)
         else
            call simint_create_multi_shellpair(1,smnt_gsh(o1),1,
     S           zero_sh(s1,b1),bra_msh,smnt_screen_method)
         endif
      elseif (g1.eq.1.and.g2.eq.1) then
         call simint_create_multi_shellpair(1,smnt_sh(s1,b1),1,
     S        smnt_sh(s2,b2),bra_msh,smnt_screen_method)
      elseif (g1.eq.1) then
         call simint_create_multi_shellpair(1,smnt_sh(s1,b1),1,
     S        smnt_gsh(o2),bra_msh,smnt_screen_method)
      elseif (g2.eq.1) then
         call simint_create_multi_shellpair(1,smnt_gsh(o1),1,
     S        smnt_sh(s2,b2),bra_msh,smnt_screen_method)
      else
         call simint_create_multi_shellpair(1,smnt_gsh(o1),1,
     S        smnt_gsh(o2),bra_msh,smnt_screen_method)
      endif
      else
      o1 = nwcsim_goff(s1,b1)+g1-2
      o2 = nwcsim_goff(s2,b2)+g2-2
      if (izero.ne.0) then
         if (g1.eq.1) then
            call simint_create_multi_shellpair(1,smnt_sh(s1,b1),1,
     S           zero_sh(s1,b1),ket_msh,smnt_screen_method)
         else
            call simint_create_multi_shellpair(1,smnt_gsh(o1),1,
     S           zero_sh(s1,b1),ket_msh,smnt_screen_method)
         endif
      elseif (g1.eq.1.and.g2.eq.1) then
         call simint_create_multi_shellpair(1,smnt_sh(s1,b1),1,
     S        smnt_sh(s2,b2),ket_msh,smnt_screen_method)
      elseif (g1.eq.1) then
         call simint_create_multi_shellpair(1,smnt_sh(s1,b1),1,
     S        smnt_gsh(o2),ket_msh,smnt_screen_method)
      elseif (g2.eq.1) then
         call simint_create_multi_shellpair(1,smnt_gsh(o1),1,
     S        smnt_sh(s2,b2),ket_msh,smnt_screen_method)
      else
         call simint_create_multi_shellpair(1,smnt_gsh(o1),1,
     S        smnt_gsh(o2),ket_msh,smnt_screen_method)
      endif
      endif
      return
      end
      logical function nwcsim_gen_4c(ideriv,bas,sh,izb,izk,
     O     ncomputed,eri,leri,scr)
c     Quartets containing general contractions (ngen>1, e.g. ANO/Roos).
c     Each contracted function is a segmented Simint shell, so the block
c     is assembled from ngen(1)*..*ngen(4) Simint quartets.
c     NWChem layout of a general shell: function index = (g-1)*ncart+c
c     (contraction outer, cartesian component inner); the quartet block
c     is (l,k,j,i), l fastest; first derivatives are (3,4,nint).
c     izb/izk: the 2nd shell of the bra/ket is the dummy zero shell
c     (3c/2c integrals).  Returns .false. and does nothing when no shell
c     is a general contraction.
      use nwcsim_shell
      implicit none
#include "errquit.fh"
      integer ideriv                 ! 0 integrals, 1 first derivatives
      integer bas(4), sh(4)
      integer izb, izk
      integer ncomputed, leri
      double precision eri(*), scr(*)
      integer ng(4), nc(4), nall(4), m, mult
      integer g1,g2,g3,g4,c1,c2,c3,c4, nblk, nout, ib, io, d, ncmp
      integer nwcsim_ngen_of
      external nwcsim_ngen_of
      integer simint_am_of
      external simint_am_of
      ng(1) = nwcsim_ngen_of(bas(1),sh(1))
      ng(3) = nwcsim_ngen_of(bas(3),sh(3))
      ng(2) = 1
      ng(4) = 1
      if (izb.eq.0) ng(2) = nwcsim_ngen_of(bas(2),sh(2))
      if (izk.eq.0) ng(4) = nwcsim_ngen_of(bas(4),sh(4))
      nwcsim_gen_4c = .false.
      if (ng(1)*ng(2)*ng(3)*ng(4).eq.1) return
      nwcsim_gen_4c = .true.
      mult = 1
      if (ideriv.gt.0) mult = 12
      nc(1) = simint_am_of(bas(1),sh(1))
      nc(2) = 1
      nc(3) = simint_am_of(bas(3),sh(3))
      nc(4) = 1
      if (izb.eq.0) nc(2) = simint_am_of(bas(2),sh(2))
      if (izk.eq.0) nc(4) = simint_am_of(bas(4),sh(4))
      nblk = nc(1)*nc(2)*nc(3)*nc(4)
      do m=1,4
         nall(m) = nc(m)*ng(m)
      enddo
      nout = nall(1)*nall(2)*nall(3)*nall(4)
      if (nout*mult.gt.leri) call errquit(
     &    'nwcsim_gen_4c: buffer too small',nout*mult,BASIS_ERR)
      call nwcsim_gblk_get(nblk*mult)
      do g1=1,ng(1)
       do g2=1,ng(2)
        call nwcsim_mkpair(bas(1),sh(1),g1,bas(2),sh(2),g2,izb,1)
        do g3=1,ng(3)
         do g4=1,ng(4)
          call nwcsim_mkpair(bas(3),sh(3),g3,bas(4),sh(4),g4,izk,
     &         2)
          if (ideriv.eq.0) then
             ncmp = simint_compute_eri(bra_msh,ket_msh,smnt_screen_tol,
     C            scr,nwcsim_gblk(1+nwcsim_gshift))
          else
             ncmp = simint_compute_eri_deriv(smnt_deriv,bra_msh,
     C            ket_msh,smnt_screen_tol,scr,
     C            nwcsim_gblk(1+nwcsim_gshift))
          endif
          if (ncmp.le.0) then
             call dcopy(nblk*mult,0.0d0,0,
     &            nwcsim_gblk(1+nwcsim_gshift),1)
          endif
          ib = 0
          do c1=0,nc(1)-1
           do c2=0,nc(2)-1
            do c3=0,nc(3)-1
             do c4=0,nc(4)-1
              io = (g4-1)*nc(4)+c4 + nall(4)*(
     &             (g3-1)*nc(3)+c3 + nall(3)*(
     &             (g2-1)*nc(2)+c2 + nall(2)*(
     &             (g1-1)*nc(1)+c1)))
c             Simint block index: c4 fastest, then c3, c2, c1 (slowest)
              ib = c4 + nc(4)*(c3 + nc(3)*(c2 + nc(2)*c1))
              do d=1,mult
                 eri(mult*io+d) = nwcsim_gblk(nwcsim_gshift+mult*ib+d)
              enddo
             enddo
            enddo
           enddo
          enddo
         enddo
        enddo
       enddo
      enddo
      ncomputed = nout
c     bra/ket pair caches of the plain wrappers are stale now
      call nwcsim_clearcache()
      return
      end
      integer function simint_am_of(bas,sh)
c     number of cartesian functions of the shell
      use nwcsim_shell
      implicit none
      integer bas,sh,l
      l = smnt_sh(sh,bas)%am
      simint_am_of = (l+1)*(l+2)/2
      return
      end
      integer function nwcsim_cache(bas_in,sh_in)
      implicit none
      integer bas_in,sh_in
      nwcsim_cache=sh_in+10000000*bas_in
      if(nwcsim_cache.le.0) then
         write(6,*) 'nwcsim_cache: bas_in,sh_in',bas_in,sh_in,
     W        'returns ',nwcsim_cache
         call errquit(' wrong caching ',0,0)
      endif
      return
      end
      subroutine nwcsim_zero_block(ncomputed,eri,leri,mult)
c     Fill the output for a quartet that Simint screened away
c     (simint_compute_* returned -1): ncomputed becomes the number of
c     cartesian integrals of the quartet and eri(1:mult*ncomputed) = 0
c     (mult = 1 for integrals, 12 for first derivatives).
      use nwcsim_shell
      implicit none
#include "errquit.fh"
      integer ncomputed,leri,mult
      double precision eri(*)
      integer nc, i, l1, l2, l3, l4
      nc(i) = (i+1)*(i+2)/2
      l1 = bra_msh%am1
      l2 = bra_msh%am2
      l3 = ket_msh%am1
      l4 = ket_msh%am2
      ncomputed = nc(l1)*nc(l2)*nc(l3)*nc(l4)
      if (ncomputed*mult.gt.leri) call errquit(
     &    'nwcsim_zero_block: buffer too small',ncomputed*mult,
     &    BASIS_ERR)
      call dcopy(ncomputed*mult,0.0d0,0,eri,1)
      return
      end
      subroutine nwcsim_clearcache()
      implicit none
#include "nwcsim_hf.fh"
      cache1=-1
      cache2=-1
      cache3=-1
      cache4=-1
      return
      end
#endif
#else
      subroutine nwcsim_hf2()
      implicit none
#include "errquit.fh"
      call errquit(
     $   'simint is not in this build of NWChem',
     $    0, CAPMIS_ERR)
      return
      end
      subroutine nwcsim_hf2_3c()
      implicit none
#include "errquit.fh"
      call errquit(
     $   'simint is not in this build of NWChem',
     $    0, CAPMIS_ERR)
      return
      end
      subroutine nwcsim_hf2_2c()
      implicit none
#include "errquit.fh"
      call errquit(
     $   'simint is not in this build of NWChem',
     $    0, CAPMIS_ERR)
      return
      end
      subroutine nwcsim_hf2d()
      implicit none
#include "errquit.fh"
      call errquit(
     $   'simint is not in this build of NWChem',
     $    0, CAPMIS_ERR)
      return
      end
      subroutine nwcsim_hf2d_3c()
      implicit none
#include "errquit.fh"
      call errquit(
     $   'simint is not in this build of NWChem',
     $    0, CAPMIS_ERR)
      return
      end
      subroutine nwcsim_hf2d_2c()
      implicit none
#include "errquit.fh"
      call errquit(
     $   'simint is not in this build of NWChem',
     $    0, CAPMIS_ERR)
      return
      end
#endif
