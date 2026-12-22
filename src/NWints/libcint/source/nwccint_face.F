#ifdef USE_LIBCINT
c
c     libcint back end: registration of the NWChem basis sets and the
c     Cartesian integral blocks.  See nwccint.c and libcint.txt.
c
      block data nwccint_bd
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
      data cint_initialized /.false./
      data cint_nbas /0/, cint_maxl /0/, cint_nnuc /0/
      data cint_noshell /cint_max_bases*0/
      end
c
      subroutine nwccint_init(rtdb,nbas,bases,num_der)
      use iso_c_binding
      implicit none
#include "nwc_const.fh"
#include "bas.fh"
#include "geom.fh"
#include "basP.fh"
#include "basdeclsP.fh"
#include "geomP.fh"
#include "geobasmapP.fh"
#include "apiP.fh"
#include "errquit.fh"
#include "mafdecls.fh"
#include "global.fh"
#include "rtdb.fh"
#include "stdio.fh"
#include "nwccint.fh"
      integer rtdb, nbas, bases(*), num_der
      interface
        subroutine c_reset() bind(C,name='nwccint_reset')
        end subroutine
        integer(c_int) function c_atom(q,x,y,z)
     &      bind(C,name='nwccint_atom')
          use iso_c_binding
          real(c_double), value :: q,x,y,z
        end function
        integer(c_int) function c_shell(l,np,nc,e,c,x,y,z)
     &      bind(C,name='nwccint_shell')
          use iso_c_binding
          integer(c_int), value :: l,np,nc
          real(c_double) :: e(*),c(*)
          real(c_double), value :: x,y,z
        end function
        subroutine c_commit() bind(C,name='nwccint_commit')
        end subroutine
      end interface
      integer ibasis, basis, bas, geom, natoms, iat, icset, ic1, ic2
      integer l, nprim, ncontr, isphere, mxmx, l_exp, k_exp, l_coef
      integer k_coef, ii
      character*16 tag
      double precision coord(3), q
      integer idum, nnew
      character*14 pname
      pname = 'nwccint_init  '
c
      if (nbas.gt.cint_max_bases) call errquit(
     &    pname//' too many basis sets',nbas,0)
      if (.not.cint_initialized) then
        call c_reset()
c
c       nuclei first (all bases share the geometry of the first one)
        bas = bases(1) + BASIS_HANDLE_OFFSET
        geom = ibs_geom(bas)
        natoms = ncenter(geom)
        if (natoms.gt.cint_nuc_max) call errquit(
     &      pname//' too many centres',natoms,0)
        cint_nnuc = natoms
        do iat = 1, natoms
          if (.not.geom_cent_get(geom,iat,tag,coord,q))
     &        call errquit(pname//' geom_cent_get',iat,GEOM_ERR)
          cint_nuc_q(iat) = charge(iat,geom)
          cint_nuc_xyz(1,iat) = coord(1)
          cint_nuc_xyz(2,iat) = coord(2)
          cint_nuc_xyz(3,iat) = coord(3)
          idum = c_atom(real(charge(iat,geom),c_double),
     &        real(coord(1),c_double),real(coord(2),c_double),
     &        real(coord(3),c_double))
        enddo
        cint_nbas = 0
        cint_maxl = 0
      endif
c
c     register the bases not seen yet (int_init can be called again with
c     other bases, e.g. the IAO localisation, before int_terminate)
      nnew = 0
      do ibasis = 1, nbas
        basis = bases(ibasis)
        bas = basis + BASIS_HANDLE_OFFSET
        if (cint_noshell(bas).gt.0) cycle
        nnew = nnew + 1
        cint_nbas = cint_nbas + 1
        cint_bas(cint_nbas) = bas
        if (.not.bas_nprim_cn_max(basis,mxmx))
     &      call errquit(pname//' bas_nprim_cn_max',0,BASIS_ERR)
c       general contractions: the coefficient array is nprim*ngen
        geom = ibs_geom(bas)
        ii = mxmx
        do iat = 1, ncenter(geom)
          if (.not.bas_ce2cnr(basis,iat,ic1,ic2))
     &        call errquit(pname//' bas_ce2cnr',iat,BASIS_ERR)
          do icset = ic1, ic2
            if (.not.bas_continfo(basis,icset,l,nprim,ncontr,isphere))
     &          call errquit(pname//' bas_continfo',icset,BASIS_ERR)
            ii = max(ii,nprim*max(1,ncontr))
          enddo
        enddo
        if (.not.ma_push_get(MT_Dbl,mxmx,'cintexp',l_exp,k_exp))
     &      call errquit(pname//' ma',mxmx,MA_ERR)
        if (.not.ma_push_get(MT_Dbl,ii,'cintcf',l_coef,k_coef))
     &      call errquit(pname//' ma',ii,MA_ERR)
        geom = ibs_geom(bas)
        natoms = ncenter(geom)
        cint_noshell(bas) = 0
        do iat = 1, natoms
          if (.not.bas_ce2cnr(basis,iat,ic1,ic2))
     &        call errquit(pname//' bas_ce2cnr',iat,BASIS_ERR)
          do icset = ic1, ic2
            if (.not.bas_continfo(basis,icset,l,nprim,ncontr,isphere))
     &          call errquit(pname//' bas_continfo',icset,BASIS_ERR)
            cint_noshell(bas) = cint_noshell(bas) + 1
            if (icset.ne.cint_noshell(bas)) call errquit(
     &          pname//' shell numbering assumption broken',icset,
     &          BASIS_ERR)
            if (l.lt.0) then
c             SP shell: not available, keep a placeholder index
              cint_sh(icset,bas) = -1
              cycle
            endif
            cint_maxl = max(cint_maxl,l)
            if (.not.bas_get_exponent(basis,icset,dbl_mb(k_exp)))
     &          call errquit(pname//' bas_get_exponent',7,BASIS_ERR)
            if (.not.bas_get_coeff(basis,icset,dbl_mb(k_coef)))
     &          call errquit(pname//' bas_get_coeff',8,BASIS_ERR)
            if (.not.geom_cent_get(geom,iat,tag,coord,q))
     &          call errquit(pname//' geom_cent_get',9,GEOM_ERR)
            cint_sh(icset,bas) = c_shell(int(l,c_int),
     &          int(nprim,c_int),int(ncontr,c_int),
     &          dbl_mb(k_exp),dbl_mb(k_coef),
     &          real(coord(1),c_double),real(coord(2),c_double),
     &          real(coord(3),c_double))
          enddo
        enddo
        if (.not.ma_chop_stack(l_exp))
     &      call errquit(pname//' ma_chop_stack',0,MA_ERR)
      enddo
      if (nnew.eq.0) return
      call c_commit()
      cint_initialized = .true.
      if (ga_nodeid().eq.0) then
        write(luout,*)
        write(luout,*) ' Using libcint integral package'
        write(luout,*) ' cint: max angular momentum ',cint_maxl
        write(luout,*)
        call util_flush(luout)
      endif
      return
      end
c
      subroutine nwccint_terminate()
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
      integer i
      if (cint_initialized) then
        call nwccint_reset_c()
        cint_initialized = .false.
        do i = 1, cint_max_bases
          cint_noshell(i) = 0
        enddo
        cint_nbas = 0
      endif
      return
      end
      subroutine nwccint_reset_c()
      use iso_c_binding
      implicit none
      interface
        subroutine c_reset() bind(C,name='nwccint_reset')
        end subroutine
      end interface
      call c_reset()
      return
      end
c
c     re-register after the contraction data changed (see int_normalize)
c     if int:prefer_cint is on
      subroutine nwccint_reinit(rtdb,nbas,bases)
      implicit none
#include "nwc_const.fh"
#include "mafdecls.fh"
#include "rtdb.fh"
#include "nwccint.fh"
      integer rtdb, nbas, bases(*)
      logical on
      on = .false.
      if (.not.rtdb_get(rtdb,'int:prefer_cint',MT_LOG,1,on))
     &    on = .false.
      if (on .and. .not.cint_initialized)
     &    call nwccint_init(rtdb,nbas,bases,1)
      return
      end
c
      logical function nwccint_initdone()
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
      nwccint_initdone = cint_initialized
      return
      end
c
c     was this basis (handle + BASIS_HANDLE_OFFSET) registered at init?
c     bases created after int_init (e.g. the IAO basis) were not
      logical function nwccint_has_basis(bas)
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
      integer bas
      nwccint_has_basis = .false.
      if (bas.lt.1 .or. bas.gt.cint_max_bases) return
      nwccint_has_basis = cint_noshell(bas).gt.0
      return
      end
c
      integer function nwccint_maxam()
      implicit none
      nwccint_maxam = 15
      return
      end
c
c     are the point charges the ones registered with libcint?
      logical function nwccint_nuc_match(n,q,xyz)
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
      integer n
      double precision q(*), xyz(3,*)
      integer i
      nwccint_nuc_match = .false.
      if (n.ne.cint_nnuc) return
      do i = 1, n
        if (q(i).ne.cint_nuc_q(i)) return
        if (xyz(1,i).ne.cint_nuc_xyz(1,i)) return
        if (xyz(2,i).ne.cint_nuc_xyz(2,i)) return
        if (xyz(3,i).ne.cint_nuc_xyz(3,i)) return
      enddo
      nwccint_nuc_match = .true.
      return
      end
c
c     pass the Coulomb attenuation state (case.fh) to the C layer
      subroutine nwccint_rs_set()
      use iso_c_binding
      implicit none
#include "case.fh"
      interface
        subroutine c_rs(mode,alpha,beta,omega)
     &      bind(C,name='nwccint_c_rs')
          use iso_c_binding
          integer(c_int), value :: mode
          real(c_double), value :: alpha,beta,omega
        end subroutine
      end interface
      integer(c_int) mode
      mode = 0
      if (doscreen) then
        mode = 1
        if (cam_srhf) mode = 2
      endif
      call c_rs(mode,real(cam_alpha,c_double),real(cam_beta,c_double),
     &    real(cam_omega,c_double))
      return
      end
c
      subroutine nwccint_hf2(ij_basis,i_sh,j_sh,kl_basis,k_sh,l_sh,
     &    ncomputed,eri,leri,scr,lscr)
      use iso_c_binding
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
#include "errquit.fh"
      integer ij_basis,kl_basis,i_sh,j_sh,k_sh,l_sh,ncomputed,leri,lscr
      double precision eri(*), scr(*)
      interface
        integer(c_int) function c_eri4(a,b,c,d,o)
     &      bind(C,name='nwccint_eri4')
          use iso_c_binding
          integer(c_int), value :: a,b,c,d
          real(c_double) :: o(*)
        end function
        integer(c_int) function c_ncart(s) bind(C,name='nwccint_ncart')
          use iso_c_binding
          integer(c_int), value :: s
        end function
      end interface
      integer(c_int) a,b,c,d
      integer idum
      a = cint_sh(i_sh,ij_basis)
      b = cint_sh(j_sh,ij_basis)
      c = cint_sh(k_sh,kl_basis)
      d = cint_sh(l_sh,kl_basis)
      ncomputed = c_ncart(a)*c_ncart(b)*c_ncart(c)*c_ncart(d)
      if (ncomputed.gt.leri) call errquit(
     &    'nwccint_hf2: block larger than leri',ncomputed,INT_ERR)
      call nwccint_rs_set()
      idum = c_eri4(a,b,c,d,eri)
      return
      end
c
      subroutine nwccint_hf2_3c(i_basis,i_sh,jk_basis,j_sh,k_sh,
     &    ncomputed,eri,leri,scr,lscr)
      use iso_c_binding
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
#include "errquit.fh"
      integer i_basis,jk_basis,i_sh,j_sh,k_sh,ncomputed,leri,lscr
      double precision eri(*), scr(*)
      interface
        integer(c_int) function c_eri3(a,b,c,o)
     &      bind(C,name='nwccint_eri3')
          use iso_c_binding
          integer(c_int), value :: a,b,c
          real(c_double) :: o(*)
        end function
        integer(c_int) function c_ncart(s) bind(C,name='nwccint_ncart')
          use iso_c_binding
          integer(c_int), value :: s
        end function
      end interface
      integer(c_int) a,b,c
      integer idum
      a = cint_sh(i_sh,i_basis)
      b = cint_sh(j_sh,jk_basis)
      c = cint_sh(k_sh,jk_basis)
      ncomputed = c_ncart(a)*c_ncart(b)*c_ncart(c)
      if (ncomputed.gt.leri) call errquit(
     &    'nwccint_hf2_3c: block larger than leri',ncomputed,INT_ERR)
      call nwccint_rs_set()
      idum = c_eri3(a,b,c,eri)
      return
      end
c
      subroutine nwccint_hf2_2c(i_basis,i_sh,j_basis,j_sh,
     &    ncomputed,eri,leri,scr,lscr)
      use iso_c_binding
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
#include "errquit.fh"
      integer i_basis,j_basis,i_sh,j_sh,ncomputed,leri,lscr
      double precision eri(*), scr(*)
      interface
        integer(c_int) function c_eri2(a,b,o)
     &      bind(C,name='nwccint_eri2')
          use iso_c_binding
          integer(c_int), value :: a,b
          real(c_double) :: o(*)
        end function
        integer(c_int) function c_ncart(s) bind(C,name='nwccint_ncart')
          use iso_c_binding
          integer(c_int), value :: s
        end function
      end interface
      integer(c_int) a,b
      integer idum
      a = cint_sh(i_sh,i_basis)
      b = cint_sh(j_sh,j_basis)
      ncomputed = c_ncart(a)*c_ncart(b)
      if (ncomputed.gt.leri) call errquit(
     &    'nwccint_hf2_2c: block larger than leri',ncomputed,INT_ERR)
      call nwccint_rs_set()
      idum = c_eri2(a,b,eri)
      return
      end
c
c     overlap, kinetic energy, nuclear attraction (the nuclei registered
c     in nwccint_init), Cartesian block (j,i)
      subroutine nwccint_hf1(i_basis,i_sh,j_basis,j_sh,
     &    s,t,v,leri,dos,dok,dov)
      use iso_c_binding
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
#include "errquit.fh"
      integer i_basis,j_basis,i_sh,j_sh,leri
      logical dos,dok,dov
      double precision s(*),t(*),v(*)
      interface
        integer(c_int) function c_ovlp(a,b,o)
     &      bind(C,name='nwccint_ovlp')
          use iso_c_binding
          integer(c_int), value :: a,b
          real(c_double) :: o(*)
        end function
        integer(c_int) function c_kin(a,b,o)
     &      bind(C,name='nwccint_kin')
          use iso_c_binding
          integer(c_int), value :: a,b
          real(c_double) :: o(*)
        end function
        integer(c_int) function c_nuc(a,b,o)
     &      bind(C,name='nwccint_nuc')
          use iso_c_binding
          integer(c_int), value :: a,b
          real(c_double) :: o(*)
        end function
        integer(c_int) function c_ncart(s) bind(C,name='nwccint_ncart')
          use iso_c_binding
          integer(c_int), value :: s
        end function
      end interface
      integer(c_int) a,b
      integer n,idum
      a = cint_sh(i_sh,i_basis)
      b = cint_sh(j_sh,j_basis)
      n = c_ncart(a)*c_ncart(b)
      if (n.gt.leri) call errquit(
     &    'nwccint_hf1: block larger than leri',n,INT_ERR)
      if (dos) idum = c_ovlp(a,b,s)
      if (dok) idum = c_kin(a,b,t)
      if (dov) idum = c_nuc(a,b,v)
      return
      end
c
c     first derivatives, eri(nint,3,4) in NWChem's layout (see nwccint.c)
      subroutine nwccint_hf2d(ij_basis,i_sh,j_sh,kl_basis,k_sh,l_sh,
     &    ncomputed,eri,leri,scr,lscr)
      use iso_c_binding
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
#include "errquit.fh"
      integer ij_basis,kl_basis,i_sh,j_sh,k_sh,l_sh,ncomputed,leri,lscr
      double precision eri(*), scr(*)
      interface
        integer(c_int) function c_eri4d(a,b,c,d,o)
     &      bind(C,name='nwccint_eri4d')
          use iso_c_binding
          integer(c_int), value :: a,b,c,d
          real(c_double) :: o(*)
        end function
        integer(c_int) function c_ncart(s) bind(C,name='nwccint_ncart')
          use iso_c_binding
          integer(c_int), value :: s
        end function
      end interface
      integer(c_int) a,b,c,d
      integer idum
      a = cint_sh(i_sh,ij_basis)
      b = cint_sh(j_sh,ij_basis)
      c = cint_sh(k_sh,kl_basis)
      d = cint_sh(l_sh,kl_basis)
      ncomputed = c_ncart(a)*c_ncart(b)*c_ncart(c)*c_ncart(d)
      if (12*ncomputed.gt.leri) call errquit(
     &    'nwccint_hf2d: block larger than leri',12*ncomputed,INT_ERR)
      call nwccint_rs_set()
      idum = c_eri4d(a,b,c,d,eri)
      return
      end
c
      subroutine nwccint_hf2d_3c(i_basis,i_sh,jk_basis,j_sh,k_sh,
     &    ncomputed,eri,leri,scr,lscr)
      use iso_c_binding
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
#include "errquit.fh"
      integer i_basis,jk_basis,i_sh,j_sh,k_sh,ncomputed,leri,lscr
      double precision eri(*), scr(*)
      interface
        integer(c_int) function c_eri3d(a,b,c,o)
     &      bind(C,name='nwccint_eri3d')
          use iso_c_binding
          integer(c_int), value :: a,b,c
          real(c_double) :: o(*)
        end function
        integer(c_int) function c_ncart(s) bind(C,name='nwccint_ncart')
          use iso_c_binding
          integer(c_int), value :: s
        end function
      end interface
      integer(c_int) a,b,c
      integer idum
      a = cint_sh(i_sh,i_basis)
      b = cint_sh(j_sh,jk_basis)
      c = cint_sh(k_sh,jk_basis)
      ncomputed = c_ncart(a)*c_ncart(b)*c_ncart(c)
      if (12*ncomputed.gt.leri) call errquit(
     &    'nwccint_hf2d_3c: block larger than leri',12*ncomputed,
     &    INT_ERR)
      call nwccint_rs_set()
      idum = c_eri3d(a,b,c,eri)
      return
      end
c
      subroutine nwccint_hf2d_2c(i_basis,i_sh,j_basis,j_sh,
     &    ncomputed,eri,leri,scr,lscr)
      use iso_c_binding
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
#include "errquit.fh"
      integer i_basis,j_basis,i_sh,j_sh,ncomputed,leri,lscr
      double precision eri(*), scr(*)
      interface
        integer(c_int) function c_eri2d(a,b,o)
     &      bind(C,name='nwccint_eri2d')
          use iso_c_binding
          integer(c_int), value :: a,b
          real(c_double) :: o(*)
        end function
        integer(c_int) function c_ncart(s) bind(C,name='nwccint_ncart')
          use iso_c_binding
          integer(c_int), value :: s
        end function
      end interface
      integer(c_int) a,b
      integer idum
      a = cint_sh(i_sh,i_basis)
      b = cint_sh(j_sh,j_basis)
      ncomputed = c_ncart(a)*c_ncart(b)
      if (12*ncomputed.gt.leri) call errquit(
     &    'nwccint_hf2d_2c: block larger than leri',12*ncomputed,
     &    INT_ERR)
      call nwccint_rs_set()
      idum = c_eri2d(a,b,eri)
      return
      end
c
      subroutine nwccint_hf2dd(ij_basis,i_sh,j_sh,kl_basis,k_sh,l_sh,
     &    ncomputed,eri,leri,scr,lscr)
      use iso_c_binding
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
#include "errquit.fh"
      integer ij_basis,kl_basis,i_sh,j_sh,k_sh,l_sh,ncomputed,leri,lscr
      double precision eri(*), scr(*)
      interface
        integer(c_int) function c_eri4dd(a,b,c,d,o)
     &      bind(C,name='nwccint_eri4dd')
          use iso_c_binding
          integer(c_int), value :: a,b,c,d
          real(c_double) :: o(*)
        end function
        integer(c_int) function c_ncart(s) bind(C,name='nwccint_ncart')
          use iso_c_binding
          integer(c_int), value :: s
        end function
      end interface
      integer(c_int) a,b,c,d
      integer idum
      a = cint_sh(i_sh,ij_basis)
      b = cint_sh(j_sh,ij_basis)
      c = cint_sh(k_sh,kl_basis)
      d = cint_sh(l_sh,kl_basis)
      ncomputed = c_ncart(a)*c_ncart(b)*c_ncart(c)*c_ncart(d)
      if (78*ncomputed.gt.leri) call errquit(
     &    'nwccint_hf2dd: block larger than leri',78*ncomputed,INT_ERR)
      call nwccint_rs_set()
      idum = c_eri4dd(a,b,c,d,eri)
      return
      end
c
      subroutine nwccint_hf2dd_3c(i_basis,i_sh,jk_basis,j_sh,k_sh,
     &    ncomputed,eri,leri,scr,lscr)
      use iso_c_binding
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
#include "errquit.fh"
      integer i_basis,jk_basis,i_sh,j_sh,k_sh,ncomputed,leri,lscr
      double precision eri(*), scr(*)
      interface
        integer(c_int) function c_eri3dd(a,b,c,o)
     &      bind(C,name='nwccint_eri3dd')
          use iso_c_binding
          integer(c_int), value :: a,b,c
          real(c_double) :: o(*)
        end function
        integer(c_int) function c_ncart(s) bind(C,name='nwccint_ncart')
          use iso_c_binding
          integer(c_int), value :: s
        end function
      end interface
      integer(c_int) a,b,c
      integer idum
      a = cint_sh(i_sh,i_basis)
      b = cint_sh(j_sh,jk_basis)
      c = cint_sh(k_sh,jk_basis)
      ncomputed = c_ncart(a)*c_ncart(b)*c_ncart(c)
      if (78*ncomputed.gt.leri) call errquit(
     &    'nwccint_hf2dd_3c: block larger than leri',78*ncomputed,
     &    INT_ERR)
      call nwccint_rs_set()
      idum = c_eri3dd(a,b,c,eri)
      return
      end
c
      subroutine nwccint_hf2dd_2c(i_basis,i_sh,j_basis,j_sh,
     &    ncomputed,eri,leri,scr,lscr)
      use iso_c_binding
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
#include "errquit.fh"
      integer i_basis,j_basis,i_sh,j_sh,ncomputed,leri,lscr
      double precision eri(*), scr(*)
      interface
        integer(c_int) function c_eri2dd(a,b,o)
     &      bind(C,name='nwccint_eri2dd')
          use iso_c_binding
          integer(c_int), value :: a,b
          real(c_double) :: o(*)
        end function
        integer(c_int) function c_ncart(s) bind(C,name='nwccint_ncart')
          use iso_c_binding
          integer(c_int), value :: s
        end function
      end interface
      integer(c_int) a,b
      integer idum
      a = cint_sh(i_sh,i_basis)
      b = cint_sh(j_sh,j_basis)
      ncomputed = c_ncart(a)*c_ncart(b)
      if (78*ncomputed.gt.leri) call errquit(
     &    'nwccint_hf2dd_2c: block larger than leri',78*ncomputed,
     &    INT_ERR)
      call nwccint_rs_set()
      idum = c_eri2dd(a,b,eri)
      return
      end
c
c     potential of nq point charges (V only), see nwccint_c_pot
      subroutine nwccint_1epot(i_basis,i_sh,j_basis,j_sh,nq,q,xyz,v)
      use iso_c_binding
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
      integer i_basis,i_sh,j_basis,j_sh,nq
      double precision q(*), xyz(3,*), v(*)
      interface
        integer(c_int) function c_pot(a,b,nq,q,xyz,v)
     &      bind(C,name='nwccint_c_pot')
          use iso_c_binding
          integer(c_int), value :: a,b,nq
          real(c_double) :: q(*), xyz(*), v(*)
        end function
      end interface
      integer(c_int) a,b,nqc,idum
      a = cint_sh(i_sh,i_basis)
      b = cint_sh(j_sh,j_basis)
      nqc = nq
      idum = c_pot(a,b,nqc,q,xyz,v)
      return
      end
c
c     second derivatives of S, and of T+V (buffers of hnd_stvintdd),
c     see nwccint.c
      logical function nwccint_dd_on(bit)
      use iso_c_binding
      implicit none
      integer bit
      interface
        integer(c_int) function c_ddon(b) bind(C,name='nwccint_c_ddon')
          use iso_c_binding
          integer(c_int), value :: b
        end function
      end interface
      nwccint_dd_on = c_ddon(int(bit,c_int)).ne.0
      return
      end
c
      subroutine nwccint_1edd(i_basis,i_sh,j_basis,j_sh,nat,xyz,zq,
     &    dos,dot,sder,hder)
      use iso_c_binding
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
      integer i_basis,i_sh,j_basis,j_sh,nat
      double precision xyz(3,*), zq(*), sder(*), hder(*)
      logical dos, dot
      interface
        integer(c_int) function c_1edd(a,b,nat,zq,xyz,dos,dot,s,h)
     &      bind(C,name='nwccint_c_1edd')
          use iso_c_binding
          integer(c_int), value :: a,b,nat,dos,dot
          real(c_double) :: zq(*), xyz(*), s(*), h(*)
        end function
      end interface
      integer(c_int) a,b,nat_c,ds,dt,idum
      a = cint_sh(i_sh,i_basis)
      b = cint_sh(j_sh,j_basis)
      nat_c = nat
      ds = 0
      dt = 0
      if (dos) ds = 1
      if (dot) dt = 1
      idum = c_1edd(a,b,nat_c,zq,xyz,ds,dt,sder,hder)
      return
      end
c
c     can nwccint_1eh1d do this pair? (same conditions as the energies)
      logical function nwccint_1eh1d_ok(n,q,xyz)
      implicit none
      integer n
      double precision q(*), xyz(3,*)
      logical nwccint_nuc_match
      external nwccint_nuc_match
      nwccint_1eh1d_ok = nwccint_nuc_match(n,q,xyz)
      return
      end
c
c     overlap (op=0) or kinetic (op=1) first derivatives, out(nint,3,2)
      subroutine nwccint_1esd(i_basis,i_sh,j_basis,j_sh,op,nint,out)
      use iso_c_binding
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
      integer i_basis,i_sh,j_basis,j_sh,op,nint
      double precision out(*)
      interface
        integer(c_int) function c_1esd(a,b,op,o)
     &      bind(C,name='nwccint_c_1esd')
          use iso_c_binding
          integer(c_int), value :: a,b,op
          real(c_double) :: o(*)
        end function
        integer(c_int) function c_ncart(s) bind(C,name='nwccint_ncart')
          use iso_c_binding
          integer(c_int), value :: s
        end function
      end interface
      integer(c_int) a,b
      integer idum
      a = cint_sh(i_sh,i_basis)
      b = cint_sh(j_sh,j_basis)
      nint = c_ncart(a)*c_ncart(b)
      idum = c_1esd(a,b,int(op,c_int),out)
      return
      end
c
c     kinetic and nuclear attraction derivatives (see nwccint.c);
c     H1a(nint,3,nat), Ta(nint,3,2) in NWChem's layout
      subroutine nwccint_1eh1d(i_basis,i_sh,j_basis,j_sh,nat,nout,xyz,
     &    zq,
     &    iatom,jatom,dot,nint,H1a,Ta)
      use iso_c_binding
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
      integer i_basis,i_sh,j_basis,j_sh,nat,nout,iatom,jatom,nint
      double precision xyz(3,*), zq(*), H1a(*), Ta(*)
      logical dot
      interface
        integer(c_int) function c_1eh1d(a,b,nat,nout,zq,xyz,ia,ja,dot,
     &      h,t)
     &      bind(C,name='nwccint_c_1eh1d')
          use iso_c_binding
          integer(c_int), value :: a,b,nat,nout,ia,ja,dot
          real(c_double) :: zq(*), xyz(*), h(*), t(*)
        end function
        integer(c_int) function c_ncart(s) bind(C,name='nwccint_ncart')
          use iso_c_binding
          integer(c_int), value :: s
        end function
      end interface
      integer(c_int) a,b,idot
      integer idum
      a = cint_sh(i_sh,i_basis)
      b = cint_sh(j_sh,j_basis)
      nint = c_ncart(a)*c_ncart(b)
      idot = 0
      if (dot) idot = 1
      idum = c_1eh1d(a,b,int(nat,c_int),int(nout,c_int),zq,xyz,
     &    int(iatom-1,c_int),
     &    int(jatom-1,c_int),idot,H1a,Ta)
      return
      end
c
c     multipole integrals <i|(r-C)^L|j> in the Cartesian layout of
c     int_mpole (pole_mid) or int_mpolel (see nwccint.c)
      subroutine nwccint_mpole(i_basis,i_sh,j_basis,j_sh,lval,cen,
     &    pole_mid,mp)
      use iso_c_binding
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
      integer i_basis,i_sh,j_basis,j_sh,lval
      double precision cen(3), mp(*)
      logical pole_mid
      interface
        integer(c_int) function c_mpole(a,b,l,c,mid,o)
     &      bind(C,name='nwccint_c_mpole')
          use iso_c_binding
          integer(c_int), value :: a,b,l,mid
          real(c_double) :: c(*), o(*)
        end function
      end interface
      integer(c_int) a,b,mid
      integer idum
      a = cint_sh(i_sh,i_basis)
      b = cint_sh(j_sh,j_basis)
      mid = 0
      if (pole_mid) mid = 1
      idum = c_mpole(a,b,int(lval,c_int),cen,mid,mp)
      return
      end
c
c     derivatives of the COSMO charge potential, H(nint,3,3) = d/dA,
c     d/dB, d/dC (see nwccint.c)
      subroutine nwccint_1ecosd(i_basis,i_sh,j_basis,j_sh,nq,q,xyz,H)
      use iso_c_binding
      implicit none
#include "nwc_const.fh"
#include "nwccint.fh"
      integer i_basis,i_sh,j_basis,j_sh,nq
      double precision q(*), xyz(*), H(*)
      interface
        integer(c_int) function c_1ecosd(a,b,nq,q,xyz,h)
     &      bind(C,name='nwccint_c_1ecosd')
          use iso_c_binding
          integer(c_int), value :: a,b,nq
          real(c_double) :: q(*), xyz(*), h(*)
        end function
      end interface
      integer(c_int) a,b
      integer idum
      a = cint_sh(i_sh,i_basis)
      b = cint_sh(j_sh,j_basis)
      idum = c_1ecosd(a,b,int(nq,c_int),q,xyz,H)
      return
      end
#else
      subroutine nwccint_init(rtdb,nbas,bases,num_der)
      implicit none
#include "errquit.fh"
      integer rtdb,nbas,bases(*),num_der
      call errquit('libcint is not in this build of NWChem',0,
     &     CAPMIS_ERR)
      end
      subroutine nwccint_terminate()
      end
      subroutine nwccint_reinit(rtdb,nbas,bases)
      integer rtdb,nbas,bases(*)
      end
      logical function nwccint_initdone()
      nwccint_initdone = .false.
      end
      integer function nwccint_maxam()
      nwccint_maxam = -1
      end
      logical function nwccint_has_basis(bas)
      integer bas
      nwccint_has_basis = .false.
      end
      logical function nwccint_nuc_match(n,q,xyz)
      integer n
      double precision q(*), xyz(3,*)
      nwccint_nuc_match = .false.
      end
      subroutine nwccint_hf2()
      call nwccint_stub()
      end
      subroutine nwccint_hf2_3c()
      call nwccint_stub()
      end
      subroutine nwccint_hf2_2c()
      call nwccint_stub()
      end
      subroutine nwccint_hf1()
      call nwccint_stub()
      end
      logical function nwccint_1eh1d_ok(n,q,xyz)
      integer n
      double precision q(*), xyz(3,*)
      nwccint_1eh1d_ok = .false.
      end
      subroutine nwccint_1eh1d()
      call nwccint_stub()
      end
      subroutine nwccint_1ecosd()
      call nwccint_stub()
      end
      subroutine nwccint_1esd()
      call nwccint_stub()
      end
      subroutine nwccint_mpole()
      call nwccint_stub()
      end
      subroutine nwccint_hf2d()
      call nwccint_stub()
      end
      subroutine nwccint_hf2d_3c()
      call nwccint_stub()
      end
      subroutine nwccint_hf2d_2c()
      call nwccint_stub()
      end
      subroutine nwccint_hf2dd()
      call nwccint_stub()
      end
      subroutine nwccint_hf2dd_3c()
      call nwccint_stub()
      end
      subroutine nwccint_hf2dd_2c()
      call nwccint_stub()
      end
      subroutine nwccint_1edd()
      call nwccint_stub()
      end
      subroutine nwccint_1epot()
      call nwccint_stub()
      end
      logical function nwccint_dd_on(bit)
      integer bit
      nwccint_dd_on = .true.
      end
      subroutine nwccint_stub()
      implicit none
#include "errquit.fh"
      call errquit('libcint is not in this build of NWChem',0,
     &     CAPMIS_ERR)
      end
#endif
