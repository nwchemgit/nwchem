      subroutine fcidump_header(rtdb,occ_frozen,vir_frozen,iunit)
      implicit none
      integer rtdb
      integer occ_frozen,vir_frozen
      integer iunit
#include "errquit.fh"
#include "mafdecls.fh"
#include "global.fh"
#include "bas.fh"
#include "geom.fh"
#include "util.fh"
#include "stdio.fh"
#include "inp.fh"
#include "rtdb.fh"
c     FCIDUMP references      
c     https://doi.org/10.1016/0010-4655(89)90033-7
c     https://bitbucket.org/pjknowles/fci/src/master/
c     https://bitbucket.org/pjknowles/fcidump      
c FCIDUMP header      
C Variable Default value Description
C NORB         _         Number of orbitals                                                   
C NELEC        _         Number of electrons                                                  
C MS2          0         2S, where S is the spin quantum number                          
C ISYM         1         Spatial symmetry of wavefunction                                     
C ORBSYM-      1, 1,     Spatial symmetries of orbitals                                       
C (l:NORB)     
C IPRTIM       -1        If 0, print additional CPU timing analysis                           
C INT          5         Fortran stream from which integrals will be read                     
C MEMORY       100000    Size of workspace array in floating point words                      
C CORE         0.0       Core energy (may also be given in integral file) (floatingpoint)     
C MAXIT        25        Maximum number of iterations in Davidson diagonalisation             
C THR          10-5      Convergence threshold for Davidson diagonalisation (floating point)  
C THRRES       10-1      Threshold for printing final CI coefficients (floating point)        
C NROOT        1         Number of eigenvalues of Hamiltonian to be found
C IUHF         0         0 for Restricted HF, 1 for Unrestricted
C
C HF tz example      
C $FCI NORB=11,NELEC=8,
C  ORBSYM=1,1,1,1,1,1,1,2,2,3,3,
C  MEMORY=150000,
C $END
C   0.884276869077      1  1  1  1
C     ....
      character*16 pname,theory
      character*4 scftype
      parameter(pname='fcidump_header: ')
      integer geom,basis,mult,nopen
      double precision nuclear_charge,charge
      integer nelec  ! NELEC
      integer norb   ! NORB
      integer iuhf   ! IUHF
      integer ms2    ! MS2
      integer isym   ! ISYM
      integer, dimension(:), allocatable :: orbsym
      integer mymemory,iorb
      parameter (mymemory=1000000) ! 8MB
C
      if (.not. rtdb_cget(rtdb, 'task:theory', 1, theory))
     &  call errquit(pname//'theory not specified',0, RTDB_ERR)
c
c     extract NORB<-nbf
c     
c     
c     Basis and geometry
c     
      if (.not. geom_create(geom,'geometry'))
     $     call errquit(pname//'geom failed',0, GEOM_ERR)
      if (.not. geom_rtdb_load(rtdb,geom,'geometry'))
     $     call errquit(pname//'geometry not found',0,
     &       RTDB_ERR)
      if (.not. bas_create(basis, 'ao basis'))
     $     call errquit(pname//'basis failed',0, BASIS_ERR)
      if (.not. bas_rtdb_load(rtdb, geom, basis, 'ao basis'))
     $     call errquit(pname//'ao basis not found',0, RTDB_ERR)
      if (.not. bas_numbf(basis, norb)) 
     $     call errquit(pname//'failed to get nbf', 0, BASIS_ERR)
c     if orbitals are frozen, subract no. frozen orb. from norb
      norb=norb-occ_frozen-vir_frozen

      if (.not. bas_destroy(basis))
     $     call errquit(pname//'basis corrupt',0, BASIS_ERR)

c
c     extract NELEC
c      
      if (.not. rtdb_get(rtdb, 'charge', MT_DBL, 1, charge))
     $     charge = 0.0d0
      if (.not. geom_nuc_charge(geom, nuclear_charge))
     $     call errquit(pname//'geom_nuc_charge failed', 0, GEOM_ERR)
      if (.not. geom_destroy(geom))
     $     call errquit(pname//'geom corrupt',0, GEOM_ERR)
      nelec = nint(nuclear_charge - charge)
c     if orbitals are frozen, subract no. 2x frozen occ. orb. from elec
      nelec = nelec - 2*occ_frozen

c
c     extract IHUF<-ipol
c
      iuhf=0
      ms2=0
      if(theory(1:inp_strlen(theory)) .eq. 'dft')then
         if(.not. rtdb_cget(rtdb, 'dft:scftype', 1,scftype))
     $        call errquit(pname//'cget scftype failed',0, RTDB_ERR)
         if (.not. rtdb_get(rtdb, 'dft:mult', MT_INT, 1,mult))
     *        mult = 1
         if(mult.ne.1) then
            ms2=mult-1
         endif
      elseif(theory(1:inp_strlen(theory)) .eq. 'scf')then
      if (.not. rtdb_get(rtdb, 'scf:nopen', MT_INT, 1, ms2))
     $     ms2 = 0
         if(.not. rtdb_cget(rtdb, 'scf:scftype', 1,scftype))
     $        scftype='RHF'
      else
         write(luout,*) ' fcidump for theory ',
     &        theory(1:inp_strlen(theory)), ' not implemented yet'
      endif
      if(scftype(1:inp_strlen(scftype)).eq.'UHF') iuhf=1
c      
c      ISYM/ORBSYM are written by fcidump_symm() (called from
c      moints_full); see README.md in this directory.
c
      isym=1
      allocate(orbsym(norb))
      do iorb=1,norb
         orbsym(iorb)=1
      enddo
C
      if(ga_nodeid().eq.0) then
         write(iunit,1) norb,nelec
         if(iuhf.ne.0) then
            write(iunit,3) iuhf,ms2
         else
            write(iunit,30) ms2
         endif
      endif
 11   format(1x,'$FCI NORB=',i7,',NELEC=',i6,',',/
     A 1x,'IUHF=',i1,',MS2=',i3,',',/
     A 1x,'MEMORY=',i10,/,
     A     1x'$END')
c      
 1    format(1x,'&FCI NORB=',i7,',NELEC=',i6,',')
c      
 3    format(1x,'IUHF=',i1,',MS2=',i3,',')
 30   format(1x,'MS2=',i3,',')
      return
      end
      subroutine fcidump_symm(iunit,norb,geom,irs,occ,osym)
c     Write ISYM/ORBSYM using Molpro irrep numbering of the abelian
c     (D2h subgroup) point group.  irs holds NWChem 1-based irrep
c     indices of the norb active orbitals; occ their occupations.
c     Non-abelian groups (D4h, C4v, ...) are not supported: osym is
c     false and all orbitals are labelled 1.  See README.md.
      implicit none
#include "global.fh"
      integer iunit,norb,geom
      integer irs(*)
      double precision occ(*)
      logical osym
      integer mymemory,iorb,isym,ibits,maxocc
      integer, allocatable :: orbsym(:)
      parameter (mymemory=6000000)
      allocate(orbsym(norb))
      isym=1
      if (osym) then
         call fcidump_molpro_irreps(geom,norb,irs,orbsym)
c        wavefunction irrep: product of singly occupied orbitals
c        (open-shell restricted case only; Molpro irreps are
c        bit-encoded so the direct product is an XOR)
         maxocc=0
         do iorb=1,norb
            maxocc=max(maxocc,nint(occ(iorb)))
         enddo
         if (maxocc.gt.1) then
            ibits=0
            do iorb=1,norb
               if (nint(occ(iorb)).eq.1)
     c              ibits=ieor(ibits,orbsym(iorb)-1)
            enddo
            isym=ibits+1
         endif
      else
         do iorb=1,norb
            orbsym(iorb)=1
         enddo
      endif
      if(ga_nodeid().eq.0) then
         write(iunit,2) isym,(orbsym(iorb),iorb=1,norb)
         write(iunit,4)  mymemory
      endif
      deallocate(orbsym)
 2    format(1x,'ISYM=',i2,',ORBSYM=',9999(I2,','))
 4    format(1x,'MEMORY=',i10,/,
     A     1x'&END')
      return
      end
      subroutine fcidump_molpro_irreps(geom,n,irs,orbsym)
c     map NWChem irrep indices to Molpro irrep numbers.  Molpro labels
c     are capitalized (Ag, B3u, B2u, B1g, B1u, B2g, B3g, Au; A1, B1,
c     A2, B2; A', A''); NWChem prints them lowercase, so the match
c     in here is case-insensitive.
      implicit none
#include "errquit.fh"
#include "geom.fh"
#include "sym.fh"
      integer geom,n
      integer irs(n),orbsym(n)
      character*8 gname,iname
      character*8 names(8)
      integer molpro(8),nn,i,j
      call sym_group_name(geom,gname)
      call fcidump_lower(gname)
      nn=8
      call fcidump_irrep_table(gname,names,molpro,nn)
      do i=1,n
         call sym_irrepname(geom,irs(i),iname)
         call fcidump_lower(iname)
         orbsym(i)=0
         do j=1,nn
            if (iname.eq.names(j)) orbsym(i)=molpro(j)
         enddo
         if (orbsym(i).eq.0) call errquit(
     c     'fcidump: unknown irrep '//iname,irs(i),INPUT_ERR)
      enddo
      return
      end
      subroutine fcidump_lower(s)
      implicit none
      character*(*) s
      integer i,c
      do i=1,len(s)
         c=ichar(s(i:i))
         if (c.ge.65.and.c.le.90) s(i:i)=char(c+32)
      enddo
      return
      end
      subroutine fcidump_irrep_table(g,names,molpro,nn)
      implicit none
      character*8 g
      character*8 names(8)
      integer molpro(8),nn,i
      do i=1,8
         names(i)=' '
         molpro(i)=0
      enddo
      if (g(1:3).eq.'d2h') then
         names(1)='ag'  ; molpro(1)=1
         names(2)='b3u' ; molpro(2)=2
         names(3)='b2u' ; molpro(3)=3
         names(4)='b1g' ; molpro(4)=4
         names(5)='b1u' ; molpro(5)=5
         names(6)='b2g' ; molpro(6)=6
         names(7)='b3g' ; molpro(7)=7
         names(8)='au'  ; molpro(8)=8
      else if (g(1:3).eq.'c2v') then
         names(1)='a1'; molpro(1)=1
         names(2)='b1'; molpro(2)=2
         names(3)='b2'; molpro(3)=3
         names(4)='a2'; molpro(4)=4
      else if (g(1:3).eq.'c2h') then
         names(1)='ag'; molpro(1)=1
         names(2)='au'; molpro(2)=2
         names(3)='bu'; molpro(3)=3
         names(4)='bg'; molpro(4)=4
      else if (g(1:2).eq.'d2') then
         names(1)='a1'; molpro(1)=1
         names(2)='b3'; molpro(2)=2
         names(3)='b2'; molpro(3)=3
         names(4)='b1'; molpro(4)=4
      else if (g(1:2).eq.'cs') then
         names(1)="a'" ; molpro(1)=1
         names(2)='a"'; molpro(2)=2
      else if (g(1:2).eq.'ci') then
         names(1)='ag'; molpro(1)=1
         names(2)='au'; molpro(2)=2
      else if (g(1:2).eq.'c2') then
         names(1)='a'; molpro(1)=1
         names(2)='b'; molpro(2)=2
      else
         names(1)='a'; molpro(1)=1
      endif
      return
      end
