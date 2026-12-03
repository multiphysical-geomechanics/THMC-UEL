************************************************************************
! User element for transient fluid permeation, thermal expansion and small
!  elastic deformation in 3D.
!
! Solution variables (or nodal variables) are the displacements and the
!  pressure, chemical molar concentration and temperature
! 
! This subroutine is for the following element types
!  > three-dimensional 8 node isoparametric element as shown below
!       with 8pt (full) gauss integration.
!
!  Mechanical, traction- and pressure-type boundary conditions 
!   may be applied to the dummy mesh using the Abaqus built-in 
!   commands *Dload or *Dsload.
!
!  All other flux (mass,thermal,chemical, etc) boundary conditions
!   may be applied to the dummy mesh using the Abaqus built-in 
!   commands *DFlux or *Dsflux.
!
!  8-node     8-----------7
!  brick     /|          /|       zeta
!           / |         / |       
!          5-----------6  |       |     eta
!          |  |        |  |       |   /
!          |  |        |  |       |  /
!          |  4--------|--3       | /
!          | /         | /        |/
!          |/          |/         O--------- xi
!          1-----------2        origin at cube center
!
!     Face numbering follows:
!       Face 1 = nodes 1,2,3,4
!       Face 2 = nodes 5,8,7,6
!       Face 3 = nodes 1,5,6,2
!       Face 4 = nodes 2,6,7,3
!       Face 5 = nodes 3,7,8,4
!       Face 6 = nodes 4,8,5,1
!
***********************************************************************
!
! User element statement in the input file (set ? values as needed):
!
!  3D elements
!  *User Element,Nodes=8,Type=U3,Iproperties=2,Properties=9,Coordinates=3,Variables=?,Unsymm
!  1,2,3,8
!
!
!     State Variables
!     --------------------------------------------------------------
!     Global SDV's (used for visualization)
!       1) polymer volume fraction (phi)
!
!     Local SDV's (used for the solution procedure)
!       j = 0
!       do k = 1,nIntPt
!          svars(1+j) = phi ---- polymer volume fraction at integ pt k
!          j = j + nlSdv
!       end loop over k
!
!     In the input file, set 'User output variables'= number of global SDV's
!
!     In the input file, set 'ngSdv'= number of global SDV's (=variables/nInt)
!
!     In the input file, set 'nlSdv'= number of local SDV's
!
!     In the input file, set 'varibles'=(nlSdv*nIntPt)
!
!
!     Material Properties Vector
!     --------------------------------------------------------------
!     Gshear = props(1) ! Shear modulus
!     Kbulk  = props(2) ! Bulk modulus
!     rhos   = props(3) ! solid intrinsic density
!     rhof   = props(4) ! fluid intrinsic density
!     Kf     = props(6) ! fluid bulk modulus
!     phi0   = props(7) ! initial porosity
!     kai    = props(8) ! permeability
!     miu    = props(9) ! dynamic viscosity
!     N_t    = props(10)! Biot tangent modulus
!     b      = props(11)! Biot coefficient
!     D_c    = props(12)! molecular diffisivity
!     k_tT   = props(13)! heat conductivity
!     c_s    = props(14)! specific heat of solid
!     c_f    = props(15)! specific heat of fluid
!     alpha  = props(16)! solid thermal expansion
!     alpha_f= props(17)! fluid thermal expansion
!     alpha_phi  = props(18)! thermal expansion related to porosity
!     nlSdv  = jprops(1)! Number of local sdv's per integ pt
!     ngSdv  = jprops(2)! Number of global sdv's per integ pt
!
!***********************************************************************
      module global

      ! This module is used to transfer SDV's from the UEL
      !  to the UVARM so that SDV's can be visualized on a
      !  dummy mesh
      !
      !  globalSdv(X,Y,Z)
      !   X - element pointer
      !   Y - integration point pointer
      !   Z - SDV pointer
      !
      !  numElem
      !   Total number of elements in the real mesh, the dummy
      !   mesh needs to have the same number of elements, and 
      !   the dummy mesh needs to have the same number of integ
      !   points.  You must set that parameter value here.
      !
      !  ElemOffset
      !   Offset between element numbers on the real mesh and
      !    dummy mesh.  That is set in the input file, and 
      !    that value must be set here the same.

      integer numElem,ElemOffset,err

      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! Set the number of UEL elements used here
      parameter(numElem=1504)
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      ! Set the offset here for UVARM plotting, must match input file!
      parameter(ElemOffset=10000)
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

      real*8, allocatable :: globalSdv(:,:,:)

      end module global

***********************************************************************

      SUBROUTINE UVARM(UVAR,DIRECT,T,TIME,DTIME,CMNAME,ORNAME,
     1 NUVARM,NOEL,NPT,LAYER,KSPT,KSTEP,KINC,NDI,NSHR,COORD,
     2 JMAC,JMATYP,MATLAYO,LACCFLA)

      ! This subroutine is used to transfer SDV's from the UEL
      !  onto the dummy mesh for viewing.  Note that an offset of
      !  ElemOffset is used between the real mesh and the dummy mesh.
      !  If your model has more than ElemOffset UEL elements, then
      !  this will need to be modified.
     
      use global
     
      include 'ABA_PARAM.INC'

      CHARACTER*80 CMNAME,ORNAME
      CHARACTER*3 FLGRAY(15)
      DIMENSION UVAR(NUVARM),DIRECT(3,3),T(3,3),TIME(2)
      DIMENSION ARRAY(15),JARRAY(15),JMAC(*),JMATYP(*),COORD(*)

      uvar(1) = globalSdv(noel-numElem,npt,1)
      uvar(2) = globalSdv(noel-numElem,npt,2)
      uvar(3) = globalSdv(noel-numElem,npt,3)
      uvar(4) = globalSdv(noel-numElem,npt,4)
      uvar(5) = globalSdv(noel-numElem,npt,5)
      uvar(6) = globalSdv(noel-numElem,npt,6)
      uvar(7) = globalSdv(noel-numElem,npt,7)
      uvar(8) = globalSdv(noel-numElem,npt,8)
      uvar(9) = globalSdv(noel-numElem,npt,9)
      uvar(10) = globalSdv(noel-numElem,npt,10)
      uvar(11) = globalSdv(noel-numElem,npt,11)

      return
      end subroutine uvarm

****************************************************************************

      SUBROUTINE UEL(RHS,AMATRX,SVARS,ENERGY,NDOFEL,NRHS,NSVARS,
     +     PROPS,NPROPS,coords,MCRD,NNODE,Uall,DUall,Vel,Accn,JTYPE,
     +     TIME,DTIME,KSTEP,KINC,JELEM,PARAMS,NDLOAD,JDLTYP,ADLMAG,
     +     PREDEF,NPREDF,LFLAGS,MLVARX,DDLMAG,MDLOAD,PNEWDT,JPROPS,
     +     NJPROP,PERIOD)

      use global
*
      IMPLICIT NONE
*
      REAL(8) :: RHS,AMATRX,SVARS,ENERGY
*
*     VARIABLES PASSED INTO UEL 
*
      REAL(8) :: PROPS,coords,Uall,DUall,Vel,Accn,TIME,
     1  DTIME,PARAMS,ADLMAG,PREDEF,DDLMAG,PNEWDT,PERIOD
      INTEGER :: NDOFEL,NRHS,NSVARS,NPROPS,MCRD,NNODE,JTYPE,KSTEP,KINC,
     1  JELEM,NDLOAD,JDLTYP,NPREDF,LFLAGS,MLVARX,MDLOAD,JPROPS,NJPROP
*
      DIMENSION RHS(MLVARX,*),AMATRX(NDOFEL,NDOFEL),PROPS(*),
     1 SVARS(*),ENERGY(8),coords(MCRD,NNODE),Uall(NDOFEL),
     2 DUall(MLVARX,*),Vel(NDOFEL),Accn(NDOFEL),TIME(2),PARAMS(*),
     3 JDLTYP(MDLOAD,*),ADLMAG(MDLOAD,*),DDLMAG(MDLOAD,*),
     4 PREDEF(2,NPREDF,NNODE),LFLAGS(*),JPROPS(*)

      integer lenJobName,nDim,nInt
      character*256 jobName,outDir,fileName

      
      real*8 zero,one,two,half,Pi,three,third
      parameter(zero=0.d0,one=1.d0,two=2.d0,half=0.5d0,Pi=3.141592653d0,
     +     three=3.d0,third=1.d0/3.d0)



      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      parameter(nInt=8)  ! number of volume integration pionts
      !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
      !----------------------------------------------------------------
      ! 
      ! Call the paricular element to perform the analysis
      !
      if(dtime.eq.zero) then
            dtime=1e+20
      endif

      if(jtype.eq.1) then
         !
         ! This is a 3D analysis
         !
         nDim = 3
         call U3D8(RHS,AMATRX,SVARS,ENERGY,NDOFEL,NRHS,NSVARS,
     +        PROPS,NPROPS,coords,MCRD,NNODE,Uall,DUall,Vel,Accn,JTYPE,
     +        TIME,DTIME,KSTEP,KINC,JELEM,PARAMS,NDLOAD,JDLTYP,ADLMAG,
     +        PREDEF,NPREDF,LFLAGS,MLVARX,DDLMAG,MDLOAD,PNEWDT,JPROPS,
     +        NJPROP,PERIOD,
     +        nDim,nInt)
         !
         !
      else
         !
         ! We have a problem...
         !
         call xit
         !
      endif
      !
      ! Done with this element, RHS and AMATRX already returned
      !  as output from the specific element routine called
      !
      !----------------------------------------------------------------


      return
      end subroutine uel

************************************************************************

      subroutine U3D8(RHS,AMATRX,SVARS,ENERGY,NDOFEL,NRHS,NSVARS,
     +     PROPS,NPROPS,coords,MCRD,NNODE,Uall,DUall,Vel,Accn,JTYPE,
     +     TIME,DTIME,KSTEP,KINC,JELEM,PARAMS,NDLOAD,JDLTYP,ADLMAG,
     +     PREDEF,NPREDF,LFLAGS,MLVARX,DDLMAG,MDLOAD,PNEWDT,JPROPS,
     +     NJPROP,PERIOD,
     +     nDim,nInt)

      use global

      IMPLICIT NONE
*
*     VARIABLES DEFINED IN UEL, PASSED BACK TO ABAQUS
*
      REAL(8) :: RHS,AMATRX,SVARS,ENERGY
*
*     VARIABLES PASSED INTO UEL 
*
      REAL(8) :: PROPS,coords,Uall,DUall,Vel,Accn,TIME,
     1  DTIME,PARAMS,ADLMAG,PREDEF,DDLMAG,PNEWDT,PERIOD
      INTEGER :: NDOFEL,NRHS,NSVARS,NPROPS,MCRD,NNODE,JTYPE,KSTEP,KINC,
     1  JELEM,NDLOAD,JDLTYP,NPREDF,LFLAGS,MLVARX,MDLOAD,JPROPS,NJPROP
*
      DIMENSION RHS(MLVARX,*),AMATRX(NDOFEL,NDOFEL),PROPS(*),
     1 SVARS(*),ENERGY(8),coords(MCRD,NNODE),Uall(NDOFEL),
     2 DUall(MLVARX,*),Vel(NDOFEL),Accn(NDOFEL),TIME(2),PARAMS(*),
     3 JDLTYP(MDLOAD,*),ADLMAG(MDLOAD,*),DDLMAG(MDLOAD,*),
     4 PREDEF(2,NPREDF,NNODE),LFLAGS(*),JPROPS(4)


      real*8 u(nNode,3),du(nNode,ndofel),PfNew(nNode)
      real*8 PfOld(nNode),dPf(nNode),uNew(nNode,ndofel),dPfdt(nNode)
      real*8 uOld(nNode,ndofel),u_t(nNode,ndofel),v(nNode,3)
      real*8 COld(nNode),dC(nNode),CNew(nNode),dCdt(nNode)
      real*8 coordsC(mcrd,nNode)

      integer i,j,k,l,m,n,nIntPt,nDim,intpt,pOrder,a1,b1,a11,b11,face
      integer nInt,ii,jj,a12,b12,pe,nSdv,stat,q,nIntV,nIntPtV,p,ngSdv
      integer nlSdv,kk,lenJobName

      real*8 Iden(3,3),Le,Ru(3*nNode,1),Rc(nNode,1),Rh(nNode,1),Rt(nNode,1)
      real*8 Kuu(3*nNode,3*nNode),Khh(nNode,nNode),sh0(nNode),detMapJ0
      real*8 dshxi(nNode,3),dsh0(nNode,3),dshC0(nNode,3),detMapJ0C,Vmol,D_c
      real*8 w(nInt),F_old(3,3),xi(nInt,3),eps_v_new
      real*8 sh(nNode),detMapJ,phi_old,phi_new,dsh(nNode,3),detMapJC
      real*8 dshC(nNode,3),Pf_new,Pf_old,Pf_inc,dPfdX(3,1),dPf_dt
      real*8 C_new,C_old,C_inc,dCdX(3,1),dC_dt
      real*8 Tem_new,Tem_old,Tem_inc,dTemdX(3,1),dTem_dt,TemOld(nNode)
      real*8 D_mm(6,6),D_mh(6,1),D_nm(1,6),D_nh(1,1),D_mt(6,1),D_nt(1,1)
      real*8 sig_old(6,1),sig_new(6,1),Bmat(6,3*nNode),Nmat(3,3*nNode)
      real*8 Gmat(9,3*nNode),G0mat(9,3*nNode),Amat(6,6),Qmat(9,9),dA
      real*8 Kuh(3*nNode,nNode),Khu(nNode,3*nNode),Nvec(1,nNode)
      real*8 eps_new(6,1),eps_old(6,1),deps(6,1)
      real*8 Gshear,Kbulk,rhos,rhof0,rhof,Kf,biot,N_t,b
      real*8 Kuc(3*nNode,nNode),Kcu(nNode,3*nNode)
      real*8 k_tT,c_s,c_f,q_t(3,1),Ktt(nNode,nNode)
      real*8 body(3),q_f(3,1),q_c(3,1),g_vec(3,1),F_new(3,3),dTem(nNode)
      real*8 dTemdt(nNode),TemNew(nNode),eps_v_old,deps_vdt,dphi_dt
      real*8 delT_N(1,3*nNode),del_N(3,nNode),BodyForceRes(3*nNode,1)
      real*8 Kht(nNode,nNode),kai,miu,phi0,Pf0
      real*8 Ktu(nNode,3*nNode),Kth(nNode,nNode),Kut(3*nNode,nNode)
      real*8 Kch(nNode,nNode),Kcc(nNode,nNode),Kct(nNode,nNode) 
      real*8 alpha,alpha_f,alpha_phi
      


      real*8 zero,one,two,half,Pi,three,third
      parameter(zero=0.d0,one=1.d0,two=2.d0,half=0.5d0,Pi=3.141592653d0,
     +     three=3.d0,third=1.d0/3.d0)

      character*256 jobName,outDir,fileName

      ! Get element parameters

      nlSdv  = jprops(1) ! number of local sdv's per integ point
      ngSdv  = jprops(2) ! number of global sdv's per integ point

      ! Allocate memory for the globalSdv's used for viewing
      !  results on the dummy mesh
      !
      if(.not.allocated(globalSdv)) then
         !
         ! allocate memory for the globalSdv's
         !
         ! numElem needs to be set in the MODULE
         ! nInt needs to be set in the UEL
         !
         stat=0
c         allocate(globalSdv(numElem,nInt,ngSdv))
c         deallocate(globalSdv)
         allocate(globalSdv(numElem,nInt,ngSdv),stat=err)
         if(stat.ne.0) then
            write(*,*) '//////////////////////////////////////////////'
            write(*,*) 'error when allocating globalSdv'
            write(*,*) '//////////////////////////////////////////////'
            write(*,*) '   stat=',stat
            write(*,*) '  ngSdv=',ngSdv
            write(*,*) '   nInt=',nInt
            write(*,*) 'numElem=',numElem
            write(*,*) '  nNode=',nNode
            write(*,*) 'lbound(globalSdv)',lbound(globalSdv)
            write(*,*) 'ubound(globalSdv)',ubound(globalSdv)
            write(*,*) '//////////////////////////////////////////////'
            write(80,*) '//////////////////////////////////////////////'
            write(80,*) 'error when allocating globalSdv'
            write(80,*) '//////////////////////////////////////////////'
            write(80,*) '   stat=',stat
            write(80,*) '  ngSdv=',ngSdv
            write(80,*) '   nInt=',nInt
            write(80,*) 'numElem=',numElem
            write(80,*) '  nNode=',nNode
            write(80,*) 'lbound(globalSdv)=',lbound(globalSdv)
            write(80,*) 'ubound(globalSdv)=',ubound(globalSdv)
            write(80,*) '//////////////////////////////////////////////'
            call xit
         endif
         write(*,*) '-------------------------------------------------'
         write(*,*) '----------- globalSDV ALLOCATED -----------------'
         write(*,*) '-------------------------------------------------'
         write(*,*) '---------- YOU PUT NUMBER OF ELEMENTS -----------'
         write(*,*) '---------- numElem=',numElem
         write(*,*) '---------- U3D8 ELEMENTS ------------------------'
         write(*,*) '-------------------------------------------------'
         write(*,*) '---------- YOU PUT NUMBER OF POINTS -------------'
         write(*,*) '---------- nInt =',nInt
         write(*,*) '-------------------------------------------------'
         write(*,*) '---------- YOU PUT NUMBER OF SDVs ---------------'
         write(*,*) '---------- ngSdv=',ngSdv
         write(*,*) '-------------------------------------------------'
      endif


      ! Identity tensor
      !
      call onem(Iden)

      ! Obtain material properties
      !
      Gshear = props(1)
      
      Kbulk  = props(2)
      rhos   = props(3)
      rhof0   = props(4)
      Kf     = props(6)
      phi0   = props(7)
      kai    = props(8)
      miu    = props(9)
      N_t = props(10)
      b = props(11)
      D_c = props(12)
      k_tT = props(13)
      c_s = props(14)
      c_f = props(15)
      alpha = props(16)
      alpha_f = props(17)
      alpha_phi = props(18)


      ! Initialize the residual and tangent matrices to zero.
      !
      Ru  = zero
      Rh  = zero
      Rc = zero
      Rt = zero
      Kuu = zero
      Kuh = zero
      Kut = zero
      Khu = zero
      Khh = zero
      Kht = zero
      Kcu = zero
      Kch = zero
      Kcc = zero
      Kct = zero
      Ktu = zero
      Kth = zero
      Ktt = zero
      

      ! Obtain nodal displacements and pore pressure
      !
      k = 0
      do i=1,nNode
         do j=1,nDim
            k = k + 1
            u(i,j) = Uall(k)
            du(i,j) = DUall(k,1)
            uOld(i,j) = u(i,j) - du(i,j)
         end do
         k = k+1
         PfNew(i) = Uall(k)
         dPf(i) = DUall(k,1)
         PfOld(i) = PfNew(i) - dPf(i)
         dPfdt(i) = Vel(k)
         k = k+1
         CNew(i) = Uall(k)
         dC(i) = DUall(k,1)
         COld(i) = CNew(i) - dC(i)
         dCdt(i) = Vel(k)
         k = k+1
         TemNew(i) = Uall(k)
         dTem(i) = DUall(k,1)
         TemOld(i) = TemNew(i) - dTem(i)
         dTemdt(i) = Vel(k)
      enddo
      


      ! Obtain current nodal coordinates
      !
      do i=1,nNode
         do j=1,nDim
            coordsC(j,i) = coords(j,i) + u(i,j)
         enddo
      enddo

      ! displacement increment, based on element diagonal
      !
      Le = dsqrt(((coordsC(1,1)-coordsC(1,7))**two) + 
     +     ((coordsC(2,1)-coordsC(2,7))**two) +
     +     ((coordsC(3,1)-coordsC(3,7))**two))
      !
      do i=1,nNode
         do j=1,nDim
            if(dabs(du(i,j)).gt.10.d0*Le) then
               pnewdt = 0.5
               return
            endif
         enddo
      enddo



      !----------------------------------------------------------------
      ! 
      ! Take this opportunity to perform calculations at the element
      !  centroid. 
      !
      ! Obtain shape functions and their local gradients at the element
      !  centriod, that means xi=eta=zeta=0.0, and nIntPt=1
      !
      if(nNode.eq.8) then
         call calcShape3DLinear(1,zero,1,sh0,dshxi)
      else
         call xit
      endif


      ! Map shape functions from local to global reference coordinate system
      !
      call mapShape3D(nNode,dshxi,coords,dsh0,detMapJ0,stat)
      if(stat.eq.0) then
         pnewdt = 0.5
         return
      endif



      ! Map shape functions from local to global current coordinate system
      !
      call mapShape3D(nNode,dshxi,coordsC,dshC0,detMapJ0C,stat)
      if(stat.eq.0) then
         pnewdt = 0.5
         return
      endif

      !
      !
      !----------------------------------------------------------------




      !----------------------------------------------------------------
      ! Begin the loop over integration points
      !
      ! Obtain integration point local coordinates and weights
      !
      call xint3D8pt(xi,w,nIntPt) ! 8-pt integration, nInt=8 above



      ! Loop over integration points
      !
      jj = 0 ! jj is used for tracking the state variables
      do intpt=1,nIntPt
         ! Obtain shape functions and their local gradients
         !
         if(nNode.eq.8) then
            call calcShape3DLinear(nIntPt,xi,intpt,sh,dshxi)
         else
            write(*,*) 'Incorrect number of nodes: nNode.ne.8'
            write(80,*) 'Incorrect number of nodes: nNode.ne.8'
            call xit
         endif


         ! Map shape functions from local to global reference coordinate system
         !
         call mapShape3D(nNode,dshxi,coords,dsh,detMapJ,stat)
         if(stat.eq.0) then
            pnewdt = 0.5
            return
         endif


         ! Map shape functions from local to global current coordinate system
         ! Del_N=transpose(dshC)
         call mapShape3D(nNode,dshxi,coordsC,dshC,detMapJC,stat)
         if(stat.eq.0) then
            pnewdt = 0.5
            return
         endif
         
         ! Obtain the pore pressure and its derivative's at 
         !  this intPt at the begining and end of the incrment
         !
         Pf_new = zero
         Pf_old = zero
         dPf_dt = zero
         dPfdX = zero
         do k=1,nNode
            Pf_new = Pf_new + PfNew(k)*sh(k)
            Pf_old = Pf_old + PfOld(k)*sh(k)
            dPf_dt = dPf_dt + dPfdt(k)*sh(k)
            do i=1,nDim
               dPfdX(i,1) = dPfdX(i,1) + PfNew(k)*dshC(k,i)
            enddo
         enddo
         Pf_inc = Pf_new-Pf_old

         ! Obtain the mole concentration and its derivative's at 
         !  this intPt at the begining and end of the incrment
         !
         C_new = zero
         C_old = zero
         dC_dt = zero
         dCdX = zero
         do k=1,nNode
            C_new = C_new + CNew(k)*sh(k)
            C_old = C_old + COld(k)*sh(k)
            dC_dt = dC_dt + dCdt(k)*sh(k)
            do i=1,nDim
               dCdX(i,1) = dCdX(i,1) + CNew(k)*dshC(k,i)
            enddo
         enddo
         C_inc = C_new-C_old
         
         ! Obtain the temperature and its derivative's at 
         !  this intPt at the begining and end of the incrment
         !
         Tem_new = zero
         Tem_old = zero
         dTem_dt = zero
         dTemdX = zero
         do k=1,nNode
            Tem_new = Tem_new + TemNew(k)*sh(k)
            Tem_old = Tem_old + TemOld(k)*sh(k)
            dTem_dt = dTem_dt + dTemdt(k)*sh(k)
            do i=1,nDim
               dTemdX(i,1) = dTemdX(i,1) + TemNew(k)*dshC(k,i)
            enddo
         enddo
         Tem_inc = Tem_new-Tem_old
         rhof=rhof0
         
         ! Obtain state variables from previous increment
         !
         if((kinc.le.1).and.(kstep.eq.1)) then
            !
            ! this is the first increment, of the first step
            !  give initial conditions (or just anything)
            ! note to convert void ratio into porosity
            ! initialize and update fluid density  
            !
            sig_old = zero
            phi_old  = phi0
            rhof=rhof0
            !
         else
            !
            ! this is not the first increment, read old values
            !
           sig_old(1,1) = svars(1+jj)
            sig_old(2,1) = svars(2+jj)
            sig_old(3,1) = svars(3+jj)
            sig_old(4,1) = svars(4+jj)
            sig_old(5,1) = svars(5+jj)
            sig_old(6,1) = svars(6+jj)
            phi_old      = svars(7+jj)

         endif

         ! Obtain, and modify the deformation gradient at this integration
         !  point. 
         !
         F_new = Iden
         F_old = Iden
         do i=1,nDim
            do j=1,nDim
               do k=1,nNode
                  F_new(i,j) = F_new(i,j) + dsh(k,j)*u(k,i)
                  F_old(i,j) = F_old(i,j) + dsh(k,j)*uOld(k,i)
               enddo
            enddo
         enddo
         !
         ! Obtain the strain at n and n+1 step
         call FtoStrain(F_new,F_old,eps_new,eps_old,deps)
         !
         ! Obtain eps_v and its derivative
         eps_v_new=eps_new(1,1)+eps_new(2,1)+eps_new(3,1)
         eps_v_old=eps_old(1,1)+eps_old(2,1)+eps_old(3,1)
         if(dtime.eq.0.0) then
             deps_vdt=0.0
         else
             deps_vdt=(eps_v_new-eps_v_old)/dtime
         endif

         !@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@
         !
         ! Perform the time integration at this integ. point to compute
         !  all the specific forms and parameters needed for the solution
         !
         call integ(props,nprops,dtime,deps,sig_old,C_inc,dCdX,
     +        sig_new,phi_old,phi_new,dphi_dt,Pf_inc,Tem_inc,dPfdX,
     +        dTemdX,q_f,q_c,q_t,g_vec,D_mm,D_mh,D_nm,D_nh,D_mt,D_nt)
         !
         !@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@@


         ! Save the state variables at this integ point
         !  at the end of the increment
         !
         svars(1+jj) = sig_new(1,1)
         svars(2+jj) = sig_new(2,1)
         svars(3+jj) = sig_new(3,1)
         svars(4+jj) = sig_new(4,1)
         svars(5+jj) = sig_new(5,1)
         svars(6+jj) = sig_new(6,1)
         svars(7+jj) = phi_new

         jj = jj + nlSdv ! setup for the next intPt
       


         ! Save the state variables at this integ point in the
         !  global array used for plotting field output
         !
         globalSdv(jelem,intPt,1) = sig_new(1,1)   ! sig(1)
         globalSdv(jelem,intPt,2) = sig_new(2,1)   ! sig(2)
         globalSdv(jelem,intPt,3) = sig_new(3,1)   ! sig(3)
         globalSdv(jelem,intPt,4) = eps_new(1,1)   ! sig(4)
         globalSdv(jelem,intPt,5) = eps_new(2,1)   ! sig(5)
         globalSdv(jelem,intPt,6) = eps_new(3,1)   ! sig(6)
         globalSdv(jelem,intPt,7) = phi_new        ! porosity
         globalSdv(jelem,intPt,8) = Pf_new         ! fluid pore pressure
         globalSdv(jelem,intPt,9) = C_new          ! chemical moles
         globalSdv(jelem,intPt,10) = Tem_new       ! temperature
         globalSdv(jelem,intPt,11) = q_f(3,1)    ! pressure gradient in X

         


         ! Compute/update the displacement residual vector
         !
         Bmat = zero
         do kk=1,nNode
            Bmat(1,1+nDim*(kk-1)) = dshC(kk,1)
            Bmat(2,2+nDim*(kk-1)) = dshC(kk,2)
            Bmat(3,3+nDim*(kk-1)) = dshC(kk,3)
            Bmat(4,2+nDim*(kk-1)) = dshC(kk,3)
            Bmat(4,3+nDim*(kk-1)) = dshC(kk,2)
            Bmat(5,1+nDim*(kk-1)) = dshC(kk,3)
            Bmat(5,3+nDim*(kk-1)) = dshC(kk,1)
            Bmat(6,1+nDim*(kk-1)) = dshC(kk,2)
            Bmat(6,2+nDim*(kk-1)) = dshC(kk,1)
         enddo
         Nmat = zero
         do kk=1,nNode
            Nmat(1,1+nDim*(kk-1)) = sh(kk)
            Nmat(2,2+nDim*(kk-1)) = sh(kk)
            Nmat(3,3+nDim*(kk-1)) = sh(kk)
         enddo
         !
         delT_N = zero
         do kk=1,nNode
            delT_N(1,1+nDim*(kk-1)) = dshC(kk,1)
            delT_N(1,2+nDim*(kk-1)) = dshC(kk,2)
            delT_N(1,3+nDim*(kk-1)) = dshC(kk,3)
         enddo
         Del_N=transpose(dshC)
         !
         ! Body forces
         !
         body(1:3) = zero
         BodyForceRes = zero
         do kk=1,nNode
            BodyForceRes(1+nDim*(kk-1),1) = sh(kk)*body(1)
            BodyForceRes(2+nDim*(kk-1),1) = sh(kk)*body(2)
            BodyForceRes(3+nDim*(kk-1),1) = sh(kk)*body(3)
         enddo
         !
         ! Compute/update the pore pressure residual vector
         !
         do kk=1,nNode
            Nvec(1,kk) = sh(kk)
      enddo

         Ru = Ru + detmapJC*w(intpt)*
     +        (
     +        -matmul(transpose(Bmat),sig_new)
!     +        + BodyForceRes
     +        )
     
         Rh = Rh + detmapJC*w(intpt)*
     +        (
     +        -rhof*dphi_dt*transpose(Nvec)
     +        -(rhof/Kf*dPf_dt-3.0*rhof*alpha_f*dTem_dt)*phi_new*transpose(Nvec)
     +        -rhof*phi_new*deps_vdt*transpose(Nvec)
     +        +matmul(transpose(Del_N),q_f)
     +        )
    
         Rc = Rc + detmapJC*w(intpt)*
     +        (
     +        -phi_new*dC_dt*transpose(Nvec)
     +        -C_new*dphi_dt*transpose(Nvec)
     +        -C_new*phi_new*deps_vdt*transpose(Nvec)
     +        +C_new/rhof*matmul(dshC,q_f)
     +        +matmul(dshC,q_c)
     +        )
     
         Rt = Rt + detmapJC*w(intpt)*
     +        (
     +        -((one-phi_new)*rhos*c_s+phi_new*rhof*c_f)*dTem_dt*transpose(Nvec)
     +        +Tem_new*c_s*rhos*((1.0-b)*deps_vdt-dPf_dt/N_t+3.0*alpha_phi*dTem_dt)*transpose(Nvec)
     +        -Tem_new*(c_f*rhof-c_s*rhos)*dphi_dt*transpose(Nvec)
     +        -Tem_new*c_f*phi_new*rhof*(dPf_dt/Kf-3.0*alpha_f*dTem_dt)*transpose(Nvec)
     +        -Tem_new*((one-phi_new)*rhos*c_s+phi_new*rhof*c_f)*deps_vdt*transpose(Nvec)
     +        +Tem_new*c_f*matmul(dshC,q_f)
     +        +matmul(dshC,q_t)
     +        )

         ! Compute/update the displacement tangent matrix
         !
         Gmat = zero
         do kk=1,nNode
            Gmat(1,1+nDim*(kk-1)) = dshC(kk,1)
            Gmat(2,2+nDim*(kk-1)) = dshC(kk,1)
            Gmat(3,3+nDim*(kk-1)) = dshC(kk,1)
            Gmat(4,1+nDim*(kk-1)) = dshC(kk,2)
            Gmat(5,2+nDim*(kk-1)) = dshC(kk,2)
            Gmat(6,3+nDim*(kk-1)) = dshC(kk,2)
            Gmat(7,1+nDim*(kk-1)) = dshC(kk,3)
            Gmat(8,2+nDim*(kk-1)) = dshC(kk,3)
            Gmat(9,3+nDim*(kk-1)) = dshC(kk,3)
         enddo

         G0mat = zero
         do kk=1,nNode
            G0mat(1,1+nDim*(kk-1)) = dshC0(kk,1)
            G0mat(2,2+nDim*(kk-1)) = dshC0(kk,1)
            G0mat(3,3+nDim*(kk-1)) = dshC0(kk,1)
            G0mat(4,1+nDim*(kk-1)) = dshC0(kk,2)
            G0mat(5,2+nDim*(kk-1)) = dshC0(kk,2)
            G0mat(6,3+nDim*(kk-1)) = dshC0(kk,2)
            G0mat(7,1+nDim*(kk-1)) = dshC0(kk,3)
            G0mat(8,2+nDim*(kk-1)) = dshC0(kk,3)
            G0mat(9,3+nDim*(kk-1)) = dshC0(kk,3)
         enddo

         Kuu = Kuu + detMapJC*w(intpt)*
     +        (
     +        matmul(matmul(transpose(Bmat),D_mm),Bmat)
     +          +(rhos-rhof)*matmul(matmul(matmul(transpose(Nmat),g_vec),D_nm),Bmat)
     +        )

         Kuh = Kuh + detMapJC*w(intpt)*
     +        (
     +        matmul(matmul(transpose(Bmat),D_mh),Nvec)
     +        +(rhos-rhof)*matmul(matmul(matmul(transpose(Nmat),g_vec),D_nh),Nvec)
     +        )

         Kut = Kut + detMapJC*w(intpt)*
     +        (
     +        matmul(matmul(transpose(Bmat),D_mt),Nvec)
     +        +(rhos-rhof)*matmul(matmul(matmul(transpose(Nmat),g_vec),D_nt),Nvec)
     +        )
        
          ! Compute/update the hydraulic pore pressure tangent matrix
            
         Khh = Khh + detMapJC*w(intpt)*
     +           (
     +         + rhof/dtime*D_nh(1,1)*matmul(transpose(Nvec),Nvec)
     +         + 1.0/dtime*rhof/Kf*phi_new*matmul(transpose(Nvec),Nvec)
     +         + (rhof/Kf*dPf_dt-3.0*alpha_f*rhof*dTem_dt)*D_nh(1,1)*
     +           matmul(transpose(Nvec),Nvec)
     +         + rhof*D_nh(1,1)*deps_vdt*matmul(transpose(Nvec),Nvec)
     +         + rhof*kai/miu*matmul(transpose(Del_N),Del_N)
     +           )

         ! Compute/update the pore pressure - displacement tangent matrix

         Khu = Khu + detMapJC*w(intpt)*
     +        (
     +        1.0/dtime*rhof*matmul(transpose(Nvec),matmul(D_nm,Bmat))
     +        +(rhof/Kf*dPf_dt-3.0*alpha_f*rhof*dTem_dt)*matmul(transpose(Nvec),
     +         matmul(D_nm,Bmat))
     +        +rhof*deps_vdt*matmul(transpose(Nvec),matmul(D_nm,Bmat))
     +        +1.0/dtime*rhof*matmul(transpose(Nvec),matmul(D_nm,Bmat))
     +        )
         
         ! Compute/update the pore pressure - temperature tangent matrix

         Kht = Kht + detMapJC*w(intpt)*
     +        (
     +        +rhof/dtime*D_nt(1,1)*matmul(transpose(Nvec),Nvec)
     +        +(rhof/Kf*dPf_dt-3.0*rhof*alpha_f*dTem_dt)*D_nt(1,1)*
     +           matmul(transpose(Nvec),Nvec)
     +        +rhof*D_nt(1,1)*deps_vdt*matmul(transpose(Nvec),Nvec)
     +        -3.0/dtime*rhof*alpha_f*phi_new*D_nt(1,1)*Tem_new*matmul(transpose(Nvec),Nvec)
     +        )
          Kcc = Kcc + detMapJC*w(intpt)*
     +           (
     +         + phi_new/dtime*matmul(transpose(Nvec),Nvec)
     +         + dphi_dt*matmul(transpose(Nvec),Nvec)
     +         + phi_new*deps_vdt*matmul(transpose(Nvec),Nvec)
     +         - 1.0/rhof*matmul(matmul(dshC,q_f),Nvec)
     +         + D_c*matmul(transpose(Del_N),Del_N)
     +           )
      
         ! Compute/update the chemical - displacement tangent matrix          
         Kcu = Kcu + detMapJC*w(intpt)*
     +           (
     +         + dC_dt*matmul(matmul(transpose(Nvec),D_nm),Bmat)
     +         + C_new/dtime*matmul(matmul(transpose(Nvec),D_nm),Bmat)
     +         + C_new*deps_vdt*matmul(matmul(transpose(Nvec),D_nm),Bmat)
     +           )

         Kch = Kch + detMapJC*w(intpt)*
     +           (
     +         + dC_dt*matmul(matmul(transpose(Nvec),D_nh),Nvec)
     +         + C_new/dtime*matmul(matmul(transpose(Nvec),D_nh),Nvec)
     +         + C_new*deps_vdt*matmul(matmul(transpose(Nvec),D_nh),Nvec)
     +         + C_new*c_f*kai/miu*matmul(transpose(Del_N),Del_N)
     +           )
     
          Kct = Kct + detMapJC*w(intpt)*
     +           (
     +         + dC_dt*matmul(matmul(transpose(Nvec),D_nt),Nvec)
     +         + C_new/dtime*matmul(matmul(transpose(Nvec),D_nt),Nvec)
     +         + C_new*deps_vdt*matmul(matmul(transpose(Nvec),D_nt),Nvec)
     +           ) 
     
         ! Compute/update the thermal temperature - displacement tangent matrix          
         Ktu = Ktu + detMapJC*w(intpt)*
     +           (
     +         + (rhof*c_f-rhos*c_s)*dTem_dt*matmul(matmul(transpose(Nvec),D_nm),Bmat)
     +         + (dPf_dt/Kf-3.0*alpha_f*dTem_dt)*Tem_new*rhof*c_f*matmul(matmul(transpose(Nvec),D_nm),Bmat)
     +         + ((one-phi_new)*rhos*c_s+phi_new*rhof*c_f)/dtime*Tem_new*matmul(transpose(Nvec),delT_N)
     +         + (c_f*rhof-c_s*rhos)*Tem_new*deps_vdt*matmul(matmul(transpose(Nvec),D_nm),Bmat)
     +           )

         ! Compute/update the thermal temperature - pressure tangent matrix       
         Kth = Kth + detMapJC*w(intpt)*
     +           (
     +         + (rhof*c_f-rhos*c_s)*dTem_dt*D_nh(1,1)*matmul(transpose(Nvec),Nvec)
     +         - Tem_new/dtime*c_s*rhos/N_t*matmul(transpose(Nvec),Nvec)
     +         + dTem_dt*(rhof*c_f-rhos*c_s)*D_nh(1,1)*matmul(transpose(Nvec),Nvec)
     +         + Tem_new*c_f*rhof*phi_new*(1.0/Kf/dtime)*matmul(transpose(Nvec),Nvec)
     +         + c_f*rhof*Tem_new*dPf_dt/Kf*D_nh(1,1)*matmul(transpose(Nvec),Nvec)
     +         + (rhof*c_f-rhos*c_s)*Tem_new*deps_vdt*D_nh(1,1)*matmul(transpose(Nvec),Nvec)
     +         + c_f*rhof*kai/miu*Tem_new*matmul(transpose(Del_N),Del_N)
     +           )

         ! Compute/update the thermal temperature - temperature tangent matrix      
         Ktt = Ktt + detMapJC*w(intpt)*
     +           (
     +         + ((one-phi_new)*rhos*c_s+phi_new*rhof*c_f)/dtime*matmul(transpose(Nvec),Nvec)
     +         - 6.0*c_s*rhos*alpha*Tem_new*alpha_phi*matmul(transpose(Nvec),Nvec)
     +         + (rhof*c_f-rhos*c_s)*(Tem_new/dtime*D_nt(1,1)+dphi_dt)*matmul(transpose(Nvec),Nvec)
     +         + c_f*phi_new*rhof*(dPf_dt/Kf-3.0*alpha_f*dTem_dt)*matmul(transpose(Nvec),Nvec)
     +         - 6.0*c_f*rhof*alpha_f/dtime*phi_new*Tem_new*matmul(transpose(Nvec),Nvec)
     +         + ((one-phi_new)*rhos*c_s+phi_new*rhof*c_f)*deps_vdt*matmul(transpose(Nvec),Nvec)
     +         + (rhof*c_f-rhos*c_s)*Tem_new*deps_vdt*D_nt(1,1)*matmul(transpose(Nvec),Nvec)
     +         - c_f*matmul(matmul(transpose(Nvec),transpose(q_f)),Del_N)
     +         + k_tT*matmul(transpose(Del_N),Del_N)
     +           )

      enddo
      !
      ! End the loop over integration points
      !----------------------------------------------------------------

      !----------------------------------------------------------------
      ! Return Abaqus the RHS vector and the Stiffness matrix.
      !
      call AssembleElement(nDim,nNode,ndofel,Ru,Rh,Rc,Rt,Kuu,Kuh,Kut,
     +     Khu,Khh,Kht,Kcu,Kch,Kcc,Kct,Ktt,Ktu,Kth,rhs,amatrx)
      !
      ! End return of RHS and AMATRX
      !----------------------------------------------------------------

      return
      end subroutine U3D8

************************************************************************

      subroutine integ(props,nprops,dtime,deps,sig_old,C_inc,dCdX,
     +        sig_new,phi_old,phi_new,dphi_dt,Pf_inc,Tem_inc,dPfdX,
     +        dTemdX,q_f,q_c,q_t,g_vec,D_mm,D_mh,D_nm,D_nh,D_mt,D_nt)
     
      ! This subroutine computes everything required for the time integration
      ! of the problem.
      !
      ! Inputs:
      !  1) material parameters, props(nprops)
      !  2) time increment, dtime
      !  3) strain increment, deps
      !  4) Pf_inc, pressure increment
      !  5) Tem_inc, pressure increment
      !  6) C_inc, moles increment
      !  7) dPfdX, local gradient of pressure at n+1 step
      !  8) dTemdX, local gradient of temperature at n+1 step
      !  9) dCdX, local gradient of moles at n+1 step
      !  10) sig_old, old stress
      !	 11) phi_old, old porosity
      !	 12) g_vec, gravity factor
      !
      ! Outputs:
      !  1) sig_new, new stress
      !  2) phi_new, new porosity
      !  3) dphi_dt, porosity time derivatve
      !  4) q_f, fluid flux rate
      !  5) q_t, thermal flux rate
      !  6) q_c, mole flux rate
      !  7) D_mm, D_mh, D_nm, D_nh, D_mt, D_nt material modulus components

      implicit none

      integer i,j,k,l,m,n,nprops,nargs,stat
      parameter(nargs=8)

      real*8 Iden(3,3),props(nprops),F_new(3,3),phi_new,Pf_new,C_new,q_c(3,1),q_f(3,1)
      real*8 sig_old(6,1),sig_new(6,1),dsig(6,1)
      real*8 D_mm(6,6),D_mh(6,1),D_nm(1,6),D_nh(1,1),D_mt(6,1),D_nt(1,1)
      real*8 B_new(3,3),args(nargs),D_c
      real*8 dtime,dphi_dt,g_vec(3,1)
      real*8 dphi,phi_old,deps(6,1),dPfdx(3,1),dCdx(3,1)
      real*8 Gshear,Kbulk,rhos,rhof,Kf,biot,N_t,kai,miu,b
      real*8 q_t(3,1),Pf_inc,detF
      real*8 eps_new(6,1),dTemdX(3,1),k_tT,Tem_inc,C_inc,c_s,c_f

      real*8 zero,one,two,three,third,half
      parameter(zero=0.d0,one=1.d0,two=2.d0,three=3.d0,third=1.d0/3.d0,
     +     half=1.d0/2.d0)


      ! Identity tensor
      !
      call onem(Iden)
      
      Gshear = props(1)
      Kbulk  = props(2)
      rhos   = props(3)
      rhof   = props(4)
      Kf     = props(6)
      kai    = props(8)
      miu    = props(9)
      N_t    = props(10)
      b      = props(11)
      D_c    = props(12)
      k_tT = props(13)
      c_s = props(14)
      c_f = props(15)

      ! Calculate the mechancial constitutive matrix and Cauchy stress
      ! Compute the porosity
      call Material(props,nprops,deps,Pf_inc,Tem_inc,dsig,dphi,phi_new,
     +     D_mm,D_mh,D_nm,D_nh,D_mt,D_nt)
      sig_new=sig_old+dsig
      phi_new=phi_old+dphi
      dphi_dt=dphi/dtime


      ! Compute the thermal-hydraulic-chemical flux terms
      !

       g_vec=zero
       q_c= -D_c*(dCdX)
       q_f= -rhof*kai/miu*(dPfdX-rhof*g_vec)
       q_t= -k_tT*(dTemdX)
      


      return
      end subroutine integ

************************************************************************
************************************************************************

      subroutine AssembleElement(nDim,nNode,ndofel,Ru,Rh,Rc,Rt,Kuu,Kuh,Kut,
     +     Khu,Khh,Kht,Kcu,Kch,Kcc,Kct,Ktt,Ktu,Kth,rhs,amatrx)
      
      !
      ! Subroutine to assemble the local elements residual and tangent
      !

      implicit none

      integer i,j,k,l,m,n,A11,A12,B11,B12,nDim,nNode,nDofEl,nDofN

      real*8 Rc(nNode,1),rhs(ndofel,1),Ru(nDim*nNode,1),Rh(nNode,1),Rt(nNode,1)
      real*8 Khh(nNode,nNode),Kuh(nDim*nNode,nNode),Khu(nNode,nDim*nNode)
      real*8 Ktt(nNode,nNode),Ktu(nNode,nDim*nNode),Kth(nNode,nNode)
      real*8 Kut(nDim*nNode,nNode),Kht(nNode,nNode)
      real*8 amatrx(ndofel,ndofel),Kuu(nDim*nNode,nDim*nNode)
      real*8 Kct(nNode,nNode),Kcu(nNode,nDim*nNode),Kch(nNode,nNode),Kcc(nNode,nNode)


      ! Total number of degrees of freedom per node
      !
      nDofN = nDofEl/nNode


      ! init
      !
      rhs(:,1) = 0.d0
      amatrx = 0.d0

      ! Assemble the element level residual
         !
         do i=1,nNode
            A11 = nDofN*(i-1)+1
            A12 = nDim*(i-1)+1
            !
            ! displacement
            !
            rhs(A11,1)   = Ru(A12,1)
            rhs(A11+1,1) = Ru(A12+1,1)
            rhs(A11+2,1) = Ru(A12+2,1)
            !
            ! pore pressure
            !
            rhs(A11+3,1) = Rh(i,1)
            !
            ! chemical mole
            !
            rhs(A11+4,1) = Rc(i,1)
            !
            ! temperature
            !
            rhs(A11+5,1) = Rt(i,1)
            !
         enddo
         !
         ! Assembly the element level tangent matrix
         !
         do i=1,nNode
            do j=1,nNode
               A11 = nDofN*(i-1)+1
               A12 = nDim*(i-1)+1
               B11 = nDofN*(j-1)+1
               B12 = nDim*(j-1)+1
               !
               ! displacement - displacement
               !
               amatrx(A11,B11)     = Kuu(A12,B12)
               amatrx(A11,B11+1)   = Kuu(A12,B12+1)
               amatrx(A11,B11+2)   = Kuu(A12,B12+2)
               amatrx(A11+1,B11)   = Kuu(A12+1,B12)
               amatrx(A11+1,B11+1) = Kuu(A12+1,B12+1)
               amatrx(A11+1,B11+2) = Kuu(A12+1,B12+2)
               amatrx(A11+2,B11)   = Kuu(A12+2,B12)
               amatrx(A11+2,B11+1) = Kuu(A12+2,B12+1)
               amatrx(A11+2,B11+2) = Kuu(A12+2,B12+2)
               !
               ! displacement - pore pressure
               !
               amatrx(A11,B11+3) = Kuh(A12,j)
               amatrx(A11+1,B11+3) = Kuh(A12+1,j)
               amatrx(A11+2,B11+3) = Kuh(A12+2,j)
               !
               ! displacement - temperature
               !
               amatrx(A11,B11+5) = Kut(A12,j)
               amatrx(A11+1,B11+5) = Kut(A12+1,j)
               amatrx(A11+2,B11+5) = Kut(A12+2,j)
               !
               ! pore pressure - displacement
               !
               amatrx(A11+3,B11) = Khu(i,B12)
               amatrx(A11+3,B11+1) = Khu(i,B12+1)
               amatrx(A11+3,B11+2) = Khu(i,B12+2)
               !
               ! pore pressure - pore pressure
               !
               amatrx(A11+3,B11+3) = Khh(i,j)
               !
               ! pore pressure - temperature
               !
               amatrx(A11+3,B11+5) = Kht(i,j)
               !
               ! chemical - displacement
               !
               amatrx(A11+4,B11) = Kcu(i,B12)
               amatrx(A11+4,B11+1) = Kcu(i,B12+1)
               amatrx(A11+4,B11+2) = Kcu(i,B12+2)
               !
               ! chemical - pore pressure
               !
               amatrx(A11+4,B11+3) = Kch(i,j)
               !         
               ! chemical - chemical
               !
               amatrx(A11+4,B11+4) = Kcc(i,j)
               !
               ! chemical - temperature
               !
               amatrx(A11+4,B11+5) = Kct(i,j)
               !
               ! temperature - displacement
               !
               amatrx(A11+5,B11) = Ktu(i,B12)
               amatrx(A11+5,B11+1) = Ktu(i,B12+1)
               amatrx(A11+5,B11+2) = Ktu(i,B12+2)
               !
               ! temperature - pore pressure
               !
               amatrx(A11+5,B11+3) = Kth(i,j)
               !
               ! temperature - temperature
               !
               amatrx(A11+5,B11+5) = Ktt(i,j)
               !
            enddo
         enddo


      return
      end subroutine AssembleElement

!****************************************************************************
!     Element subroutines
!****************************************************************************

      subroutine xint3D8pt(xi,w,nIntPt)
      
      ! This subroutine will get the integration point locations
      !  and corresponding gauss quadrature weights for 3D elements
      !  using 8 gauss points for integration
      !
      !  xi(nIntPt,3): xi,eta,zeta coordinates for the integration pts
      !  w(nIntPt):    corresponding integration weights
      
      implicit none

      integer nIntPt,nDim

      real*8 xi(8,3),w(8)


      ! Init
      !
      w = 0.d0
      xi = 0.d0


      ! Number of Gauss points
      !
      nIntPt = 8


      ! Gauss weights
      !
      w(1) = 1.d0
      w(2) = 1.d0
      w(3) = 1.d0
      w(4) = 1.d0
      w(5) = 1.d0
      w(6) = 1.d0
      w(7) = 1.d0
      w(8) = 1.d0
      

      ! Gauss pt locations in master element
      !
      xi(1,1) = -dsqrt(1.d0/3.d0)
      xi(1,2) = -dsqrt(1.d0/3.d0)
      xi(1,3) = -dsqrt(1.d0/3.d0)
      xi(2,1) = dsqrt(1.d0/3.d0)
      xi(2,2) = -dsqrt(1.d0/3.d0)
      xi(2,3) = -dsqrt(1.d0/3.d0)
      xi(3,1) = -dsqrt(1.d0/3.d0)
      xi(3,2) = dsqrt(1.d0/3.d0)
      xi(3,3) = -dsqrt(1.d0/3.d0)
      xi(4,1) = dsqrt(1.d0/3.d0)
      xi(4,2) = dsqrt(1.d0/3.d0)
      xi(4,3) = -dsqrt(1.d0/3.d0)
      xi(5,1) = -dsqrt(1.d0/3.d0)
      xi(5,2) = -dsqrt(1.d0/3.d0)
      xi(5,3) = dsqrt(1.d0/3.d0)
      xi(6,1) = dsqrt(1.d0/3.d0)
      xi(6,2) = -dsqrt(1.d0/3.d0)
      xi(6,3) = dsqrt(1.d0/3.d0)
      xi(7,1) = -dsqrt(1.d0/3.d0)
      xi(7,2) = dsqrt(1.d0/3.d0)
      xi(7,3) = dsqrt(1.d0/3.d0)
      xi(8,1) = dsqrt(1.d0/3.d0)
      xi(8,2) = dsqrt(1.d0/3.d0)
      xi(8,3) = dsqrt(1.d0/3.d0)


      return
      end subroutine xint3D8pt


************************************************************************

      subroutine calcShape3DLinear(nIntPt,xi_int,intpt,sh,dshxi)
      !
      !
      ! Calculate the shape functions and their derivatives at the
      ! given integration point in the master element
      !
      ! This subroutine uses a 8-node linear 3D element as shown
      !
      !      8-----------7
      !     /|          /|       zeta
      !    / |         / |       
      !   5-----------6  |       |     eta
      !   |  |        |  |       |   /
      !   |  |        |  |       |  /
      !   |  4--------|--3       | /
      !   | /         | /        |/
      !   |/          |/         O--------- xi
      !   1-----------2        origin at cube center
      !
      !
      ! sh(i) = shape function of node i at the intpt.
      ! dshxi(i,j) = derivative wrt j direction of shape fn of node i
      ! d2shxi(i,j,k) = derivatives wrt j and k of shape fn of node i

      implicit none

      integer intpt,nDim,nIntPt,i,j

      real*8 xi_int(nIntPt,3),sh(8),dshxi(8,3)
      real*8 d2shxi(8,3,3),xi,eta,zeta

      real*8 zero,one,two,half,fourth,eighth
      parameter(zero=0.d0,one=1.d0,two=2.d0,half=0.5d0,fourth=0.25d0,
     +     eighth=1.d0/8.d0)
      

      ! Location in the master element
      !
      xi = xi_int(intpt,1)
      eta = xi_int(intpt,2)
      zeta = xi_int(intpt,3)
      !
      ! The shape functions
      !
      sh(1) = eighth*(one - xi)*(one - eta)*(one - zeta)
      sh(2) = eighth*(one + xi)*(one - eta)*(one - zeta)
      sh(3) = eighth*(one + xi)*(one + eta)*(one - zeta)
      sh(4) = eighth*(one - xi)*(one + eta)*(one - zeta)
      sh(5) = eighth*(one - xi)*(one - eta)*(one + zeta)
      sh(6) = eighth*(one + xi)*(one - eta)*(one + zeta)
      sh(7) = eighth*(one + xi)*(one + eta)*(one + zeta)
      sh(8) = eighth*(one - xi)*(one + eta)*(one + zeta)
      !
      ! The first derivatives
      !
      dshxi(1,1) = -eighth*(one - eta)*(one - zeta)
      dshxi(1,2) = -eighth*(one - xi)*(one - zeta)
      dshxi(1,3) = -eighth*(one - xi)*(one - eta)
      dshxi(2,1) = eighth*(one - eta)*(one - zeta)
      dshxi(2,2) = -eighth*(one + xi)*(one - zeta)
      dshxi(2,3) = -eighth*(one + xi)*(one - eta)
      dshxi(3,1) = eighth*(one + eta)*(one - zeta)
      dshxi(3,2) = eighth*(one + xi)*(one - zeta)
      dshxi(3,3) = -eighth*(one + xi)*(one + eta)
      dshxi(4,1) = -eighth*(one + eta)*(one - zeta)
      dshxi(4,2) = eighth*(one - xi)*(one - zeta)
      dshxi(4,3) = -eighth*(one - xi)*(one + eta)
      dshxi(5,1) = -eighth*(one - eta)*(one + zeta)
      dshxi(5,2) = -eighth*(one - xi)*(one + zeta)
      dshxi(5,3) = eighth*(one - xi)*(one - eta)
      dshxi(6,1) = eighth*(one - eta)*(one + zeta)
      dshxi(6,2) = -eighth*(one + xi)*(one + zeta)
      dshxi(6,3) = eighth*(one + xi)*(one - eta)
      dshxi(7,1) = eighth*(one + eta)*(one + zeta)
      dshxi(7,2) = eighth*(one + xi)*(one + zeta)
      dshxi(7,3) = eighth*(one + xi)*(one + eta)
      dshxi(8,1) = -eighth*(one + eta)*(one + zeta)
      dshxi(8,2) = eighth*(one - xi)*(one + zeta)
      dshxi(8,3) = eighth*(one - xi)*(one + eta)
      !
      ! The second derivatives
      !
      d2shxi = zero
      d2shxi(1,1,2) = eighth*(one - zeta)
      d2shxi(1,2,1) = d2shxi(1,1,2)
      d2shxi(1,1,3) = eighth*(one - eta)
      d2shxi(1,3,1) = d2shxi(1,1,3)
      d2shxi(1,2,3) = eighth*(one - xi)
      d2shxi(1,3,2) = d2shxi(1,2,3)
      d2shxi(2,1,2) = -eighth*(one - zeta)
      d2shxi(2,2,1) = d2shxi(2,1,2)
      d2shxi(2,1,3) = -eighth*(one - eta)
      d2shxi(2,3,1) = d2shxi(2,1,3)
      d2shxi(2,2,3) = eighth*(one + xi)
      d2shxi(2,3,2) = d2shxi(2,2,3)
      d2shxi(3,1,2) = eighth*(one - zeta)
      d2shxi(3,2,1) = d2shxi(2,1,2)
      d2shxi(3,1,3) = -eighth*(one + eta)
      d2shxi(3,3,1) = d2shxi(2,1,3)
      d2shxi(3,2,3) = -eighth*(one + xi)
      d2shxi(3,3,2) = d2shxi(2,2,3)
      d2shxi(4,1,2) = -eighth*(one - zeta)
      d2shxi(4,2,1) = d2shxi(2,1,2)
      d2shxi(4,1,3) = eighth*(one + eta)
      d2shxi(4,3,1) = d2shxi(2,1,3)
      d2shxi(4,2,3) = -eighth*(one - xi)
      d2shxi(4,3,2) = d2shxi(2,2,3)
      d2shxi(5,1,2) = eighth*(one + zeta)
      d2shxi(5,2,1) = d2shxi(2,1,2)
      d2shxi(5,1,3) = -eighth*(one - eta)
      d2shxi(5,3,1) = d2shxi(2,1,3)
      d2shxi(5,2,3) = -eighth*(one - xi)
      d2shxi(5,3,2) = d2shxi(2,2,3)
      d2shxi(6,1,2) = eighth*(one + zeta)
      d2shxi(6,2,1) = d2shxi(2,1,2)
      d2shxi(6,1,3) = eighth*(one - eta)
      d2shxi(6,3,1) = d2shxi(2,1,3)
      d2shxi(6,2,3) = -eighth*(one + xi)
      d2shxi(6,3,2) = d2shxi(2,2,3)
      d2shxi(7,1,2) = eighth*(one + zeta)
      d2shxi(7,2,1) = d2shxi(2,1,2)
      d2shxi(7,1,3) = eighth*(one + eta)
      d2shxi(7,3,1) = d2shxi(2,1,3)
      d2shxi(7,2,3) = eighth*(one + xi)
      d2shxi(7,3,2) = d2shxi(2,2,3)
      d2shxi(8,1,2) = -eighth*(one + zeta)
      d2shxi(8,2,1) = d2shxi(2,1,2)
      d2shxi(8,1,3) = -eighth*(one + eta)
      d2shxi(8,3,1) = d2shxi(2,1,3)
      d2shxi(8,2,3) = eighth*(one - xi)
      d2shxi(8,3,2) = d2shxi(2,2,3)
      
      return
      end subroutine calcShape3DLinear

************************************************************************
      subroutine mapShape3D(nNode,dshxi,coords,dsh,detMapJ,stat)
      !
      ! Map derivatives of shape fns from xi-eta-zeta domain
      !  to x-y-z domain.  This subroutine works for both 8-node
      !  linear 3D elements.
      !
      implicit none

      integer i,j,k,nNode,ieror,stat

      real*8 dshxi(nNode,3),dsh(nNode,3),coords(3,nNode)
      real*8 mapJ(3,3),mapJ_inv(3,3),detmapJ

      real*8 zero,one,two,half,fourth,eighth
      parameter(zero=0.d0,one=1.d0,two=2.d0,half=0.5d0,fourth=0.25d0,
     +     eighth=1.d0/8.d0)
      

      ! Calculate the mapping Jacobian matrix:
      !
      mapJ = zero
      do i=1,3
        do j=1,3
          do k=1,nNode
              mapJ(i,j) = mapJ(i,j) + dshxi(k,i)*coords(j,k)
          end do
        end do
      end do


      ! Calculate the inverse and the determinant of Jacobian
      !
      call matInv3D(mapJ,mapJ_inv,detMapJ,stat)
      if(stat.eq.0) then
         write(*,*) 'Problem: detF.lt.zero in mapShape3D'
         call xit
      endif


      ! Calculate first derivatives wrt x, y, z
      !
      dsh = transpose(matmul(mapJ_inv,transpose(dshxi)))


      ! The second derivatives may be calculated.
      !

      return
      end subroutine mapShape3D

!****************************************************************************
!     Utility subroutines
!****************************************************************************

      subroutine matInv3D(A,A_inv,det_A,istat)
      !
      ! Returns A_inv, the inverse and det_A, the determinant
      ! Note that the det is of the original matrix, not the
      ! inverse
      !
      implicit none
      !
      integer istat
      !
      real*8 A(3,3),A_inv(3,3),det_A,det_A_inv


      istat = 1
      
      det_A = ABS(A(1,1)*(A(2,2)*A(3,3) - A(3,2)*A(2,3)) -
     +        A(2,1)*(A(1,2)*A(3,3) - A(3,2)*A(1,3)) +
     +        A(3,1)*(A(1,2)*A(2,3) - A(2,2)*A(1,3)))
      
      if (det_A .le. 0.d0) then
        write(*,*) 'WARNING: subroutine matInv3D:'
        write(*,*) 'WARNING: det of mat=',det_A
        istat = 0
        return
      end if
          
      det_A_inv = abs(1.d0/det_A)
        
      A_inv(1,1) = det_A_inv*(A(2,2)*A(3,3)-A(3,2)*A(2,3))
      A_inv(1,2) = det_A_inv*(A(3,2)*A(1,3)-A(1,2)*A(3,3))
      A_inv(1,3) = det_A_inv*(A(1,2)*A(2,3)-A(2,2)*A(1,3))
      A_inv(2,1) = det_A_inv*(A(3,1)*A(2,3)-A(2,1)*A(3,3))
      A_inv(2,2) = det_A_inv*(A(1,1)*A(3,3)-A(3,1)*A(1,3))
      A_inv(2,3) = det_A_inv*(A(2,1)*A(1,3)-A(1,1)*A(2,3))
      A_inv(3,1) = det_A_inv*(A(2,1)*A(3,2)-A(3,1)*A(2,2))
      A_inv(3,2) = det_A_inv*(A(3,1)*A(1,2)-A(1,1)*A(3,2))
      A_inv(3,3) = det_A_inv*(A(1,1)*A(2,2)-A(2,1)*A(1,2))
      

      return
      end subroutine matInv3D

!****************************************************************************

      subroutine mdet(A,det)
      !
      ! This subroutine calculates the determinant
      ! of a 3 by 3 matrix [A]
      !
      implicit none
      !
      real*8  A(3,3),det


      det = A(1,1)*A(2,2)*A(3,3) 
     +	  + A(1,2)*A(2,3)*A(3,1)
     +	  + A(1,3)*A(2,1)*A(3,2)
     +	  - A(3,1)*A(2,2)*A(1,3)
     +	  - A(3,2)*A(2,3)*A(1,1)
     +	  - A(3,3)*A(2,1)*A(1,2)


      return
      end subroutine mdet
	
!****************************************************************************

      subroutine onem(A)
      !
      ! This subroutine stores the identity matrix in the
      ! 3 by 3 matrix [A]
      !
      implicit none
      !
      integer i,j
      !
      real*8 A(3,3)


      do i=1,3
         do J=1,3
	    if (i .eq. j) then
              A(i,j) = 1.0
            else
              A(i,j) = 0.0
            end if
         end do
      end do
      return
      end subroutine onem

****************************************************************************

      subroutine FtoStrain(F_new,F_old,eps_new,eps_old,deps)
      !
      ! This subroutine transforms deformation gradient to strain tensor in voigt notation
      ! Infinitesimal strain theory
      !
      implicit none
      !
      real*8 F_new(3,3),F_old(3,3),eps_new(6,1),eps_old(6,1),deps(6,1)
      
      eps_new(1,1)=1.0/2.0*(F_new(1,1)+F_new(1,1))-1.0
      eps_new(2,1)=1.0/2.0*(F_new(2,2)+F_new(2,2))-1.0
      eps_new(3,1)=1.0/2.0*(F_new(3,3)+F_new(3,3))-1.0
      eps_new(4,1)=1.0/2.0*(F_new(3,2)+F_new(2,3))
      eps_new(5,1)=1.0/2.0*(F_new(3,1)+F_new(1,3))
      eps_new(6,1)=1.0/2.0*(F_new(2,1)+F_new(1,2))
      
      eps_old(1,1)=1.0/2.0*(F_old(1,1)+F_old(1,1))-1.0
      eps_old(2,1)=1.0/2.0*(F_old(2,2)+F_old(2,2))-1.0
      eps_old(3,1)=1.0/2.0*(F_old(3,3)+F_old(3,3))-1.0
      eps_old(4,1)=1.0/2.0*(F_old(3,2)+F_old(2,3))
      eps_old(5,1)=1.0/2.0*(F_old(3,1)+F_old(1,3))
      eps_old(6,1)=1.0/2.0*(F_old(2,1)+F_old(1,2))
      
      deps=eps_new-eps_old
      
      return
      end subroutine FtoStrain
      
****************************************************************************

      subroutine Material(props,nprops,deps,Pf_inc,Tem_inc,dsig,dphi,phi_new,
     +     D_mm,D_mh,D_nm,D_nh,D_mt,D_nt)
      !
      ! This subroutine governs all constitutive relationship
      !
      implicit none
      !
      integer nprops
      real*8 D_mm(6,6),dsig(6,1),dphi(1,1),deps(6,1),D_mh(6,1),D_nm(1,6)
      real*8 props(nprops),Gshear,Kbulk,b,N_t,Pf_inc,Tem_inc,alpha
      real*8 zero,one,two,half,fourth,eighth,phi0,alpha_phi,phi_new
      real*8 D_nh(1,1),D_mt(6,1),D_nt(1,1)
      parameter(zero=0.d0,one=1.d0,two=2.d0,half=0.5d0,fourth=0.25d0,
     +     eighth=1.d0/8.d0)
      !
      
      Gshear = props(1)
      Kbulk  = props(2)
      phi0   = props(7)
      N_t = props(10)
      b = props(11)
      alpha = props(16)
      alpha_phi = props(18)
      
      D_mm = zero
      D_mm(1,1) = Kbulk+4.0/3.0*Gshear
      D_mm(1,2) = Kbulk-2.0/3.0*Gshear
      D_mm(1,3) = Kbulk-2.0/3.0*Gshear
      D_mm(2,1) = Kbulk-2.0/3.0*Gshear
      D_mm(2,2) = Kbulk+4.0/3.0*Gshear
      D_mm(2,3) = Kbulk-2.0/3.0*Gshear
      D_mm(3,1) = Kbulk-2.0/3.0*Gshear
      D_mm(3,2) = Kbulk-2.0/3.0*Gshear
      D_mm(3,3) = Kbulk+4.0/3.0*Gshear
      D_mm(4,4) = 2*Gshear
      D_mm(5,5) = 2*Gshear
      D_mm(6,6) = 2*Gshear
      
      D_mh = zero
      D_mh(1,1) = -b
      D_mh(2,1) = -b
      D_mh(3,1) = -b
      
      D_nm = zero
      D_nm(1,1) = b-phi_new
      D_nm(1,2) = b-phi_new
      D_nm(1,3) = b-phi_new

      D_nh = zero
      D_nh(1,1) = 1/N_t
      
      D_mt = zero
      D_mt(1,1) = -3.0*alpha*Kbulk
      D_mt(2,1) = -3.0*alpha*Kbulk
      D_mt(3,1) = -3.0*alpha*Kbulk
      
      D_nt = zero
      D_nt(1,1) = -3.0*alpha_phi

      dsig=matmul(D_mm,deps)+Pf_inc*D_mh+Tem_inc*D_mt
      dphi=matmul(D_nm,deps)+D_nh*Pf_inc+D_nt*Tem_inc
      
 
      return
      end subroutine Material
