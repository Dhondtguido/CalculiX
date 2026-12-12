!
!     reading the input deck: *TOPOLOGY
!
!     element-wise scaling factors for the element stiffness matrix
!     (density-based topology optimization)
!
!     data lines:
!       element number, scaling factor
!
!     - elements without a data line keep the factor 1
!     - an element listed more than once gets the last factor
!     - several *TOPOLOGY cards are allowed
!     - the factor must be positive
!     - the card belongs to the model definition (before *STEP)
!
!     topologyget(ielem,xval) returns the factor of element ielem;
!     mafillsm.f multiplies the element stiffness matrix with it
!
      subroutine topology(inpc,textpart,istep,istat,n,iline,ipol,
     &  inl,ipoinp,inp,ipoinpc,ne,ipkon,ier)
!
      implicit none
!
      character*1 inpc(*)
      character*132 textpart(16)
!
      integer istep,istat,n,ipoinpc(0:*),key,iline,ipol,inl,
     &  ipoinp(2,*),inp(3,*),ier,ne,ipkon(*),i,jelem,ielem,ndata
!
      real*8 xval,yval
!
      real*8, dimension(:), allocatable, save :: scal
      integer, save :: nscal=0
!
      if(istep.gt.0) then
         write(*,*) '*ERROR reading *TOPOLOGY: *TOPOLOGY should be'
         write(*,*) '       placed before all step definitions'
         ier=1
         return
      endif
!
      do i=2,n
         write(*,*)
     &        '*WARNING reading *TOPOLOGY: parameter not recognized:'
         write(*,*) '         ',
     &        textpart(i)(1:index(textpart(i),' ')-1)
         call inputwarning(inpc,ipoinpc,iline,
     &        "*TOPOLOGY%")
      enddo
!
!     first *TOPOLOGY card: all elements get the factor 1
!
      if(.not.allocated(scal)) then
         allocate(scal(max(ne,1)))
         do i=1,ne
            scal(i)=1.d0
         enddo
         nscal=ne
      endif
!
      ndata=0
      do
         call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &        ipoinp,inp,ipoinpc)
         if((istat.lt.0).or.(key.eq.1)) exit
!
         if(n.lt.2) then
            write(*,*) '*ERROR reading *TOPOLOGY: element number and'
            write(*,*) '       scaling factor required'
            call inputerror(inpc,ipoinpc,iline,
     &           "*TOPOLOGY%",ier)
            return
         endif
!
         read(textpart(1)(1:10),'(i10)',iostat=istat) jelem
         if(istat.gt.0) then
            call inputerror(inpc,ipoinpc,iline,
     &           "*TOPOLOGY%",ier)
            return
         endif
!
         read(textpart(2)(1:20),'(f20.0)',iostat=istat) yval
         if(istat.gt.0) then
            call inputerror(inpc,ipoinpc,iline,
     &           "*TOPOLOGY%",ier)
            return
         endif
!
         if((jelem.lt.1).or.(jelem.gt.nscal)) then
            write(*,*) '*ERROR reading *TOPOLOGY: element',jelem
            write(*,*) '       does not exist'
            call inputerror(inpc,ipoinpc,iline,
     &           "*TOPOLOGY%",ier)
            return
         endif
         if(ipkon(jelem).lt.0) then
            write(*,*) '*ERROR reading *TOPOLOGY: element',jelem
            write(*,*) '       does not exist'
            call inputerror(inpc,ipoinpc,iline,
     &           "*TOPOLOGY%",ier)
            return
         endif
!
         if(yval.le.0.d0) then
            write(*,*) '*ERROR reading *TOPOLOGY: the scaling factor'
            write(*,*) '       must be positive'
            call inputerror(inpc,ipoinpc,iline,
     &           "*TOPOLOGY%",ier)
            return
         endif
!
         scal(jelem)=yval
         ndata=ndata+1
      enddo
!
      if(ndata.eq.0) then
         write(*,*) '*WARNING reading *TOPOLOGY: no data lines'
         write(*,*)
      endif
!
      return
!
!     scaling factor of element ielem
!
      entry topologyget(ielem,xval)
!
      if((ielem.ge.1).and.(ielem.le.nscal)) then
         xval=scal(ielem)
      else
         xval=1.d0
      endif
!
      return
      end
