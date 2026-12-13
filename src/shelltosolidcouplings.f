!
!     CalculiX - A 3-dimensional finite element program
!              Copyright (C) 1998-2023 Guido Dhondt
!
!     This program is free software; you can redistribute it and/or
!     modify it under the terms of the GNU General Public License as
!     published by the Free Software Foundation(version 2);
!
!
!     This program is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with this program; if not, write to the Free Software
!     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.
!
      subroutine shelltosolidcouplings(inpc,textpart,set,istartset,
     &  iendset,ialset,nset,ipompc,nodempc,coefmpc,nmpc,nmpc_,mpcfree,
     &  ikmpc,ilmpc,labmpc,co,ipkon,kon,lakon,ne,nk,ielprop,prop,
     &  istep,istat,n,iline,ipol,inl,ipoinp,inp,ipoinpc,ier)
!
!     reading the input deck: *SHELL TO SOLID COUPLING
!
!     *SHELL TO SOLID COUPLING,NSET=<shell edge nodes>,
!        SURFACE=<solid element faces>[,POSITION TOLERANCE=<d>]
!
!     Couples the 6 dofs of each US45 node on the shell edge to the
!     translations of a patch of nodes on the solid surface
!     (distributing coupling, geometrically linear). The weight of
!     solid node j for shell node s is the integral of N_s*N_j over
!     the part of the surface within half a shell thickness of the
!     edge (N_s: linear shape function along the shell edge, N_j:
!     shape function of the solid face). With c the weighted center
!     of the patch and r_j=x_j-c:
!
!        theta_s = T^-1 sum(w_j r_j x u_j)
!        u_s     = sum(w_j u_j)/sum(w_j) - theta_s x (c-x_s)
!
!     The shell dofs are the dependent ones.
!
      implicit none
!
      character*1 inpc(*)
      character*8 lakon(*)
      character*20 labmpc(*)
      character*81 set(*),noset,surface
      character*132 textpart(16)
!
      integer istartset(*),iendset(*),ialset(*),nset,ipompc(*),
     &  nodempc(3,*),nmpc,nmpc_,mpcfree,ikmpc(*),ilmpc(*),ipkon(*),
     &  kon(*),ne,nk,ielprop(*),istep,istat,n,iline,ipol,inl,
     &  ipoinp(2,*),inp(3,*),ipoinpc(0:*),ier
!
      real*8 coefmpc(*),co(3,*),prop(*),tol
!
      integer i,j,k,l,m,is,key,id,iset,isurf,ipos,ipos2,nedge,nface,
     &  nseg,indexe,ielem,iface,nope,npn,n1,n2,iu,iv,ig,jg,
     &  ibest,npatch,node,idof,impc,ncoupled
!
      integer getnodel,maxface,mint2d
!
      integer, allocatable :: iedge(:),kedge(:),mark(:),iseg(:,:),
     &  ifac(:,:),ipatch(:)
      real*8, allocatable :: w(:,:),seg(:,:),wp(:)
!
      real*8 xf(3,8),shp(7,8),xs(3,7),xsj(3),p(3),dA,u,v,weight,
     &  d(3),dn,dl,dist,dbest,t,tbest,al2,h,c(3),wsum,r(3),ti(3,3),
     &  tm(3,3),det,b(3,3),sd(3,3),xd(3),cm(3,3),x1(3),x2(3)
!
      real*8 xn(3),dn1(3),dn2(3)
      integer, parameter :: nsub=10
!
      if(istep.gt.0) then
         write(*,*) '*ERROR reading *SHELL TO SOLID COUPLING: the'
         write(*,*) '       card belongs to the model definition'
         ier=1
         return
      endif
!
      noset(1:1)=' '
      surface(1:1)=' '
      tol=-1.d0
      do i=2,n
         if(textpart(i)(1:5).eq.'NSET=') then
            noset=textpart(i)(6:85)
            noset(81:81)=' '
            ipos=index(noset,' ')
            noset(ipos:ipos)='N'
         elseif(textpart(i)(1:8).eq.'SURFACE=') then
            surface=textpart(i)(9:88)
            surface(81:81)=' '
            ipos2=index(surface,' ')
            surface(ipos2:ipos2)='T'
         elseif(textpart(i)(1:18).eq.'POSITIONTOLERANCE=') then
            read(textpart(i)(19:38),'(f20.0)',iostat=istat) tol
            if(istat.gt.0) then
               call inputerror(inpc,ipoinpc,iline,
     &              "*SHELL TO SOLID COUPLING%",ier)
               return
            endif
         elseif(textpart(i)(1:15).ne.'CONSTRAINTNAME=') then
            write(*,*) '*WARNING reading *SHELL TO SOLID COUPLING:'
            write(*,*) '         parameter not recognized:'
            write(*,*) '         ',
     &           textpart(i)(1:index(textpart(i),' ')-1)
            call inputwarning(inpc,ipoinpc,iline,
     &           "*SHELL TO SOLID COUPLING%")
         endif
      enddo
!
      iset=0
      isurf=0
      if(noset(1:1).ne.' ') then
         call cident81(set,noset,nset,id)
         if(id.gt.0) then
            if(set(id).eq.noset) iset=id
         endif
      endif
      if(surface(1:1).ne.' ') then
         call cident81(set,surface,nset,id)
         if(id.gt.0) then
            if(set(id).eq.surface) isurf=id
         endif
      endif
      if((iset.eq.0).or.(isurf.eq.0)) then
         write(*,*) '*ERROR reading *SHELL TO SOLID COUPLING: an'
         write(*,*) '       existing node set (NSET=) and element'
         write(*,*) '       face surface (SURFACE=) are required'
         ier=1
         return
      endif
!
!     shell edge nodes: mark(node)=position in iedge
!
      allocate(mark(nk),iedge(nk),kedge(nk))
      mark(:)=0
      nedge=0
      do j=istartset(iset),iendset(iset)
         if(ialset(j).gt.0) then
            node=ialset(j)
            if(mark(node).eq.0) then
               nedge=nedge+1
               iedge(nedge)=node
               mark(node)=nedge
            endif
         else
            node=ialset(j-2)
            do
               node=node-ialset(j)
               if(node.ge.ialset(j-1)) exit
               if(mark(node).eq.0) then
                  nedge=nedge+1
                  iedge(nedge)=node
                  mark(node)=nedge
               endif
            enddo
         endif
      enddo
!
!     shell edge segments: element edges with both nodes in the set
!     seg(1..3,*): normal, seg(4,*): thickness
!
      allocate(iseg(2,4*ne),seg(4,4*ne))
      nseg=0
      do i=1,ne
         if(ipkon(i).lt.0) cycle
         if(lakon(i)(1:4).ne.'US45') cycle
         indexe=ipkon(i)
         do j=1,4
            n1=kon(indexe+j)
            n2=kon(indexe+mod(j,4)+1)
            if((mark(n1).eq.0).or.(mark(n2).eq.0)) cycle
            if(ielprop(i).lt.0) then
               write(*,*) '*ERROR reading *SHELL TO SOLID COUPLING:'
               write(*,*) '       *USER SECTION (thickness) must'
               write(*,*) '       precede this card'
               ier=1
               return
            endif
            nseg=nseg+1
            iseg(1,nseg)=n1
            iseg(2,nseg)=n2
            do k=1,3
               dn1(k)=co(k,kon(indexe+3))-co(k,kon(indexe+1))
               dn2(k)=co(k,kon(indexe+4))-co(k,kon(indexe+2))
            enddo
            xn(1)=dn1(2)*dn2(3)-dn1(3)*dn2(2)
            xn(2)=dn1(3)*dn2(1)-dn1(1)*dn2(3)
            xn(3)=dn1(1)*dn2(2)-dn1(2)*dn2(1)
            t=dsqrt(dot_product(xn,xn))
            do k=1,3
               seg(k,nseg)=xn(k)/t
            enddo
            seg(4,nseg)=prop(ielprop(i)+1)
         enddo
      enddo
      if(nseg.eq.0) then
         write(*,*) '*ERROR reading *SHELL TO SOLID COUPLING: no'
         write(*,*) '       US45 element edge lies in the node set'
         ier=1
         return
      endif
!
!     solid faces
!
      nface=iendset(isurf)-istartset(isurf)+1
      allocate(ifac(9,nface))
      do m=1,nface
         j=ialset(istartset(isurf)+m-1)
         ielem=j/10
         iface=j-10*ielem
         maxface=0
         if(lakon(ielem)(1:3).eq.'C3D') then
            select case(lakon(ielem)(4:5))
            case('10')
               maxface=4
            case('15')
               maxface=5
            case('20')
               maxface=6
            case default
               select case(lakon(ielem)(4:4))
               case('4')
                  maxface=4
               case('6')
                  maxface=5
               case('8')
                  maxface=6
               end select
            end select
         endif
         if(iface.lt.1.or.iface.gt.maxface) then
            write(*,*) '*ERROR reading *SHELL TO SOLID COUPLING:'
            write(*,*) '       unsupported solid face ',ielem,iface
            ier=1
            return
         endif
         call faceinfo(ielem,iface,lakon,nope,npn,mint2d)
         ifac(9,m)=npn
         do k=1,npn
            ifac(k,m)=kon(ipkon(ielem)+getnodel(k,iface,nope))
            if(mark(ifac(k,m)).ne.0) then
               write(*,*) '*ERROR reading *SHELL TO SOLID COUPLING:'
               write(*,*) '       node ',ifac(k,m),' belongs to the'
               write(*,*) '       shell edge and to the solid surface'
               ier=1
               return
            endif
         enddo
      enddo
!
!     weights: integration over the solid faces; each point is
!     attributed to the closest edge segment it projects onto
!
      allocate(w(nk,nedge))
      w(:,:)=0.d0
      do m=1,nface
         npn=ifac(9,m)
         do k=1,npn
            do l=1,3
               xf(l,k)=co(l,ifac(k,m))
            enddo
         enddo
!
         do iu=1,nsub
         do iv=1,nsub
         do ig=1,2
         do jg=1,2
            u=-1.d0+(2.d0*iu-1.d0+(2*ig-3)/dsqrt(3.d0))/nsub
            v=-1.d0+(2.d0*iv-1.d0+(2*jg-3)/dsqrt(3.d0))/nsub
            weight=1.d0/(nsub*nsub)
            if(npn.eq.3.or.npn.eq.6) then
!              Map the square to the reference triangle.
               u=(1.d0+u)/2.d0
               v=(1.d0-u)*(1.d0+v)/2.d0
               weight=weight*(1.d0-u)/4.d0
            endif
            select case(npn)
            case(3)
               call shape3tri(u,v,xf,xsj,xs,shp,2)
            case(4)
               call shape4q(u,v,xf,xsj,xs,shp,2)
            case(6)
               call shape6tri(u,v,xf,xsj,xs,shp,2)
            case(8)
               call shape8q(u,v,xf,xsj,xs,shp,2)
            end select
            p=matmul(xf(:,1:npn),shp(4,1:npn))
            dA=weight*dsqrt(dot_product(xsj,xsj))
!
            ibest=0
            dbest=1.d30
            do is=1,nseg
               al2=0.d0
               t=0.d0
               do l=1,3
                  x1(l)=co(l,iseg(1,is))
                  x2(l)=co(l,iseg(2,is))-x1(l)
                  al2=al2+x2(l)**2
                  t=t+(p(l)-x1(l))*x2(l)
               enddo
               t=t/al2
               if((t.lt.-1.d-8).or.(t.gt.1.d0+1.d-8)) cycle
               h=seg(4,is)
               d(:)=p(:)-x1(:)-t*x2(:)
               dn=d(1)*seg(1,is)+d(2)*seg(2,is)+d(3)*seg(3,is)
               dl=dsqrt(max(dot_product(d,d)-dn*dn,0.d0))
               dist=dsqrt(dot_product(d,d))
               if(tol.lt.0.d0) then
                  if((dabs(dn).gt.0.55d0*h).or.(dl.gt.0.05d0*h)) cycle
               else
                  if((dabs(dn).gt.0.5d0*h+tol).or.(dl.gt.tol)) cycle
               endif
               if(dist.lt.dbest) then
                  dbest=dist
                  ibest=is
                  tbest=t
               endif
            enddo
            if(ibest.eq.0) cycle
            n1=mark(iseg(1,ibest))
            n2=mark(iseg(2,ibest))
            do k=1,npn
               node=ifac(k,m)
               w(node,n1)=w(node,n1)+(1.d0-tbest)*shp(4,k)*dA
               w(node,n2)=w(node,n2)+tbest*shp(4,k)*dA
            enddo
         enddo
         enddo
         enddo
         enddo
      enddo
!
!     constraints
!
      allocate(ipatch(nk),wp(nk))
      ncoupled=0
      do is=1,nedge
         npatch=0
         wsum=0.d0
         do node=1,nk
            if(w(node,is).ne.0.d0) then
               npatch=npatch+1
               ipatch(npatch)=node
               wp(npatch)=w(node,is)
               wsum=wsum+w(node,is)
            endif
         enddo
         if(npatch.eq.0) then
            write(*,*) '*WARNING reading *SHELL TO SOLID COUPLING:'
            write(*,*) '         shell node ',iedge(is),
     &           ' is not coupled'
            cycle
         endif
         c(:)=0.d0
         do j=1,npatch
            c(:)=c(:)+wp(j)*co(1:3,ipatch(j))/wsum
         enddo
         ti(:,:)=0.d0
         do j=1,npatch
            r(:)=co(1:3,ipatch(j))-c(:)
            do k=1,3
               do l=1,3
                  ti(k,l)=ti(k,l)-wp(j)*r(k)*r(l)
               enddo
               ti(k,k)=ti(k,k)+wp(j)*dot_product(r,r)
            enddo
         enddo
         det=ti(1,1)*(ti(2,2)*ti(3,3)-ti(2,3)*ti(3,2))
     &      -ti(1,2)*(ti(2,1)*ti(3,3)-ti(2,3)*ti(3,1))
     &      +ti(1,3)*(ti(2,1)*ti(3,2)-ti(2,2)*ti(3,1))
         if(det.le.1.d-10*((ti(1,1)+ti(2,2)+ti(3,3))/3.d0)**3) then
            write(*,*) '*ERROR reading *SHELL TO SOLID COUPLING:'
            write(*,*) '       the solid nodes coupled to node ',
     &           iedge(is),' are collinear'
            ier=1
            return
         endif
         do k=1,3
            do l=1,3
               tm(l,k)=(ti(mod(k,3)+1,mod(l,3)+1)*
     &                  ti(mod(k+1,3)+1,mod(l+1,3)+1)-
     &                  ti(mod(k,3)+1,mod(l+1,3)+1)*
     &                  ti(mod(k+1,3)+1,mod(l,3)+1))/det
            enddo
         enddo
!
!        skew matrix of d=c-x_s
!
         xd(:)=c(:)-co(1:3,iedge(is))
         sd(:,:)=0.d0
         sd(1,2)=-xd(3)
         sd(1,3)=xd(2)
         sd(2,1)=xd(3)
         sd(2,3)=-xd(1)
         sd(3,1)=-xd(2)
         sd(3,2)=xd(1)
!
         do idof=1,6
            i=8*(iedge(is)-1)+idof
            call nident(ikmpc,i,nmpc,id)
            if(id.gt.0) then
               if(ikmpc(id).eq.i) then
                  write(*,*) '*ERROR reading *SHELL TO SOLID COUPLING:'
                  write(*,*) '       dof ',idof,' of node ',iedge(is),
     &                 ' is already dependent in another MPC'
                  ier=1
                  return
               endif
            endif
            nmpc=nmpc+1
            if(nmpc.gt.nmpc_) then
               write(*,*) '*ERROR reading *SHELL TO SOLID COUPLING:'
               write(*,*) '       increase nmpc_'
               ier=1
               return
            endif
            impc=nmpc
            do k=nmpc-1,id+1,-1
               ikmpc(k+1)=ikmpc(k)
               ilmpc(k+1)=ilmpc(k)
            enddo
            ikmpc(id+1)=i
            ilmpc(id+1)=impc
            labmpc(impc)='                    '
!
!           dependent term: -u_s (or -theta_s)
!
            ipompc(impc)=mpcfree
            call s2s_term(nodempc,coefmpc,mpcfree,iedge(is),idof,-1.d0,
     &           .false.,ier)
            if(ier.ne.0) return
            do j=1,npatch
               r(:)=co(1:3,ipatch(j))-c(:)
!
!              b = w_j T^-1 skew(r_j)
!
               do l=1,3
                  b(l,1)=wp(j)*(tm(l,2)*r(3)-tm(l,3)*r(2))
                  b(l,2)=wp(j)*(tm(l,3)*r(1)-tm(l,1)*r(3))
                  b(l,3)=wp(j)*(tm(l,1)*r(2)-tm(l,2)*r(1))
               enddo
               if(idof.le.3) then
                  cm=matmul(sd,b)
                  cm(idof,idof)=cm(idof,idof)+wp(j)/wsum
                  k=idof
               else
                  cm=b
                  k=idof-3
               endif
               do l=1,3
                  if(dabs(cm(k,l)).lt.1.d-12) cycle
                  call s2s_term(nodempc,coefmpc,mpcfree,ipatch(j),l,
     &                 cm(k,l),.true.,ier)
                  if(ier.ne.0) return
               enddo
            enddo
         enddo
         ncoupled=ncoupled+1
      enddo
!
      if(ncoupled.eq.0) then
         write(*,*) '*ERROR reading *SHELL TO SOLID COUPLING: no'
         write(*,*) '       shell node could be coupled'
         ier=1
         return
      endif
      write(*,*) '*SHELL TO SOLID COUPLING: ',ncoupled,
     &     ' shell nodes coupled (geometrically linear constraint)'
      write(*,*)
!
      call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &     ipoinp,inp,ipoinpc)
!
      return
      end
!
      subroutine s2s_term(nodempc,coefmpc,mpcfree,node,idir,coef,
     &     append,ier)
!
!     takes one term from the free list; if append is true it is
!     linked behind the previously written term
!
      implicit none
      integer nodempc(3,*),mpcfree,node,idir,ier,inew,inext
      real*8 coefmpc(*),coef
      logical append
      integer, save :: ilast=0
!
      inew=mpcfree
      inext=nodempc(3,inew)
      if(inext.eq.0) then
         write(*,*) '*ERROR reading *SHELL TO SOLID COUPLING:'
         write(*,*) '       increase memmpc_'
         ier=1
         return
      endif
      mpcfree=inext
      nodempc(1,inew)=node
      nodempc(2,inew)=idir
      nodempc(3,inew)=0
      coefmpc(inew)=coef
      if(append) nodempc(3,ilast)=inew
      ilast=inew
      return
      end
!
