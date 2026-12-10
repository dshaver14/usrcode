c-----------------------------------------------------------------------
      subroutine compute_tke(avgFile,rmsFile,rm2File)
      implicit none
      include 'SIZE'
      include 'TOTAL'

      character*(*) avgFile
      character*(*) rmsFile
      character*(*) rm2File

      real ubar(lx1,ly1,lz1,lelt)
      real vbar(lx1,ly1,lz1,lelt)
      real wbar(lx1,ly1,lz1,lelt)

      real uvbar(lx1,ly1,lz1,lelt)
      real uwbar(lx1,ly1,lz1,lelt)
      real vwbar(lx1,ly1,lz1,lelt)

      real u2bar(lx1,ly1,lz1,lelt)
      real v2bar(lx1,ly1,lz1,lelt)
      real w2bar(lx1,ly1,lz1,lelt)

      real uuC(lx1,ly1,lz1,lelt)
      real vvC(lx1,ly1,lz1,lelt)
      real wwC(lx1,ly1,lz1,lelt)

      real uvC(lx1,ly1,lz1,lelt)
      real uwC(lx1,ly1,lz1,lelt)
      real vwC(lx1,ly1,lz1,lelt)

      real tke(lx1,ly1,lz1,lelt)
      common /rstress/ uuC,vvC,wwC,uvC,uwC,vwC,tke

      integer n,i

      n=lx1*ly1*lz1*nelv

c     read in avgfoo0.f00001
      initc(1)=avgFile
      call restart(1)

      do i=1,n
        ubar(i,1,1,1)=vx(i,1,1,1)
        vbar(i,1,1,1)=vy(i,1,1,1)
        wbar(i,1,1,1)=vz(i,1,1,1)
      enddo

c     read in rmsfoo0.f00001
      initc(1)=rmsFile
      call restart(1)

c     Calculate Normal Components
      do i=1,n
        u2bar(i,1,1,1)=vx(i,1,1,1)
        v2bar(i,1,1,1)=vy(i,1,1,1)
        w2bar(i,1,1,1)=vz(i,1,1,1)

        uuC(i,1,1,1)=u2bar(i,1,1,1)-ubar(i,1,1,1)**2
        vvC(i,1,1,1)=v2bar(i,1,1,1)-vbar(i,1,1,1)**2
        wwC(i,1,1,1)=w2bar(i,1,1,1)-wbar(i,1,1,1)**2
      enddo

      do i=1,n
        uuC(i,1,1,1) = max(uuC(i,1,1,1), 0.0)
        vvC(i,1,1,1) = max(vvC(i,1,1,1), 0.0)
        wwC(i,1,1,1) = max(wwC(i,1,1,1), 0.0)
      enddo

      do i=1,n
        tke(i,1,1,1) = 0.5*(uuC(i,1,1,1)+vvC(i,1,1,1)
     &   +wwC(i,1,1,1))
      enddo

      call copy(vx,uuC,n)
      call copy(vy,vvC,n)
      call copy(vz,wwC,n)
      call copy(t,tke,n)
      call prepost(.true.,'uuB')
      call print_limits

c     read in rm2foo0.f00001
      initc(1)=rm2File
      call restart(1)

c     Calculate Off-Diagonal Components
      do i =1,n
        uvbar(i,1,1,1)=vx(i,1,1,1)
        vwbar(i,1,1,1)=vy(i,1,1,1)
        uwbar(i,1,1,1)=vz(i,1,1,1)

        uvC(i,1,1,1)=uvbar(i,1,1,1)-ubar(i,1,1,1)*vbar(i,1,1,1)
        uwC(i,1,1,1)=uwbar(i,1,1,1)-ubar(i,1,1,1)*wbar(i,1,1,1)
        vwC(i,1,1,1)=vwbar(i,1,1,1)-vbar(i,1,1,1)*wbar(i,1,1,1)
      enddo

      call copy(vx,uvC,n)
      call copy(vy,vwC,n)
      call copy(vz,uwC,n)
      call prepost(.true.,'uvB')
      call print_limits

      return
      end
c-----------------------------------------------------------------------
      subroutine compute_vorticity(avgFile)
      implicit none
      include 'SIZE'
      include 'TOTAL'

      character*(*) avgFile
      
      real w1(lx1,ly1,lz1,lelv)
      real w2(lx1,ly1,lz1,lelv)
      real w3(lx1,ly1,lz1,lelv)

      real work1(lx1,ly1,lz1,lelt)
      real work2(lx1,ly1,lz1,lelt)

      integer n

      logical ifavg

      ifavg = .true.

      !read in time-averaged velocity file 
      initc(1)=avgFile
      call restart(1)

      !compute curl of velocity
      call op_curl(w1,w2,w3,vx,vy,vz,ifavg,work1,work2)
      
      n=lx1*ly1*lz1*nelv

      !write vorticity components to velocity components for paraview
      call copy(vx,w1,n)
      call copy(vy,w2,n)
      call copy(vz,w3,n)

      !write 'vor' + 'foo' + '0.f00001' field file
      call prepost(.true.,'vor')

      return
      end
c-----------------------------------------------------------------------
      subroutine qcriterion(q)
c
c     Generate Q-criterion
c
      include 'SIZE'
      include 'TOTAL'

      real q(lx1,ly1,lz1,1)

      parameter (lxyz=lx1*ly1*lz1)

      real gije(lxyz,ldim,ldim)
      real ss(ldim,ldim),oo(ldim,ldim)
      real snorm,onorm

      nxyz = lx1*ly1*lz1
      n    = nxyz*nelv

      do ie=1,nelv
         ! Compute velocity gradient tensor
         call comp_gije(gije,vx(1,1,1,ie),vy(1,1,1,ie),vz(1,1,1,ie),ie)

         do l=1,nxyz
            ! decompose into symm. and antisymm. part
            do j=1,ldim
            do i=1,ldim
               ss(i,j) = 0.5*(gije(l,i,j)+gije(l,j,i))
               oo(i,j) = 0.5*(gije(l,i,j)-gije(l,j,i))
            enddo
            enddo
         
            ! Compute Frobenius norms

            snorm = 0.0
            onorm = 0.0

            do j=1,ldim
            do i=1,ldim
               snorm = snorm + ss(i,j)*ss(i,j)
               onorm = onorm + oo(i,j)*oo(i,j)
            enddo
            enddo

            q(l,1,1,ie) = 0.5*(onorm-snorm)

         enddo
      enddo

      ! smooth field
      ifld   = ifield
      ifield = 1
      wght   = 0.5 
      ncut   = 1
      call filter_s0(q,wght,ncut,'vortx') 
      ifield = ifld

      return
      end
c-----------------------------------------------------------------------
      subroutine compute_anisotropy
      implicit none
      include 'SIZE'
      include 'TOTAL'

      real uuC(lx1,ly1,lz1,lelt)
      real vvC(lx1,ly1,lz1,lelt)
      real wwC(lx1,ly1,lz1,lelt)

      real uvC(lx1,ly1,lz1,lelt)
      real uwC(lx1,ly1,lz1,lelt)
      real vwC(lx1,ly1,lz1,lelt)

      real tke(lx1,ly1,lz1,lelt)
      common /rstress/ uuC,vvC,wwC,uvC,uwC,vwC,tke

      real b(3,3),work(3,3),lam(3)
      real twok
      integer ierr

      integer n,i

      n=lx1*ly1*lz1*nelv

c     Compute Turbulence Anisotropy Tensor
      do i=1,n
         twok=uuC(i,1,1,1)+vvC(i,1,1,1)+wwC(i,1,1,1)

         if (twok.gt.1.e-6) then
            b(1,1)=uuC(i,1,1,1)/twok-1./3.
            b(2,2)=vvC(i,1,1,1)/twok-1./3.
            b(3,3)=wwC(i,1,1,1)/twok-1./3.

            b(1,2)=uvC(i,1,1,1)/twok
            b(2,1)=b(1,2)

            b(1,3)=uwC(i,1,1,1)/twok
            b(3,1)=b(1,3)

            b(2,3)=vwC(i,1,1,1)/twok
            b(3,2)=b(2,3)
         else
            call rzero(b,9)
         endif

         call find_lam3_loc(lam,b,work,3,ierr)

c        Store eigenvalues (largest to smallest)

         vx(i,1,1,1)=lam(3)
         vy(i,1,1,1)=lam(2)
         vz(i,1,1,1)=lam(1)
      enddo

      close(99)

      call prepost(.true.,'eig')
 
      return
      end
c-----------------------------------------------------------------------
