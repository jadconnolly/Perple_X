       subroutine invrs1
c----------------------------------------------------------------------
      implicit none

      include 'perplex_parameters.h'

      integer i, j, k

      double precision bstx(l2+k5), x(200,l2+k5), sx(l2+k5), ss(l2+k5)
c----------------------------------------------------------------------- 
c                                 best model statistics for error evaluation
      call mertxt (tfname,prject,'.bst',0)
      open (n7,file=tfname)
c                                 initialize drand
      if (seed) call random_seed
c                                 get best model, 1st argument sets 
c                                 random perturbation off, 2nd sets 
c                                 output of all sucessful 
      call bstmd1 (.false.,.true., bstx)

      x(1,1:nparm) = bstx(1:nparm)

      oprt = .false.

      do i = 1, nunc(1)

         call opnimc

         call bstmd1 (.true.,.false., bstx)

         x(1+i,1:nparm) = bstx(1:nparm)

         sx(1:nparm) = 0d0
         ss(1:nparm) = 0d0

         do j = 1, 1 + i

            do k = 1, nparm
c                                 sum x
               sx(k) = sx(k) + x(j,k)
            end do

         end do

         do j = 1, 1 + i

            do k = 1, nparm
c                                 sum of squares
               ss(k) = ss(k) + (x(j,k) - sx(k)/(i+1d0))**2

            end do

         end do

         do k = 1, nparm
c                                 standard deviation
            ss(k) = dsqrt(ss(k)/(i))

         end do

         write (n7,'(20(g12.6,1x))') ss(1:nparm)

      end do

      close (n7)

      stop

1010  format (/,'Try: ',i4,/)
1030  format ('Final coordinates: ',5(g12.6,1x))
1050  format (/,'Number of function evaluations: ',i5,', igood = ',i3,/)
1080  format ('Initial normalized coordinates: ',5(g12.6,1x))
1085  format ('Initial coordinates: ',5(g12.6,1x))
1100  format (i3,' Successes in ',i4,' tries.')
1110  format (/,'Best result so far is try ',i3,', bstobj = ',g12.6,/)
1120  format ('ntry = ',i3,', igood = ',i3,', icount = ',i3,
     *        ', obj = ',g12.6,', ibest = ',i3,', bestobj = ',g12.6)

      end

      subroutine bstmd1 (randm,n6out, bstx)
c----------------------------------------------------------------------
      implicit none

      include 'perplex_parameters.h'

      integer i, icount, jcount, ifault, j, igood, ibest, jbest

      logical readyn, bad, randm, n6out

      double precision var(l2+k5), objf, x(l2+k5), sx(l2+k5), x0(l2+k5),
     *                 tol, step(l2+k5), bstlik, bstx(*), rvar, point5, 
     *                 bstvar(l2+k5), bstbay

      external readyn, mcobj2

      integer npt,jdv
      double precision cptot,ctotal
      common/ cst78 /cptot(k19),ctotal,jdv(k19),npt

      integer is
      double precision a,b,c
      common/ cst313 /a(k5,k1),b(k5),c(k1),is(k1+k5)
c----------------------------------------------------------------------- 
c                                 read experimental data and inversion candidates
c                                 if randm, then experimental data is perturbed within
c                                 its uncertainty.
      call mcxpt (randm)
c                                 set scales/transformations for nelder-meade variables
      call sttrns (step)

      ibest = 0
      igood = 0
      ifault = 0
      bstlik = 1d99
      bstbay = 0d0
      jbest = 0
      point5 = 0.5d0


      if (n6out) then 
c                                 output file
         call mertxt (tfname,prject,'.out',0)
         open (n6,file=tfname)

         write (n6,*) 'tol/frac/simplx',tol, frac, simplx
         write (n6,'(80(''-''))')
      end if 

      do i = 1, mtry

         write (*,1010) i
         write (*,1080) sx(1:nparm)
c                                 unscale sx
         do j = 1, nparm
            x(j) = plow(j) + sx(j)*pdelta(j)
         end do 

         x0 = x
c                                 initialize icount in case of failure
         icount = 0

         write (*,1085) x(1:nparm)

         call minim (x, step, nparm, objf, kcount, jprint, invtol, 
     *                  conchk, iquad, simplx, covar, mcobj2, icount, 
     *                  jcount, ifault, oktol)

         if (ifault.gt.2.or.(ifault.gt.0.and.objf.gt.1d2)) then 

            write (*,1020) ifault, icount

         else

            igood = igood + 1

            if (objf.lt.bstlik) then 
               ibest = i
               bstlik = objf
               bstx(1:nparm) = x(1:nparm)
               bstvar = var
            end if

            if (n6out) then
               write (n6,1120) i, igood, icount, objf, ibest, bstlik
               write (n6,1085) x0(1:nparm)
               write (n6,1030) x(1:nparm)
               write (n6,'(80(''-''))')
            end if

            write (*,1030) x(1:nparm)
            write (*,1050) icount, igood

         end if

         write (*,'(80(''-''))')
c                               new starting point
         do j = 1, nparm
            call random_number (sx(j))
         end do

      end do
c                               print residuals for best model
      x(1:nparm) = bstx(1:nparm)
      oprt = .true.
c                               write best model to *.bst
      write (n7,'(20(g12.6,1x))') bstx(1:nparm), bstlik

      fprint = .true.
      write (n6,'(80(''-''))')
      write (n6,1100) igood, mtry
      write (n6,1110) ibest, bstlik
      write (n6,'(80(''-''))')

      call mcobj2 (x,objf,rvar,bad)
      fprint = .false.

      write (*,1100) igood, mtry
      write (*,1110) ibest, bstlik

      if (n6out) close (n6)

1010  format (/,'Try: ',i4,/)
1020  format (/,'Minimization FAILED, ifault = ',i3,', icount = ',i4,/)
1030  format ('Final coordinates: ',5(g12.6,1x))
1050  format (/,'Number of function evaluations: ',i5,', igood = ',i3,/)
1080  format ('Initial normalized coordinates: ',5(g12.6,1x))
1085  format ('Initial coordinates: ',5(g12.6,1x))
1100  format (i3,' Successes in ',i4,' tries.')
1110  format (/,'Best result so far is try ',i3,', bstlik = ',g12.6,/)
1120  format ('ntry = ',i3,', igood = ',i3,', icount = ',i4,
     *        ', obj = ',g12.6,', ibest = ',i3,', bstlik = ',g12.6)

      end
