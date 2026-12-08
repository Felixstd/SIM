subroutine nonlocal_icestrength(P_nl)

! Solving the inhomogeneous Helmholtz equation for the ice strength 
!                       nabla^2P = 1/l^2(P-P_H)
!
! This equation is turned into a matrix equation as 
!                                   Ax = b
! where Ax = - nabla^2P + 1/l^2P and b = P_H/l^2
!
! The already implemented GMRES solver is used to solve this equation to
! simplify the implementation. The matrix A is also non-symmetric (because of the 
! boundary conditions) making GMRES one of the best solvers to use. 

    implicit none 

    include 'parameter.h' 
    include 'CB_DynVariables.h'
    include 'CB_mask.h'
    include 'CB_nonlocal.h'
    include 'CB_options.h'
    include 'CB_const.h'

    
    double precision, intent(inout) :: P_nl(0:nx+2,0:ny+2)
    double precision  eps, rnorm, bnorm
    double precision  Ppvect(ntot), rhs(ntot)
    double precision  sol(ntot), diag(ntot)
    double precision  vv(ntot,img1), wk(ntot,img)
    double precision  wk1(ntot), wk2(ntot)
    double precision  res(ntot)

    integer  icode, iter, maxits, iout, k, tot_its
    integer i,j
    ! print*, 'here'
    if (Periodic_x + Periodic_y .gt. 0) then
           print *, 'nonlocal ice strength: periodic boundaries not implemented'
           stop
    endif

    !----------------------------------------
    ! Setting local constants
    nonlocal_tol = 1d-5
    maxits = 50  ! should be divisible by img (15)   
    iout   = 1   ! set higher than 0 to have res(ite)

    ! Local ice strength to vector
    call transformer_P(2*Pp, Ppvect, 1)

    !----------------------------------------
    ! Setting the mask for the ice strength 
    ! to have 2 ghost cells. 
    maskP = 0d0
    do i = 1, nx 
        do j = 1, ny 
            if (maskC(i,j) .eq. 1) then 
                maskP(i,j) = 1
            endif 
        enddo 
    enddo

    !----------------------------------------
    ! Computing the RHS of the equation and 
    ! transforming to vector
    call bvect_P
    call transformer_P(rhs_P, rhs, 1)

    !----------------------------------------
    ! Initial solution is local ice strength and
    ! computing the diagonal of the matrix A
    do j = 1, ny
        do i = 1, nx
            k = i+(j-1)*nx

            sol(k)  = 0d0
            diag(k) = 1d0
            if (maskP(i,j) .eq. 1) then

                sol(k)  = Ppvect(k)
                diag(k) = ONEoverl2 + ONEoverDx2 * diag_P(maskP(i-1,j), maskP(i+1,j), &
                                        maskP(i-2,j), maskP(i+2,j))    &
                                    + ONEoverDx2 * diag_P(maskP(i,j-1), maskP(i,j+1), &
                                        maskP(i,j-2), maskP(i,j+2))
            endif
        enddo
    enddo

    !----------------------------------------
    ! Computing initial norm

    bnorm = sqrt( dot_product(rhs, rhs) )
    ! if (bnorm .eq. 0d0) return

    call MATVEC_P(sol, wk1)
    res   = rhs - wk1
    rnorm = sqrt( dot_product(res, res) )

    if (rnorm .le. nonlocal_tol * bnorm) goto 300

    !----------------------------------------
    ! Setting the convergence criterion
    eps   = nonlocal_tol * bnorm

    icode = 0

    !----------------------------------------
    ! Main solver loop

    10   CONTINUE

    call fgmres (ntot,img,rhs,sol,iter,vv,wk,wk1,wk2, &
                   eps,maxits,iout,icode,tot_its)
    ! print*, 'here'
    if ( icode == 1 ) then
        wk2 = wk1 / (diag+1d-20)                   ! Jacobi preconditioner
        goto 10  
    ELSEIF ( icode >= 2 ) THEN
        CALL MATVEC_P ( wk1, wk2) 
        GOTO 10
    ENDIF

    call MATVEC_P(sol, wk1)
    res   = rhs - wk1
    rnorm = sqrt( dot_product(res, res) )

    print*, 'residual norm: ', rnorm

    if (rnorm .gt. 10d0 * nonlocal_tol * bnorm) then
        print *, 'nonlocal_pressure: FGMRES not converged, rel. res =', &
                rnorm / bnorm
    endif
! 
300    continue

    !----------------------------------------
    ! Solution back to a matrix 
    call transformer_P(P_nl, sol, 0)

    contains 

        double precision function diag_P(ijm1, ijp1, ijm2, ijp2)

            !--------------------------------------------------
            ! Computing the diagonal of the matrix A for the preconditionner
            ! It follows the same cases as the matvec_P subroutine. 
            ! 
            ! It takes the same form as the Matvec subroutine. 

            
            integer, intent(in) :: ijm1, ijp1, ijm2, ijp2


            if (ijm1 .eq. 1 .and. ijp1 .eq. 1) then 
            ! default o o o or 
            ! o 
            ! o 
            ! o
                diag_P = 1d0 

            elseif (ijm1 .eq. 0 .and. ijp1 .eq. 1 .and. ijp2 .eq. 1) then 
            ! land on the left default x o o o or bottom 
            ! o 
            ! o 
            ! x
                diag_P = 25d0/23d0

            elseif (ijp1 .eq. 0 .and. ijm1 .eq. 1 .and. ijm2 .eq. 1) then 
                ! land on the right default x o o o or top 
            ! x
            ! o 
            ! o
                diag_P = 25d0/23d0
            else
                diag_P = 0d0
            endif 
        end function diag_P


end subroutine nonlocal_icestrength