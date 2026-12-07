subroutine micro_friction()

    use MC_teardrop

    implicit none 

    include 'parameter.h'
    include 'CB_options.h'
    include 'CB_mask.h'
    include 'CB_DynVariables.h'
    include 'CB_const.h'

    integer i, j 
    double precision deg2rad, pi, smallNbr

    smallNbr = 1d-20

    pi = 4 * datan(1d0)

    deg2rad = pi/180d0

    if (friction .eq. 'constant') then

        do i = 1, nx
                do j = 1, ny
                if (maskC(i,j) .eq. 1) then
                    phi_micro(i,j) = phi_prime*deg2rad
                endif
            enddo
        enddo

    elseif (friction .eq. 'muofI') then 

        do i = 1, nx
            do j = 1, ny
                if (maskC(i,j) .eq. 1) then
                    phi_micro(i,j) = asin(mu_0 + (mu_inf - mu_0)/((I0/(iner_num(i,j)+smallNbr))+1))
                endif
            enddo
        enddo
    endif 


end subroutine micro_friction 


subroutine macro_friction(phi, delta, mu)

    use MC_teardrop

    implicit none 

    include 'parameter.h'
    include 'CB_options.h'
    include 'CB_mask.h'
    include 'CB_DynVariables.h'

    double precision, intent(in) :: phi(0:nx+2,0:ny+2), delta(0:nx+2,0:ny+2)
    double precision, intent(out) :: mu(0:nx+2,0:ny+2)

    double precision :: phi_macro 
    integer :: i, j 


    do i = 1, nx
        do j = 1, ny
            if (maskC(i,j) .eq. 1) then
                    phi_macro = phi(i,j) + delta(i,j)
                    mu(i,j) = sin(phi_macro)
            endif
        enddo
    enddo


end subroutine macro_friction


subroutine inertial_number(utp, vtp)

    use MC_teardrop

    implicit none

    include 'parameter.h'
    include 'CB_options.h'
    include 'CB_mask.h'
    include 'CB_DynVariables.h'
    include 'CB_const.h'

    double precision, intent(in) :: utp(0:nx+2,0:ny+2), vtp(0:nx+2,0:ny+2)

    double precision :: dudx,dudy, dvdy, dvdx
    double precision :: shear, smallNbr
    integer :: i, j 

    smallNbr = 1d-20

    dudx       = 0d0
    dvdy       = 0d0
    dudy       = 0d0
    dvdx       = 0d0

    do i = 1, nx
        do j = 1, ny

            if ( maskC(i,j) .eq. 1 ) then
                    
                dudx = ( utp(i+1,j) - utp(i,j) ) / Deltax
                dvdy = ( vtp(i,j+1) - vtp(i,j) ) / Deltax
                  
                if     ( maskC(i+1,j) + maskC(i-1,j) .eq. 2 ) then
                     
                    dvdx = ( ( vtp(i+1,j) + vtp(i+1,j+1) ) -        &
                        ( vtp(i-1,j) + vtp(i-1,j+1) ) ) /      &
                        ( 4d0 * Deltax )
                     
                elseif ( maskC(i+1,j) - maskC(i-1,j) .eq. 1 ) then
                        
                    dvdx = ( 1d0 * ( vtp(i+1,j) + vtp(i+1,j+1) ) +  &
                        3d0 * ( vtp(i,j)   + vtp(i,j+1) ) ) /  &
                        ( 6d0 * Deltax )
                     
                elseif ( maskC(i+1,j) - maskC(i-1,j) .eq. -1 ) then
                        
                    dvdx = ( -1d0 * ( vtp(i-1,j) + vtp(i-1,j+1) ) - &
                        3d0 * ( vtp(i,j)   + vtp(i,j+1) ) ) / &
                        ( 6d0 * Deltax )
                     
                elseif ( maskC(i+1,j) + maskC(i-1,j) .eq. 0 ) then
                        
                    print *, 'WARNING: irregular grid cell case1', i, j
                        
                endif

                
                if     ( maskC(i,j+1) + maskC(i,j-1) .eq. 2 ) then
                        
                    dudy = ( ( utp(i,j+1) + utp(i+1,j+1) ) -        &
                        ( utp(i,j-1) + utp(i+1,j-1) ) ) /     &
                        ( 4d0 * Deltax )
                        
                elseif ( maskC(i,j+1) - maskC(i,j-1) .eq. 1 ) then
                     
                    dudy = ( 1d0 * ( utp(i,j+1) + utp(i+1,j+1) ) +  &
                        3d0 * ( utp(i,j)   + utp(i+1,j) ) ) / &
                        ( 6d0 * Deltax )
                        
                elseif ( maskC(i,j+1) - maskC(i,j-1) .eq. -1 ) then
                        
                    dudy = ( -1d0 * ( utp(i,j-1) + utp(i+1,j-1) ) - &
                        3d0 * ( utp(i,j)   + utp(i+1,j) ) ) / &
                        ( 6d0 * Deltax )
                        
                elseif ( maskC(i,j+1) + maskC(i,j-1) .eq. 0 ) then
                        
                    print *, 'WARNING: irregular grid cell case2',i,j
                        
                endif

                shear = sqrt(( dudx - dvdy )**2d0 &  
                       + ( dudy + dvdx )**2d0 )
            
                iner_num(i,j) = min(shear*diam_floe*sqrt(rhoice*h(i,j)/(Pp(i,j)+smallNbr)), 1d0)


            endif
        enddo
    enddo


end subroutine

