    
!========================================================================
!     Common block nonlocal: constants and variables 
!========================================================================
    
    double precision l_nl, Dxoverl2, ONEoverl2
    double precision rhs_P(0:nx+2, 0:ny+2)
    double precision nonlocal_tol

    integer maskP(-1:nx+2, -1:ny+2)

    common/nonlocal/  &
        l_nl        , & 
        Dxoverl2    , & 
        ONEoverl2   , &
        rhs_P       , &
        maskP       , &
        nonlocal_tol
        
