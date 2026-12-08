!========================================================================
!     Common block options: program options
!========================================================================

      logical                   &
                Dynamic,        &
                Thermodyn,      &
                BuoyTrack,      &
                calc_month_mean,&
                RampupWind,     &
                RampupForcing,  &
                ideal,          &
                runoff,         &
                nonlocalP,      &
                post_def,       &
                water_bands,    &
                ice_bands

      character(LEN=20)         &
                BndyCond,       &
                linearization,  &
                regularization, &
                regularization_visc, &
                ini_guess,      &
                AirTemp,        &
                OcnTemp,        &
                Wind,           &
                Current,        &
                adv_scheme,     &
                startdate,      &
                enddate,        &
                Buoys,          &
                Jac_finite_diff,&
                Dam_correction, & 
                friction      , &
                dilatation 

      integer   Rheology, IMEX, BDF, visc_method, Periodic_x, Periodic_y

      common/options/           &
                Dynamic,        & ! sea ice dynamic model (yes or no)
                Thermodyn,      & ! sea ice thermodynamic (yes or no)
                BuoyTrack,      & ! Track buoy position (yes or no)
                calc_month_mean,& ! to calc monthly mean fields (yes or no)
                Buoys,          & ! 'Track' or 'Daily'
                runoff,         & ! River runoff switch
                AirTemp,        & ! specified, MonthlyMean
                OcnTemp,        & ! specified, MonthlyMean
                Wind,           & ! specified, clim, 6hours
                RampupWind,     & ! smooth increase of surface wind
                RampupForcing,  & ! smooth increase of surface wind stress
                Current,        & ! specified, clim
                adv_scheme,     & ! advection scheme: upwind or upwindRK2
                BndyCond,       & ! noslip or freeslip
                Periodic_x,     & ! open or periodic condition in x
                Periodic_y,     & ! open or periodic condition in y
                ideal,          & ! if true, no coriolis, turning angles eq 0
                Rheology,       & ! ellipse, triangle, MEB
                IMEX,           & ! 0: standard (splitting in time), 1 and 2: IMEX
                BDF,            & ! 0: standard, 1: Backward diff formula (2nd order)
                visc_method,    & ! choice of calc of visc coeff
                nonlocalP,      & ! solve the inhomogeneous Helmholtz equation for P (true or false)
                startdate,      & ! starting date
                enddate,        & ! end date
                post_def,       & ! posting invariants 
                water_bands,    & ! adding columns of water for uniaxial
                ice_bands         ! adding columns of ice for uniaxial

      common/options/           &
                linearization,  & ! Tremblay, Zhang
                regularization, & ! tanh, Kreyscher
                regularization_visc, &
                ini_guess,      & ! freedrift, previous time step
                Jac_finite_diff,&
                Dam_correction ,&   ! Choice of MEB stress correction: standard, specified
                friction       ,&
                dilatation 

