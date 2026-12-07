! *****************************COPYRIGHT****************************************
! (c) Crown copyright, Met Office. All rights reserved.
!
! This routine has been licensed to the other JULES partners for use and
! distribution under the JULES collaboration agreement, subject to the terms and
! conditions set out therein.
!
! Code Owner: Please refer to ModuleLeaders.txt
! This file belongs in Veg3 Ecosystem Demography
! *****************************COPYRIGHT****************************************
!
! Some of the content of this file has been produced with the assistance of
! Met Office Github Copilot Enterprise.
!
! Description:
! This module contains parameters necessary to run the RED demographic drynamic
! vegetation model (Argles et al., 2020)
!
! Citation:
! Argles, A. P. K., Moore, J. R., Huntingford, C., Wiltshire,
! A. J., Harper, A. B., Jones, C. D., & Cox, P. M. (2020).
! Robust Ecosystem Demography (RED version 1.0): A parsimonious approach to
! modelling vegetation dynamics in Earth system models. Geoscientific Model
! Development, 13(9), 4067–4089. https://doi.org/10.5194/gmd-13-4067-2020

MODULE veg3_parm_mod

USE jules_vegetation_mod, ONLY: l_red

IMPLICIT NONE

!Set up object for veg3 control

TYPE :: veg3_ctrl_type
  INTEGER :: land_pts,nsurft,npft,nnpft,soil,triffid_period,nstep_trif,nmasst, &
             phenol_period,nstep_phen,npft_totmclass
  REAL    :: timestep,dt_red,dt_phen_360d
             ! dt_red - Length of the RED/vegetation dynamics coupling
             !          timestep (s).
             ! dt_phen_360d - Length of the phenology coupling timestep
             !                (360 days).
END TYPE veg3_ctrl_type

!Set up objects containing everything we need for litter calculation

TYPE :: litter_parm_type
  REAL, ALLOCATABLE ::                                                         &
    g_wood(:),              & ! Turnover rate for woody biomass (/s).
    g_root(:),              & ! Turnover rate for root biomass (/s).
    g_leaf(:)                 ! Turnover rate for leaf biomass (/s).
END TYPE litter_parm_type

TYPE :: red_parm_type
  INTEGER, ALLOCATABLE ::                                                      &
    mclass(:),                                                                 &
    mclass_below_small(:),                                                     &
              ! Mass classes from mass_seed up to, but excluding, mass_small.
    dom_order(:)
  REAL, ALLOCATABLE ::                                                         &
    alpha_recrt(:),                                                            &
    crwn_area_ref(:),                                                          &
              ! Crown area at mass_ref. [m2]
    height_ref(:),                                                             &
              ! Height at mass_ref. [m]
    lai_bal_ref(:),                                                            &
              ! Balanced leaf area index at mass_ref. [m2 m-2]
    mass_ref(:),                                                               &
              ! Allometry reference mass. [kg C]
    mass_seed(:),                                                              &
              ! Individual seed/recruit mass and lowest mass class. [kg C]
    mass_small(:),                                                             &
              ! Mass class at and above which geometric spacing to mass_max
              ! applies; below it, pool fractions are held at their
              ! mass_small values. [kg C]
    mass_max(:),                                                               &
              ! Highest mass class. [kg C]
    mort_base(:),                                                              &
    phi_a(:),                                                                  &
    phi_g(:),                                                                  &
    phi_h(:),                                                                  &
    phi_l(:),                                                                  &
    comp_coef(:,:),                                                            &
    seedNumDensity_min(:),                                                     &
              ! Minimum gridbox seed number density. (m-2)
    seedNumDensity_initial(:),                                                 &
              ! Initial gridbox seed number density. (m-2)
    seedC_min(:),                                                              &
              ! Minimum gridbox seed carbon density, derived as
              ! mass_seed * seedNumDensity_min. (kg C m-2)
    germ_seed(:),                                                              &
              ! Unshaded seed germination rate. (s-1)
    mort_seed_base(:),                                                         &
              ! Baseline seed mortality rate, diagnosed from tau_seed_g,
              ! tau_seed_l and f_rs under equilibrium assumptions. (s-1)
    mclass_geom_mult(:),                                                       &
              ! Geometric mass-class multiplier from mass_small to mass_max.
    mclass_geom_mult_small(:),                                                 &
              ! Geometric mass-class multiplier from mass_seed to mass_small.
    k_cai(:)
              ! PFT crown overlap coefficient used to determine the total
              ! PFT canopy area / vegetation fraction. (-)
END TYPE red_parm_type

TYPE(veg3_ctrl_type)   :: veg3_ctrl
TYPE(litter_parm_type) :: litter_parms
TYPE(red_parm_type)    :: red_parms

!Set up object containing everything we need for soil carbon coupling

TYPE :: soil_parm_type
  LOGICAL :: l_layeredc
              ! Layered (.TRUE.) or single-layer (.FALSE.) soil carbon.
  INTEGER :: soil_bgc_model
              ! Soil biogeochemistry model in use.
  INTEGER :: dim_cslayer
              ! Number of soil carbon layers.
  INTEGER :: dim_cs1
              ! Number of soil carbon pools.
  REAL    :: tau_lit
              ! Litter decomposition rate exponent for the vertical litter
              ! profile (m-1).
  REAL    :: litc_norm
              ! Normalisation for the vertical litter profile.
  REAL    :: resp_frac_a
  REAL    :: resp_frac_b
  REAL    :: resp_frac_c
              ! Coefficients relating clay content to the fraction of soil
              ! respiration that forms new soil C.
  REAL, ALLOCATABLE :: dzsoil(:)
              ! Soil layer thicknesses (m).
END TYPE soil_parm_type

TYPE(soil_parm_type)   :: soil_parms

!Private by default
PRIVATE

!Expose routines
PUBLIC :: veg3_parm_init, veg3_parm_allocate, check_jules_red_parms

!Expose data
PUBLIC :: veg3_ctrl, litter_parms, red_parms, soil_parms, l_red

!Expose data structures
PUBLIC :: veg3_ctrl_type, litter_parm_type, red_parm_type, soil_parm_type

!Allow external code to read but not write
PROTECTED :: litter_parms, veg3_ctrl, red_parms, soil_parms

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName='VEG3_PARM_MOD'

CONTAINS
!-------------------------------------------------------------------------------

SUBROUTINE veg3_parm_allocate(land_pts,nsurft,nnpft,npft)

USE missing_data_mod, ONLY: rmdi, imdi
USE ancil_info,       ONLY: dim_cslayer

IMPLICIT NONE
INTEGER, INTENT(IN) :: land_pts, nsurft, nnpft, npft

!End of Header

! Set up litter_parms object

ALLOCATE(litter_parms%g_wood(nnpft))
ALLOCATE(litter_parms%g_leaf(nnpft))
ALLOCATE(litter_parms%g_root(nnpft))

! Allocate red_data_type
ALLOCATE(red_parms%alpha_recrt        (nnpft))
ALLOCATE(red_parms%crwn_area_ref      (nnpft))
ALLOCATE(red_parms%dom_order          (nnpft))
ALLOCATE(red_parms%height_ref         (nnpft))
ALLOCATE(red_parms%lai_bal_ref        (nnpft))
ALLOCATE(red_parms%mass_ref           (nnpft))
ALLOCATE(red_parms%mass_seed          (nnpft))
ALLOCATE(red_parms%mass_small         (nnpft))
ALLOCATE(red_parms%mass_max           (nnpft))
ALLOCATE(red_parms%mclass             (nnpft))
ALLOCATE(red_parms%mclass_below_small (nnpft))
ALLOCATE(red_parms%mort_base          (nnpft))
ALLOCATE(red_parms%phi_a              (nnpft))
ALLOCATE(red_parms%phi_g              (nnpft))
ALLOCATE(red_parms%phi_h              (nnpft))
ALLOCATE(red_parms%phi_l              (nnpft))
ALLOCATE(red_parms%seedNumDensity_min (nnpft))
ALLOCATE(red_parms%seedNumDensity_initial(nnpft))
ALLOCATE(red_parms%seedC_min          (nnpft))
ALLOCATE(red_parms%germ_seed          (nnpft))
ALLOCATE(red_parms%mort_seed_base     (nnpft))
ALLOCATE(red_parms%comp_coef          (nnpft,nnpft))
ALLOCATE(red_parms%mclass_geom_mult   (nnpft))
ALLOCATE(red_parms%mclass_geom_mult_small(nnpft))
ALLOCATE(red_parms%k_cai              (nnpft))

! Allocate soil_parm_type
ALLOCATE(soil_parms%dzsoil(dim_cslayer))

litter_parms%g_wood          = rmdi
litter_parms%g_leaf          = rmdi
litter_parms%g_root          = rmdi

red_parms%alpha_recrt        = rmdi
red_parms%crwn_area_ref      = rmdi
red_parms%dom_order          = rmdi
red_parms%height_ref         = rmdi
red_parms%lai_bal_ref        = rmdi
red_parms%mass_ref           = rmdi
red_parms%mass_seed          = rmdi
red_parms%mass_small         = rmdi
red_parms%mass_max           = rmdi
red_parms%mclass             = imdi
red_parms%mclass_below_small = imdi
red_parms%mort_base          = rmdi
red_parms%phi_a              = rmdi
red_parms%phi_g              = rmdi
red_parms%phi_h              = rmdi
red_parms%phi_l              = rmdi
red_parms%seedNumDensity_min = rmdi
red_parms%seedNumDensity_initial = rmdi
red_parms%seedC_min          = rmdi
red_parms%germ_seed          = rmdi
red_parms%mort_seed_base     = rmdi
red_parms%comp_coef          = rmdi
red_parms%mclass_geom_mult   = rmdi
red_parms%mclass_geom_mult_small = rmdi
red_parms%k_cai              = rmdi

soil_parms%dzsoil             = rmdi

RETURN
END SUBROUTINE veg3_parm_allocate

!-------------------------------------------------------------------------------
SUBROUTINE veg3_set_parms(land_pts,nsurft,nnpft,npft,nmasst)

!Source parms, etc from io modules - these should be available on and offline

USE pftparm,                  ONLY: g_leaf_0
USE trif,                     ONLY: g_root, g_wood
! Above only allocated if triffid on - needs to be addressed
USE jules_vegetation_mod,     ONLY: l_triffid, triffid_period, phenol_period

USE red_io,                   ONLY: alpha_recrt, crwn_area_ref, dom_order,     &
                                    height_ref, lai_bal_ref, mass_ref,         &
                                    mass_seed, mass_small, mass_max, mclass,   &
                                    mclass_below_small, mort_base,             &
                                    phi_a, phi_g, phi_h, phi_l,                &
                                    k_cai, tau_seed_g, tau_seed_l, f_rs,       &
                                    seedNumDensity_min, seedNumDensity_initial
USE jules_print_mgr,          ONLY: jules_print, jules_message
USE missing_data_mod, ONLY: rmdi
USE, INTRINSIC :: ieee_arithmetic, ONLY: IEEE_IS_FINITE
USE ereport_mod, ONLY: ereport
!Get the timestep length
USE timestep_mod,             ONLY: timestep
USE conversions_mod,          ONLY: rsec_per_day

USE jules_surface_types_mod,  ONLY: soil, c3_crop, c4_crop, c3_pasture,        &
                                    c4_pasture, c3_irrig, c4_irrig

!Soil carbon coupling parameters
USE jules_soil_biogeochem_mod, ONLY: l_layeredC, soil_bgc_model, tau_lit
USE ancil_info,                ONLY: dim_cslayer, dim_cs1
#if !defined(UM_JULES)
USE jules_soil_mod,            ONLY: dzsoil
USE veg_param,                 ONLY: litc_norm
#endif

IMPLICIT NONE

INTEGER, INTENT(IN) :: land_pts, nsurft, nnpft, npft, nmasst

INTEGER :: n,k
INTEGER :: errorstatus
CHARACTER(LEN=512) :: message_text
REAL, PARAMETER :: seedling_cover_min = 1.0e-6
REAL :: seed_cover_cai

! Coefficients relating clay content to the fraction of soil respiration
! that forms new soil C (i.e. is NOT released to the atmosphere).
REAL, PARAMETER :: resp_frac_a_local = 4.0895
REAL, PARAMETER :: resp_frac_b_local = 2.672
REAL, PARAMETER :: resp_frac_c_local = -0.0786

!End of header

IF (l_red .AND. l_triffid) THEN

  ! Allocate memory for veg3 objects
  !  CALL veg3_parm_allocate(land_pts,nsurft,nnpft,npft)

  ! Setup parameters/control

  !Get the timestep length
  !Convert JULES to real number - important for call later
  !This way call occurs on same timestep on or offline - addresses issue in
  !current setup such that REAL is always used

  veg3_ctrl%timestep = REAL(timestep)
  veg3_ctrl%triffid_period = triffid_period
  veg3_ctrl%dt_red = rsec_per_day * REAL(veg3_ctrl%triffid_period)
  veg3_ctrl%nstep_trif = INT(rsec_per_day * veg3_ctrl%triffid_period           &
    / veg3_ctrl%timestep)

  veg3_ctrl%phenol_period = phenol_period
  veg3_ctrl%dt_phen_360d = REAL(veg3_ctrl%phenol_period) / 360.0
  veg3_ctrl%nstep_phen = INT(rsec_per_day * veg3_ctrl%phenol_period            &
    / veg3_ctrl%timestep)

  veg3_ctrl%land_pts = land_pts
  veg3_ctrl%nsurft   = nsurft
  veg3_ctrl%nnpft    = nnpft
  veg3_ctrl%npft     = npft
  veg3_ctrl%nmasst   = nmasst
  veg3_ctrl%npft_totmclass = nnpft * nmasst
  veg3_ctrl%soil     = soil

  ! Convert to s-1 from 360d-1
  litter_parms%g_wood(:) = g_wood(1:nnpft)   / rsec_per_day / 360.0
  litter_parms%g_leaf(:) = g_leaf_0(1:nnpft) / rsec_per_day / 360.0
  litter_parms%g_root(:) = g_root(1:nnpft)   / rsec_per_day / 360.0

  !RED
  red_parms%alpha_recrt(:)      = alpha_recrt(1:nnpft)
  red_parms%crwn_area_ref(:)    = crwn_area_ref(1:nnpft)
  red_parms%dom_order(:)        = dom_order(1:nnpft)
  red_parms%height_ref(:)       = height_ref(1:nnpft)
  red_parms%lai_bal_ref(:)      = lai_bal_ref(1:nnpft)
  red_parms%mass_ref(:)         = mass_ref(1:nnpft)
  red_parms%mass_seed(:)        = mass_seed(1:nnpft)
  red_parms%mass_small(:)       = mass_small(1:nnpft)
  red_parms%mass_max(:)         = mass_max(1:nnpft)
  red_parms%mclass(:)           = mclass(1:nnpft)
  red_parms%mclass_below_small(:) = mclass_below_small(1:nnpft)
  red_parms%mort_base(:)        = mort_base(1:nnpft) / rsec_per_day / 360.0
  red_parms%phi_a(:)            = phi_a(1:nnpft)
  red_parms%phi_g(:)            = phi_g(1:nnpft)
  red_parms%phi_h(:)            = phi_h(1:nnpft)
  red_parms%phi_l(:)            = phi_l(1:nnpft)
  red_parms%mclass_geom_mult(:) = 1.0 ! Default assumes 1 mass class
  red_parms%mclass_geom_mult_small(:) = 1.0 ! No classes below mass_small
  red_parms%k_cai(:)            = k_cai(1:nnpft)

  red_parms%comp_coef(:,:)      = 0.0

  CALL jules_print('VEG3_SET_PARMS',                                           &
    'Seed mortality estimated from tau_s, tau_g, and f_rs:')
  DO n = 1,nnpft
    IF (.NOT. ALL(IEEE_IS_FINITE([mass_ref(n), mass_seed(n), mass_max(n),      &
        crwn_area_ref(n), height_ref(n), lai_bal_ref(n), phi_a(n), phi_h(n),   &
        phi_l(n), phi_g(n)])) .OR. mass_ref(n) <= 0.0 .OR.                     &
        mass_seed(n) <= 0.0 .OR. mass_max(n) < mass_seed(n) .OR.               &
        crwn_area_ref(n) <= 0.0 .OR. height_ref(n) < 0.0 .OR.                  &
        lai_bal_ref(n) < 0.0 .OR. MIN(phi_a(n), phi_h(n), phi_l(n),            &
        phi_g(n)) < 0.0 .OR. mclass(n) < 1 .OR. mclass(n) > nmasst) THEN
      errorstatus = 3
      WRITE(message_text, '(A,I0,A,10(ES12.4,1X),A,I0,A,I0)')                  &
        'Invalid RED allometry or mass grid for PFT ', n,                      &
        ' (mass_ref, mass_seed, mass_max, crwn_area_ref, height_ref, ' //      &
        'lai_bal_ref, phi_a, phi_h, phi_l, phi_g): ',                          &
        mass_ref(n), mass_seed(n), mass_max(n), crwn_area_ref(n),              &
        height_ref(n), lai_bal_ref(n), phi_a(n), phi_h(n), phi_l(n), phi_g(n), &
        ', mclass=', mclass(n), ', nmasst=', nmasst
      CALL ereport('VEG3_SET_PARMS', errorstatus, message_text)
    END IF

    ! mass_small defaults to mass_seed, giving one geometric grid.
    IF (ABS(mass_small(n) - rmdi) < EPSILON(1.0))                              &
      red_parms%mass_small(n) = mass_seed(n)
    CALL check_mass_small_grid(n, red_parms%mass_seed(n),                      &
      red_parms%mass_small(n), red_parms%mass_ref(n), red_parms%mass_max(n),   &
      red_parms%mclass(n), red_parms%mclass_below_small(n))

    IF (.NOT. ALL(IEEE_IS_FINITE([tau_seed_g(n), tau_seed_l(n),                &
        f_rs(n), k_cai(n)])) .OR.                                              &
        tau_seed_g(n) <= 0.0 .OR. tau_seed_l(n) < 0.0 .OR.                     &
        f_rs(n) <= 0.0 .OR. f_rs(n) > 1.0 .OR.                                 &
        k_cai(n) <= 0.0) THEN
      errorstatus = 1
      WRITE(message_text, '(A,I0,A,4(ES12.4,1X))')                             &
        'Invalid RED seed parameters for PFT ', n,                             &
        ' (tau_seed_g, tau_seed_l, f_rs, k_cai): ',                            &
        tau_seed_g(n), tau_seed_l(n), f_rs(n), k_cai(n)
      CALL ereport('VEG3_SET_PARMS', errorstatus, message_text)
    END IF

    ! Equilibrium seed pool: a fraction f_rs of seeds survive to germinate
    ! over the mean residence time tau_seed_g + tau_seed_l (360days).
    red_parms%germ_seed(n) = 1.0 /                                             &
      ((tau_seed_g(n) + tau_seed_l(n)) * rsec_per_day * 360.0)
    red_parms%mort_seed_base(n) = red_parms%germ_seed(n) *                     &
      (1.0 - f_rs(n)) / f_rs(n)
    WRITE(jules_message, '(A,I0,A,ES12.4,A)') '  PFT ', n,                     &
      ': mort_seed_base = ',                                                   &
      red_parms%mort_seed_base(n) * rsec_per_day * 360.0, ' (360d)-1'
    CALL jules_print('VEG3_SET_PARMS', jules_message)

    red_parms%seedNumDensity_min(n) = seedNumDensity_min(n)
    IF (ABS(seedNumDensity_min(n) - rmdi) < EPSILON(1.0)) THEN
      ! Density that, as seedlings, would cover seedling_cover_min. Series
      ! for -LOG(1-cover) retains precision at small cover.
      seed_cover_cai = seedling_cover_min + seedling_cover_min**2 / 2.0
      red_parms%seedNumDensity_min(n) = seed_cover_cai /                       &
        (k_cai(n) * crwn_area_ref(n) * (mass_seed(n) / mass_ref(n))**phi_a(n))
      IF (ANY(n == [c3_crop, c4_crop, c3_pasture, c4_pasture,                  &
                    c3_irrig, c4_irrig])) red_parms%seedNumDensity_min(n) = 0.0
    END IF
    red_parms%seedNumDensity_initial(n) = seedNumDensity_initial(n)
    IF (ABS(seedNumDensity_initial(n) - rmdi) < EPSILON(1.0))                  &
      red_parms%seedNumDensity_initial(n) = red_parms%seedNumDensity_min(n)
    IF (.NOT. ALL(IEEE_IS_FINITE([red_parms%seedNumDensity_min(n),             &
        red_parms%seedNumDensity_initial(n)])) .OR.                            &
        MIN(red_parms%seedNumDensity_min(n),                                   &
            red_parms%seedNumDensity_initial(n)) < 0.0) THEN
      errorstatus = 2
      WRITE(message_text, '(A,I0,A,2(ES12.4,1X))')                             &
        'Invalid seedNumDensity_min/seedNumDensity_initial for PFT ', n,       &
        ': ', red_parms%seedNumDensity_min(n),                                 &
        red_parms%seedNumDensity_initial(n)
      CALL ereport('VEG3_SET_PARMS', errorstatus, message_text)
    END IF
    red_parms%seedC_min(n) = mass_seed(n) * red_parms%seedNumDensity_min(n)

    ! Cycle through the PFTs
    ! Update the geometric multipliers for each PFT. Mass classes are spaced
    ! geometrically in two segments either side of mass_small, with
    ! nb = mclass_below_small classes below mass_small:
    !
    ! mass_i = mass_seed  * mclass_geom_mult_small^(i-1),  i = 1, ..., nb+1
    ! mass_i = mass_small * mclass_geom_mult^(i-1-nb),     i = nb+1, ..., mclass
    !
    ! mclass_geom_mult_small = (mass_small / mass_seed)^(1/nb)
    ! mclass_geom_mult       = (mass_max / mass_small)^(1/(mclass-1-nb))
    !
    ! With nb = 0, mass_small = mass_seed and the grid is a single geometric
    ! series from mass_seed to mass_max.
    IF (red_parms%mclass_below_small(n) > 0) THEN
      red_parms%mclass_geom_mult_small(n) =                                    &
        (red_parms%mass_small(n) / red_parms%mass_seed(n))**                   &
        (1.0 / REAL(red_parms%mclass_below_small(n)))
    END IF
    IF (red_parms%mclass(n) - red_parms%mclass_below_small(n) > 1) THEN
      red_parms%mclass_geom_mult(n) =                                          &
        (red_parms%mass_max(n) / red_parms%mass_small(n))**                    &
        (1.0 / REAL(red_parms%mclass(n) - 1                                    &
        - red_parms%mclass_below_small(n)))
    END IF

    DO k=1,nnpft
      ! If the n'th PFT is less dominant than k'th PFT, then k shades n.
      IF (dom_order(n)  <=  dom_order(k)) THEN
        red_parms%comp_coef(n,k) = 1.0
      END IF

    END DO


  END DO

  ! Soil carbon coupling parameters
  soil_parms%l_layeredc    = l_layeredC
  soil_parms%soil_bgc_model = soil_bgc_model
  soil_parms%dim_cslayer   = dim_cslayer
  soil_parms%dim_cs1       = dim_cs1
  soil_parms%tau_lit       = tau_lit
  soil_parms%resp_frac_a   = resp_frac_a_local
  soil_parms%resp_frac_b   = resp_frac_b_local
  soil_parms%resp_frac_c   = resp_frac_c_local
#if !defined(UM_JULES)
  soil_parms%litc_norm     = litc_norm
  soil_parms%dzsoil(:)     = dzsoil(1:dim_cslayer)
#else
  soil_parms%litc_norm     = 1.0
  soil_parms%dzsoil(:)     = 0.0
#endif

END IF

RETURN
END SUBROUTINE veg3_set_parms

!-------------------------------------------------------------------------------

SUBROUTINE check_mass_small_grid(n, mass_seed, mass_small, mass_ref, mass_max, &
                                 mclass, mclass_below_small)

! Description:
!   Checks mass_small and mclass_below_small for one PFT. Aborts on an
!   inconsistent mass grid and warns when more classes lie below mass_small
!   than at and above it.

USE ereport_mod, ONLY: ereport
USE, INTRINSIC :: ieee_arithmetic, ONLY: IEEE_IS_FINITE

IMPLICIT NONE

INTEGER, INTENT(IN) :: n
              ! PFT index.
INTEGER, INTENT(IN) :: mclass
              ! Number of mass classes for this PFT.
INTEGER, INTENT(IN) :: mclass_below_small
              ! Mass classes below mass_small for this PFT.

REAL, INTENT(IN) :: mass_seed
              ! Seed/recruit mass and lowest mass class. [kg C]
REAL, INTENT(IN) :: mass_small
              ! Mass at which the upper geometric segment starts. [kg C]
REAL, INTENT(IN) :: mass_ref
              ! Allometry reference mass. [kg C]
REAL, INTENT(IN) :: mass_max
              ! Highest mass class. [kg C]

INTEGER :: errorstatus
CHARACTER(LEN=512) :: message_text
CHARACTER(LEN=*), PARAMETER :: RoutineName='CHECK_MASS_SMALL_GRID'
CHARACTER(LEN=*), PARAMETER :: grid_fmt = '(A,I0,A,4(ES12.4,1X),A,I0,A,I0)'

!End of header

errorstatus = 0
IF (.NOT. IEEE_IS_FINITE(mass_small) .OR. mass_small < mass_seed .OR.          &
    mass_small > mass_ref .OR. mass_small > mass_max) THEN
  errorstatus = 4
  message_text = 'mass_small must satisfy mass_seed <= mass_small <= ' //      &
    'MIN(mass_ref, mass_max)'
ELSE IF (mclass_below_small < 0 .OR. mclass_below_small > mclass - 1) THEN
  errorstatus = 5
  message_text = 'mclass_below_small must satisfy ' //                         &
    '0 <= mclass_below_small <= mclass - 1'
ELSE IF (mclass_below_small == 0 .AND. mass_small > mass_seed) THEN
  errorstatus = 6
  message_text = 'mclass_below_small must be at least 1 when ' //              &
    'mass_small > mass_seed'
ELSE IF (mclass_below_small > 0 .AND. mass_small <= mass_seed) THEN
  errorstatus = 7
  message_text = 'mass_small must exceed mass_seed when ' //                   &
    'mclass_below_small > 0'
ELSE IF (mclass_below_small > 0 .AND. mclass_below_small == mclass - 1         &
         .AND. mass_max > mass_small) THEN
  errorstatus = 8
  message_text = 'mclass_below_small = mclass - 1 leaves no classes ' //       &
    'between mass_small and mass_max > mass_small'
END IF

IF (errorstatus /= 0) THEN
  WRITE(message_text, grid_fmt) TRIM(message_text) // ' for PFT ', n,          &
    ' (mass_seed, mass_small, mass_ref, mass_max): ', mass_seed, mass_small,   &
    mass_ref, mass_max, ', mclass=', mclass,                                   &
    ', mclass_below_small=', mclass_below_small
  CALL ereport(RoutineName, errorstatus, message_text)
END IF

IF (mclass_below_small > mclass - mclass_below_small) THEN
  errorstatus = -1
  WRITE(message_text, '(A,I0,A,I0,A,I0,A)')                                    &
    'More mass classes below mass_small than at and above it for PFT ', n,     &
    ' (mclass_below_small=', mclass_below_small,                               &
    ', mclass - mclass_below_small=', mclass - mclass_below_small,             &
    '); relative growth (mass**(phi_g-1)) is largest in the small classes.'
  CALL ereport(RoutineName, errorstatus, message_text)
END IF

RETURN
END SUBROUTINE check_mass_small_grid

!-------------------------------------------------------------------------------

SUBROUTINE veg3_parm_init(land_pts,nsurft,nnpft,npft,nmasst)

IMPLICIT NONE

INTEGER, INTENT(IN) :: land_pts, nnpft, npft, nsurft, nmasst

!End of header

CALL veg3_set_parms(land_pts,nsurft,nnpft,npft,nmasst)

RETURN
END SUBROUTINE veg3_parm_init

!-------------------------------------------------------------------------------

SUBROUTINE check_jules_red_parms()

USE ereport_mod,     ONLY: ereport
USE jules_print_mgr, ONLY: jules_print, jules_message
USE jules_soil_biogeochem_mod, ONLY: soil_model_4pool, soil_bgc_model
USE ancil_info,      ONLY: nmasst
USE jules_surface_mod, ONLY: all_tiles

IMPLICIT NONE

! Work variables
INTEGER :: error_sum
CHARACTER(LEN=*), PARAMETER :: RoutineName='CHECK_JULES_RED_PARMS'

!-----------------------------------------------------------------------------
! Check that all required variables were present in the namelist.
! The namelist variables were initialised to rmdi.
!-----------------------------------------------------------------------------
error_sum = 0
IF ( l_red ) THEN
  IF (all_tiles /= 1) THEN
    error_sum = error_sum + 1
    CALL jules_print(RoutineName,                                              &
      "RED seed recruitment requires all_tiles=1 for absent PFTs")
  END IF

  ! soil_bgc_4pool_control only supports the 4-pool soil carbon model
  ! (layered or single-layer).
  IF ( soil_bgc_model /= soil_model_4pool ) THEN
    error_sum = error_sum + 1
    CALL jules_print(RoutineName, "l_red requires soil_bgc_model=" //          &
      "soil_model_4pool")
  END IF

  IF ( ANY( red_parms%alpha_recrt(:) < 0 ) ) THEN
    error_sum = error_sum + 1
    CALL jules_print(RoutineName, "No value for alpha_recrt")
  END IF
  IF ( ANY( red_parms%crwn_area_ref(:) < 0 ) ) THEN
    error_sum = error_sum + 1
    CALL jules_print(RoutineName, "No value for crwn_area_ref")
  END IF
  IF ( ANY( red_parms%dom_order(:) < 0 ) ) THEN
    error_sum = error_sum + 1
    CALL jules_print(RoutineName, "No value for dom_order")
  END IF
  IF ( ANY( red_parms%height_ref(:) < 0 ) ) THEN
    error_sum = error_sum + 1
    CALL jules_print(RoutineName, "No value for height_ref")
  END IF
  IF ( ANY( red_parms%lai_bal_ref(:) < 0 ) ) THEN
    error_sum = error_sum + 1
    CALL jules_print(RoutineName, "No value for lai_bal_ref")
  END IF
  IF ( ANY( red_parms%mass_ref(:) < 0 ) ) THEN
    error_sum = error_sum + 1
    CALL jules_print(RoutineName, "No value for mass_ref")
  END IF
  IF ( ANY( red_parms%mass_seed(:) < 0 ) ) THEN
    error_sum = error_sum + 1
    CALL jules_print(RoutineName, "No value for mass_seed")
  END IF
  IF ( ANY( red_parms%mass_max(:) < 0 ) ) THEN
    error_sum = error_sum + 1
    CALL jules_print(RoutineName, "No value for mass_max")
  END IF
  IF ( ANY( red_parms%mclass(:) < 0 ) ) THEN
    error_sum = error_sum + 1
    CALL jules_print(RoutineName, "No value for mclass")
  END IF
  IF ( ANY( red_parms%mclass(:) > nmasst ) ) THEN
    error_sum = error_sum + 1
    CALL jules_print(RoutineName, "mclass exceeds nmasst")
  END IF
  IF ( ANY( red_parms%mort_base(:) < 0 ) ) THEN
    error_sum = error_sum + 1
    CALL jules_print(RoutineName, "No value for mort_base")
  END IF
  IF ( ANY( red_parms%phi_a(:) < 0 ) ) THEN
    error_sum = error_sum + 1
    CALL jules_print(RoutineName, "No value for phi_a")
  END IF
  IF ( ANY( red_parms%phi_g(:) < 0 ) ) THEN
    error_sum = error_sum + 1
    CALL jules_print(RoutineName, "No value for phi_g")
  END IF
  IF ( ANY( red_parms%phi_h(:) < 0 ) ) THEN
    error_sum = error_sum + 1
    CALL jules_print(RoutineName, "No value for phi_h")
  END IF
  IF ( ANY( red_parms%phi_l(:) < 0 ) ) THEN
    error_sum = error_sum + 1
    CALL jules_print(RoutineName, "No value for phi_l")
  END IF
  IF ( ANY( red_parms%k_cai(:) < 0 ) ) THEN
    error_sum = error_sum + 1
    CALL jules_print(RoutineName, "No value for k_cai")
  END IF
END IF

! Defining errors ends here. Now issue FATAL ereport.
IF ( error_sum > 0 ) THEN
  CALL ereport(RoutineName, error_sum,                                         &
     "Variable(s) missing from namelist - see earlier " //                     &
     "error message(s)")
END IF

END SUBROUTINE check_jules_red_parms

END MODULE veg3_parm_mod
