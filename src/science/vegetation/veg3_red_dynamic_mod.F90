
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
!   Advances RED seed and cohort populations and predicts baseline CAI changes.

MODULE veg3_red_dynamic_mod

IMPLICIT NONE

PRIVATE
PUBLIC :: veg3_red_dynamic, veg3_red_competition_shade,                        &
          veg3_red_predict_cai, veg3_germination_rate

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName='VEG3_RED_DYNAMIC_MOD'

TYPE :: cohort_flux_type
  REAL :: litter ! Demographic litter [kg C m-2 s-1]
  REAL :: luc ! Above-ground LUC carbon [kg C m-2 s-1]
  REAL :: harvest_rate ! Limited terminal harvest mortality [s-1]
  REAL :: harvest_carbon ! Above-ground harvested carbon [kg C m-2 s-1]
END TYPE cohort_flux_type

TYPE :: seed_flux_type
  REAL :: recruits ! Seed carbon transferred to recruits [kg C m-2 s-1]
  REAL :: loss ! Seed carbon lost through mortality [kg C m-2 s-1]
  REAL :: floor_carbon ! Seed-pool floor carbon input [kg C m-2 s-1]
END TYPE seed_flux_type

CONTAINS

!-----------------------------------------------------------------------------
SUBROUTINE veg3_red_dynamic(dt_red, veg_index_pts, veg_index, land_pts,        &
                            nnpft, red_parms, veg_state, red_state)
! Description:
!   Updates seed and cohort populations and their carbon fluxes.
! Method:
!   Apply jointly limited outflows, then normalise litter to PFT canopy area.

USE veg3_parm_mod,ONLY:  red_parm_type
USE veg3_field_mod,ONLY:  veg_state_type, red_state_type
USE jules_surface_types_mod, ONLY: c3_crop, c4_crop
USE jules_vegetation_mod, ONLY: l_landuse
USE parkind1, ONLY: jprb, jpim
USE yomhook, ONLY: lhook, dr_hook

IMPLICIT NONE

INTEGER, INTENT(IN) :: land_pts ! Number of land points
INTEGER, INTENT(IN) :: nnpft ! Number of PFTs
INTEGER, INTENT(IN) :: veg_index_pts ! Number of active vegetation points
INTEGER, INTENT(IN) :: veg_index(land_pts) ! Active vegetation point indices

REAL, INTENT(IN) :: dt_red ! Dynamic vegetation timestep [s]

TYPE(red_parm_type), INTENT(IN) :: red_parms ! RED parameters

TYPE(veg_state_type), INTENT(IN OUT) :: veg_state ! PFT state and fluxes
TYPE(red_state_type), INTENT(IN OUT) :: red_state ! Cohort state and fluxes

INTEGER :: l ! Land point index
INTEGER :: n ! PFT index
INTEGER :: i ! Active vegetation point index
INTEGER :: nk ! Number of valid mass classes
INTEGER(KIND=jpim), PARAMETER :: zhook_in = 0 ! DrHook entry
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1 ! DrHook exit

REAL :: density(SIZE(red_state%mass_cohort,2)) ! Updated population [m-2]
REAL :: germination
              !  Competition-limited seed germination rate. [s-1]
REAL :: seed_input
              !  Reproductive carbon reaching the seed pool. [kg C m-2 s-1]
REAL :: frac_shade(land_pts,nnpft) ! Competitive seedling shading [1]
REAL(KIND=jprb) :: zhook_handle ! DrHook handle

LOGICAL :: harvest_crop ! Crop reproduction goes to fast products

CHARACTER(LEN=*), PARAMETER :: RoutineName='VEG3_RED_DYNAMIC' ! DrHook routine

TYPE(cohort_flux_type) :: cohort_flux ! Limited cohort carbon fluxes
TYPE(seed_flux_type) :: seed_flux ! Limited seed carbon fluxes

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in, zhook_handle)

! Initialise vars
veg_state%mort_litC(:,:)    = 0.0
frac_shade(:,:)             = 0.0
red_state%seedC_in = 0.0
red_state%seedC_out = 0.0
red_state%seedC_loss = 0.0
red_state%seedC_floor = 0.0
red_state%luc_c_ag(:,:) = 0.0
red_state%mort_harvest(:,:) = 0.0
red_state%crop_product_c(:,:) = 0.0

CALL veg3_red_competition_shade(land_pts, nnpft, red_parms, veg_state,         &
                                frac_shade)

! Pass 1: update each PFT's size structure (growth/mortality) independently.
! mort_litC remains gridbox-normalised at this point.
vegetation_points: DO i = 1,veg_index_pts
  l = veg_index(i)
  population_pfts: DO n = 1,nnpft
    nk = red_parms%mclass(n)
    germination = veg3_germination_rate(l, n, red_parms, veg_state,            &
                                        frac_shade(l,n))
    harvest_crop = l_landuse .AND. (n == c3_crop .OR. n == c4_crop)
    seed_input = red_state%P_s(l,n)
    IF (harvest_crop) THEN
      red_state%crop_product_c(l,n) = seed_input
      seed_input = 0.0
    END IF
    CALL update_seed_pool(dt_red,n,red_parms,seed_input,germination,           &
      red_state%mort_seed(l,n),red_state%seedNumDensity(l,n),seed_flux)
    red_state%seedC_out(l,n) = seed_flux%recruits
    red_state%seedC_loss(l,n) = seed_flux%loss
    red_state%seedC_floor(l,n) = seed_flux%floor_carbon
    red_state%seedC_in(l,n) = seed_input + red_state%luc_sow_c(l,n)

    ! Keep the output separate from the input state to avoid dummy aliasing.
    CALL update_pft_size_structure(dt_red,l,n,red_parms,red_state,             &
      seed_flux%recruits,density(1:nk),cohort_flux)
    red_state%plantNumDensity(l,n,1:nk) = density(1:nk)
    red_state%luc_c_ag(l,n) = cohort_flux%luc
    red_state%mort_harvest(l,n) = cohort_flux%harvest_rate
    red_state%crop_product_c(l,n) = red_state%crop_product_c(l,n)              &
      + cohort_flux%harvest_carbon
    veg_state%mort_litC(l,n) = cohort_flux%litter + seed_flux%loss

  END DO population_pfts
END DO vegetation_points

! Normalise demographic litter per unit PFT canopy area.
normalise_pfts: DO n = 1,nnpft
  normalise_points: DO l = 1,land_pts
    IF (veg_state%frac(l,n) > 0.0) THEN
      veg_state%mort_litC(l,n) = veg_state%mort_litC(l,n) /                    &
        veg_state%frac(l,n)
    ELSE
      veg_state%mort_litC(l,n) = 0.0
    END IF
  END DO normalise_points
END DO normalise_pfts

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out,               &
                         zhook_handle)
END SUBROUTINE veg3_red_dynamic
!-----------------------------------------------------------------------------

SUBROUTINE veg3_red_competition_shade(land_pts, nnpft, red_parms,              &
                                      veg_state, frac_shade)

! Description:
!   Diagnoses seedling shading across all competing PFTs.
!
! Method:
!   Sum the configured inter-PFT competition weights against each PFT's
!   current canopy fraction.
USE veg3_parm_mod, ONLY: red_parm_type
USE veg3_field_mod, ONLY: veg_state_type
USE parkind1, ONLY: jprb, jpim
USE yomhook, ONLY: lhook, dr_hook

IMPLICIT NONE

INTEGER, INTENT(IN) :: land_pts ! Number of land points
INTEGER, INTENT(IN) :: nnpft ! Number of PFTs

TYPE(red_parm_type), INTENT(IN) :: red_parms ! Competition parameters
TYPE(veg_state_type), INTENT(IN) :: veg_state ! Current PFT cover

REAL, INTENT(OUT) :: frac_shade(land_pts,nnpft) ! Seedling shading [1]

INTEGER :: l ! Land point index
INTEGER :: n ! Shaded PFT index
INTEGER :: j ! Competing PFT index
INTEGER(KIND=jpim), PARAMETER :: zhook_in = 0 ! DrHook entry
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1 ! DrHook exit

REAL(KIND=jprb) :: zhook_handle ! DrHook handle

CHARACTER(LEN=*), PARAMETER :: RoutineName='VEG3_RED_COMPETITION_SHADE'
                              ! DrHook routine name

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in, zhook_handle)
frac_shade(:,:) = 0.0
shade_points: DO l = 1, land_pts
  shade_pfts: DO n = 1, nnpft
    competitors: DO j = 1, nnpft
      frac_shade(l,n) = MIN(1.0, frac_shade(l,n) +                             &
        red_parms%comp_coef(n,j) * veg_state%frac(l,j))
    END DO competitors
  END DO shade_pfts
END DO shade_points

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out,               &
                         zhook_handle)
END SUBROUTINE veg3_red_competition_shade

REAL FUNCTION veg3_germination_rate(point, pft, parms, state, shade)
! Description:
!   Uses the same germination gates for forecasts and demographic updates.
! Method:
!   Apply NPP and shading gates, overridden within prescribed managed cover.
USE veg3_parm_mod, ONLY: red_parm_type
USE veg3_field_mod, ONLY: veg_state_type
USE jules_surface_types_mod, ONLY: c3_crop, c4_crop, c3_pasture, c4_pasture
USE jules_vegetation_mod, ONLY: l_landuse
USE parkind1, ONLY: jprb, jpim
USE yomhook, ONLY: lhook, dr_hook
IMPLICIT NONE
INTEGER, INTENT(IN) :: point ! Land point index
INTEGER, INTENT(IN) :: pft ! PFT index

REAL, INTENT(IN) :: shade ! Seedling shading fraction [1]

TYPE(red_parm_type), INTENT(IN) :: parms ! Germination parameters
TYPE(veg_state_type), INTENT(IN) :: state ! PFT NPP and managed cover

INTEGER(KIND=jpim), PARAMETER :: zhook_in = 0 ! DrHook entry
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1 ! DrHook exit

REAL(KIND=jprb) :: zhook_handle ! DrHook handle

CHARACTER(LEN=*), PARAMETER :: RoutineName='VEG3_GERMINATION_RATE'
                              ! DrHook routine name

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in, zhook_handle)
veg3_germination_rate = 0.0
IF (state%npp_dr_out(point,pft) > 0.0)                                         &
  veg3_germination_rate = parms%germ_seed(pft) * (1.0 - shade)
IF (l_landuse) THEN
  IF ((pft == c3_crop .OR. pft == c4_crop) .AND.                               &
      state%frac_agr(point) > 0.0)                                             &
    veg3_germination_rate = parms%germ_seed(pft)
  IF ((pft == c3_pasture .OR. pft == c4_pasture) .AND.                         &
      state%frac_pas(point) > 0.0)                                             &
    veg3_germination_rate = parms%germ_seed(pft)
END IF
IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out, zhook_handle)
END FUNCTION veg3_germination_rate

SUBROUTINE veg3_red_predict_cai(dt_red, point, parms, veg, state, shade,       &
                                dcai)
! Description:
!   Predicts the no-new-sowing CAI increment without changing model state.
! Method:
!   Reuse the limited seed and cohort updates on local population copies.
USE veg3_parm_mod, ONLY: red_parm_type
USE veg3_field_mod, ONLY: veg_state_type, red_state_type
USE parkind1, ONLY: jprb, jpim
USE yomhook, ONLY: lhook, dr_hook
IMPLICIT NONE
INTEGER, INTENT(IN) :: point ! Land point index

REAL, INTENT(IN) :: dt_red ! Dynamics timestep [s]
REAL, INTENT(IN) :: shade(:) ! PFT seedling shading [1]

TYPE(red_parm_type), INTENT(IN) :: parms ! RED parameters
TYPE(veg_state_type), INTENT(IN) :: veg ! PFT NPP and managed cover
TYPE(red_state_type), INTENT(IN) :: state ! Unmodified cohort and seed state

REAL, INTENT(OUT) :: dcai(SIZE(state%mass_cohort,1),                           &
                         SIZE(state%mass_cohort,2)) ! CAI increment [1]
INTEGER :: n ! PFT index
INTEGER :: nk ! Number of valid mass classes
INTEGER(KIND=jpim), PARAMETER :: zhook_in = 0 ! DrHook entry
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1 ! DrHook exit

REAL :: density(SIZE(state%mass_cohort,2)) ! Local number density [m-2]
REAL :: seeds ! Local seed number density [m-2]
REAL(KIND=jprb) :: zhook_handle ! DrHook handle

CHARACTER(LEN=*), PARAMETER :: RoutineName='VEG3_RED_PREDICT_CAI'
                              ! DrHook routine name

TYPE(cohort_flux_type) :: cohort_flux ! Limited cohort carbon fluxes
TYPE(seed_flux_type) :: seed_flux ! Limited seed carbon fluxes

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in, zhook_handle)
dcai = 0.0
DO n = 1, SIZE(state%mass_cohort,1)
  nk = parms%mclass(n)
  seeds = state%seedNumDensity(point,n)
  CALL update_seed_pool(dt_red,n,parms,                                        &
    0.0, veg3_germination_rate(point,n,parms,veg,shade(n)),                    &
    state%mort_seed(point,n),seeds,seed_flux)
  CALL update_pft_size_structure(dt_red,point,n,parms,state,                   &
    seed_flux%recruits,density(1:nk),cohort_flux)
  dcai(n,1:nk) = (density(1:nk) - state%plantNumDensity(point,n,1:nk))         &
    * state%crwn_area_mass(n,1:nk)
END DO
IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out, zhook_handle)
END SUBROUTINE veg3_red_predict_cai

!-----------------------------------------------------------------------------
SUBROUTINE update_pft_size_structure(dt_red, point, pft, parms, state,         &
                                     P_s, plantNumDensity, fluxes)

! Description:
!   Explicit update of one PFT's number density across its mass classes from
!   growth, shrinkage, recruitment and mortality.
!
! Method:
!   Upward or downward fluxes are formed from the positive or negative
!   growth of each class. All outflows from a class are scaled together so
!   that the class cannot be exhausted. Litter is the assimilate not retained
!   in the population or transferred to harvest products.

USE veg3_parm_mod, ONLY: red_parm_type
USE veg3_field_mod, ONLY: red_state_type
USE jules_surface_types_mod, ONLY: c3_crop, c4_crop
USE jules_vegetation_mod, ONLY: l_landuse
USE parkind1, ONLY: jprb, jpim
USE yomhook, ONLY: lhook, dr_hook
IMPLICIT NONE

INTEGER, INTENT(IN) :: point ! Land point index
INTEGER, INTENT(IN) :: pft ! PFT index

REAL, INTENT(IN) :: dt_red ! Dynamic vegetation timestep [s]
REAL, INTENT(IN) :: P_s ! Seed carbon transferred to recruits [kg C m-2 s-1]

TYPE(red_parm_type), INTENT(IN) :: parms ! Class counts and parameters
TYPE(red_state_type), INTENT(IN) :: state ! Old cohort populations and rates

REAL, INTENT(OUT) :: plantNumDensity(parms%mclass(pft)) ! Population [m-2]

TYPE(cohort_flux_type), INTENT(OUT) :: fluxes ! Limited cohort carbon fluxes

INTEGER :: k ! Mass class index
INTEGER(KIND=jpim), PARAMETER :: zhook_in = 0 ! DrHook entry
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1 ! DrHook exit

REAL :: flux_harvest
              !  Terminal individuals harvested. [m-2 s-1]
REAL :: terminal_density
              !  Terminal number density before the update. [m-2]

REAL :: growth_up(parms%mclass(pft)) ! Positive growth [kg C m-2 s-1]
REAL :: growth_down(parms%mclass(pft)) ! Negative growth [kg C m-2 s-1]
REAL :: flux_up(parms%mclass(pft)) ! Individuals growing upward [m-2 s-1]
REAL :: flux_down(parms%mclass(pft)) ! Individuals shrinking downward [m-2 s-1]
REAL :: flux_mort(parms%mclass(pft)) ! Individuals lost by mortality [m-2 s-1]
REAL :: flux_mort_luc(parms%mclass(pft)) ! Individuals lost by LUC [m-2 s-1]
REAL :: flux_recruit ! Successful lowest-class recruits [m-2 s-1]
REAL :: outflow ! Combined loss rate of a class [m-2 s-1]
REAL :: dplantNumDensity_dt ! Population density increment rate [m-2 s-1]
REAL :: carbon_stored ! Population carbon increment rate [kg C m-2 s-1]
REAL(KIND=jprb) :: zhook_handle ! DrHook handle

LOGICAL :: harvest_crop ! Terminal crop individuals are harvested

CHARACTER(LEN=*), PARAMETER :: RoutineName='UPDATE_PFT_SIZE_STRUCTURE'
                              ! DrHook routine name

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in, zhook_handle)
ASSOCIATE(mclass => parms%mclass(pft),                                         &
          mass_cohort => state%mass_cohort(pft,1:parms%mclass(pft)),           &
          dmass_mass => state%dmass_mass(pft,1:parms%mclass(pft)),             &
          froot_mass => state%froot_mass(pft,1:parms%mclass(pft)),             &
          mort => state%mort(point,pft,1:parms%mclass(pft)),                   &
          mort_luc => state%mort_luc(point,pft,1:parms%mclass(pft)),           &
          luc_c_ag => fluxes%luc, mort_litC => fluxes%litter,                  &
          mort_harvest => fluxes%harvest_rate,                                 &
          harvest_carbon => fluxes%harvest_carbon)
plantNumDensity = state%plantNumDensity(point,pft,1:mclass)
growth_up = plantNumDensity * MAX(0.0,state%g_mass(point,pft,1:mclass))
growth_down = plantNumDensity * MAX(0.0,-state%g_mass(point,pft,1:mclass))
harvest_crop = l_landuse .AND. (pft == c3_crop .OR. pft == c4_crop)
flux_recruit = P_s / mass_cohort(1)
terminal_density = plantNumDensity(mclass)
flux_harvest = 0.0
IF (harvest_crop) flux_harvest = growth_up(mclass) / dmass_mass(mclass)

DO k = 1, mclass
  ! Only crops lose top-class individuals through harvest. Lowest-class
  ! shrinkage is met by starvation mortality.
  flux_up(k)   = 0.0
  flux_down(k) = 0.0
  IF (k < mclass) flux_up(k) = growth_up(k) / dmass_mass(k)
  IF (k > 1) flux_down(k) = growth_down(k)                                     &
                            / dmass_mass(k-1)
  flux_mort(k) = mort(k) * plantNumDensity(k)
  flux_mort_luc(k) = MIN(mort_luc(k), mort(k)) * plantNumDensity(k)

  ! Prevent the class from being exhausted over a timestep.
  outflow = flux_up(k) + flux_down(k) + flux_mort(k)
  IF (k == mclass) outflow = outflow + flux_harvest
  IF (outflow * dt_red > plantNumDensity(k)) THEN
    flux_up(k)   = flux_up(k)   * plantNumDensity(k) / (outflow * dt_red)
    flux_down(k) = flux_down(k) * plantNumDensity(k) / (outflow * dt_red)
    flux_mort(k) = flux_mort(k) * plantNumDensity(k) / (outflow * dt_red)
    flux_mort_luc(k) = flux_mort_luc(k) * plantNumDensity(k) /                 &
      (outflow * dt_red)
    IF (k == mclass) flux_harvest = flux_harvest * plantNumDensity(k) /        &
      (outflow * dt_red)
  END IF
END DO

luc_c_ag = SUM(flux_mort_luc * MAX(0.0, mass_cohort - froot_mass))
harvest_carbon = flux_harvest * MAX(0.0,                                       &
  mass_cohort(mclass) - froot_mass(mclass))
mort_harvest = 0.0
IF (terminal_density > 0.0) mort_harvest = flux_harvest / terminal_density
carbon_stored = 0.0
DO k = 1, mclass
  dplantNumDensity_dt = - flux_up(k) - flux_down(k) - flux_mort(k)
  IF (k == mclass) dplantNumDensity_dt = dplantNumDensity_dt - flux_harvest
  IF (k == 1) dplantNumDensity_dt = dplantNumDensity_dt + flux_recruit
  IF (k > 1) dplantNumDensity_dt = dplantNumDensity_dt + flux_up(k-1)
  IF (k < mclass) dplantNumDensity_dt = dplantNumDensity_dt + flux_down(k+1)

  carbon_stored = carbon_stored + dplantNumDensity_dt * mass_cohort(k)
  plantNumDensity(k) = MAX(0.0,                                                &
                           plantNumDensity(k) + dplantNumDensity_dt * dt_red)
END DO

! Assimilate (P_s plus net structural growth) not retained in the population.
mort_litC = P_s + SUM(growth_up) - SUM(growth_down) - carbon_stored            &
  - harvest_carbon
END ASSOCIATE

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out, zhook_handle)
END SUBROUTINE update_pft_size_structure
!-----------------------------------------------------------------------------
SUBROUTINE update_seed_pool(dt_red, pft, parms, P_s, germination, mort_seed,   &
                            seedNumDensity, fluxes)

! Description:
!   Explicit update of one PFT's gridbox seed number density from
!   reproduction, germination and seed mortality.
!
! Method:
!   Germination and mortality are scaled together so that the pool cannot
!   be exhausted over a timestep, as for the mass classes. The minimum seed
!   carbon is applied only when the updated pool falls below it and is
!   reported separately from reproductive seed input.

USE veg3_parm_mod, ONLY: red_parm_type
USE parkind1, ONLY: jprb, jpim
USE yomhook, ONLY: lhook, dr_hook
IMPLICIT NONE

INTEGER, INTENT(IN) :: pft ! PFT index

REAL, INTENT(IN) :: dt_red
              !  Dynamic vegetation time-step. [s]
REAL, INTENT(IN) :: P_s
              !  Gridbox carbon assimilate devoted to reproduction.
              !  [kg C m-2 s-1]
REAL, INTENT(IN) :: germination
              !  Competition-limited germination rate. [s-1]
REAL, INTENT(IN) :: mort_seed
              !  Total seed mortality rate (mort_seed_base +
              !  mort_seed_dstrb). [s-1]

TYPE(red_parm_type), INTENT(IN) :: parms ! Seed mass and floor parameters

REAL, INTENT(IN OUT) :: seedNumDensity
              !  Gridbox seed number density. [m-2]

TYPE(seed_flux_type), INTENT(OUT) :: fluxes ! Limited seed carbon fluxes

INTEGER(KIND=jpim), PARAMETER :: zhook_in = 0 ! DrHook entry
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1 ! DrHook exit

REAL :: flux_germ
              !  Seeds germinating. [m-2 s-1]
REAL :: flux_mort
              !  Seeds lost by mortality. [m-2 s-1]
REAL :: outflow
              !  Total loss rate of seeds. [m-2 s-1]
REAL(KIND=jprb) :: zhook_handle ! DrHook handle

CHARACTER(LEN=*), PARAMETER :: RoutineName='UPDATE_SEED_POOL' ! DrHook routine

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in, zhook_handle)
ASSOCIATE(mass_seed => parms%mass_seed(pft),                                   &
          seedC_min => parms%seedC_min(pft),                                   &
          seedC_out => fluxes%recruits, seedC_loss => fluxes%loss,             &
          seedC_floor => fluxes%floor_carbon)
flux_germ = germination * seedNumDensity
flux_mort = mort_seed * seedNumDensity

! Prevent the pool from being exhausted over a timestep.
outflow = flux_germ + flux_mort
IF (outflow * dt_red > seedNumDensity) THEN
  flux_germ = flux_germ * seedNumDensity / (outflow * dt_red)
  flux_mort = flux_mort * seedNumDensity / (outflow * dt_red)
END IF

seedNumDensity = seedNumDensity                                                &
                 + (P_s / mass_seed - flux_germ - flux_mort) * dt_red
seedC_floor = MAX(0.0, seedC_min - mass_seed * seedNumDensity) / dt_red
seedNumDensity = MAX(seedC_min / mass_seed, seedNumDensity)

seedC_out  = flux_germ * mass_seed
seedC_loss = flux_mort * mass_seed
END ASSOCIATE

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out, zhook_handle)
END SUBROUTINE update_seed_pool
!-----------------------------------------------------------------------------

END MODULE veg3_red_dynamic_mod
