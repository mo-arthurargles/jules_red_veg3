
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

MODULE veg3_red_dynamic_mod

IMPLICIT NONE

PRIVATE
PUBLIC :: veg3_red_dynamic, veg3_red_competition_shade

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName='VEG3_RED_DYNAMIC_MOD'

CONTAINS

!-----------------------------------------------------------------------------
SUBROUTINE veg3_red_dynamic(                                                   &
                !IN Control vars
                dt_red,veg_index_pts,veg_index,veg3_ctrl,land_pts,             &
                nnpft,nmasst,                                                  &
                !IN red_parms
                red_parms,                                                     &
                !IN state
                veg_state,red_state                                            &
                !OUT Diagnostics
                )

!Only get the data structures - the data comes through the calling tree
USE veg3_parm_mod,ONLY:  red_parm_type, veg3_ctrl_type
USE veg3_field_mod,ONLY:  veg_state_type, red_state_type
USE jules_surface_types_mod, ONLY: c3_crop, c4_crop, c3_pasture, c4_pasture
USE jules_vegetation_mod, ONLY: l_landuse
USE parkind1, ONLY: jprb, jpim
USE yomhook, ONLY: lhook, dr_hook

IMPLICIT NONE

!-----------------------------------------------------------------------------
! Objects with INTENT IN
!-----------------------------------------------------------------------------
TYPE(red_state_type), INTENT(IN OUT) :: red_state
TYPE(red_parm_type), INTENT(IN) :: red_parms
TYPE(veg_state_type), INTENT(IN OUT) :: veg_state
TYPE(veg3_ctrl_type), INTENT(IN) :: veg3_ctrl

!----------------------------------------------------------------------------
! Integers with INTENT IN
!----------------------------------------------------------------------------
INTEGER, INTENT(IN) :: land_pts,nnpft,veg_index(land_pts),veg_index_pts,nmasst

!----------------------------------------------------------------------------
! Reals with INTENT IN
!----------------------------------------------------------------------------
REAL, INTENT(IN)   ::                                                          &
dt_red
              !  Dynamic vegetation time-step (s)

!-----------------------------------------------------------------------------
!Local Vars
!-----------------------------------------------------------------------------
INTEGER                ::l,n,k
INTEGER :: i
INTEGER(KIND=jpim), PARAMETER :: zhook_in = 0, zhook_out = 1
REAL(KIND=jprb) :: zhook_handle
CHARACTER(LEN=*), PARAMETER :: RoutineName='VEG3_RED_DYNAMIC'
REAL :: germination
              !  Competition-limited seed germination rate. [s-1]

REAL                   ::                                                      &
frac_shade(land_pts,nnpft),                                                    &
              !  Competitive shading of seedlings in each PFT. (-)
growth_up(nmasst),                                                             &
              !  Positive structural growth of each mass class.
              !  [kg C m-2 s-1]
growth_down(nmasst)
              !  Magnitude of negative structural growth of each mass class.
              !  [kg C m-2 s-1]


!End of headers
IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in, zhook_handle)

! Initialise vars
veg_state%mort_litC(:,:)    = 0.0
frac_shade(:,:)             = 0.0
red_state%seedC_in = 0.0
red_state%seedC_out = 0.0
red_state%seedC_loss = 0.0
red_state%seedC_floor = 0.0
red_state%luc_c_ag(:,:) = 0.0

CALL veg3_red_competition_shade(land_pts, nnpft, red_parms, veg_state,         &
                                frac_shade)

! Pass 1: update each PFT's size structure (growth/mortality) independently.
! mort_litC remains gridbox-normalised at this point.
DO i = 1,veg_index_pts
  l = veg_index(i)
  DO n = 1,nnpft
    germination = 0.0
    IF (veg_state%npp_dr_out(l,n) > 0.0)                                       &
      germination = red_parms%germ_seed(n) * (1.0 - frac_shade(l,n))
    IF (l_landuse .AND. ((n == c3_crop .OR. n == c4_crop) .AND.                &
                         veg_state%frac_agr(l) > 0.0))                         &
      germination = red_parms%germ_seed(n)
    IF (l_landuse .AND. ((n == c3_pasture .OR. n == c4_pasture) .AND.          &
                         veg_state%frac_pas(l) > 0.0))                         &
      germination = red_parms%germ_seed(n)
    CALL update_seed_pool(dt_red, red_parms%mass_seed(n),                      &
      red_parms%seedC_min(n), red_state%P_s(l,n), germination,                 &
      red_state%mort_seed(l,n),                                                &
      red_state%seedNumDensity(l,n), red_state%seedC_out(l,n),                 &
      red_state%seedC_loss(l,n), red_state%seedC_floor(l,n))
    red_state%seedC_in(l,n) = red_state%P_s(l,n) + red_state%luc_sow_c(l,n)

    ! All plants, intra- and inter-PFT overlapped, share one growth rate.
    growth_up(:)   = 0.0
    growth_down(:) = 0.0
    DO k = 1, red_parms%mclass(n)
      growth_up(k) = red_state%plantNumDensity(l,n,k)                          &
                     * MAX(0.0, red_state%g_mass(l,n,k))
      growth_down(k) = red_state%plantNumDensity(l,n,k)                        &
                       * MAX(0.0, -red_state%g_mass(l,n,k))
    END DO

    ! Update the PFT number density, using growth/P_s/mort precomputed by
    ! veg3_red_assimilate_partition/veg3_mortality_partition.
    CALL update_pft_size_structure(                                            &
      !IN sizing and control
      red_parms%mclass(n), dt_red,                                             &
      !IN fields
      red_state%seedC_out(l,n),                                                &
      red_state%mort(l,n,1:red_parms%mclass(n)),                               &
      red_state%mort_luc(l,n,1:red_parms%mclass(n)),                           &
      growth_up(1:red_parms%mclass(n)), growth_down(1:red_parms%mclass(n)),    &
      red_state%mass_cohort(n,1:red_parms%mclass(n)),                          &
      red_state%froot_mass(n,1:red_parms%mclass(n)),                           &
      !INOUT state
      red_state%plantNumDensity(l,n,1:red_parms%mclass(n)),                    &
      !OUT diagnostics
      veg_state%mort_litC(l,n), red_state%luc_c_ag(l,n)                        &
      )
    veg_state%mort_litC(l,n) = veg_state%mort_litC(l,n)                        &
                                + red_state%seedC_loss(l,n)

  END DO
END DO

! Normalise demographic litter per unit PFT canopy area.
DO n = 1,nnpft
  DO l = 1,land_pts
    IF (veg_state%frac(l,n) > 0.0) THEN
      veg_state%mort_litC(l,n) = veg_state%mort_litC(l,n) /                    &
        veg_state%frac(l,n)
    ELSE
      veg_state%mort_litC(l,n) = 0.0
    END IF
  END DO
END DO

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

INTEGER, INTENT(IN) :: land_pts, nnpft
TYPE(red_parm_type), INTENT(IN) :: red_parms
TYPE(veg_state_type), INTENT(IN) :: veg_state
REAL, INTENT(OUT) :: frac_shade(land_pts,nnpft)

INTEGER :: l, n, j
INTEGER(KIND=jpim), PARAMETER :: zhook_in = 0, zhook_out = 1
REAL(KIND=jprb) :: zhook_handle
CHARACTER(LEN=*), PARAMETER :: RoutineName='VEG3_RED_COMPETITION_SHADE'

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in, zhook_handle)
frac_shade(:,:) = 0.0
DO l = 1, land_pts
  DO n = 1, nnpft
    DO j = 1, nnpft
      frac_shade(l,n) = MIN(1.0, frac_shade(l,n) +                             &
        red_parms%comp_coef(n,j) * veg_state%frac(l,j))
    END DO
  END DO
END DO

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out,               &
                         zhook_handle)
END SUBROUTINE veg3_red_competition_shade

!-----------------------------------------------------------------------------
SUBROUTINE update_pft_size_structure(                                          &
                !IN sizing and control
                mclass,dt_red,                                                 &
                !IN fields
                P_s,mort,mort_luc,growth_up,growth_down,mass_cohort,           &
                froot_mass,                                                    &
                !INOUT state
                plantNumDensity,                                               &
                !OUT diagnostics
                mort_litC,luc_c_ag                                             &
                )

! Description:
!   Explicit update of one PFT's number density across its mass classes from
!   growth, shrinkage, recruitment and mortality.
!
! Method:
!   Upward or downward fluxes are formed from the positive or negative
!   growth of each class. All outflows from a class are scaled together so
!   that the class cannot be exhausted, conserving plants. The demographic
!   litter is the
!   part of the assimilate not retained in the population.

IMPLICIT NONE

!-----------------------------------------------------------------------------
! Integers with INTENT IN
!-----------------------------------------------------------------------------
INTEGER, INTENT(IN) :: mclass
              !  Number of mass classes for this PFT.

!-----------------------------------------------------------------------------
! Reals with INTENT IN
!-----------------------------------------------------------------------------
REAL, INTENT(IN)     ::                                                        &
dt_red,                                                                        &
              !  Dynamic vegetation time-step. [s]
P_s,                                                                           &
              !  Gridbox seed carbon transferred to recruits.
              !  [kg C m-2 s-1]
mort(mclass),                                                                  &
              !  Total mortality rate across the mass cohorts, precomputed by
              !  veg3_mortality_partition. [s-1]
mort_luc(mclass),                                                              &
              !  LUC mortality rate across the mass cohorts. [s-1]
growth_up(mclass),                                                             &
              !  Positive structural growth of each mass class. [kg C m-2 s-1]
growth_down(mclass),                                                           &
              !  Magnitude of negative structural growth of each mass class.
              !  [kg C m-2 s-1]
mass_cohort(mclass)
              !  Mass of an individual member of each mass cohort. [kg C]
REAL, INTENT(IN) :: froot_mass(mclass)
              !  Fine-root mass of an individual in each cohort. [kg C]

!-----------------------------------------------------------------------------
! Reals with INTENT INOUT
!-----------------------------------------------------------------------------
REAL, INTENT(IN OUT)  ::                                                       &
plantNumDensity(mclass)
              !  Population density within each mass cohort. [m-2]

!-----------------------------------------------------------------------------
! Reals with INTENT OUT
!-----------------------------------------------------------------------------
REAL, INTENT(OUT)    :: mort_litC
              !  Mortality/demographic litter for this PFT, normalised per
              !  unit gridbox area, veg3_red_dynamics renormalises to
              !  PFT canopy area. [kg C m-2 s-1]
REAL, INTENT(OUT) :: luc_c_ag
              !  Above-ground carbon removed by LUC. [kg C m-2 s-1]

!-----------------------------------------------------------------------------
!Local Vars
!-----------------------------------------------------------------------------
INTEGER              :: k

REAL                 ::                                                        &
flux_up(mclass),                                                               &
              !  Plants growing from each class into the class above.
              !  [m-2 s-1]
flux_down(mclass),                                                             &
              !  Plants shrinking from each class into the class below.
              !  [m-2 s-1]
flux_mort(mclass),                                                             &
              !  Plants lost from each class by mortality. [m-2 s-1]
flux_mort_luc(mclass),                                                         &
              !  Plants lost from each class by LUC. [m-2 s-1]
flux_recruit,                                                                  &
              !  Successful recruits into the lowest class. [m-2 s-1]
outflow,                                                                       &
              !  Total loss rate of plants from a class. [m-2 s-1]
dplantNumDensity_dt,                                                           &
              !  Net rate of change of a class's number density. [m-2 s-1]
carbon_stored
              !  Rate of change of the population's carbon. [kg C m-2 s-1]

!End of headers

flux_recruit = P_s / mass_cohort(1)

DO k = 1, mclass
  ! Growth beyond the top class and shrinkage below the lowest class cannot
  ! move plants; the former goes to litter and the latter is met by
  ! starvation mortality (veg3_red_assimilate_partition).
  flux_up(k)   = 0.0
  flux_down(k) = 0.0
  IF (k < mclass) flux_up(k) = growth_up(k)                                    &
                               / (mass_cohort(k+1) - mass_cohort(k))
  IF (k > 1) flux_down(k) = growth_down(k)                                     &
                            / (mass_cohort(k) - mass_cohort(k-1))
  flux_mort(k) = mort(k) * plantNumDensity(k)
  flux_mort_luc(k) = MIN(mort_luc(k), mort(k)) * plantNumDensity(k)

  ! Prevent the class from being exhausted over a timestep.
  outflow = flux_up(k) + flux_down(k) + flux_mort(k)
  IF (outflow * dt_red > plantNumDensity(k)) THEN
    flux_up(k)   = flux_up(k)   * plantNumDensity(k) / (outflow * dt_red)
    flux_down(k) = flux_down(k) * plantNumDensity(k) / (outflow * dt_red)
    flux_mort(k) = flux_mort(k) * plantNumDensity(k) / (outflow * dt_red)
    flux_mort_luc(k) = flux_mort_luc(k) * plantNumDensity(k) /                 &
      (outflow * dt_red)
  END IF
END DO

luc_c_ag = SUM(flux_mort_luc * MAX(0.0, mass_cohort - froot_mass))
carbon_stored = 0.0
DO k = 1, mclass
  dplantNumDensity_dt = - flux_up(k) - flux_down(k) - flux_mort(k)
  IF (k == 1) dplantNumDensity_dt = dplantNumDensity_dt + flux_recruit
  IF (k > 1) dplantNumDensity_dt = dplantNumDensity_dt + flux_up(k-1)
  IF (k < mclass) dplantNumDensity_dt = dplantNumDensity_dt + flux_down(k+1)

  carbon_stored = carbon_stored + dplantNumDensity_dt * mass_cohort(k)
  plantNumDensity(k) = MAX(0.0,                                                &
                           plantNumDensity(k) + dplantNumDensity_dt * dt_red)
END DO

! Assimilate (P_s plus net structural growth) not retained in the population.
mort_litC = P_s + SUM(growth_up) - SUM(growth_down) - carbon_stored

END SUBROUTINE update_pft_size_structure
!-----------------------------------------------------------------------------
SUBROUTINE update_seed_pool(dt_red, mass_seed, seedC_min, P_s, germination,    &
                            mort_seed, seedNumDensity, seedC_out, seedC_loss,  &
                            seedC_floor)

! Description:
!   Explicit update of one PFT's gridbox seed number density from
!   reproduction, germination and seed mortality.
!
! Method:
!   Germination and mortality are scaled together so that the pool cannot
!   be exhausted over a timestep, as for the mass classes. The minimum seed
!   carbon is applied only when the updated pool falls below it and is
!   reported separately from reproductive seed input.

IMPLICIT NONE

REAL, INTENT(IN) :: dt_red
              !  Dynamic vegetation time-step. [s]
REAL, INTENT(IN) :: mass_seed
              !  Mass of an individual seed or recruit. [kg C]
REAL, INTENT(IN) :: seedC_min
              !  Minimum gridbox seed carbon density. [kg C m-2]
REAL, INTENT(IN) :: P_s
              !  Gridbox carbon assimilate devoted to reproduction.
              !  [kg C m-2 s-1]
REAL, INTENT(IN) :: germination
              !  Competition-limited germination rate. [s-1]
REAL, INTENT(IN) :: mort_seed
              !  Total seed mortality rate (mort_seed_base +
              !  mort_seed_dstrb). [s-1]
REAL, INTENT(IN OUT) :: seedNumDensity
              !  Gridbox seed number density. [m-2]
REAL, INTENT(OUT) :: seedC_out
              !  Seed carbon germinating into recruits. [kg C m-2 s-1]
REAL, INTENT(OUT) :: seedC_loss
              !  Seed carbon lost by mortality. [kg C m-2 s-1]
REAL, INTENT(OUT) :: seedC_floor
              !  Carbon added by the minimum seed-pool floor. [kg C m-2 s-1]

REAL :: flux_germ
              !  Seeds germinating. [m-2 s-1]
REAL :: flux_mort
              !  Seeds lost by mortality. [m-2 s-1]
REAL :: outflow
              !  Total loss rate of seeds. [m-2 s-1]

!End of headers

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

END SUBROUTINE update_seed_pool
!-----------------------------------------------------------------------------

END MODULE veg3_red_dynamic_mod
