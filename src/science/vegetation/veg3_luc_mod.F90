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
!   Applies net land-use mortality and establishes crop and pasture seed pools.

MODULE veg3_luc_mod

IMPLICIT NONE

PRIVATE
PUBLIC :: veg3_mort_luc_net, veg3_sow_luc

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName='VEG3_LUC_MOD'

CONTAINS

! Description:
!   Diagnoses net LUC mortality for expanding managed land and managed
!   crop-to-pasture or pasture-to-crop conversion.
!
! Method:
!   Convert the prescribed area change to uniform cohort and seed mortality.
!   Expansion clears bare soil first, then removes natural vegetation.
SUBROUTINE veg3_mort_luc_net(dt_red, veg_index_pts, veg_index, land_pts,       &
                             red_parms, veg_state, red_state, mort_luc)

USE veg3_parm_mod, ONLY: red_parm_type
USE veg3_field_mod, ONLY: veg_state_type, red_state_type
USE jules_surface_types_mod, ONLY: c3_crop, c4_crop, c3_pasture, c4_pasture,   &
                                   soil
USE jules_vegetation_mod, ONLY: l_landuse
USE ereport_mod, ONLY: ereport
USE yomhook, ONLY: lhook, dr_hook
USE parkind1, ONLY: jprb, jpim

IMPLICIT NONE

REAL, INTENT(IN) :: dt_red
INTEGER, INTENT(IN) :: land_pts, veg_index_pts
INTEGER, INTENT(IN) :: veg_index(land_pts)
TYPE(red_parm_type), INTENT(IN) :: red_parms
TYPE(veg_state_type), INTENT(IN) :: veg_state
TYPE(red_state_type), INTENT(IN OUT) :: red_state
REAL, INTENT(OUT) :: mort_luc(:,:,:)

INTEGER :: l, i, n, nnpft, errorstatus
REAL :: dfrac_agr, dfrac_pas, dfrac_lu, frac_crop, frac_pasture
REAL :: frac_natural, clear_area, convert_area, mortality_rate
REAL(KIND=jprb) :: zhook_handle
LOGICAL :: crop_conversion, pasture_conversion
INTEGER(KIND=jpim), PARAMETER :: zhook_in = 0, zhook_out = 1
CHARACTER(LEN=*), PARAMETER :: RoutineName='VEG3_MORT_LUC_NET'

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in,                &
                         zhook_handle)

mort_luc(:,:,:) = 0.0
red_state%mort_seed_dstrb(:,:) = 0.0
nnpft = SIZE(mort_luc,2)
IF (.NOT. l_landuse) THEN
  IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out,             &
                           zhook_handle)
  RETURN
END IF
IF (MIN(c3_crop,c4_crop,c3_pasture,c4_pasture) <= 0 .OR.                       &
    MAX(c3_crop,c4_crop,c3_pasture,c4_pasture) > nnpft) THEN
  errorstatus = 1
  CALL ereport('VEG3_MORT_LUC_NET', errorstatus,                               &
    'l_landuse requires valid C3/C4 crop and pasture PFT indices')
END IF

DO i = 1, veg_index_pts
  l = veg_index(i)
  dfrac_agr = veg_state%frac_agr(l) - veg_state%frac_agr_prev(l)
  dfrac_pas = veg_state%frac_pas(l) - veg_state%frac_pas_prev(l)
  dfrac_lu = dfrac_agr + dfrac_pas
  crop_conversion = dfrac_agr < 0.0 .AND. dfrac_pas > 0.0
  pasture_conversion = dfrac_pas < 0.0 .AND. dfrac_agr > 0.0

  IF (crop_conversion) THEN
    convert_area = MIN(-dfrac_agr, dfrac_pas)
    frac_crop = veg_state%frac(l,c3_crop) + veg_state%frac(l,c4_crop)
    mortality_rate = rate_for_area(convert_area, frac_crop, dt_red)
    DO n = 1, nnpft
      IF (n == c3_crop .OR. n == c4_crop)                                      &
        mort_luc(l,n,1:red_parms%mclass(n)) = mortality_rate
      IF (n == c3_crop .OR. n == c4_crop)                                      &
        red_state%mort_seed_dstrb(l,n) = mortality_rate
    END DO
  ELSE IF (pasture_conversion) THEN
    convert_area = MIN(-dfrac_pas, dfrac_agr)
    frac_pasture = veg_state%frac(l,c3_pasture)                                &
      + veg_state%frac(l,c4_pasture)
    mortality_rate = rate_for_area(convert_area, frac_pasture, dt_red)
    DO n = 1, nnpft
      IF (n == c3_pasture .OR. n == c4_pasture)                                &
        mort_luc(l,n,1:red_parms%mclass(n)) = mortality_rate
      IF (n == c3_pasture .OR. n == c4_pasture)                                &
        red_state%mort_seed_dstrb(l,n) = mortality_rate
    END DO
  END IF

  IF (dfrac_lu > 0.0) THEN
    clear_area = MAX(0.0, dfrac_lu - veg_state%frac(l,soil))
    frac_natural = SUM(veg_state%frac(l,1:nnpft)) -                            &
      veg_state%frac(l,c3_crop) - veg_state%frac(l,c4_crop) -                  &
      veg_state%frac(l,c3_pasture) - veg_state%frac(l,c4_pasture)
    mortality_rate = rate_for_area(clear_area, frac_natural, dt_red)
    DO n = 1, nnpft
      IF (n == c3_crop .OR. n == c4_crop .OR.                                  &
          n == c3_pasture .OR. n == c4_pasture) CYCLE
      mort_luc(l,n,1:red_parms%mclass(n)) = MAX(                               &
        mort_luc(l,n,1:red_parms%mclass(n)), mortality_rate)
      red_state%mort_seed_dstrb(l,n) = MAX(                                    &
        red_state%mort_seed_dstrb(l,n), mortality_rate)
    END DO
  END IF
END DO

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out,               &
                         zhook_handle)

CONTAINS

REAL FUNCTION rate_for_area(area, available_area, timestep)
REAL, INTENT(IN) :: area, available_area, timestep

rate_for_area = 0.0
IF (area > 0.0 .AND. available_area > 0.0 .AND. timestep > 0.0) THEN
  rate_for_area = MIN(1.0 / timestep, area / (available_area * timestep))
END IF
END FUNCTION rate_for_area

END SUBROUTINE veg3_mort_luc_net

! Description:
!   Adds RED seed density for newly prescribed crop and pasture area.
!
! Method:
!   Estimate expected seedling cover from germination and crown area, then
!   add enough seed density to fill the unmet managed-area fraction.
SUBROUTINE veg3_sow_luc(dt_red, land_pts, veg_index_pts, veg_index, nnpft,     &
                        red_parms, veg_state, red_state)

USE veg3_parm_mod, ONLY: red_parm_type
USE veg3_field_mod, ONLY: veg_state_type, red_state_type
USE veg3_red_dynamic_mod, ONLY: veg3_red_competition_shade
USE jules_surface_types_mod, ONLY: c3_grass, c4_grass, c3_crop, c4_crop,       &
                                   c3_pasture, c4_pasture
USE jules_vegetation_mod, ONLY: l_landuse
USE yomhook, ONLY: lhook, dr_hook
USE parkind1, ONLY: jprb, jpim

IMPLICIT NONE

REAL, INTENT(IN) :: dt_red
INTEGER, INTENT(IN) :: land_pts, veg_index_pts, nnpft
INTEGER, INTENT(IN) :: veg_index(land_pts)
TYPE(red_parm_type), INTENT(IN) :: red_parms
TYPE(veg_state_type), INTENT(IN) :: veg_state
TYPE(red_state_type), INTENT(IN OUT) :: red_state

INTEGER :: i, l, crop_pft, pasture_pft, n
REAL :: shade(land_pts,nnpft), crop_cover, seed_area
REAL :: grass_c3, grass_c4, crop_gap, germ_frac
REAL :: pasture_gap
REAL :: seed_add
REAL(KIND=jprb) :: zhook_handle
INTEGER(KIND=jpim), PARAMETER :: zhook_in = 0, zhook_out = 1
CHARACTER(LEN=*), PARAMETER :: RoutineName='VEG3_SOW_LUC'

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in,                &
                         zhook_handle)

red_state%luc_sow_c(:,:) = 0.0
IF (.NOT. l_landuse) THEN
  IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out,             &
                           zhook_handle)
  RETURN
END IF

CALL veg3_red_competition_shade(land_pts, nnpft, red_parms, veg_state, shade)

DO i = 1, veg_index_pts
  l = veg_index(i)
  grass_c3 = 0.0
  grass_c4 = 0.0
  IF (c3_grass > 0) THEN
    IF (veg_state%frac(l,c3_grass) > 0.0)                                      &
      grass_c3 = veg_state%vegCpft(l,c3_grass)
  END IF
  IF (c4_grass > 0) THEN
    IF (veg_state%frac(l,c4_grass) > 0.0)                                      &
      grass_c4 = veg_state%vegCpft(l,c4_grass)
  END IF
  crop_pft = c3_crop
  pasture_pft = c3_pasture
  IF (grass_c4 > grass_c3) THEN
    crop_pft = c4_crop
    pasture_pft = c4_pasture
  END IF

  crop_cover = veg_state%frac(l,c3_crop) + veg_state%frac(l,c4_crop)
  crop_gap = MAX(0.0, veg_state%frac_agr(l) - crop_cover)
  seed_area = 0.0
  DO n = 1, nnpft
    IF (n /= c3_crop .AND. n /= c4_crop) CYCLE
    germ_frac = expected_germ_fraction(n, l, dt_red, red_parms,                &
                                        red_state, shade)
    seed_area = seed_area + red_state%seedNumDensity(l,n)                      &
      * red_state%crwn_area_mass(n,1) * germ_frac
  END DO
  crop_gap = MAX(0.0, crop_gap - seed_area)
  IF (crop_gap > 0.0) THEN
    germ_frac = expected_germ_fraction(crop_pft, l, dt_red, red_parms,         &
                                        red_state, shade)
    CALL add_seed(crop_gap, germ_frac, crop_pft, l, dt_red, red_parms,         &
                  red_state, seed_add)
    red_state%luc_sow_c(l,crop_pft) = seed_add
  END IF

  pasture_gap = MAX(0.0, veg_state%frac_pas(l) - veg_state%frac_pas_prev(l))
  IF (pasture_gap > 0.0) THEN
    germ_frac = expected_germ_fraction(pasture_pft, l, dt_red, red_parms,      &
                                        red_state, shade)
    CALL add_seed(pasture_gap, germ_frac, pasture_pft, l, dt_red, red_parms,   &
                  red_state, seed_add)
    red_state%luc_sow_c(l,pasture_pft) = seed_add
  END IF
END DO

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out,               &
                         zhook_handle)

CONTAINS

REAL FUNCTION expected_germ_fraction(pft, point, timestep, parms, state,       &
                                     shade_fraction)
INTEGER, INTENT(IN) :: pft, point
REAL, INTENT(IN) :: timestep
TYPE(red_parm_type), INTENT(IN) :: parms
TYPE(red_state_type), INTENT(IN) :: state
REAL, INTENT(IN) :: shade_fraction(land_pts,nnpft)
REAL :: germ_rate

germ_rate = 0.0
IF (state%g_mass(point,pft,1) > 0.0) THEN
  germ_rate = parms%germ_seed(pft) * (1.0 - shade_fraction(point,pft))
END IF
IF (l_landuse .AND. (pft == c3_crop .OR. pft == c4_crop) .AND.                 &
    veg_state%frac_agr(point) > 0.0) germ_rate = parms%germ_seed(pft)
IF (l_landuse .AND. (pft == c3_pasture .OR. pft == c4_pasture) .AND.           &
    veg_state%frac_pas(point) > 0.0) germ_rate = parms%germ_seed(pft)
expected_germ_fraction = MIN(1.0, germ_rate * timestep)
END FUNCTION expected_germ_fraction

SUBROUTINE add_seed(area, germ_fraction, pft, point, timestep, parms, state,   &
                    carbon_rate)
REAL, INTENT(IN) :: area, germ_fraction, timestep
INTEGER, INTENT(IN) :: pft, point
TYPE(red_parm_type), INTENT(IN) :: parms
TYPE(red_state_type), INTENT(IN OUT) :: state
REAL, INTENT(OUT) :: carbon_rate
REAL :: area_per_seed

carbon_rate = 0.0
IF (pft <= 0 .OR. area <= 0.0 .OR. timestep <= 0.0) RETURN
area_per_seed = germ_fraction * state%crwn_area_mass(pft,1)
IF (area_per_seed <= 0.0) RETURN
state%seedNumDensity(point,pft) = state%seedNumDensity(point,pft)              &
  + area / area_per_seed
carbon_rate = area / area_per_seed * parms%mass_seed(pft) / timestep
END SUBROUTINE add_seed

END SUBROUTINE veg3_sow_luc

END MODULE veg3_luc_mod
