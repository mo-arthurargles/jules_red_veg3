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
!   Sows crop and pasture seeds from their coupled closed-canopy cover deficits.
MODULE veg3_sow_lu_mod
USE parkind1, ONLY: jprb, jpim
USE yomhook, ONLY: lhook, dr_hook
USE ereport_mod, ONLY: ereport
IMPLICIT NONE
PRIVATE
PUBLIC :: veg3_sow_luc
REAL, PARAMETER :: tolerance_factor = 32.0 ! Round-off safety factor [1]
INTEGER(KIND=jpim), PARAMETER :: zhook_in = 0 ! DrHook entry
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1 ! DrHook exit
CHARACTER(LEN=*), PARAMETER :: ModuleName='VEG3_SOW_LU_MOD' ! DrHook module
CONTAINS

SUBROUTINE veg3_sow_luc(dt_red, land_pts, veg_index_pts, veg_index, nnpft,     &
                        red_parms, veg_state, red_state)
! Description:
!   Adds external seeds to fill the current crop and pasture cover deficits.
! Method:
!   Predict baseline RED CAI changes using the actual limited dynamics, then
!   solve the two-group linear cover complementarity problem.
USE veg3_parm_mod, ONLY: red_parm_type
USE veg3_field_mod, ONLY: veg_state_type, red_state_type
USE veg3_red_dynamic_mod, ONLY: veg3_red_competition_shade,                    &
  veg3_red_predict_cai, veg3_germination_rate
USE veg3_area_based_disturbance_mod, ONLY: veg3_cover_response
USE jules_surface_types_mod, ONLY: c3_grass, c4_grass, c3_crop, c4_crop,       &
  c3_pasture, c4_pasture
USE jules_vegetation_mod, ONLY: l_landuse
IMPLICIT NONE
INTEGER, INTENT(IN) :: land_pts ! Number of land points
INTEGER, INTENT(IN) :: veg_index_pts ! Number of active vegetation points
INTEGER, INTENT(IN) :: nnpft ! Number of PFTs
INTEGER, INTENT(IN) :: veg_index(land_pts) ! Active vegetation point indices

REAL, INTENT(IN) :: dt_red ! Dynamics timestep [s]

TYPE(red_parm_type), INTENT(IN) :: red_parms ! RED parameters
TYPE(veg_state_type), INTENT(IN) :: veg_state ! PFT cover and grass carbon

TYPE(red_state_type), INTENT(IN OUT) :: red_state ! Seed state and sowing flux

INTEGER :: i ! Active vegetation point index
INTEGER :: l ! Land point index
INTEGER :: g ! Target managed group index
INTEGER :: h ! Sown managed group index
INTEGER :: slot ! C3 or C4 selection index
INTEGER :: pft ! Selected PFT index
INTEGER :: errorstatus ! Error reporting status
INTEGER :: io_status ! Internal message formatting status
INTEGER :: managed(2,2) ! Crop and pasture C3/C4 PFT indices
INTEGER :: selected(2) ! Selected PFT in each managed group

REAL :: shade(land_pts,nnpft) ! Seedling shading [1]
REAL :: dcai(nnpft,SIZE(red_state%mass_cohort,2)) ! Baseline CAI change [1]
REAL :: response(nnpft,nnpft,SIZE(red_state%mass_cohort,2)) ! dCover/dCAI [1]
REAL :: baseline(nnpft) ! Baseline cover increments [1]
REAL :: gap(2) ! Managed cover deficits [1]
REAL :: residual(2) ! Cover deficits after baseline changes [1]
REAL :: gain(2,2) ! Cover gain per unit sown number density [m2]
REAL :: seeds(2) ! Sown seed number density [m-2]
REAL :: grass_c3 ! Natural C3 grass carbon per PFT tile [kg C m-2]
REAL :: grass_c4 ! Natural C4 grass carbon per PFT tile [kg C m-2]
REAL :: germ ! Seed germination rate [s-1]
REAL :: theta ! Limited seed outflow timescale [s]
REAL :: factor ! Recruited crown area per sown seed [m2]
REAL(KIND=jprb) :: zhook_handle ! DrHook handle

LOGICAL :: active(2) ! Managed groups with a cover deficit
LOGICAL :: solved ! Nonnegative sowing solution found

CHARACTER(LEN=180) :: message ! Warning context
CHARACTER(LEN=180) :: io_message ! Message formatting error
CHARACTER(LEN=*), PARAMETER :: RoutineName='VEG3_SOW_LUC' ! DrHook routine

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in, zhook_handle)
red_state%luc_sow_c = 0.0
IF (l_landuse) THEN
  managed(:,1) = [c3_crop, c4_crop]
  managed(:,2) = [c3_pasture, c4_pasture]
  IF (dt_red <= 0.0 .OR. ANY(managed <= 0) .OR. ANY(managed > nnpft)) THEN
    errorstatus = 1
    CALL ereport(RoutineName, errorstatus,                                     &
      'Sowing requires a positive timestep and valid crop/pasture PFTs')
  END IF
  CALL veg3_red_competition_shade(land_pts,nnpft,red_parms,veg_state,shade)
  sowing_points: DO i = 1, veg_index_pts
    l = veg_index(i)
    gap(1) = MAX(0.0, veg_state%frac_agr(l)                                    &
      - SUM(veg_state%frac(l,managed(:,1))))
    gap(2) = MAX(0.0, veg_state%frac_pas(l)                                    &
      - SUM(veg_state%frac(l,managed(:,2))))
    active = gap > 0.0
    IF (.NOT. ANY(active)) CYCLE
    grass_c3 = 0.0
    grass_c4 = 0.0
    IF (c3_grass > 0 .AND. c3_grass <= nnpft) THEN
      IF (veg_state%frac(l,c3_grass) > 0.0)                                    &
        grass_c3 = veg_state%vegCpft(l,c3_grass)
    END IF
    IF (c4_grass > 0 .AND. c4_grass <= nnpft) THEN
      IF (veg_state%frac(l,c4_grass) > 0.0)                                    &
        grass_c4 = veg_state%vegCpft(l,c4_grass)
    END IF
    slot = 1
    IF (grass_c4 > grass_c3) slot = 2
    selected = managed(slot,:)
    CALL veg3_red_predict_cai(dt_red,l,red_parms,veg_state,red_state,          &
      shade(l,:),dcai)
    CALL veg3_cover_response(l,red_parms,veg_state,red_state,dcai,             &
      response,baseline)
    target_residuals: DO g = 1, 2
      residual(g) = gap(g) - SUM(baseline(managed(:,g)))
    END DO target_residuals
    gain = 0.0
    sown_groups: DO h = 1, 2
      IF (.NOT. active(h)) CYCLE
      pft = selected(h)
      germ = veg3_germination_rate(l,pft,red_parms,veg_state,shade(l,pft))
      theta = dt_red
      IF (germ + red_state%mort_seed(l,pft) > 0.0)                             &
        theta = MIN(theta, 1.0 / (germ + red_state%mort_seed(l,pft)))
      factor = red_state%crwn_area_mass(pft,1) * germ * theta
      target_gains: DO g = 1, 2
        gain(g,h) = SUM(response(managed(:,g),pft,1)) * factor
      END DO target_gains
    END DO sown_groups
    CALL solve_sowing(gain,residual,active,seeds,solved)
    IF (.NOT. solved) THEN
      WRITE(message,'(A,I0,A,2ES14.6)',IOSTAT=io_status,IOMSG=io_message)      &
        'Unmet sowing target: zero gain or singular response at point=',       &
        l, ', crop/pasture residual=', residual
      IF (io_status /= 0) THEN
        errorstatus = 1
        CALL ereport(RoutineName,errorstatus,io_message)
      END IF
      errorstatus = -1
      CALL ereport(RoutineName,errorstatus,message)
      CYCLE
    END IF
    seed_inputs: DO g = 1, 2
      pft = selected(g)
      red_state%seedNumDensity(l,pft) = red_state%seedNumDensity(l,pft)        &
        + seeds(g)
      red_state%luc_sow_c(l,pft) = red_parms%mass_seed(pft) * seeds(g) / dt_red
    END DO seed_inputs
  END DO sowing_points
END IF
IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out, zhook_handle)
END SUBROUTINE veg3_sow_luc

SUBROUTINE solve_sowing(gain, residual, active, seeds, solved)
! Description:
!   Enumerates the zero, single-positive and both-positive sowing cases.
! Method:
!   Test complementarity for each active set, retaining a nonnegative solution.
USE, INTRINSIC :: ieee_arithmetic, ONLY: IEEE_IS_FINITE
IMPLICIT NONE
REAL, INTENT(IN) :: gain(2,2) ! Cover gain coefficients [m2]
REAL, INTENT(IN) :: residual(2) ! Remaining target increments [1]

LOGICAL, INTENT(IN) :: active(2) ! Managed groups eligible for sowing

REAL, INTENT(OUT) :: seeds(2) ! Sown seed number density [m-2]

LOGICAL, INTENT(OUT) :: solved ! Feasible nonnegative solution found

INTEGER :: g ! Single-positive managed group index

REAL(KIND=jprb) :: candidate(2) ! Candidate sown density [m-2]
REAL(KIND=jprb) :: det ! Gain determinant [m4]
REAL(KIND=jprb) :: det_scale ! Determinant comparison scale [m4]
REAL(KIND=jprb) :: tol ! Cover tolerance [1]
REAL(KIND=jprb) :: rhs(2) ! Remaining target cover increments [1]
REAL(KIND=jprb) :: matrix(2,2) ! Cover gain coefficients [m2]
REAL(KIND=jprb) :: zhook_handle ! DrHook handle

CHARACTER(LEN=*), PARAMETER :: RoutineName='SOLVE_SOWING' ! DrHook routine

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in, zhook_handle)
seeds = 0.0
candidate = 0.0
matrix = REAL(gain,KIND=jprb)
rhs = REAL(residual,KIND=jprb)
tol = tolerance_factor * EPSILON(1.0) * MAX(MAXVAL(ABS(residual)),TINY(1.0))
solved = ALL(.NOT. active .OR. residual <= tol)
single_positive: DO g = 1, 2
  IF (solved) EXIT single_positive
  IF (.NOT. active(g) .OR. gain(g,g) <= 0.0) CYCLE
  candidate = 0.0
  candidate(g) = MAX(0.0_jprb,rhs(g) / matrix(g,g))
  solved = ALL(.NOT. active .OR. MATMUL(matrix,candidate) >= rhs - tol)
END DO single_positive
IF (.NOT. solved .AND. ALL(active)) THEN
  det_scale = MAX(ABS(matrix(1,1)*matrix(2,2)),ABS(matrix(1,2)*matrix(2,1)))
  det = matrix(1,1)*matrix(2,2) - matrix(1,2)*matrix(2,1)
  IF (det > tolerance_factor * EPSILON(1.0) * det_scale .AND.                  &
      gain(1,1) > 0.0 .AND. gain(2,2) > 0.0) THEN
    candidate(1) = (matrix(2,2)*rhs(1) - matrix(1,2)*rhs(2)) / det
    candidate(2) = (matrix(1,1)*rhs(2) - matrix(2,1)*rhs(1)) / det
    solved = ALL(candidate >= 0.0) .AND.                                       &
      ALL(MATMUL(matrix,candidate) >= rhs - tol)
  END IF
END IF
solved = solved .AND. ALL(IEEE_IS_FINITE(candidate)) .AND.                     &
  ALL(candidate <= REAL(HUGE(1.0),KIND=jprb))
IF (solved) seeds = REAL(candidate)
IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out, zhook_handle)
END SUBROUTINE solve_sowing
END MODULE veg3_sow_lu_mod
