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
!   Shared closed-canopy sensitivities and ranked area-loss mortality diagnosis.
MODULE veg3_area_based_disturbance_mod
USE parkind1, ONLY: jprb, jpim
USE yomhook, ONLY: lhook, dr_hook
USE ereport_mod, ONLY: ereport
IMPLICIT NONE
PRIVATE
PUBLIC :: veg3_area_based_disturbance, veg3_cover_response,                    &
          veg3_diagnose_group_mortality
REAL, PARAMETER :: tolerance_factor = 32.0 ! Round-off safety factor [1]
INTEGER(KIND=jpim), PARAMETER :: zhook_in = 0 ! DrHook entry
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1 ! DrHook exit
CHARACTER(LEN=*), PARAMETER :: ModuleName='VEG3_AREA_BASED_DISTURBANCE_MOD'
                              ! DrHook module name
CONTAINS

SUBROUTINE veg3_cover_response(point, parms, veg, state, dcai, response,       &
                               baseline)
! Description:
!   Diagnoses cover derivatives with respect to every cohort CAI at fixed
!   excluded area, and the no-new-sowing cover increment.
! Method:
!   A reverse height pass accumulates cover below each cohort; multiplying
!   the resulting derivatives by cohort CAI increments gives the baseline.
USE veg3_parm_mod, ONLY: red_parm_type
USE veg3_field_mod, ONLY: veg_state_type, red_state_type
IMPLICIT NONE
INTEGER, INTENT(IN) :: point ! Land point index

REAL, INTENT(IN) :: dcai(:,:) ! Baseline CAI increment [1]

TYPE(red_parm_type), INTENT(IN) :: parms ! Canopy attenuation parameters
TYPE(veg_state_type), INTENT(IN) :: veg ! Non-vegetation cover
TYPE(red_state_type), INTENT(IN) :: state ! Height-ordered cohort cover

REAL, INTENT(OUT) :: response(SIZE(dcai,1),SIZE(dcai,1),SIZE(dcai,2))
                            ! PFT cover derivative with respect to CAI [1]
REAL, INTENT(OUT) :: baseline(SIZE(dcai,1)) ! Baseline cover increment [1]
INTEGER :: p ! Height-order position
INTEGER :: n ! PFT index
INTEGER :: k ! Mass class index
INTEGER :: nvalid ! Number of valid height-order entries

REAL :: scaled_cai ! Cumulative scaled CAI [1]
REAL :: gap(SIZE(state%order_pft_desc)) ! Remaining area after cohort [1]
REAL :: below(SIZE(dcai,1)) ! PFT cover below the current cohort [1]
REAL(KIND=jprb) :: zhook_handle ! DrHook handle

CHARACTER(LEN=*), PARAMETER :: RoutineName='VEG3_COVER_RESPONSE'
                              ! DrHook routine name

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in, zhook_handle)
response = 0.0
baseline = 0.0
below = 0.0
scaled_cai = 0.0
nvalid = 0
descending_cohorts: DO p = 1, SIZE(state%order_pft_desc)
  n = state%order_pft_desc(p)
  IF (n == 0) EXIT descending_cohorts
  k = state%order_mclass_desc(p)
  nvalid = p
  scaled_cai = scaled_cai + parms%k_cai(n) * state%CAI_mass(point,n,k)
  gap(p) = (1.0 - veg%frac_tile_excl(point)) * EXP(-scaled_cai)
END DO descending_cohorts
DO p = nvalid, 1, -1
  n = state%order_pft_desc(p)
  k = state%order_mclass_desc(p)
  response(:,n,k) = -parms%k_cai(n) * below
  response(n,n,k) = response(n,n,k) + parms%k_cai(n) * gap(p)
  baseline = baseline + response(:,n,k) * dcai(n,k)
  below(n) = below(n) + state%frac_mass(point,n,k)
END DO
IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out, zhook_handle)
END SUBROUTINE veg3_cover_response

SUBROUTINE veg3_area_based_disturbance(dt, area_loss, response, baseline,      &
                                       priority, weight, mortality, shortfall)
! Description:
!   Converts an area loss into per-PFT mortality for LUC or other disturbance.
! Method:
!   Apply the linear cover constraint to positive-rank PFTs, processing ranks
!   in ascending order with weighted rates capped at one per timestep.
USE, INTRINSIC :: ieee_arithmetic, ONLY: IEEE_IS_FINITE
IMPLICIT NONE
INTEGER, INTENT(IN) :: priority(:) ! Zero excludes a PFT from disturbance

REAL, INTENT(IN) :: dt ! Dynamics timestep [s]
REAL, INTENT(IN) :: area_loss ! Target loss of disturbed PFT cover [1]
REAL, INTENT(IN) :: response(:,:) ! Cover-loss sensitivity J [1]
REAL, INTENT(IN) :: baseline(:) ! No-disturbance cover increment [1]
REAL, INTENT(IN) :: weight(:) ! Relative within-rank mortality weights [1]
REAL, INTENT(OUT) :: mortality(SIZE(priority)) ! PFT disturbance rate [s-1]
REAL, INTENT(OUT) :: shortfall ! Unmet loss; negative means excess loss [1]
INTEGER :: r ! Current disturbance priority rank
INTEGER :: next_rank ! Next nonempty priority rank
INTEGER :: n ! PFT index
INTEGER :: errorstatus ! Error reporting status
INTEGER :: io_status ! Internal message formatting status

REAL :: coeff(SIZE(priority)) ! Net disturbed-cover loss sensitivity [1]
REAL :: residual ! Remaining disturbed-cover loss rate [s-1]
REAL :: rate_cap ! Maximum common mortality rate within rank [s-1]
REAL :: rank_rate ! Diagnosed common mortality rate within rank [s-1]
REAL :: effectiveness ! Weighted rank cover response [1]
REAL(KIND=jprb) :: zhook_handle ! DrHook handle

CHARACTER(LEN=180) :: message ! Error context
CHARACTER(LEN=180) :: io_message ! Message formatting error
CHARACTER(LEN=*), PARAMETER :: RoutineName='VEG3_AREA_BASED_DISTURBANCE'
                              ! DrHook routine name

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in, zhook_handle)
errorstatus = 0
IF (.NOT. IEEE_IS_FINITE(dt) .OR. .NOT. IEEE_IS_FINITE(area_loss)) THEN
  errorstatus = 1
ELSE IF (dt <= 0.0 .OR. area_loss < 0.0 .OR. ANY(priority < 0)) THEN
  errorstatus = 1
ELSE IF (SIZE(response,1) /= SIZE(priority) .OR.                               &
         SIZE(response,2) /= SIZE(priority) .OR.                               &
         SIZE(baseline) /= SIZE(priority) .OR.                                 &
         SIZE(weight) /= SIZE(priority)) THEN
  errorstatus = 1
ELSE IF (.NOT. ALL(IEEE_IS_FINITE(response)) .OR.                              &
         .NOT. ALL(IEEE_IS_FINITE(baseline)) .OR.                              &
         .NOT. ALL(IEEE_IS_FINITE(weight))) THEN
  errorstatus = 1
ELSE IF (ANY(weight <= 0.0 .AND. priority > 0)) THEN
  errorstatus = 1
END IF
IF (errorstatus > 0) THEN
  WRITE(message,'(A,ES14.6,A,ES14.6,A,I0)',                                    &
    IOSTAT=io_status,IOMSG=io_message)                                         &
    'Invalid area diagnosis inputs: dt=',dt,', area_loss=',area_loss,          &
    ', PFT count=',SIZE(priority)
  IF (io_status /= 0) CALL ereport(RoutineName,errorstatus,io_message)
  errorstatus = 1
  CALL ereport(RoutineName,errorstatus,message)
END IF

mortality = 0.0
coeff = 0.0
DO n = 1, SIZE(priority)
  coeff(n) = SUM(response(:,n), mask=priority > 0)
  IF (priority(n) > 0 .AND. coeff(n) < -tolerance_factor * EPSILON(1.0)        &
      * MAXVAL(ABS(response(:,n)))) THEN
    WRITE(message,'(A,I0,A,ES14.6)',IOSTAT=io_status,IOMSG=io_message)         &
      'Negative disturbed-cover response for PFT=',n,', coefficient=',         &
      coeff(n)
    errorstatus = 1
    IF (io_status /= 0) CALL ereport(RoutineName,errorstatus,io_message)
    errorstatus = 1
    CALL ereport(RoutineName,errorstatus,message)
  END IF
  coeff(n) = MAX(0.0,coeff(n))
END DO
residual = (area_loss + SUM(baseline, mask=priority > 0)) / dt
shortfall = MIN(0.0, residual * dt)
residual = MAX(0.0, residual)
r = 0
DO WHILE (ANY(priority > r) .AND. residual > 0.0)
  next_rank = MINVAL(priority, mask=priority > r)
  r = next_rank
  effectiveness = SUM(weight * coeff, mask=priority == r)
  IF (effectiveness <= 0.0) CYCLE
  rate_cap = 1.0 / (dt * MAXVAL(weight, mask=priority == r))
  rank_rate = MIN(residual / effectiveness, rate_cap)
  WHERE (priority == r) mortality = weight * rank_rate
  residual = MAX(0.0, residual - effectiveness * rank_rate)
END DO
shortfall = shortfall + dt * residual
IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out, zhook_handle)
END SUBROUTINE veg3_area_based_disturbance

SUBROUTINE veg3_diagnose_group_mortality(dt, point, label, group, loss,        &
                                         response, baseline, rate)
! Description:
!   Diagnoses group-uniform disturbance mortality from group cover losses,
!   accounting for cover unmasked in other groups by each group's loss.
! Method:
!   Iterate the capped linear diagnoses to a fixed point; report residual
!   target errors and a failure to converge rather than hiding unmet losses.
IMPLICIT NONE
INTEGER, INTENT(IN) :: point ! Land point index
INTEGER, INTENT(IN) :: group(:) ! Disturbance group per PFT; zero excludes

REAL, INTENT(IN) :: dt ! Dynamics timestep [s]
REAL, INTENT(IN) :: loss(:) ! Target cover loss per group [1]
REAL, INTENT(IN) :: response(:,:) ! PFT mortality response J [1]
REAL, INTENT(IN) :: baseline(:) ! No-disturbance cover increment [1]

REAL, INTENT(OUT) :: rate(SIZE(group)) ! Disturbance PFT mortality [s-1]

CHARACTER(LEN=*), INTENT(IN) :: label ! Disturbance name for messages

INTEGER :: iteration ! Fixed-point iteration index
INTEGER :: g ! Disturbed group index
INTEGER :: errorstatus ! Error reporting status
INTEGER :: io_status ! Internal message formatting status
INTEGER :: priority(SIZE(group)) ! Selected group priority per PFT
INTEGER, PARAMETER :: max_iterations = 64 ! Fixed-point iteration limit

REAL :: old(SIZE(group)) ! Previous iteration mortality rates [s-1]
REAL :: other(SIZE(group)) ! Other-group mortality rates [s-1]
REAL :: proposed(SIZE(group)) ! Diagnosed group mortality rates [s-1]
REAL :: increment(SIZE(group)) ! Predicted PFT cover increments [1]
REAL :: shortfall ! Unmet group cover loss [1]
REAL :: mismatch ! Group target residual [1]
REAL :: tol ! Cover convergence tolerance [1]
REAL(KIND=jprb) :: zhook_handle ! DrHook handle

CHARACTER(LEN=180) :: message ! Warning context
CHARACTER(LEN=180) :: io_message ! Message formatting error
CHARACTER(LEN=*), PARAMETER :: RoutineName='VEG3_DIAGNOSE_GROUP_MORTALITY'
                              ! DrHook routine name

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in, zhook_handle)
rate = 0.0
tol = tolerance_factor * EPSILON(1.0)
coupled_iterations: DO iteration = 1, max_iterations
  old = rate
  clearance_groups: DO g = 1, SIZE(loss)
    IF (loss(g) <= 0.0) CYCLE
    priority = 0
    WHERE (group == g) priority = 1
    other = rate
    WHERE (group == g) other = 0.0
    increment = baseline - dt * MATMUL(response,other)
    CALL veg3_area_based_disturbance(dt,loss(g),response,increment,priority,   &
      SPREAD(1.0,1,SIZE(group)),proposed,shortfall)
    WHERE (group == g) rate = proposed
  END DO clearance_groups
  IF (MAXVAL(ABS(rate - old)) * dt <= tol) EXIT coupled_iterations
END DO coupled_iterations
IF (iteration > max_iterations) THEN
  WRITE(message,'(A,I0)',IOSTAT=io_status,IOMSG=io_message)                    &
    'Coupled '//label//' diagnosis did not converge at point=',                &
    point
  IF (io_status /= 0) THEN
    errorstatus = 1
    CALL ereport(RoutineName,errorstatus,io_message)
  END IF
  errorstatus = -1
  CALL ereport(RoutineName,errorstatus,message)
END IF
increment = baseline - dt * MATMUL(response,rate)
DO g = 1, SIZE(loss)
  IF (loss(g) <= 0.0) CYCLE
  mismatch = loss(g) + SUM(increment,mask=group == g)
  IF (ABS(mismatch) <= tol) CYCLE
  WRITE(message,'(A,I0,A,I0,A,ES14.6)',IOSTAT=io_status,IOMSG=io_message)      &
    label//' linear clearance shortfall (negative is excess) at point=',       &
    point, ', group=', g, ', area=', mismatch
  IF (io_status /= 0) THEN
    errorstatus = 1
    CALL ereport(RoutineName,errorstatus,io_message)
  END IF
  errorstatus = -1
  CALL ereport(RoutineName,errorstatus,message)
END DO
IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out, zhook_handle)
END SUBROUTINE veg3_diagnose_group_mortality
END MODULE veg3_area_based_disturbance_mod
