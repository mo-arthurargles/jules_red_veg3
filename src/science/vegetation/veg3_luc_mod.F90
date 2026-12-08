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
!   Diagnoses net land-use mortality; sowing is in veg3_sow_lu_mod.
MODULE veg3_luc_mod
USE parkind1, ONLY: jprb, jpim
USE yomhook, ONLY: lhook, dr_hook
USE ereport_mod, ONLY: ereport
IMPLICIT NONE
PRIVATE
PUBLIC :: veg3_mort_luc_net
REAL, PARAMETER :: tolerance_factor = 32.0 ! Round-off safety factor [1]
INTEGER(KIND=jpim), PARAMETER :: zhook_in = 0 ! DrHook entry
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1 ! DrHook exit
CHARACTER(LEN=*), PARAMETER :: ModuleName='VEG3_LUC_MOD' ! DrHook module
CONTAINS

SUBROUTINE veg3_mort_luc_net(dt_red, veg_index_pts, veg_index, land_pts,       &
                             red_parms, veg_state, red_state, mort_luc)
! Description:
!   Clears managed contractions, including abandonment, and natural cover
!   needed for net managed expansion after using bare soil.
! Method:
!   Diagnose coupled crop, pasture and natural cover losses using the shared
!   area response; mortality is uniform within each managed or natural group.
USE veg3_parm_mod, ONLY: red_parm_type
USE veg3_field_mod, ONLY: veg_state_type, red_state_type
USE veg3_red_dynamic_mod, ONLY: veg3_red_competition_shade,                    &
  veg3_red_predict_cai, veg3_germination_rate
USE veg3_area_based_disturbance_mod, ONLY: veg3_cover_response
USE jules_surface_types_mod, ONLY: c3_crop, c4_crop, c3_pasture, c4_pasture,   &
  soil
USE jules_vegetation_mod, ONLY: l_landuse
IMPLICIT NONE
INTEGER, INTENT(IN) :: land_pts ! Number of land points
INTEGER, INTENT(IN) :: veg_index_pts ! Number of active vegetation points
INTEGER, INTENT(IN) :: veg_index(land_pts) ! Active vegetation point indices

REAL, INTENT(IN) :: dt_red ! Dynamics timestep [s]

TYPE(red_parm_type), INTENT(IN) :: red_parms ! RED parameters
TYPE(veg_state_type), INTENT(IN) :: veg_state ! Current and prescribed cover

TYPE(red_state_type), INTENT(IN OUT) :: red_state ! Seed disturbance rates

REAL, INTENT(OUT) :: mort_luc(:,:,:) ! LUC cohort mortality [s-1]

INTEGER :: i ! Active vegetation point index
INTEGER :: l ! Land point index
INTEGER :: n ! PFT index
INTEGER :: k ! Mass class index
INTEGER :: nnpft ! Number of PFTs
INTEGER :: errorstatus ! Error reporting status
INTEGER :: group(SIZE(mort_luc,2)) ! Crop, pasture or natural group per PFT

REAL :: shade(land_pts,SIZE(mort_luc,2)) ! Seedling shading [1]
REAL :: dcai(SIZE(mort_luc,2),SIZE(mort_luc,3)) ! Baseline CAI change [1]
REAL :: response(SIZE(mort_luc,2),SIZE(mort_luc,2),SIZE(mort_luc,3))
                          ! Cover derivative with respect to cohort CAI [1]
REAL :: jacobian(SIZE(mort_luc,2),SIZE(mort_luc,2)) ! Mortality response J [1]
REAL :: baseline(SIZE(mort_luc,2)) ! Baseline cover increments [1]
REAL :: loss(3) ! Crop, pasture and natural cover loss targets [1]
REAL :: dc ! Prescribed crop cover change [1]
REAL :: dp ! Prescribed pasture cover change [1]
REAL :: mortality(SIZE(mort_luc,2)) ! Diagnosed PFT LUC mortality [s-1]
REAL :: outflow_rate ! Combined old-cohort outflow rate [s-1]
REAL :: germination ! Seed germination rate [s-1]
REAL(KIND=jprb) :: zhook_handle ! DrHook handle

CHARACTER(LEN=*), PARAMETER :: RoutineName='VEG3_MORT_LUC_NET' ! DrHook routine

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in, zhook_handle)
mort_luc = 0.0
red_state%mort_seed_dstrb = 0.0
IF (l_landuse) THEN
  nnpft = SIZE(mort_luc,2)
  IF (dt_red <= 0.0 .OR. MIN(c3_crop,c4_crop,c3_pasture,c4_pasture) <= 0       &
      .OR. MAX(c3_crop,c4_crop,c3_pasture,c4_pasture) > nnpft) THEN
    errorstatus = 1
    CALL ereport(RoutineName,errorstatus,                                      &
      'LUC requires a positive timestep and valid crop/pasture PFTs')
  END IF
  group = 3
  group([c3_crop,c4_crop]) = 1
  group([c3_pasture,c4_pasture]) = 2
  CALL veg3_red_competition_shade(land_pts,nnpft,red_parms,veg_state,shade)
  disturbed_points: DO i = 1, veg_index_pts
    l = veg_index(i)
    dc = veg_state%frac_agr(l) - veg_state%frac_agr_prev(l)
    dp = veg_state%frac_pas(l) - veg_state%frac_pas_prev(l)
    loss = [MAX(0.0,-dc), MAX(0.0,-dp),                                        &
      MAX(0.0,dc + dp - veg_state%frac(l,soil))]
    IF (.NOT. ANY(loss > 0.0)) CYCLE
    CALL veg3_red_predict_cai(dt_red,l,red_parms,veg_state,red_state,          &
      shade(l,:),dcai)
    CALL veg3_cover_response(l,red_parms,veg_state,red_state,dcai,             &
      response,baseline)
    jacobian = 0.0
    response_pfts: DO n = 1, nnpft
      response_classes: DO k = 1, red_parms%mclass(n)
        jacobian(:,n) = jacobian(:,n) + response(:,n,k)                        &
          * red_state%CAI_mass(l,n,k)
      END DO response_classes
    END DO response_pfts
    CALL diagnose_groups(dt_red,l,group,loss,jacobian,baseline,mortality)
    disturbed_pfts: DO n = 1, nnpft
      mort_luc(l,n,1:red_parms%mclass(n)) = mortality(n)
      red_state%mort_seed_dstrb(l,n) = mortality(n)
      IF (mortality(n) <= 0.0) CYCLE
      germination = veg3_germination_rate(l,n,red_parms,veg_state,shade(l,n))
      IF (red_state%seedNumDensity(l,n) > 0.0 .AND. germination > 0.0          &
          .AND. (germination + red_state%mort_seed(l,n) + mortality(n))        &
          * dt_red > 1.0) THEN
        CALL report_limiter(l,n)
      END IF
      disturbed_classes: DO k = 1, red_parms%mclass(n)
        IF (red_state%plantNumDensity(l,n,k) <= 0.0) CYCLE
        outflow_rate = red_state%mort(l,n,k) + mortality(n)
        IF (k < red_parms%mclass(n) .OR. group(n) == 1)                        &
          outflow_rate = outflow_rate + MAX(0.0,red_state%g_mass(l,n,k))       &
            / red_state%dmass_mass(n,k)
        IF (k > 1) outflow_rate = outflow_rate                                 &
          + MAX(0.0,-red_state%g_mass(l,n,k)) / red_state%dmass_mass(n,k-1)
        IF (outflow_rate * dt_red <= 1.0) CYCLE
        CALL report_limiter(l,n,k)
        EXIT disturbed_classes
      END DO disturbed_classes
    END DO disturbed_pfts
  END DO disturbed_points
END IF
IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out, zhook_handle)
END SUBROUTINE veg3_mort_luc_net

SUBROUTINE diagnose_groups(dt, point, group, loss, response, baseline, rate)
! Description:
!   Accounts for cover unmasked in other groups by each group's clearance.
! Method:
!   Iterate the capped linear diagnoses to a fixed point; report residual
!   target errors and a failure to converge rather than hiding unmet losses.
USE veg3_area_based_disturbance_mod, ONLY: veg3_area_based_disturbance
IMPLICIT NONE
INTEGER, INTENT(IN) :: point ! Land point index
INTEGER, INTENT(IN) :: group(:) ! Crop, pasture or natural group per PFT

REAL, INTENT(IN) :: dt ! Dynamics timestep [s]
REAL, INTENT(IN) :: loss(3) ! Target group cover losses [1]
REAL, INTENT(IN) :: response(:,:) ! PFT mortality response J [1]
REAL, INTENT(IN) :: baseline(:) ! No-LUC cover increment [1]

REAL, INTENT(OUT) :: rate(SIZE(group)) ! LUC PFT mortality [s-1]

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
CHARACTER(LEN=*), PARAMETER :: RoutineName='DIAGNOSE_GROUPS' ! DrHook routine

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in, zhook_handle)
rate = 0.0
tol = tolerance_factor * EPSILON(1.0)
coupled_iterations: DO iteration = 1, max_iterations
  old = rate
  clearance_groups: DO g = 1, 3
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
    'Coupled LUC diagnosis did not converge at point=',                        &
    point
  IF (io_status /= 0) THEN
    errorstatus = 1
    CALL ereport(RoutineName,errorstatus,io_message)
  END IF
  errorstatus = -1
  CALL ereport(RoutineName,errorstatus,message)
END IF
increment = baseline - dt * MATMUL(response,rate)
DO g = 1, 3
  IF (loss(g) <= 0.0) CYCLE
  mismatch = loss(g) + SUM(increment,mask=group == g)
  IF (ABS(mismatch) <= tol) CYCLE
  WRITE(message,'(A,I0,A,I0,A,ES14.6)',IOSTAT=io_status,IOMSG=io_message)      &
    'LUC linear clearance shortfall (negative is excess) at point=',           &
    point, ', group=', g, ', area=', mismatch
  IF (io_status /= 0) THEN
    errorstatus = 1
    CALL ereport(RoutineName,errorstatus,io_message)
  END IF
  errorstatus = -1
  CALL ereport(RoutineName,errorstatus,message)
END DO
IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out, zhook_handle)
END SUBROUTINE diagnose_groups

SUBROUTINE report_limiter(point, pft, cohort)
! Description:
!   Reports an outflow limiter invalidating the linear LUC diagnosis.
IMPLICIT NONE
INTEGER, INTENT(IN) :: point ! Land point index
INTEGER, INTENT(IN) :: pft ! PFT index
INTEGER, INTENT(IN), OPTIONAL :: cohort ! Affected cohort; absent for seeds

INTEGER :: errorstatus ! Error reporting status
INTEGER :: io_status ! Internal message formatting status

REAL(KIND=jprb) :: zhook_handle ! DrHook handle

CHARACTER(LEN=180) :: message ! Warning context
CHARACTER(LEN=180) :: io_message ! Message formatting error
CHARACTER(LEN=*), PARAMETER :: RoutineName='REPORT_LIMITER' ! DrHook routine

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in, zhook_handle)
IF (PRESENT(cohort)) THEN
  WRITE(message,'(A,I0,A,I0,A,I0)',IOSTAT=io_status,IOMSG=io_message)          &
    'LUC linear diagnosis invalidated by cohort outflow limiter: point=',      &
    point, ', PFT=', pft, ', class=', cohort
ELSE
  WRITE(message,'(A,I0,A,I0)',IOSTAT=io_status,IOMSG=io_message)               &
    'LUC seed outflow limiter changes baseline recruitment: point=',           &
    point, ', PFT=', pft
END IF
IF (io_status /= 0) THEN
  errorstatus = 1
  CALL ereport(RoutineName,errorstatus,io_message)
END IF
errorstatus = -1
CALL ereport('VEG3_MORT_LUC_NET',errorstatus,message)
IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out, zhook_handle)
END SUBROUTINE report_limiter
END MODULE veg3_luc_mod
