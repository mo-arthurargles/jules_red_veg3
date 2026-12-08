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
!   Diagnoses RED fire mortality from INFERNO burnt area.
MODULE veg3_fire_mod
USE parkind1, ONLY: jprb, jpim
USE yomhook, ONLY: lhook, dr_hook
IMPLICIT NONE
PRIVATE
PUBLIC :: veg3_mort_fire
INTEGER(KIND=jpim), PARAMETER :: zhook_in = 0 ! DrHook entry
INTEGER(KIND=jpim), PARAMETER :: zhook_out = 1 ! DrHook exit
CHARACTER(LEN=*), PARAMETER :: ModuleName='VEG3_FIRE_MOD' ! DrHook module
CONTAINS

SUBROUTINE veg3_mort_fire(dt_red, veg_index_pts, veg_index, land_pts,          &
                          red_parms, veg_state, red_state)
! Description:
!   Converts INFERNO's accumulated burnt fraction of each PFT's own area,
!   already weighted by fire_mort, into fire mortality.
! Method:
!   Each PFT's burnt cover is a separate group target in the shared
!   area-based disturbance diagnosis, coupled through the closed-canopy
!   cover response. A zero baseline makes the loss relative to the no-fire
!   trajectory, which includes any LUC mortality already in red_state%mort.
USE veg3_parm_mod, ONLY: red_parm_type
USE veg3_field_mod, ONLY: veg_state_type, red_state_type
USE veg3_area_based_disturbance_mod, ONLY: veg3_cover_response,                &
  veg3_diagnose_group_mortality
USE jules_vegetation_mod, ONLY: l_inferno, l_trif_fire
IMPLICIT NONE
INTEGER, INTENT(IN) :: land_pts ! Number of land points
INTEGER, INTENT(IN) :: veg_index_pts ! Number of active vegetation points
INTEGER, INTENT(IN) :: veg_index(land_pts) ! Active vegetation point indices

REAL, INTENT(IN) :: dt_red ! Dynamics timestep [s]

TYPE(red_parm_type), INTENT(IN) :: red_parms ! RED parameters
TYPE(veg_state_type), INTENT(IN) :: veg_state ! PFT cover and burnt fraction

TYPE(red_state_type), INTENT(IN OUT) :: red_state ! Fire mortality [s-1]

INTEGER :: i ! Active vegetation point index
INTEGER :: l ! Land point index
INTEGER :: n ! PFT index
INTEGER :: k ! Mass class index
INTEGER :: nnpft ! Number of PFTs
INTEGER :: group(SIZE(red_state%mass_cohort,1)) ! One fire group per PFT

REAL :: dcai(SIZE(red_state%mass_cohort,1),SIZE(red_state%mass_cohort,2))
                          ! Unused CAI increment for the zero baseline [1]
REAL :: response(SIZE(red_state%mass_cohort,1),SIZE(red_state%mass_cohort,1),  &
                 SIZE(red_state%mass_cohort,2))
                          ! Cover derivative with respect to cohort CAI [1]
REAL :: jacobian(SIZE(red_state%mass_cohort,1),SIZE(red_state%mass_cohort,1))
                          ! Mortality response J [1]
REAL :: baseline(SIZE(red_state%mass_cohort,1)) ! Unused cover increment [1]
REAL :: loss(SIZE(red_state%mass_cohort,1)) ! Burnt PFT cover target [1]
REAL :: mortality(SIZE(red_state%mass_cohort,1)) ! PFT fire mortality [s-1]
REAL(KIND=jprb) :: zhook_handle ! DrHook handle

CHARACTER(LEN=*), PARAMETER :: RoutineName='VEG3_MORT_FIRE' ! DrHook routine

IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_in, zhook_handle)
red_state%mort_fire = 0.0
IF (l_inferno .AND. l_trif_fire) THEN
  nnpft = SIZE(red_state%mass_cohort,1)
  group = [(n, n = 1, nnpft)]
  dcai = 0.0
  burnt_points: DO i = 1, veg_index_pts
    l = veg_index(i)
    loss = veg_state%frac(l,1:nnpft)                                           &
      * MIN(1.0, MAX(0.0, veg_state%g_burn_pft_acc(l,1:nnpft)))
    IF (.NOT. ANY(loss > 0.0)) CYCLE
    CALL veg3_cover_response(l,red_parms,veg_state,red_state,dcai,             &
      response,baseline)
    jacobian = 0.0
    response_pfts: DO n = 1, nnpft
      response_classes: DO k = 1, red_parms%mclass(n)
        jacobian(:,n) = jacobian(:,n) + response(:,n,k)                        &
          * red_state%CAI_mass(l,n,k)
      END DO response_classes
    END DO response_pfts
    CALL veg3_diagnose_group_mortality(dt_red,l,'Fire',group,loss,jacobian,    &
      SPREAD(0.0,1,nnpft),mortality)
    red_state%mort_fire(l,:) = mortality
  END DO burnt_points
END IF
IF (lhook) CALL dr_hook(ModuleName//':'//RoutineName, zhook_out, zhook_handle)
END SUBROUTINE veg3_mort_fire
END MODULE veg3_fire_mod
