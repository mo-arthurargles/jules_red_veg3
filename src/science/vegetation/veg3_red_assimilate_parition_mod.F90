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

MODULE veg3_red_assimilate_parition_mod

IMPLICIT NONE

PRIVATE
PUBLIC :: veg3_red_assimilate_partition

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName=                            &
  'VEG3_RED_ASSIMILATE_PARITION_MOD'

CONTAINS

!-----------------------------------------------------------------------------
SUBROUTINE veg3_red_assimilate_partition(                                      &
                !IN Control vars
                land_pts,nnpft,                                                &
                !IN red_parms
                red_parms,                                                     &
                !IN fields
                npp_dr,frac,                                                   &
                !INOUT state
                red_state                                                      &
                )

! Description:
!   Partitions each PFT's gridbox assimilate across its mass classes, ahead
!   of veg3_red_dynamic, as a single growth stream for the whole population.
!
! Method:
!   The per-plant NPP (npp_mass) is diagnosed from the intra-PFT group only,
!   whose crowns set the surface coupling (npp_dr on the exposed fraction),
!   shared by metabolic (phi_g) scaling. The same per-plant NPP and local
!   litterfall (litter_mass, from veg3_litter) are then applied to every
!   plant, including those overlapped by other PFTs (inter-PFT group), so
!   the whole-population NPP exceeds the surface NPP by the inter-PFT
!   contribution. Recruitment P_s = alpha*MAX(0,P_a) is debited from all
!   plants by phi_g. A deficit in the lowest class cannot shrink, so
!   becomes starvation mortality.

!Only get the data structures - the data comes through the calling tree
USE veg3_parm_mod,  ONLY: red_parm_type
USE veg3_field_mod, ONLY: red_state_type

IMPLICIT NONE

!-----------------------------------------------------------------------------
! Objects with INTENT IN OUT
!-----------------------------------------------------------------------------
TYPE(red_state_type)  :: red_state
TYPE(red_parm_type)   :: red_parms

!----------------------------------------------------------------------------
! Integers with INTENT IN
!----------------------------------------------------------------------------
INTEGER, INTENT(IN) :: land_pts,nnpft

!----------------------------------------------------------------------------
! Reals with INTENT IN
!----------------------------------------------------------------------------
REAL, INTENT(IN)   ::                                                          &
npp_dr(land_pts,nnpft),                                                        &
              !  Mean NPP driving vegetation, per top-down tile area.
              !  [kg C m-2 s-1]
frac(land_pts,nnpft)
              !  Exposed top-down PFT fraction. [-]

!-----------------------------------------------------------------------------
!Local Vars
!-----------------------------------------------------------------------------
INTEGER                :: l,n,k,mclass

REAL                   ::                                                      &
npp_gb_intra,                                                                  &
              !  Surface-coupled NPP of the intra-PFT group per gridbox area.
              !  [kg C m-2 s-1]
npp_gb,                                                                        &
              !  NPP of the whole population per gridbox area.
              !  [kg C m-2 s-1]
litter_gb,                                                                     &
              !  Local litterfall of the whole population per gridbox area.
              !  [kg C m-2 s-1]
w_intra_sum,                                                                   &
              !  Intra-group number density weighted by the metabolic
              !  growth scaling. [m-2]
w_sum
              !  Whole-population number density weighted by the metabolic
              !  growth scaling. [m-2]

!End of headers

red_state%P_a(:,:)               = 0.0
red_state%G_struct(:,:)          = 0.0
red_state%P_s(:,:)               = 0.0
red_state%npp_mass(:,:,:)        = 0.0
red_state%g_mass(:,:,:)          = 0.0
red_state%mort_starv(:,:,:)      = 0.0

DO l = 1,land_pts
  DO n = 1,nnpft
    mclass = red_parms%mclass(n)

    w_intra_sum = 0.0
    w_sum       = 0.0
    litter_gb   = 0.0
    DO k = 1, mclass
      w_intra_sum = w_intra_sum + red_state%plantNumDensity_intra(l,n,k)       &
                    * red_state%g_mass_scale(n,k)
      w_sum = w_sum + red_state%plantNumDensity(l,n,k)                         &
              * red_state%g_mass_scale(n,k)
      litter_gb = litter_gb + red_state%plantNumDensity(l,n,k)                 &
                  * red_state%litter_mass(l,n,k)
    END DO

    ! A positive exposed fraction implies a non-empty intra group, so no NPP
    ! is lost by this guard.
    npp_gb_intra = 0.0
    npp_gb       = 0.0
    IF (w_intra_sum > 0.0) THEN
      npp_gb_intra = npp_dr(l,n) * frac(l,n)
      npp_gb       = npp_gb_intra * w_sum / w_intra_sum
      DO k = 1, mclass
        red_state%npp_mass(l,n,k) = npp_gb_intra * red_state%g_mass_scale(n,k) &
                                    / w_intra_sum
      END DO
    ELSE
      ! Potential seedling growth gates germination without creating NPP.
      red_state%npp_mass(l,n,1) = npp_dr(l,n) * red_parms%k_cai(n)             &
                                   * red_state%crwn_area_mass(n,1)
    END IF

    ! Total gridbox growth (P_a), split into recruitment (P_s) and
    ! structural growth (G_struct): P_a = P_s + G_struct.
    red_state%P_a(l,n) = npp_gb - litter_gb
    red_state%P_s(l,n) = red_parms%alpha_recrt(n)                              &
                         * MAX(0.0, red_state%P_a(l,n))
    red_state%G_struct(l,n) = red_state%P_a(l,n) - red_state%P_s(l,n)

    DO k = 1, mclass
      red_state%g_mass(l,n,k) = red_state%npp_mass(l,n,k)                      &
                                - red_state%litter_mass(l,n,k)
      ! P_s > 0 implies w_sum > 0.
      IF (red_state%P_s(l,n) > 0.0) THEN
        red_state%g_mass(l,n,k) = red_state%g_mass(l,n,k)                      &
          - red_state%P_s(l,n) * red_state%g_mass_scale(n,k) / w_sum
      END IF
    END DO

    ! Plants in the lowest class cannot shrink, so their carbon deficit is
    ! met by the death of plants (carbon starvation).
    IF (red_state%plantNumDensity(l,n,1) > 0.0) THEN
      red_state%mort_starv(l,n,1) = MAX(0.0, -red_state%g_mass(l,n,1))         &
                                    / red_state%mass_cohort(n,1)
    END IF
  END DO
END DO

END SUBROUTINE veg3_red_assimilate_partition
!-----------------------------------------------------------------------------

END MODULE veg3_red_assimilate_parition_mod
