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

MODULE veg3_field_mod

! Description:
!   Holds the veg3/RED vegetation state variables/fields (veg_state,
!   red_state) and provides routines to allocate, deallocate, associate and
!   initialise them.
!
!   Note: the soil biogeochemistry state (soil_state) previously held here
!   now lives in soil_bgc_4pool_field_mod.F90, and the veg3/RED-soil
!   carbon coupling routine (veg3_soil_couple) now lives in
!   soil_bgc_4pool_control_mod.F90. This keeps soil biogeochemistry
!   modular and independent of the choice of vegetation dynamics model.
!   Its allocation/association is therefore called separately from
!   init_mod.F90, not from within this module.

USE veg3_parm_mod, ONLY: red_parms
USE um_types, ONLY: real_jlslsm
USE jules_vegetation_mod, ONLY: l_red

!Use at module level
USE ancil_info,    ONLY: ainfo_type
USE prognostics,   ONLY: progs_type

IMPLICIT NONE

! Structure to keep the vegetation state variables and fields
TYPE :: veg_state_type
  REAL, POINTER ::                                                             &
      leafC(:,:),                                                              &
              ! PFT leaf carbon per PFT area fraction. (kg C m-2)
      rootC(:,:),                                                              &
              ! PFT root carbon per PFT area fraction. (kg C m-2)
      woodC(:,:),                                                              &
              ! PFT woody carbon per PFT area fraction. (kg C m-2)
      lai_bal(:,:),                                                            &
              ! Balanced LAI per exposed PFT tile area, using intra-PFT CAI.
              ! (m2 m-2)
      vegCpft(:,:),                                                            &
              ! Total PFT carbon density per PFT area fraction. (kg C m-2)
      vegC(:),                                                                 &
              ! Gridbox mean vegetation carbon. (kg C m-2)
      npp_gb(:),                                                               &
              ! Gridbox mean NPP driving RED. (kg C m-2 s-1)
      npp_n_gb(:),                                                             &
              ! Gridbox mean NPP after nitrogen limitation. Nitrogen is not
              ! yet coupled to veg3/RED, so this is npp_gb converted to
              ! (360d)-1 units, matching trif_vars_data%npp_n_gb.
              ! (kg C m-2 (360d)-1)
      npp_acc(:,:),                                                            &
              ! Accumulated NPP. (kg C m-2 s-1)
      npp_dr_out(:,:),                                                         &
              ! NPP driving RED for the whole population (intra- plus
              ! inter-PFT groups) per PFT area fraction. (kg C m-2 (360d)-1)
      frac(:,:),                                                               &
              ! Gridbox area fraction of each tile type including PFTs.
      phen(:,:),                                                               &
              ! PFT phenology state variable, diagnosed from lai and lai_bal.
      lai(:,:),                                                                &
              ! Leaf area index per exposed PFT tile area.
              ! Associated with trif_vars%lai_pft (m2 m-2).
      canht(:,:),                                                              &
              ! Exposed-fraction-weighted canopy height. Associated with
              ! trif_vars%canht_pft. (m)
      g_leaf_phen(:,:),                                                        &
              ! PFT leaf carbon mass density turnover. ((360d)-1)
      g_leaf(:,:),                                                             &
              ! Pointer necessary to get the diagnosed g_leaf rate from the
              ! rest of JULES. ((360d)-1)
      g_leaf_day(:,:),                                                         &
              ! PFT mean leaf turnover rate for input to phenology. ((360d)-1)
      g_leaf_dr_out(:,:),                                                      &
              ! PFT mean leaf turnover rate for driving vegetation dynamics.
              ! ((360d)-1)
      lai_phen(:,:),                                                           &
              ! Diagnostic LAI immediately following the phenology update.
              ! Associated with trifctl%lai_phen_pft. (m2 m-2)
      g_leaf_acc(:,:),                                                         &
              ! Accumulated leaf turnover rate since the last phenology call.
              ! ((360d)-1)
      g_leaf_phen_acc(:,:),                                                    &
              ! Accumulated mean phenological leaf turnover rate since the
              ! last vegetation dynamics call. ((360d)-1)
      leaf_litC(:,:),                                                          &
              ! Leaf litter carbon flux per PFT fraction. (kg C m-2 (360d)-1)
      root_litC(:,:),                                                          &
              ! Root litter carbon flux per PFT fraction. (kg C m-2 (360d)-1)
      wood_litC(:,:),                                                          &
              ! Wood litter carbon flux per PFT fraction. (kg C m-2 (360d)-1)
      litCpft(:,:),                                                            &
              ! Total litter carbon flux per PFT fraction, also includes any
              ! litter from dynamics (e.g., mortality). (kg C m-2 (360d)-1)
      litC(:)
              ! Total litter carbon flux per gridbox. (kg C m-2 (360d)-1)

  REAL, ALLOCATABLE ::                                                         &
    mort_litC(:,:),                                                            &
            ! Mortality/demographic litter carbon flux from vegetation
            ! dynamics, normalised per unit PFT canopy area (kg C m-2 s-1).
    frac_tile_excl(:),                                                         &
            ! Fraction of the gridbox excluded from vegetation (non-soil,
            ! non-PFT tiles: urban/lake/ice). Static. (-)
    cai(:,:),                                                                  &
            ! PFT crown area index (CAI) (m2 m-2)
    npp_dr_inter(:,:),                                                         &
            ! Part of npp_dr_out from the inter-PFT group, applying the
            ! intra-PFT per-plant NPP to plants overlapped by other PFTs.
            ! Not seen by the surface exchange. (kg C m-2 (360d)-1)
    vegCpft_intra(:,:),                                                        &
            ! Intra-PFT carbon density per exposed PFT tile area. (kg C m-2)
    leafC_intra(:,:),                                                          &
            ! Intra-PFT leaf carbon density per exposed PFT tile area.
            ! (kg C m-2)
    rootC_intra(:,:),                                                          &
            ! Intra-PFT root carbon density per exposed PFT tile area.
            ! (kg C m-2)
    woodC_intra(:,:)
            ! Intra-PFT wood carbon density per exposed PFT tile area.
            ! (kg C m-2)
  REAL, POINTER ::                                                             &
    frac_agr(:),                                                               &
          ! Prescribed agricultural fraction. (-)
    frac_pas(:),                                                               &
          ! Prescribed pasture fraction. (-)
    frac_agr_prev(:),                                                          &
          ! Agricultural fraction at the previous RED timestep. (-)
    frac_pas_prev(:),                                                          &
          ! Pasture fraction at the previous RED timestep. (-)
    wood_prod_fast(:),                                                         &
          ! Fast-turnover wood product carbon pool. (kg C m-2)
    wood_prod_med(:),                                                          &
          ! Medium-turnover wood product carbon pool. (kg C m-2)
    wood_prod_slow(:),                                                         &
          ! Slow-turnover wood product carbon pool. (kg C m-2)
    wp_fast_in(:), wp_med_in(:), wp_slow_in(:),                                &
          ! Wood-product carbon input rates. (kg C m-2 (360d)-1)
    wp_fast_out(:), wp_med_out(:), wp_slow_out(:)
          ! Wood-product carbon output rates. (kg C m-2 (360d)-1)
  REAL, POINTER :: lit_c_ag_pft(:,:)
          ! LUC carbon input to wood products by PFT. (kg C m-2 (360d)-1)
  REAL, POINTER :: g_burn_pft_acc(:,:) => NULL()
          ! Accumulated fire-affected fraction of each PFT's own area. [1]

END TYPE veg_state_type

! Structure to keep the RED state variables and fields
TYPE :: red_state_type
  REAL, ALLOCATABLE :: mass_cohort(:,:)
              !  PFT plant mass tiles/classes. (kg C)
  REAL, ALLOCATABLE :: dmass_mass(:,:)
              !  Upward class mass interval; terminal harvest denominator.
              !  [kg C]
  REAL, ALLOCATABLE ::                                                         &
    ht_mass(:,:),                                                              &
              !  PFT height across plant mass. (m)
    lai_bal_mass(:,:),                                                         &
              !  PFT balanced leaf area index across plant mass. (m2/m2)
    crwn_area_mass(:,:),                                                       &
              !  PFT crown area across plant mass. (m2)
    g_mass_scale(:,:),                                                         &
              !  PFT plant growth scaling wrt metabolic scaling
              !  theory across mass. (kg C /kg C)
    leaf_mass(:,:),                                                            &
              !  Individual leaf carbon mass, by mass class. (kg C)
    froot_mass(:,:),                                                           &
              !  Individual fine root carbon mass, by mass class. (kg C)
    wood_mass(:,:),                                                            &
              !  Individual wood carbon mass, by mass class. (kg C)
    mclass_geom_mult(:),                                                       &
              !  PFT geometric scaling coefficent for binning mass classes (-)
    frac_mass(:,:,:),                                                          &
              !  PFT closed-canopy overlap-corrected area fraction, by mass
              !  class. (-)
    CAI_mass(:,:,:),                                                           &
              !  PFT crown area index, by mass class. (m2 m-2)
    CAI_intra_mass(:,:,:),                                                     &
              !  Includes same-PFT overlap; excludes area under other PFTs.
              !  (m2 m-2)
    plantNumDensity_intra(:,:,:),                                              &
              !  Number density not overlapped by other PFTs (includes
              !  same-PFT overlap), diagnosed as CAI_intra_mass /
              !  crwn_area_mass. (m-2)
    plantNumDensity_inter(:,:,:),                                              &
              !  Number density overlapped by other PFTs, diagnosed as
              !  plantNumDensity - plantNumDensity_intra. (m-2)
    mort(:,:,:),                                                               &
              !  Total PFT mortality rate across plant mass (mort_base +
              !  mort_dstrb), precomputed by veg3_mortality_partition_mod.
              !  (/s)
    mort_dstrb(:,:,:),                                                         &
              !  Disturbance PFT mortality rate across plant mass, including
              !  carbon starvation (mort_starv). (/s)
    mort_starv(:,:,:),                                                         &
              !  Carbon-starvation mortality rate across plant mass, from
              !  carbon deficits that cannot be met by shrinking,
              !  precomputed by veg3_red_assimilate_parition_mod. (/s)
    npp_mass(:,:,:),                                                           &
              !  NPP of an individual plant in each mass class, diagnosed
              !  from the intra-PFT group and applied to all plants. (kgC s-1)
    litter_mass(:,:,:),                                                        &
              !  Local litterfall (leaf, root and wood turnover) of an
              !  individual plant in each mass class. (kgC s-1)
    g_mass(:,:,:),                                                             &
              !  Net structural growth of an individual plant across plant
              !  mass: npp_mass - litter_mass - recruitment share,
              !  precomputed by veg3_red_assimilate_parition_mod. (kgC s-1)
    P_s(:,:),                                                                  &
              !  Gridbox carbon assimilate devoted to recruitment, precomputed
              !  by veg3_red_assimilate_parition_mod. (kgC m-2 s-1)
    P_a(:,:),                                                                  &
              !  Total gridbox carbon assimilate (P_a = P_s + G_struct).
              !  (kgC m-2 s-1)
    G_struct(:,:),                                                             &
              !  Gridbox carbon assimilate devoted to structural growth
              !  (P_a = P_s + G_struct). (kgC m-2 s-1)
    mort_seed(:,:),                                                            &
              !  Total seed mortality rate (mort_seed_base + mort_seed_dstrb),
              !  precomputed by veg3_mortality_partition_mod. (s-1)
    mort_seed_dstrb(:,:),                                                      &
              !  Additional disturbance mortality of the seed pool. (s-1)
    seedC(:,:),                                                                &
              !  Seed carbon density per gridbox area. (kg C m-2)
    seedC_in(:,:),                                                             &
              !  Reproductive carbon entering the seed pool. (kg C m-2 s-1)
    seedC_out(:,:),                                                            &
              !  Seed carbon germinating into recruits. (kg C m-2 s-1)
    seedC_loss(:,:)
              !  Seed carbon lost by mortality. (kg C m-2 s-1)
  REAL, ALLOCATABLE :: seedC_floor(:,:)
              !  Carbon added to the seed pool by its minimum-density floor.
              !  (kg C m-2 s-1)
  REAL, ALLOCATABLE :: mort_harvest(:,:)
              !  Actual limited crop mortality in the terminal class. [s-1]
  REAL, ALLOCATABLE :: crop_product_c(:,:)
              !  Crop reproduction and harvested above-ground carbon.
              !  [kg C m-2 s-1]
  REAL, ALLOCATABLE :: mort_fire(:,:)
              !  Fire mortality, uniform across each PFT's mass classes. [s-1]
  REAL, ALLOCATABLE ::                                                         &
    mort_luc(:,:,:),                                                           &
            ! Additional LUC mortality rate. (s-1)
    luc_c_ag(:,:),                                                             &
            ! LUC above-ground carbon transferred to wood products. (kg C m-2 s-1)
    luc_sow_c(:,:)
            ! Carbon added to the seed pool by LUC sowing. (kg C m-2 s-1)
  REAL, POINTER ::                                                             &
    litC_store(:,:),                                                           &
              !  PFT litter retained while the PFT has zero cover, released
              !  once cover becomes positive. Held in the dump.
              !  (kg C m-2 per gridbox area)
    seedNumDensity(:,:),                                                       &
              !  Gridbox seed number density. (/m2)
    plantNumDensity(:,:,:)
              !  PFT number density across plant mass. (/m2)
  INTEGER, ALLOCATABLE ::                                                      &
    order_pft_desc(:), order_mclass_desc(:),                                   &
              !  Flattened (PFT, mass-class) pairs ordered tallest-to-shortest
              !  by static allometric height.
    order_pft_asc(:), order_mclass_asc(:)
              !  As above, ordered shortest-to-tallest.
END TYPE red_state_type

TYPE(veg_state_type), SAVE :: veg_state
TYPE(red_state_type)   :: red_state

!Private by default
PRIVATE

!Expose routines
PUBLIC :: veg3_field_init, veg3_field_allocate, veg3_field_deallocate,         &
          veg3_field_assoc, red_veg3_couple

!Expose data
PUBLIC :: veg_state, red_state

!Expose data structures
PUBLIC :: veg_state_type, red_state_type

!Allow external code to read but not write
!PROTECTED ::

CHARACTER(LEN=*), PARAMETER, PRIVATE :: ModuleName='VEG3_FIELD_MOD'

CONTAINS
!-------------------------------------------------------------------------------

SUBROUTINE veg3_field_allocate(land_pts,nsurft,nnpft,nmasst,npft_totmclass)

IMPLICIT NONE
INTEGER, INTENT(IN) :: land_pts, nsurft, nnpft, nmasst, npft_totmclass

!End of Header

ALLOCATE(veg_state%leafC        ( land_pts, nnpft) )
ALLOCATE(veg_state%rootC        ( land_pts, nnpft) )
ALLOCATE(veg_state%woodC        ( land_pts, nnpft) )
ALLOCATE(veg_state%vegCpft      ( land_pts, nnpft) )
ALLOCATE(veg_state%lai_bal      ( land_pts, nnpft) )
ALLOCATE(veg_state%canht        ( land_pts, nnpft) )
ALLOCATE(veg_state%lai          ( land_pts, nnpft) )
ALLOCATE(veg_state%phen         ( land_pts, nnpft) )
ALLOCATE(veg_state%npp_acc      ( land_pts, nnpft) )
ALLOCATE(veg_state%npp_dr_out   ( land_pts, nnpft) )
ALLOCATE(veg_state%g_leaf_phen  ( land_pts, nnpft) )
ALLOCATE(veg_state%g_leaf       ( land_pts, nnpft) )
ALLOCATE(veg_state%g_leaf_day   ( land_pts, nnpft) )
ALLOCATE(veg_state%g_leaf_dr_out( land_pts, nnpft) )
ALLOCATE(veg_state%lai_phen     ( land_pts, nnpft) )
ALLOCATE(veg_state%g_leaf_acc   ( land_pts, nnpft) )
ALLOCATE(veg_state%g_leaf_phen_acc ( land_pts, nnpft) )
ALLOCATE(veg_state%frac         ( land_pts, nsurft) )
ALLOCATE(veg_state%vegC         ( land_pts) )
ALLOCATE(veg_state%npp_gb       ( land_pts) )
ALLOCATE(veg_state%npp_n_gb     ( land_pts) )
ALLOCATE(veg_state%leaf_litC    ( land_pts, nnpft) )
ALLOCATE(veg_state%root_litC    ( land_pts, nnpft) )
ALLOCATE(veg_state%wood_litC    ( land_pts, nnpft) )
ALLOCATE(veg_state%litCpft     ( land_pts, nnpft) )
ALLOCATE(veg_state%litC         ( land_pts) )
ALLOCATE(veg_state%mort_litC    ( land_pts, nnpft) )
ALLOCATE(veg_state%cai          ( land_pts, nnpft) )
ALLOCATE(veg_state%npp_dr_inter ( land_pts, nnpft) )
ALLOCATE(veg_state%vegCpft_intra ( land_pts, nnpft) )
ALLOCATE(veg_state%leafC_intra   ( land_pts, nnpft) )
ALLOCATE(veg_state%rootC_intra   ( land_pts, nnpft) )
ALLOCATE(veg_state%woodC_intra   ( land_pts, nnpft) )
ALLOCATE(veg_state%frac_tile_excl( land_pts) )
ALLOCATE(veg_state%frac_agr      ( land_pts) )
ALLOCATE(veg_state%frac_pas      ( land_pts) )
ALLOCATE(veg_state%frac_agr_prev ( land_pts) )
ALLOCATE(veg_state%frac_pas_prev ( land_pts) )
ALLOCATE(veg_state%wood_prod_fast( land_pts) )
ALLOCATE(veg_state%wood_prod_med ( land_pts) )
ALLOCATE(veg_state%wood_prod_slow( land_pts) )
ALLOCATE(veg_state%wp_fast_in    ( land_pts) )
ALLOCATE(veg_state%wp_med_in     ( land_pts) )
ALLOCATE(veg_state%wp_slow_in    ( land_pts) )
ALLOCATE(veg_state%wp_fast_out   ( land_pts) )
ALLOCATE(veg_state%wp_med_out    ( land_pts) )
ALLOCATE(veg_state%wp_slow_out   ( land_pts) )
ALLOCATE(veg_state%lit_c_ag_pft  ( land_pts, nnpft) )
ALLOCATE(veg_state%g_burn_pft_acc( land_pts, nnpft) )

!Initialise
veg_state%leafC(:,:)           = 0.0
veg_state%rootC(:,:)           = 0.0
veg_state%woodC(:,:)           = 0.0
veg_state%vegCpft(:,:)         = 0.0
veg_state%lai_bal(:,:)         = 0.0
veg_state%canht(:,:)           = 0.0
veg_state%lai(:,:)             = 0.0
veg_state%phen(:,:)            = 0.0
veg_state%npp_acc(:,:)         = 0.0
veg_state%npp_dr_out(:,:)      = 0.0
veg_state%g_leaf_phen(:,:)     = 0.0
veg_state%g_leaf(:,:)          = 0.0
veg_state%g_leaf_day(:,:)      = 0.0
veg_state%g_leaf_dr_out(:,:)   = 0.0
veg_state%lai_phen(:,:)        = 0.0
veg_state%g_leaf_acc(:,:)      = 0.0
veg_state%g_leaf_phen_acc(:,:) = 0.0
veg_state%frac(:,:)            = 0.0
veg_state%vegC(:)              = 0.0
veg_state%npp_gb(:)            = 0.0
veg_state%npp_n_gb(:)          = 0.0
veg_state%leaf_litC(:,:)       = 0.0
veg_state%root_litC(:,:)       = 0.0
veg_state%wood_litC(:,:)       = 0.0
veg_state%litCpft(:,:)         = 0.0
veg_state%litC(:)              = 0.0
veg_state%mort_litC(:,:)       = 0.0
veg_state%cai(:,:)             = 0.0
veg_state%npp_dr_inter(:,:)    = 0.0
veg_state%vegCpft_intra(:,:)   = 0.0
veg_state%leafC_intra(:,:)     = 0.0
veg_state%rootC_intra(:,:)     = 0.0
veg_state%woodC_intra(:,:)     = 0.0
veg_state%frac_tile_excl(:)    = 0.0
veg_state%frac_agr(:)          = 0.0
veg_state%frac_pas(:)          = 0.0
veg_state%frac_agr_prev(:)     = 0.0
veg_state%frac_pas_prev(:)     = 0.0
veg_state%wood_prod_fast(:)    = 0.0
veg_state%wood_prod_med(:)     = 0.0
veg_state%wood_prod_slow(:)    = 0.0
veg_state%wp_fast_in(:)        = 0.0
veg_state%wp_med_in(:)         = 0.0
veg_state%wp_slow_in(:)        = 0.0
veg_state%wp_fast_out(:)       = 0.0
veg_state%wp_med_out(:)        = 0.0
veg_state%wp_slow_out(:)       = 0.0
veg_state%lit_c_ag_pft(:,:)    = 0.0
veg_state%g_burn_pft_acc(:,:)  = 0.0

! RED

! Allocate red_data_type
ALLOCATE(red_state%mass_cohort          (nnpft, nmasst ))
ALLOCATE(red_state%dmass_mass           (nnpft, nmasst ))
ALLOCATE(red_state%mort_harvest         (land_pts, nnpft ))
ALLOCATE(red_state%crop_product_c       (land_pts, nnpft ))
ALLOCATE(red_state%ht_mass            (nnpft, nmasst ))
ALLOCATE(red_state%lai_bal_mass       (nnpft, nmasst ))
ALLOCATE(red_state%crwn_area_mass     (nnpft, nmasst ))
ALLOCATE(red_state%g_mass_scale       (nnpft, nmasst ))
ALLOCATE(red_state%leaf_mass           (nnpft, nmasst ))
ALLOCATE(red_state%froot_mass          (nnpft, nmasst ))
ALLOCATE(red_state%wood_mass           (nnpft, nmasst ))
ALLOCATE(red_state%plantNumDensity    (land_pts, nnpft, nmasst ))
ALLOCATE(red_state%mort               (land_pts, nnpft, nmasst ))
ALLOCATE(red_state%mort_dstrb         (land_pts, nnpft, nmasst ))
ALLOCATE(red_state%mort_luc           (land_pts, nnpft, nmasst ))
ALLOCATE(red_state%mort_fire          (land_pts, nnpft ))
ALLOCATE(red_state%frac_mass          (land_pts, nnpft, nmasst ))
ALLOCATE(red_state%CAI_mass           (land_pts, nnpft, nmasst ))
ALLOCATE(red_state%CAI_intra_mass     (land_pts, nnpft, nmasst ))
ALLOCATE(red_state%plantNumDensity_intra (land_pts, nnpft, nmasst ))
ALLOCATE(red_state%plantNumDensity_inter (land_pts, nnpft, nmasst ))
ALLOCATE(red_state%mort_starv         (land_pts, nnpft, nmasst ))
ALLOCATE(red_state%npp_mass           (land_pts, nnpft, nmasst ))
ALLOCATE(red_state%litter_mass        (land_pts, nnpft, nmasst ))
ALLOCATE(red_state%g_mass             (land_pts, nnpft, nmasst ))
ALLOCATE(red_state%P_s                (land_pts, nnpft ))
ALLOCATE(red_state%P_a                 (land_pts, nnpft ))
ALLOCATE(red_state%G_struct            (land_pts, nnpft ))
ALLOCATE(red_state%mort_seed          (land_pts, nnpft ))
ALLOCATE(red_state%mort_seed_dstrb    (land_pts, nnpft ))
ALLOCATE(red_state%seedC              (land_pts, nnpft ))
ALLOCATE(red_state%seedC_in           (land_pts, nnpft ))
ALLOCATE(red_state%seedC_out          (land_pts, nnpft ))
ALLOCATE(red_state%seedC_loss         (land_pts, nnpft ))
ALLOCATE(red_state%seedC_floor        (land_pts, nnpft ))
ALLOCATE(red_state%luc_c_ag           (land_pts, nnpft ))
ALLOCATE(red_state%luc_sow_c          (land_pts, nnpft ))
ALLOCATE(red_state%order_pft_desc     (npft_totmclass))
ALLOCATE(red_state%order_mclass_desc  (npft_totmclass))
ALLOCATE(red_state%order_pft_asc      (npft_totmclass))
ALLOCATE(red_state%order_mclass_asc   (npft_totmclass))

! Initialise red_data_type
red_state%mass_cohort(:,:)          = 0.0
red_state%dmass_mass(:,:)           = 0.0
red_state%mort_harvest(:,:)         = 0.0
red_state%crop_product_c(:,:)       = 0.0
red_state%ht_mass(:,:)            = 0.0
red_state%lai_bal_mass(:,:)       = 0.0
red_state%crwn_area_mass(:,:)     = 0.0
red_state%g_mass_scale(:,:)       = 0.0
red_state%leaf_mass(:,:)           = 0.0
red_state%froot_mass(:,:)          = 0.0
red_state%wood_mass(:,:)           = 0.0
red_state%plantNumDensity(:,:,:)  = 0.0
red_state%mort(:,:,:)             = 0.0
red_state%mort_dstrb(:,:,:)       = 0.0
red_state%mort_luc(:,:,:)         = 0.0
red_state%mort_fire(:,:)          = 0.0
red_state%frac_mass(:,:,:)        = 0.0
red_state%CAI_mass(:,:,:)         = 0.0
red_state%CAI_intra_mass(:,:,:)   = 0.0
red_state%plantNumDensity_intra(:,:,:) = 0.0
red_state%plantNumDensity_inter(:,:,:) = 0.0
red_state%mort_starv(:,:,:)       = 0.0
red_state%npp_mass(:,:,:)         = 0.0
red_state%litter_mass(:,:,:)      = 0.0
red_state%g_mass(:,:,:)           = 0.0
red_state%P_s(:,:)                = 0.0
red_state%P_a(:,:)                = 0.0
red_state%G_struct(:,:)           = 0.0
red_state%mort_seed(:,:)          = 0.0
red_state%mort_seed_dstrb(:,:)    = 0.0
red_state%seedC(:,:)              = 0.0
red_state%seedC_in(:,:)           = 0.0
red_state%seedC_out(:,:)          = 0.0
red_state%seedC_loss(:,:)         = 0.0
red_state%seedC_floor(:,:)        = 0.0
red_state%luc_c_ag(:,:)           = 0.0
red_state%luc_sow_c(:,:)          = 0.0
red_state%order_pft_desc(:)       = 0
red_state%order_mclass_desc(:)    = 0
red_state%order_pft_asc(:)        = 0
red_state%order_mclass_asc(:)     = 0

RETURN
END SUBROUTINE veg3_field_allocate

!-------------------------------------------------------------------------------

SUBROUTINE veg3_field_deallocate()

! Deallocates the veg_state and red_state POINTER components that were
! allocated locally by veg3_field_allocate but which veg3_field_assoc later
! re-associates onto external targets (e.g. progs, trif_vars_data and
! trifctl_data fields). This must be called before that re-association is
! done, otherwise the original local allocations become orphaned (leaked) -
! this can be a significant leak for red_state%plantNumDensity in particular.
!
! Note: veg_state%phen, veg_state%npp_acc, veg_state%mort_litC and the
! red_state ALLOCATABLE components (mass_cohort, ht_mass, lai_bal_mass,
! crwn_area_mass, g_mass_scale, leaf_mass, froot_mass, wood_mass, mort) are
! deliberately NOT included here. None of these are re-associated in
! veg3_field_assoc (the red_state ones are ALLOCATABLE rather than
! POINTER, so cannot be re-associated at all) and they remain the arrays
! allocated in veg3_field_allocate for the lifetime of the run. They are
! read/written every timestep (e.g. in red_veg3_couple and
! veg3_red_dynamic_mod), so deallocating them here - before that ongoing
! use - would break the run.

IMPLICIT NONE

!End of header

DEALLOCATE(veg_state%leafC)
DEALLOCATE(veg_state%rootC)
DEALLOCATE(veg_state%woodC)
DEALLOCATE(veg_state%vegCpft)
DEALLOCATE(veg_state%lai_bal)
DEALLOCATE(veg_state%canht)
DEALLOCATE(veg_state%lai)
DEALLOCATE(veg_state%npp_dr_out)
DEALLOCATE(veg_state%frac)
DEALLOCATE(veg_state%g_leaf_phen)
DEALLOCATE(veg_state%g_leaf)
DEALLOCATE(veg_state%g_leaf_day)
DEALLOCATE(veg_state%g_leaf_dr_out)
DEALLOCATE(veg_state%lai_phen)
DEALLOCATE(veg_state%g_leaf_acc)
DEALLOCATE(veg_state%g_leaf_phen_acc)
DEALLOCATE(veg_state%leaf_litC)
DEALLOCATE(veg_state%root_litC)
DEALLOCATE(veg_state%wood_litC)
DEALLOCATE(veg_state%litCpft)
DEALLOCATE(veg_state%litC)
DEALLOCATE(veg_state%vegC)
DEALLOCATE(veg_state%npp_gb)
DEALLOCATE(veg_state%npp_n_gb)
DEALLOCATE(veg_state%frac_agr)
DEALLOCATE(veg_state%frac_pas)
DEALLOCATE(veg_state%frac_agr_prev)
DEALLOCATE(veg_state%frac_pas_prev)
DEALLOCATE(veg_state%wood_prod_fast)
DEALLOCATE(veg_state%wood_prod_med)
DEALLOCATE(veg_state%wood_prod_slow)
DEALLOCATE(veg_state%wp_fast_in)
DEALLOCATE(veg_state%wp_med_in)
DEALLOCATE(veg_state%wp_slow_in)
DEALLOCATE(veg_state%wp_fast_out)
DEALLOCATE(veg_state%wp_med_out)
DEALLOCATE(veg_state%wp_slow_out)
DEALLOCATE(veg_state%lit_c_ag_pft)
DEALLOCATE(veg_state%g_burn_pft_acc)

DEALLOCATE(red_state%plantNumDensity)

RETURN
END SUBROUTINE veg3_field_deallocate

!-------------------------------------------------------------------------------
SUBROUTINE veg3_field_assoc(progs, ainfo, trifctl_data, trif_vars_data)

! Initial code to associate the veg3 and red fields to the rest of JULES
! This new routine moves out the pointers from veg3_set_fields to here
! to keep clean and more in line with in init.F90.

! We still need to run with l_triffid, but this will need to be addressed in a
! future revision to allow for veg3 to run fully independently of the switch.

! Note: trifctl_data and trif_vars_data are passed in as arguments (rather than
! USE-associated from jules_fields_mod) because this module lives in
! src/control/shared and must also build for the UM, where jules_fields_mod
! (a standalone-only module) is not available.

USE jules_vegetation_mod,     ONLY: l_triffid
USE trifctl,                  ONLY: trifctl_data_type
USE trif_vars_mod,            ONLY: trif_vars_data_type

IMPLICIT NONE

TYPE(progs_type), INTENT(IN) :: progs
TYPE(ainfo_type), INTENT(IN) :: ainfo
TYPE(trifctl_data_type), INTENT(IN), TARGET :: trifctl_data
TYPE(trif_vars_data_type), INTENT(IN), TARGET :: trif_vars_data
! End of header
!-------------------------------------------------------------------------------
IF (l_red .AND. l_triffid) THEN

  ! Deallocate the local pointer targets set up in veg3_field_allocate before
  ! they are re-associated onto external targets below, to avoid leaking the
  ! original allocations (see veg3_field_deallocate for details).
  CALL veg3_field_deallocate()

  ! Set pointers to the prognostic fields
  ! Note: veg_state%phen is not associated to an external target here - it is
  ! not an independent prognostic. It is diagnosed each phenology call as
  ! lai / lai_bal (see veg3_phenol_couple in next_gen_biogeochem_mod), so it
  ! remains the array allocated locally in veg3_field_allocate.
  red_state%plantNumDensity => progs%plantNumDensity
  red_state%seedNumDensity =>                                                  &
    progs%seedNumDensity(:,1:SIZE(red_state%seedC,2))
  red_state%litC_store =>                                                      &
    progs%litC_store(:,1:SIZE(red_state%seedC,2))
  veg_state%frac_agr => trifctl_data%frac_agr_gb
  veg_state%frac_pas => trif_vars_data%frac_past_gb
  veg_state%frac_agr_prev => progs%frac_agr_prev_gb
  veg_state%frac_pas_prev => progs%frac_past_prev_gb
  veg_state%wood_prod_fast => progs%wood_prod_fast_gb
  veg_state%wood_prod_med => progs%wood_prod_med_gb
  veg_state%wood_prod_slow => progs%wood_prod_slow_gb
  veg_state%wp_fast_in => trif_vars_data%wp_fast_in_gb
  veg_state%wp_med_in => trif_vars_data%wp_med_in_gb
  veg_state%wp_slow_in => trif_vars_data%wp_slow_in_gb
  veg_state%wp_fast_out => trif_vars_data%wp_fast_out_gb
  veg_state%wp_med_out => trif_vars_data%wp_med_out_gb
  veg_state%wp_slow_out => trif_vars_data%wp_slow_out_gb
  veg_state%lit_c_ag_pft => trif_vars_data%lit_c_ag_pft
  veg_state%g_burn_pft_acc => trif_vars_data%g_burn_pft_acc
  veg_state%frac        => ainfo%frac_surft
  veg_state%canht       => progs%canht_pft
  veg_state%lai         => progs%lai_pft

  ! Additional TRIFFID fields mimicking the pointer associations set up in
  ! trif_vars_assoc and trifctl_assoc, so that veg3/RED diagnostics feed
  ! straight back into the standard JULES carbon diagnostics and outputs.

  ! Firstly trif_vars_data
  veg_state%lai_bal => trif_vars_data%lai_bal_pft
  veg_state%leafC   => trif_vars_data%leafc_pft
  veg_state%rootC   => trif_vars_data%rootc_pft
  veg_state%woodC   => trif_vars_data%woodc_pft
  veg_state%leaf_litC => trif_vars_data%leaf_litc_pft
  veg_state%root_litC => trif_vars_data%root_litc_pft
  veg_state%wood_litC => trif_vars_data%wood_litc_pft

  ! Next trifctl_data
  veg_state%npp_dr_out => trifctl_data%npp_dr_out_pft
  veg_state%g_leaf => trifctl_data%g_leaf_pft
  veg_state%g_leaf_phen => trifctl_data%g_leaf_phen_pft
  veg_state%g_leaf_day => trifctl_data%g_leaf_day_pft
  veg_state%g_leaf_dr_out => trifctl_data%g_leaf_dr_out_pft
  veg_state%lai_phen => trifctl_data%lai_phen_pft
  veg_state%g_leaf_acc => trifctl_data%g_leaf_acc_pft
  veg_state%g_leaf_phen_acc => trifctl_data%g_leaf_phen_acc_pft
  veg_state%vegCpft => trifctl_data%c_veg_pft
  veg_state%litCpft => trifctl_data%lit_c_pft
  veg_state%vegC => trifctl_data%cv_gb
  veg_state%litC => trifctl_data%lit_c_mn_gb
  veg_state%npp_gb => trifctl_data%npp_gb
  veg_state%npp_n_gb => trif_vars_data%npp_n_gb

END IF

RETURN

END SUBROUTINE veg3_field_assoc


!-------------------------------------------------------------------------------
SUBROUTINE veg3_set_fields(land_pts,nsurft,nnpft,nmasst,ainfo,progs)

!Source parms, etc from io modules - these should be available on and offline

! Above only allocated if triffid on - needs to be addressed
USE jules_vegetation_mod,     ONLY: l_triffid, triffid_period
USE conversions_mod,          ONLY: rsec_per_day

USE jules_surface_types_mod,  ONLY: soil, urban, urban_canyon, urban_roof,     &
                                    lake, ice
USE veg3_canopy_mod,          ONLY: veg3_canopy_frac,                          &
                                    veg3_canopy_intra_inter_density
USE veg3_parm_mod,            ONLY: veg3_ctrl
USE, INTRINSIC :: ieee_arithmetic, ONLY: IEEE_IS_FINITE
USE ereport_mod, ONLY: ereport

IMPLICIT NONE

INTEGER, INTENT(IN) :: land_pts, nsurft, nnpft, nmasst

TYPE(ainfo_type), INTENT(IN OUT) :: ainfo
TYPE(progs_type), INTENT(IN) :: progs

INTEGER :: l,n
INTEGER :: errorstatus

REAL :: frac_above_mclass1(land_pts,nnpft)
        ! frac_above at the moment each PFT's lowest mass class was
        ! processed (see veg3_canopy_frac).

!End of header
!-----------------------------------------------------------------------------

IF (l_red .AND. l_triffid) THEN
  veg_state%phen(:,:) = 1.0

  ! Static fraction excluded from vegetation (non-soil, non-PFT tiles).
  veg_state%frac_tile_excl(:) = 0.0
  IF (urban        > 0) veg_state%frac_tile_excl(:) =                          &
    veg_state%frac_tile_excl(:) + ainfo%frac_surft(:,urban)
  IF (urban_canyon  > 0) veg_state%frac_tile_excl(:) =                         &
    veg_state%frac_tile_excl(:) + ainfo%frac_surft(:,urban_canyon)
  IF (urban_roof    > 0) veg_state%frac_tile_excl(:) =                         &
    veg_state%frac_tile_excl(:) + ainfo%frac_surft(:,urban_roof)
  IF (lake          > 0) veg_state%frac_tile_excl(:) =                         &
    veg_state%frac_tile_excl(:) + ainfo%frac_surft(:,lake)
  IF (ice           > 0) veg_state%frac_tile_excl(:) =                         &
    veg_state%frac_tile_excl(:) + ainfo%frac_surft(:,ice)

  IF (.NOT. ALL(IEEE_IS_FINITE(red_state%seedNumDensity)) .OR.                 &
      ANY(red_state%seedNumDensity < 0.0)) THEN
    errorstatus = 1
    CALL ereport('VEG3_SET_FIELDS', errorstatus,                               &
      'seedNumDensity must be finite and non-negative in initial conditions')
  END IF

  IF (.NOT. ALL(IEEE_IS_FINITE(red_state%litC_store))) THEN
    errorstatus = 1
    CALL ereport('VEG3_SET_FIELDS', errorstatus,                               &
      'litC_store must be finite in initial conditions')
  END IF

  CALL veg3_canopy_frac(land_pts, nnpft, nmasst, veg3_ctrl%npft_totmclass,     &
    red_state%order_pft_desc, red_state%order_mclass_desc, red_parms%k_cai,    &
    veg_state%frac_tile_excl, red_state%crwn_area_mass,                        &
    red_state%plantNumDensity, red_state%frac_mass, red_state%CAI_mass,        &
    veg_state%frac(:,1:nnpft), veg_state%cai, frac_above_mclass1,              &
    red_state%CAI_intra_mass)

  CALL veg3_canopy_intra_inter_density(land_pts, nnpft, nmasst,                &
    red_state%crwn_area_mass, red_state%plantNumDensity,                       &
    red_state%CAI_intra_mass, red_state%plantNumDensity_intra,                 &
    red_state%plantNumDensity_inter)

  DO l = 1, land_pts
    DO n = 1, nnpft

      ! red_veg3_couple needs to know the phen state variable, which is
      ! diagnosed from lai_bal. Both are not prognostic variables, but lai
      ! is, so we can infer the phen state from this and plantNumDensity
      ! for lai_bal.

      CALL pft_mean_from_mass_class(                                           &
        !IN sizing
        red_parms%mclass(n),                                                   &
        !IN mass-cohort properties
        red_state%plantNumDensity(l,n,1:red_parms%mclass(n)),                  &
        red_state%mass_cohort(n,1:red_parms%mclass(n)),                        &
        red_state%lai_bal_mass(n,1:red_parms%mclass(n)),                       &
        red_state%ht_mass(n,1:red_parms%mclass(n)),                            &
        red_state%leaf_mass(n,1:red_parms%mclass(n)),                          &
        red_state%froot_mass(n,1:red_parms%mclass(n)),                         &
        red_state%wood_mass(n,1:red_parms%mclass(n)),                          &
        red_state%crwn_area_mass(n,1:red_parms%mclass(n)),                     &
        !IN intra-PFT density and class fractions
        red_state%plantNumDensity_intra(l,n,1:red_parms%mclass(n)),            &
        red_state%frac_mass(l,n,1:red_parms%mclass(n)),                        &
        veg_state%frac(l,n),                                                   &
        !OUT fields (all recomputed properly below by the red_veg3_couple
        ! call, not needed here)
        veg_state%vegCpft(l,n),                                                &
        veg_state%leafC(l,n),veg_state%rootC(l,n),veg_state%woodC(l,n),        &
        veg_state%vegCpft_intra(l,n),veg_state%leafC_intra(l,n),               &
        veg_state%rootC_intra(l,n),veg_state%woodC_intra(l,n),                 &
        veg_state%canht(l,n),veg_state%lai_bal(l,n)                            &
        )


      ! Here we estimate the phenology diagnosed from the lai and lai_bal
      ! from the dump/intialisation.
      IF (veg_state%lai_bal(l,n) > 0.0 .AND.                                   &
          veg_state%lai_bal(l,n) >= veg_state%lai(l,n)) THEN
        veg_state%phen(l,n) = veg_state%lai(l,n) / veg_state%lai_bal(l,n)

      ELSE
        veg_state%phen(l,n) = TINY(0.0)

      END IF

    END DO
  END DO

  ! Initialise veg state from red prognostic
  CALL red_veg3_couple(ainfo)

  !-----------------------------------------------------------------------------
  ! AJW <<END
  !-----------------------------------------------------------------------------

END IF

RETURN
END SUBROUTINE veg3_set_fields

!-------------------------------------------------------------------------------
SUBROUTINE veg3_red_set_fields(nnpft,nmasst)

!Source parms, etc from io modules - these should be available on and offline

USE veg3_canopy_mod, ONLY: veg3_canopy_height_order
USE veg3_parm_mod, ONLY: veg3_ctrl
USE jules_surface_mod, ONLY: cmass
USE pftparm, ONLY: lma
USE ereport_mod, ONLY: ereport
IMPLICIT NONE

INTEGER, INTENT(IN) :: nnpft, nmasst

INTEGER :: n,k
INTEGER :: errorstatus
REAL :: leaf_frac_small
              ! Leaf fraction of individual mass at mass_small. [kg C kg C-1]
CHARACTER(LEN=200) :: message_text
CHARACTER(LEN=*), PARAMETER :: RoutineName='VEG3_RED_SET_FIELDS'

!End of header

! Setup Allometry
DO k = 1,nmasst
  DO n = 1,nnpft
    IF (k == 1) THEN
      red_state%mass_cohort(n,k) = red_parms%mass_seed(n)
    ELSE IF (k <= red_parms%mclass_below_small(n) + 1) THEN
      red_state%mass_cohort(n,k) = red_state%mass_cohort(n,k-1)                &
        * red_parms%mclass_geom_mult_small(n)
    ELSE IF (k <= red_parms%mclass(n)) THEN
      red_state%mass_cohort(n,k) = red_state%mass_cohort(n,k-1)                &
        * red_parms%mclass_geom_mult(n)
    END IF

    IF (k <= red_parms%mclass(n)) THEN
      red_state%ht_mass(n,k) = red_parms%height_ref(n)                         &
        * (red_state%mass_cohort(n,k) / red_parms%mass_ref(n))                 &
        ** red_parms%phi_h(n)
      red_state%crwn_area_mass(n,k) = red_parms%crwn_area_ref(n)               &
        * (red_state%mass_cohort(n,k) / red_parms%mass_ref(n))                 &
        ** red_parms%phi_a(n)
      red_state%g_mass_scale(n,k) = (red_state%mass_cohort(n,k)                &
        / red_parms%mass_ref(n))** red_parms%phi_g(n)
      red_state%lai_bal_mass(n,k) = red_parms%lai_bal_ref(n)                   &
        * (red_state%mass_cohort(n,k) / red_parms%mass_ref(n))                 &
        ** red_parms%phi_l(n)

      ! Individual leaf/fine-root/wood carbon mass within this mass class,
      ! partitioned out of the individual's total mass (mass_cohort). Fine
      ! root mass is assumed equal to leaf mass (as for the PFT-area-mean
      ! leafC/rootC previously calculated directly from lai_bal).
      IF (k <= red_parms%mclass_below_small(n)) THEN
        ! Below mass_small, hold pool fractions at their mass_small values.
        leaf_frac_small = cmass * lma(n)                                       &
          * red_parms%lai_bal_ref(n)                                           &
          * (red_parms%mass_small(n) / red_parms%mass_ref(n))                  &
          ** red_parms%phi_l(n)                                                &
          * red_parms%crwn_area_ref(n)                                         &
          * (red_parms%mass_small(n) / red_parms%mass_ref(n))                  &
          ** red_parms%phi_a(n)                                                &
          / red_parms%mass_small(n)
        IF (2.0 * leaf_frac_small >= 1.0) THEN
          errorstatus = 102
          WRITE(message_text, '(A,I0,A,ES12.5,A,ES12.5)')                      &
            'Leaf plus fine-root fraction must be < 1 for pft=', n,            &
            ', mass_small=', red_parms%mass_small(n),                          &
            ', 2*leaf_frac_small=', 2.0 * leaf_frac_small
          CALL ereport(RoutineName, errorstatus, message_text)
        END IF
        red_state%leaf_mass(n,k) = leaf_frac_small                             &
          * red_state%mass_cohort(n,k)
      ELSE
        red_state%leaf_mass(n,k) = cmass * lma(n)                              &
          * red_state%lai_bal_mass(n,k) * red_state%crwn_area_mass(n,k)
      END IF
      red_state%froot_mass(n,k) = red_state%leaf_mass(n,k)
      red_state%wood_mass(n,k) = red_state%mass_cohort(n,k)                    &
        - red_state%leaf_mass(n,k) - red_state%froot_mass(n,k)

      IF (red_state%wood_mass(n,k) < 0.0) THEN
        errorstatus = 101
        WRITE(message_text, '(A,I0,A,I0)') 'Negative wood_mass diagnosed ' //  &
          'for pft=', n, ', mass class=', k
        CALL ereport(RoutineName, errorstatus, message_text)
      END IF
    END IF
  END DO
END DO

red_state%dmass_mass = 0.0
mass_interval_pfts: DO n = 1, nnpft
  mass_intervals: DO k = 1, red_parms%mclass(n) - 1
    red_state%dmass_mass(n,k) = red_state%mass_cohort(n,k+1)                   &
      - red_state%mass_cohort(n,k)
  END DO mass_intervals
  k = red_parms%mclass(n)
  red_state%dmass_mass(n,k) = red_state%mass_cohort(n,k)                       &
    * red_parms%mclass_geom_mult(n)
END DO mass_interval_pfts

! Height-order the (PFT, mass-class) pairs once (static allometry).
CALL veg3_canopy_height_order(nnpft, nmasst, veg3_ctrl%npft_totmclass,         &
  red_parms%mclass, red_state%ht_mass, red_state%order_pft_desc,               &
  red_state%order_mclass_desc, red_state%order_pft_asc,                        &
  red_state%order_mclass_asc)

RETURN
END SUBROUTINE veg3_red_set_fields

!-------------------------------------------------------------------------------

SUBROUTINE veg3_field_init(land_pts,nsurft,nnpft,npft,nmasst,ainfo,progs)

IMPLICIT NONE

INTEGER, INTENT(IN) :: land_pts, nnpft, npft, nsurft,nmasst

TYPE(ainfo_type), INTENT(IN OUT) :: ainfo
TYPE(progs_type), INTENT(IN) :: progs

!End of header

IF (l_red) THEN
  ! Set up all the necessary fields in RED
  CALL veg3_red_set_fields(nnpft,nmasst)
  ! Set up the rest of the fields for VEG3
  CALL veg3_set_fields(land_pts,nsurft,nnpft,nmasst,ainfo,progs)
END IF

RETURN
END SUBROUTINE veg3_field_init
!-----------------------------------------------------------------------------

SUBROUTINE red_veg3_couple(ainfo, frac_before, vegC_pft_before, luc_sow_c,     &
                           luc_c_ag, crop_product_c)
!-----------------------------------------------------------------------------
! Main coupling routine to aggregate between mass tiles to pft properties
! provides diagnostics and the main coupling fields back to JULES
! Same routine called during initialisation and runtime
!-----------------------------------------------------------------------------

USE ancil_info,                   ONLY: land_pts, nmasst, ainfo_type
USE jules_surface_types_mod,      ONLY: nnpft, soil
USE conversions_mod, ONLY: rsec_per_day
USE veg3_parm_mod, ONLY: veg3_ctrl
USE veg3_canopy_mod, ONLY: veg3_canopy_frac, veg3_canopy_intra_inter_density

IMPLICIT NONE

!-----------------------------------------------------------------------------
! Arguments with INTENT(INOUT).
!-----------------------------------------------------------------------------
TYPE(ainfo_type),INTENT(IN OUT) :: ainfo
REAL, INTENT(IN), OPTIONAL :: frac_before(land_pts,nnpft)
        ! PFT fractions saved before dynamics; absent at initialisation.
REAL, INTENT(IN), OPTIONAL :: vegC_pft_before(land_pts,nnpft)
        ! Whole-PFT carbon before sowing and dynamics. [kg C m-2]
REAL, INTENT(IN), OPTIONAL :: luc_sow_c(land_pts,nnpft)
        ! LUC seed carbon input rate by PFT. (kg C m-2 s-1)
REAL, INTENT(IN), OPTIONAL :: luc_c_ag(land_pts,nnpft)
        ! Above-ground LUC carbon sent to wood products. (kg C m-2 s-1)
REAL, INTENT(IN), OPTIONAL :: crop_product_c(land_pts,nnpft)
        ! Crop carbon transferred to fast products. [kg C m-2 s-1]

!Local
INTEGER :: l,n  ! Index variables.

REAL :: frac_old(land_pts,nnpft)
        ! PFT fraction before this call updates veg_state%frac.
REAL :: vegC_pft_old(land_pts,nnpft)
        ! Whole-PFT carbon, including seeds, per gridbox area before this
        ! call. Used to derive the implicit litter flux below. (kg C m-2)
REAL :: vegC_pft_new
        ! Whole-PFT carbon, including seeds, per gridbox area. (kg C m-2)
REAL :: frac_above_mclass1(land_pts,nnpft)
        ! frac_above at the moment each PFT's lowest mass class was
        ! processed (see veg3_canopy_frac).
REAL :: area_scale
        ! Old/new top-down fraction ratio for conserving gridbox fluxes.
REAL :: npp_pft_gb
        ! Whole-PFT NPP per gridbox area. (kg C m-2 (360d)-1)
REAL :: luc_c_ag_rate
        ! Above-ground LUC carbon transfer rate. (kg C m-2 s-1)

!-----------------------------------------------------------------------------
!end of header

frac_old(:,:) = veg_state%frac(:,1:nnpft)
IF (PRESENT(frac_before)) frac_old(:,:) = frac_before(:,:)
IF (PRESENT(vegC_pft_before)) THEN
  vegC_pft_old(:,:) = vegC_pft_before(:,:)
ELSE
  DO n = 1,nnpft
    DO l = 1,land_pts
      vegC_pft_old(l,n) = SUM(                                                 &
        red_state%plantNumDensity(l,n,1:red_parms%mclass(n))                   &
        * red_state%mass_cohort(n,1:red_parms%mclass(n)))                      &
        + red_state%seedNumDensity(l,n) * red_parms%mass_seed(n)
    END DO
  END DO
END IF

veg_state%vegCpft(:,:)  = 0.0
veg_state%lai_bal(:,:)  = 0.0
veg_state%canht(:,:)    = 0.0
veg_state%vegC(:) = 0.0
veg_state%litC(:) = 0.0
veg_state%lit_c_ag_pft(:,:) = 0.0
veg_state%npp_n_gb(:) = 0.0
veg_state%npp_gb(:) = 0.0

! Estimate the vegetation fraction and CAI.
CALL veg3_canopy_frac(land_pts, nnpft, nmasst, veg3_ctrl%npft_totmclass,       &
  red_state%order_pft_desc, red_state%order_mclass_desc, red_parms%k_cai,      &
  veg_state%frac_tile_excl, red_state%crwn_area_mass,                          &
  red_state%plantNumDensity, red_state%frac_mass, red_state%CAI_mass,          &
  veg_state%frac(:,1:nnpft), veg_state%cai, frac_above_mclass1,                &
  red_state%CAI_intra_mass)

! Diagnose the intra- and inter-PFT overlap groups for the new population.
CALL veg3_canopy_intra_inter_density(land_pts, nnpft, nmasst,                  &
  red_state%crwn_area_mass, red_state%plantNumDensity,                         &
  red_state%CAI_intra_mass, red_state%plantNumDensity_intra,                   &
  red_state%plantNumDensity_inter)

DO n = 1,nnpft
  DO l = 1,land_pts

    ! Whole-population carbon diagnostics and intra-PFT means use separate
    ! weights and normalisations.
    CALL pft_mean_from_mass_class(                                             &
      !IN sizing
      red_parms%mclass(n),                                                     &
      !IN mass-cohort properties
      red_state%plantNumDensity(l,n,1:red_parms%mclass(n)),                    &
      red_state%mass_cohort(n,1:red_parms%mclass(n)),                          &
      red_state%lai_bal_mass(n,1:red_parms%mclass(n)),                         &
      red_state%ht_mass(n,1:red_parms%mclass(n)),                              &
      red_state%leaf_mass(n,1:red_parms%mclass(n)),                            &
      red_state%froot_mass(n,1:red_parms%mclass(n)),                           &
      red_state%wood_mass(n,1:red_parms%mclass(n)),                            &
      red_state%crwn_area_mass(n,1:red_parms%mclass(n)),                       &
      !IN intra-PFT density and class fractions
      red_state%plantNumDensity_intra(l,n,1:red_parms%mclass(n)),              &
      red_state%frac_mass(l,n,1:red_parms%mclass(n)),                          &
      veg_state%frac(l,n),                                                     &
      !OUT fields
      veg_state%vegCpft(l,n),                                                  &
      veg_state%leafC(l,n),veg_state%rootC(l,n),veg_state%woodC(l,n),          &
      veg_state%vegCpft_intra(l,n),veg_state%leafC_intra(l,n),                 &
      veg_state%rootC_intra(l,n),veg_state%woodC_intra(l,n),                   &
      veg_state%canht(l,n),veg_state%lai_bal(l,n)                              &
      )

    ! Seeds are held as woody carbon of the PFT tile.
    red_state%seedC(l,n) = red_state%seedNumDensity(l,n)                       &
      * red_parms%mass_seed(n)
    vegC_pft_new = SUM(                                                        &
      red_state%plantNumDensity(l,n,1:red_parms%mclass(n))                     &
      * red_state%mass_cohort(n,1:red_parms%mclass(n)))                        &
      + red_state%seedC(l,n)
    IF (veg_state%frac(l,n) > 0.0) THEN
      veg_state%vegCpft(l,n) = veg_state%vegCpft(l,n)                          &
                               + red_state%seedC(l,n) / veg_state%frac(l,n)
      veg_state%woodC(l,n) = veg_state%woodC(l,n)                              &
                             + red_state%seedC(l,n) / veg_state%frac(l,n)
    END IF
    veg_state%lai(l,n)   = veg_state%phen(l,n) * veg_state%lai_bal(l,n)

    IF (PRESENT(frac_before)) THEN
      npp_pft_gb = veg_state%npp_dr_out(l,n) * frac_old(l,n)
      IF (PRESENT(luc_sow_c)) THEN
        npp_pft_gb = npp_pft_gb + luc_sow_c(l,n) * rsec_per_day * 360.0
      END IF
      luc_c_ag_rate = 0.0
      IF (PRESENT(luc_c_ag)) THEN
        luc_c_ag_rate = luc_c_ag(l,n)
        veg_state%lit_c_ag_pft(l,n) = luc_c_ag_rate * rsec_per_day * 360.0
      END IF
      ! NPP and turnover were evaluated on the old top-down tile area.
      ! Output and soil coupling use the new top-down area, not CAI.
      area_scale = 0.0
      IF (veg_state%frac(l,n) > 0.0) THEN
        area_scale = frac_old(l,n) / veg_state%frac(l,n)
      END IF
      veg_state%npp_dr_out(l,n) = veg_state%npp_dr_out(l,n) * area_scale
      veg_state%npp_dr_inter(l,n) = veg_state%npp_dr_inter(l,n) * area_scale
      veg_state%leaf_litC(l,n) = veg_state%leaf_litC(l,n) * area_scale
      veg_state%root_litC(l,n) = veg_state%root_litC(l,n) * area_scale
      veg_state%wood_litC(l,n) = veg_state%wood_litC(l,n) * area_scale

      ! Include all demographic and seed losses through the actual
      ! whole-population carbon change.
      IF (PRESENT(crop_product_c)) THEN
        luc_c_ag_rate = luc_c_ag_rate + crop_product_c(l,n)
      END IF
      CALL litCpft_implicit(npp_pft_gb, veg_state%frac(l,n),                   &
        vegC_pft_old(l,n), vegC_pft_new, veg3_ctrl%dt_red,                     &
        luc_c_ag_rate, red_state%litC_store(l,n), veg_state%litCpft(l,n))
    END IF

    ! Update bare soil, also subtracts from urban, lake and snow fractions
    veg_state%frac(l,soil) = MAX(0.0, 1.0 - SUM(veg_state%frac(l,1:nnpft)) -   &
                             veg_state%frac_tile_excl(l))

    ! Aggregate the per-PFT contributions to update the gridbox-level fields
    veg_state%vegC(l) = veg_state%vegC(l) + vegC_pft_new
    veg_state%npp_n_gb(l) = veg_state%npp_n_gb(l) + veg_state%npp_dr_out(l,n) *&
                            veg_state%frac(l,n)
    veg_state%npp_gb(l) = veg_state%npp_gb(l) + veg_state%npp_dr_out(l,n) *    &
                          veg_state%frac(l,n) / (rsec_per_day * 360.0)
    veg_state%litC(l) = veg_state%litC(l) + veg_state%litCpft(l,n) *           &
                        veg_state%frac(l,n)

  END DO

END DO


RETURN
END SUBROUTINE red_veg3_couple

!-----------------------------------------------------------------------------
SUBROUTINE pft_mean_from_mass_class(                                           &
                !IN sizing
                mclass,                                                        &
                !IN mass-cohort properties
                plantNumDensity,mass_cohort,lai_bal_mass,ht_mass,              &
                leaf_mass,froot_mass,wood_mass,crwn_area_mass,                 &
                !IN intra-PFT density and exposed fraction by mass class
                plantNumDensity_intra,                                         &
                frac_mass,                                                     &
                !IN top-down PFT fraction
                frac,                                                          &
                !OUT fields, per unit frac (whole-population)
                vegCpft,leafC,rootC,woodC,                                     &
                !OUT intra-PFT physical means per PFT tile area
                vegCpft_intra,leafC_intra,rootC_intra,woodC_intra,             &
                canht,lai_bal                                                  &
                )
!-----------------------------------------------------------------------------
! Aggregates the plant number density across the mass class structure of a
! single PFT at a single point into the PFT mean physical properties.
!
! Whole-population carbon pools use plantNumDensity. Intra-PFT pools use
! plantNumDensity_intra, which excludes other-PFT canopy overlap but retains
! same-PFT overlap. Height is weighted by each class's exposed fraction; LAI and carbon
! pools are normalised by the top-down PFT fraction to give values per tile.
!-----------------------------------------------------------------------------
USE ereport_mod, ONLY: ereport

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
plantNumDensity(mclass),                                                       &
              !  Population density within each mass cohort. (m-2)
mass_cohort(mclass),                                                           &
              !  Mass of an individual member of each mass cohort. (kgC)
lai_bal_mass(mclass),                                                          &
              !  Balanced leaf area index of an individual member of each mass
              !  cohort. (m2 m-2)
ht_mass(mclass),                                                               &
              !  Height of an individual member of each mass cohort. (m)
leaf_mass(mclass),                                                             &
              !  Individual leaf carbon mass of each mass cohort. (kg C)
froot_mass(mclass),                                                            &
              !  Individual fine root carbon mass of each mass cohort. (kg C)
wood_mass(mclass),                                                             &
              !  Individual wood carbon mass of each mass cohort. (kg C)
crwn_area_mass(mclass),                                                        &
              !  Crown area of an individual member of each mass cohort.
              !  (m2)
plantNumDensity_intra(mclass),                                                 &
              !  Density excluding other-PFT overlap, including same-PFT
              !  overlap. (m-2 gridbox)
frac_mass(mclass),                                                             &
              !  Exposed PFT fraction contributed by each mass class. (-)
frac
              !  Total exposed, top-down PFT ground area fraction. (-)

!-----------------------------------------------------------------------------
! Reals with INTENT OUT
!-----------------------------------------------------------------------------
REAL, INTENT(OUT)    ::                                                        &
vegCpft,                                                                       &
              !  Total PFT carbon density per unit PFT ground area. (kg C m-2)
leafC,                                                                         &
              !  PFT leaf carbon density per unit PFT ground area. (kg C m-2)
rootC,                                                                         &
              !  PFT fine root carbon density per unit PFT ground area.
              !  (kg C m-2)
woodC,                                                                         &
              !  PFT wood carbon density per unit PFT ground area. (kg C m-2)
vegCpft_intra,                                                                 &
              !  Intra-PFT total carbon density per unit PFT tile area.
              !  (kg C m-2)
leafC_intra,                                                                   &
              !  Intra-PFT leaf carbon density per unit PFT tile area.
              !  (kg C m-2)
rootC_intra,                                                                   &
              !  Intra-PFT root carbon density per unit PFT tile area.
              !  (kg C m-2)
woodC_intra,                                                                   &
              !  Intra-PFT wood carbon density per unit PFT tile area.
              !  (kg C m-2)
canht,                                                                         &
              !  Physical canopy mean height. (m)
lai_bal
              !  Physical canopy mean balanced LAI per unit PFT area.
              !  (m2 m-2)

!-----------------------------------------------------------------------------
!Local Vars
!-----------------------------------------------------------------------------
INTEGER              :: k
REAL                 :: vegCpft_raw, leafC_raw, rootC_raw, woodC_raw
              ! Whole-population carbon sums per gridbox area (kg C m-2)
REAL                 :: vegCpft_intra_raw, leafC_intra_raw
              ! Intra-PFT carbon sums per gridbox area (kg C m-2)
REAL                 :: rootC_intra_raw, woodC_intra_raw
              ! Intra-PFT carbon sums per gridbox area (kg C m-2)
REAL                 :: canht_raw
              ! Sum of height weighted by exposed fraction (m)
REAL                 :: lai_bal_raw
              ! Intra-PFT balanced leaf area per gridbox area (m2 m-2)

!End of headers

! Initialise vars
vegCpft_raw    = 0.0
leafC_raw      = 0.0
rootC_raw      = 0.0
woodC_raw      = 0.0
vegCpft_intra_raw = 0.0
leafC_intra_raw   = 0.0
rootC_intra_raw   = 0.0
woodC_intra_raw   = 0.0
canht_raw         = 0.0
lai_bal_raw       = 0.0

DO k = 1, mclass
  vegCpft_raw   = vegCpft_raw   + plantNumDensity(k) * mass_cohort(k)
  leafC_raw     = leafC_raw     + plantNumDensity(k) * leaf_mass(k)
  rootC_raw     = rootC_raw     + plantNumDensity(k) * froot_mass(k)
  woodC_raw     = woodC_raw     + plantNumDensity(k) * wood_mass(k)
  canht_raw = canht_raw + frac_mass(k) * ht_mass(k)
  lai_bal_raw = lai_bal_raw + plantNumDensity_intra(k) *                       &
                crwn_area_mass(k) * lai_bal_mass(k)
  vegCpft_intra_raw = vegCpft_intra_raw +                                      &
                      plantNumDensity_intra(k) * mass_cohort(k)
  leafC_intra_raw = leafC_intra_raw +                                          &
                    plantNumDensity_intra(k) * leaf_mass(k)
  rootC_intra_raw = rootC_intra_raw +                                          &
                    plantNumDensity_intra(k) * froot_mass(k)
  woodC_intra_raw = woodC_intra_raw +                                          &
                    plantNumDensity_intra(k) * wood_mass(k)
END DO

IF (frac > 0.0) THEN
  vegCpft = vegCpft_raw / frac
  leafC   = leafC_raw   / frac
  rootC   = rootC_raw   / frac
  woodC   = woodC_raw   / frac
  canht   = canht_raw / frac
  lai_bal = lai_bal_raw / frac
  vegCpft_intra = vegCpft_intra_raw / frac
  leafC_intra   = leafC_intra_raw / frac
  rootC_intra   = rootC_intra_raw / frac
  woodC_intra   = woodC_intra_raw / frac
ELSE

  vegCpft = mass_cohort(1) / crwn_area_mass(1)
  leafC   = leaf_mass(1)  / crwn_area_mass(1)
  rootC   = froot_mass(1) / crwn_area_mass(1)
  woodC   = wood_mass(1)  / crwn_area_mass(1)
  canht   = ht_mass(1)
  lai_bal = lai_bal_mass(1)
  vegCpft_intra = vegCpft
  leafC_intra   = leafC
  rootC_intra   = rootC
  woodC_intra   = woodC

END IF

END SUBROUTINE pft_mean_from_mass_class
!-----------------------------------------------------------------------------

SUBROUTINE litCpft_implicit(npp_pft_gb, frac_flux, vegC_pft_old,               &
                             vegC_pft_new, dt, luc_c_ag, litC_store, litCpft)
!-----------------------------------------------------------------------------
! Derives the PFT litter flux implicitly from carbon conservation (NPP minus
! the change in standing PFT carbon, including seeds), rather than summing
! the explicit leaf/root/wood/mortality/seed litter fluxes:
!   litCpft = (npp_pft_gb - d(vegC_pft)/dt * rsec_per_day*360) / frac_flux
! frac_flux is the area used for flux output and soil coupling (frac_new).
! While frac_flux is zero the litter cannot reach the soil, so it is
! retained in litC_store and released once the PFT cover becomes positive.
!-----------------------------------------------------------------------------
USE conversions_mod, ONLY: rsec_per_day

IMPLICIT NONE

REAL, INTENT(IN)  :: npp_pft_gb
              !  PFT NPP per gridbox area. (kg C m-2 (360d)-1)
REAL, INTENT(IN)  :: frac_flux
              !  PFT fraction used to normalise the litter flux. (-)
REAL, INTENT(IN)  :: vegC_pft_old, vegC_pft_new
              !  PFT carbon, including seeds, per gridbox area before/after
              !  this call. (kg C m-2)
REAL, INTENT(IN)  :: dt
              !  Vegetation dynamics timestep over which growth was applied
              !  and the PFT carbon changed. (s)
REAL, INTENT(IN)  :: luc_c_ag
              ! Above-ground carbon transferred to wood products. (kg C m-2 s-1)
REAL, INTENT(IN OUT) :: litC_store
              !  Litter retained while the PFT has zero cover.
              !  (kg C m-2 per gridbox area)
REAL, INTENT(OUT) :: litCpft
              !  Implicit litter flux consistent with carbon conservation.
              !  (kg C m-2 (360d)-1)

REAL :: litC_gb
              !  Litter carbon released over the timestep per gridbox area.
              !  (kg C m-2)

!End of header

litC_gb = npp_pft_gb * dt / (rsec_per_day * 360.0)                             &
          - (vegC_pft_new - vegC_pft_old) - luc_c_ag * dt + litC_store

IF (frac_flux > 0.0) THEN
  litCpft    = litC_gb / (frac_flux * dt) * rsec_per_day * 360.0
  litC_store = 0.0
ELSE
  litCpft    = 0.0
  litC_store = litC_gb
END IF

END SUBROUTINE litCpft_implicit
!-----------------------------------------------------------------------------

END MODULE veg3_field_mod
