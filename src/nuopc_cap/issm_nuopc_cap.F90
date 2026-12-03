module ISSM_NUOPC_CapMod

use, intrinsic :: iso_c_binding, only: c_associated, c_char, c_double, c_int, c_null_char, c_null_ptr, c_ptr
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite

use ESMF, only: ESMF_Clock, ESMF_ClockGet, ESMF_ClockSet, ESMF_COORDSYS_CART, ESMF_COORDSYS_SPH_DEG
use ESMF, only: ESMF_DistGrid, ESMF_DistGridCreate
use ESMF, only: ESMF_Field, ESMF_FieldCreate, ESMF_FieldGet
use ESMF, only: ESMF_Grid, ESMF_GridCreate
use ESMF, only: ESMF_GridComp, ESMF_GridCompGet, ESMF_GridCompSetEntryPoint
use ESMF, only: ESMF_LOGMSG_ERROR, ESMF_LOGMSG_INFO, ESMF_LogWrite
use ESMF, only: ESMF_Mesh, ESMF_MeshCreate
use ESMF, only: ESMF_MESHLOC_ELEMENT, ESMF_METHOD_INITIALIZE
use ESMF, only: ESMF_State, ESMF_StateGet
use ESMF, only: ESMF_SUCCESS, ESMF_TimeInterval, ESMF_TimeIntervalGet, ESMF_TimeIntervalSet
use ESMF, only: ESMF_KIND_R8, ESMF_TYPEKIND_R8, ESMF_VM, ESMF_VMAllReduce, ESMF_VMGet, ESMF_VMGetCurrent
use ESMF, only: ESMF_REDUCE_MAX, ESMF_REDUCE_MIN, ESMF_REDUCE_SUM

use NUOPC, only: NUOPC_AddNestedState, NUOPC_Advertise, NUOPC_CompAttributeSet, NUOPC_CompDerive
use NUOPC, only: NUOPC_CompFilterPhaseMap, NUOPC_CompAttributeGet
use NUOPC, only: NUOPC_CompSetEntryPoint, NUOPC_CompSpecialize
use NUOPC, only: NUOPC_IsConnected, NUOPC_Realize, NUOPC_SetAttribute
use NUOPC_Model, only: NUOPC_ModelGet
use NUOPC_Model, only: model_label_Advance        => label_Advance
use NUOPC_Model, only: model_label_CheckImport    => label_CheckImport
use NUOPC_Model, only: model_label_DataInitialize => label_DataInitialize
use NUOPC_Model, only: model_label_Finalize       => label_Finalize
use NUOPC_Model, only: model_routine_SS           => SetServices

implicit none
private

public :: SetServices

integer, parameter :: coord_dim = 2
integer, parameter :: nodes_per_element = 3
character(len=*), parameter :: glc_cplset_name = 'GLC1'
character(len=*), parameter :: default_scalar_field_name = 'cpl_scalars'
character(len=*), parameter :: import_melt_name = 'IceSheetBasalMeltRate'
character(len=*), parameter :: import_melt_stdname = 'IceSheetBasalMeltRate'
character(len=*), parameter :: import_mass_flux_name = 'IceSheetBasalMassFlux'
character(len=*), parameter :: import_mass_flux_stdname = 'IceSheetBasalMassFlux'
character(len=*), parameter :: import_heat_flux_name = 'IceSheetBasalHeatFlux'
character(len=*), parameter :: import_heat_flux_stdname = 'IceSheetBasalHeatFlux'
character(len=*), parameter :: import_salt_flux_name = 'IceSheetBasalSaltFlux'
character(len=*), parameter :: import_salt_flux_stdname = 'IceSheetBasalSaltFlux'
character(len=*), parameter :: import_interface_temp_name = 'IceSheetInterfaceTemperature'
character(len=*), parameter :: import_interface_temp_stdname = 'IceSheetInterfaceTemperature'
real(c_double), parameter :: rho_ice = 918.0_c_double
real(c_double), parameter :: max_valid_melt_rate = 1.0e-3_c_double
real(c_double), parameter :: thermo_missing_limit = 1.0e29_c_double
real(c_double), parameter :: max_valid_ice_thickness = 1.0e5_c_double
real(c_double), parameter :: max_valid_elevation = 1.0e7_c_double
real(c_double), parameter :: max_valid_mass_flux = 1.0_c_double
real(c_double), parameter :: max_valid_heat_flux = 1.0e7_c_double
real(c_double), parameter :: max_valid_salt_flux = 1.0_c_double
real(c_double), parameter :: max_valid_interface_temperature = 1.0e3_c_double
real(c_double), parameter :: ice_occupancy_tolerance = 1.0e-10_c_double
character(len=*), parameter :: export_thickness_name = 'iceThickness'
character(len=*), parameter :: export_thickness_stdname = 'IceSheetThickness'
character(len=*), parameter :: export_base_name = 'iceBase'
character(len=*), parameter :: export_base_stdname = 'IceSheetBaseElevation'
character(len=*), parameter :: export_bed_name = 'iceBed'
character(len=*), parameter :: export_bed_stdname = 'IceSheetBedElevation'
character(len=*), parameter :: export_rule_name = 'iceMeltRuleEligibility'
character(len=*), parameter :: export_floating_fraction_name = 'iceFloatingFraction'
character(len=*), parameter :: export_floating_fraction_stdname = 'IceSheetFloatingFraction'
character(len=*), parameter :: export_total_load_name = 'iceTotalLoadThickness'
character(len=*), parameter :: export_total_load_stdname = 'IceSheetTotalLoadThickness'
character(len=*), parameter :: export_floating_load_name = 'iceFloatingLoadThickness'
character(len=*), parameter :: export_floating_load_stdname = 'IceSheetFloatingLoadThickness'
character(len=*), parameter :: export_grounded_fraction_name = 'iceGroundedFraction'
character(len=*), parameter :: export_grounded_fraction_stdname = 'IceSheetGroundedFraction'
character(len=*), parameter :: export_surface_name = 'iceSurface'
character(len=*), parameter :: export_surface_stdname = 'IceSheetSurfaceElevation'
character(len=*), parameter :: export_mask_name = 'iceMask'
character(len=*), parameter :: export_mask_stdname = 'IceSheetMask'
character(len=*), parameter :: export_sg_area_name = 'Sg_area'
character(len=*), parameter :: export_sg_area_stdname = 'Sg_area'
character(len=*), parameter :: export_sg_icemask_name = 'Sg_icemask'
character(len=*), parameter :: export_sg_icemask_stdname = 'Sg_icemask'
character(len=*), parameter :: export_sg_icemask_fluxes_name = 'Sg_icemask_coupled_fluxes'
character(len=*), parameter :: export_sg_icemask_fluxes_stdname = 'Sg_icemask_coupled_fluxes'
character(len=*), parameter :: export_sg_covered_name = 'Sg_ice_covered'
character(len=*), parameter :: export_sg_covered_stdname = 'Sg_ice_covered'
character(len=*), parameter :: export_sg_topo_name = 'Sg_topo'
character(len=*), parameter :: export_sg_topo_stdname = 'Sg_topo'
character(len=*), parameter :: export_flgg_hflx_name = 'Flgg_hflx'
character(len=*), parameter :: export_flgg_hflx_stdname = 'Flgg_hflx'
character(len=*), parameter :: export_fgrg_rofl_name = 'Fgrg_rofl'
character(len=*), parameter :: export_fgrg_rofl_stdname = 'Fgrg_rofl'
character(len=*), parameter :: export_fgrg_rofi_name = 'Fgrg_rofi'
character(len=*), parameter :: export_fgrg_rofi_stdname = 'Fgrg_rofi'

type issm_cap_state_type
  type(c_ptr) :: handle = c_null_ptr
  type(ESMF_Mesh) :: mesh
  type(ESMF_State) :: glc_import_state
  type(ESMF_State) :: glc_export_state
  integer(c_int) :: mpi_comm = 0_c_int
  integer(c_int) :: node_count = 0_c_int
  integer(c_int) :: global_node_count = 0_c_int
  integer(c_int) :: element_count = 0_c_int
  integer(c_int) :: global_element_count = 0_c_int
  integer :: local_pet = -1
  integer :: scalar_field_count = 0
  integer :: scalar_idx_grid_nx = 0
  integer :: scalar_idx_grid_ny = 0
  integer :: scalar_idx_next_sw_cday = 0
  integer :: scalar_idx_precip_factor = 0
  logical :: mesh_created = .false.
  logical :: write_restart = .false.
  logical :: restart_on_initialize = .false.
  logical :: versioned_checkpoints = .false.
  logical :: require_melt_import = .true.
  logical :: require_thermo_import = .false.
  logical :: area_weighted_melt_projection = .false.
  logical :: operator_consistent_element_forcing = .false.
  logical :: melt_diagnostics = .false.
  logical :: mapping_diagnostics = .false.
  logical :: cartesian_coupling_mesh = .false.
  logical :: geometry_exports_are_elemental = .false.
  logical :: m20_freeze_grounding = .false.
  logical :: sensitivity_fixed_geometry = .false.
  logical :: sensitivity_exports_initialized = .false.
  character(len=256) :: sensitivity_restart_directory = 'RESTART'
  character(len=4096) :: sensitivity_base_export_file = ''
  integer :: advance_count = 0
  integer :: last_restart_advance = -1
  integer :: status_diagnostics_interval = 0
  integer :: melt_diagnostics_interval = 1
  integer :: restart_interval_steps = 0
  integer :: issm_advance_seconds = 0
  real(c_double) :: mesh_coordinate_scale = 1.0e-3_c_double
  real(c_double) :: native_rho_ice = 0.0_c_double
  character(len=64) :: scalar_field_name = default_scalar_field_name
  character(len=64) :: m20_melt_rule_override = ''
  integer(c_int), allocatable :: node_ids(:)
  integer(c_int), allocatable :: node_owners(:)
  integer(c_int), allocatable :: element_ids(:)
  integer(c_int), allocatable :: element_types(:)
  integer(c_int), allocatable :: element_conn(:)
  real(c_double), allocatable :: node_coords(:)
  real(c_double), allocatable :: element_coords(:)
  real(c_double), allocatable :: element_areas(:)
  real(c_double), allocatable :: import_melt(:)
  real(c_double), allocatable :: import_melt_elements(:)
  real(c_double), allocatable :: import_mass_flux_elements(:)
  real(c_double), allocatable :: import_heat_flux_elements(:)
  real(c_double), allocatable :: import_salt_flux_elements(:)
  real(c_double), allocatable :: import_interface_temp_elements(:)
  real(c_double), allocatable :: element_floating_fraction(:)
  real(c_double), allocatable :: element_melt_rule_eligibility(:)
  real(c_double), allocatable :: retained_melt(:)
  real(c_double), allocatable :: export_thickness(:)
  real(c_double), allocatable :: export_base(:)
  real(c_double), allocatable :: export_bed(:)
  real(c_double), allocatable :: export_floating_fraction(:)
  real(c_double), allocatable :: export_floating_load(:)
  real(c_double), allocatable :: export_total_load(:)
  real(c_double), allocatable :: export_grounded_fraction(:)
  real(c_double), allocatable :: export_surface(:)
  real(c_double), allocatable :: export_mask(:)
  real(c_double), allocatable :: export_thickness_elements(:)
  real(c_double), allocatable :: export_base_elements(:)
  real(c_double), allocatable :: export_bed_elements(:)
  real(c_double), allocatable :: export_floating_fraction_elements(:)
  real(c_double), allocatable :: export_floating_load_elements(:)
  real(c_double), allocatable :: export_total_load_elements(:)
  real(c_double), allocatable :: export_grounded_fraction_elements(:)
  real(c_double), allocatable :: export_surface_elements(:)
  real(c_double), allocatable :: export_mask_elements(:)
end type issm_cap_state_type

type(issm_cap_state_type), save :: cap_state

interface
  function ISSM_NUOPC_CreateFromCase(case_dir, model_name, solution_name, restart_directory, &
    restart_pointer, restart_basename, mpi_comm_f, restart_on_initialize, versioned_checkpoints) &
    bind(C, name='ISSM_NUOPC_CreateFromCase') result(handle)
    import :: c_char, c_int, c_ptr
    character(kind=c_char), intent(in) :: case_dir(*)
    character(kind=c_char), intent(in) :: model_name(*)
    character(kind=c_char), intent(in) :: solution_name(*)
    character(kind=c_char), intent(in) :: restart_directory(*)
    character(kind=c_char), intent(in) :: restart_pointer(*)
    character(kind=c_char), intent(in) :: restart_basename(*)
    integer(c_int), value, intent(in) :: mpi_comm_f
    integer(c_int), value, intent(in) :: restart_on_initialize
    integer(c_int), value, intent(in) :: versioned_checkpoints
    type(c_ptr) :: handle
  end function ISSM_NUOPC_CreateFromCase

  subroutine ISSM_NUOPC_Destroy(handle) bind(C, name='ISSM_NUOPC_Destroy')
    import :: c_ptr
    type(c_ptr), value, intent(in) :: handle
  end subroutine ISSM_NUOPC_Destroy

  subroutine ISSM_NUOPC_WriteRestart(handle) bind(C, name='ISSM_NUOPC_WriteRestart')
    import :: c_ptr
    type(c_ptr), value, intent(in) :: handle
  end subroutine ISSM_NUOPC_WriteRestart

  subroutine ISSM_NUOPC_ConfigureM20Diagnostic(handle, melt_rule, freeze_grounding) &
    bind(C, name='ISSM_NUOPC_ConfigureM20Diagnostic')
    import :: c_ptr, c_char, c_int
    type(c_ptr), value, intent(in) :: handle
    character(kind=c_char), intent(in) :: melt_rule(*)
    integer(c_int), value, intent(in) :: freeze_grounding
  end subroutine ISSM_NUOPC_ConfigureM20Diagnostic

  subroutine ISSM_NUOPC_GetMeshCounts(handle, num_nodes, num_elements) bind(C, name='ISSM_NUOPC_GetMeshCounts')
    import :: c_ptr, c_int
    type(c_ptr), value, intent(in) :: handle
    integer(c_int), intent(out) :: num_nodes
    integer(c_int), intent(out) :: num_elements
  end subroutine ISSM_NUOPC_GetMeshCounts

  subroutine ISSM_NUOPC_GetMeshNodes(handle, node_ids, node_owners, node_coords) bind(C, name='ISSM_NUOPC_GetMeshNodes')
    import :: c_ptr, c_int, c_double
    type(c_ptr), value, intent(in) :: handle
    integer(c_int), intent(out) :: node_ids(*)
    integer(c_int), intent(out) :: node_owners(*)
    real(c_double), intent(out) :: node_coords(*)
  end subroutine ISSM_NUOPC_GetMeshNodes

  subroutine ISSM_NUOPC_GetMeshElements(handle, elem_ids, elem_types, elem_conn) &
    bind(C, name='ISSM_NUOPC_GetMeshElements')
    import :: c_ptr, c_int
    type(c_ptr), value, intent(in) :: handle
    integer(c_int), intent(out) :: elem_ids(*)
    integer(c_int), intent(out) :: elem_types(*)
    integer(c_int), intent(out) :: elem_conn(*)
  end subroutine ISSM_NUOPC_GetMeshElements

  subroutine ISSM_NUOPC_GetIceDensity(handle, density) bind(C, name='ISSM_NUOPC_GetIceDensity')
    import :: c_ptr, c_double
    type(c_ptr), value, intent(in) :: handle
    real(c_double), intent(out) :: density
  end subroutine ISSM_NUOPC_GetIceDensity

  subroutine ISSM_NUOPC_GetLastMassLedger(handle, basal_standard, basal_selected, &
      floating_assembled, grounded_assembled, fractional_proxy, thickness_floor, &
      assembly_samples, postsolve_samples, melt_style, stabilization) &
      bind(C, name='ISSM_NUOPC_GetLastMassLedger')
    import :: c_ptr, c_double, c_int
    type(c_ptr), value, intent(in) :: handle
    real(c_double), intent(out) :: basal_standard, basal_selected, floating_assembled
    real(c_double), intent(out) :: grounded_assembled, fractional_proxy, thickness_floor
    integer(c_int), intent(out) :: assembly_samples, postsolve_samples, melt_style, stabilization
  end subroutine ISSM_NUOPC_GetLastMassLedger

  subroutine ISSM_NUOPC_ImportFloatingMelt(handle, melt_rate, size) bind(C, name='ISSM_NUOPC_ImportFloatingMelt')
    import :: c_ptr, c_double, c_int
    type(c_ptr), value, intent(in) :: handle
    real(c_double), intent(in) :: melt_rate(*)
    integer(c_int), value, intent(in) :: size
  end subroutine ISSM_NUOPC_ImportFloatingMelt

  subroutine ISSM_NUOPC_ImportFloatingMeltElements(handle, melt_rate, size) &
    bind(C, name='ISSM_NUOPC_ImportFloatingMeltElements')
    import :: c_ptr, c_double, c_int
    type(c_ptr), value, intent(in) :: handle
    real(c_double), intent(in) :: melt_rate(*)
    integer(c_int), value, intent(in) :: size
  end subroutine ISSM_NUOPC_ImportFloatingMeltElements

  subroutine ISSM_NUOPC_RequireExternalFloatingMelt(handle) bind(C, name='ISSM_NUOPC_RequireExternalFloatingMelt')
    import :: c_ptr
    type(c_ptr), value, intent(in) :: handle
  end subroutine ISSM_NUOPC_RequireExternalFloatingMelt

  subroutine ISSM_NUOPC_ExportFloatingMelt(handle, melt_rate, size) bind(C, name='ISSM_NUOPC_ExportFloatingMelt')
    import :: c_ptr, c_double, c_int
    type(c_ptr), value, intent(in) :: handle
    real(c_double), intent(out) :: melt_rate(*)
    integer(c_int), value, intent(in) :: size
  end subroutine ISSM_NUOPC_ExportFloatingMelt

  subroutine ISSM_NUOPC_ExportThickness(handle, thickness, size) bind(C, name='ISSM_NUOPC_ExportThickness')
    import :: c_ptr, c_double, c_int
    type(c_ptr), value, intent(in) :: handle
    real(c_double), intent(out) :: thickness(*)
    integer(c_int), value, intent(in) :: size
  end subroutine ISSM_NUOPC_ExportThickness

  subroutine ISSM_NUOPC_ExportBase(handle, base, size) bind(C, name='ISSM_NUOPC_ExportBase')
    import :: c_ptr, c_double, c_int
    type(c_ptr), value, intent(in) :: handle
    real(c_double), intent(out) :: base(*)
    integer(c_int), value, intent(in) :: size
  end subroutine ISSM_NUOPC_ExportBase

  subroutine ISSM_NUOPC_ExportBed(handle, bed, size) bind(C, name='ISSM_NUOPC_ExportBed')
    import :: c_ptr, c_double, c_int
    type(c_ptr), value, intent(in) :: handle
    real(c_double), intent(out) :: bed(*)
    integer(c_int), value, intent(in) :: size
  end subroutine ISSM_NUOPC_ExportBed

  subroutine ISSM_NUOPC_ExportFloatingFraction(handle, floating_fraction, size) &
    bind(C, name='ISSM_NUOPC_ExportFloatingFraction')
    import :: c_ptr, c_double, c_int
    type(c_ptr), value, intent(in) :: handle
    real(c_double), intent(out) :: floating_fraction(*)
    integer(c_int), value, intent(in) :: size
  end subroutine ISSM_NUOPC_ExportFloatingFraction

  subroutine ISSM_NUOPC_ExportElementFloatingFraction(handle, floating_fraction, size) &
    bind(C, name='ISSM_NUOPC_ExportElementFloatingFraction')
    import :: c_ptr, c_double, c_int
    type(c_ptr), value, intent(in) :: handle
    real(c_double), intent(out) :: floating_fraction(*)
    integer(c_int), value, intent(in) :: size
  end subroutine ISSM_NUOPC_ExportElementFloatingFraction

  subroutine ISSM_NUOPC_ExportElementMeltRuleEligibility(handle, eligibility, size, melt_style) &
    bind(C, name='ISSM_NUOPC_ExportElementMeltRuleEligibility')
    import :: c_ptr, c_double, c_int
    type(c_ptr), value, intent(in) :: handle
    real(c_double), intent(out) :: eligibility(*)
    integer(c_int), value, intent(in) :: size
    integer(c_int), intent(out) :: melt_style
  end subroutine ISSM_NUOPC_ExportElementMeltRuleEligibility

  subroutine ISSM_NUOPC_ExportGroundedFraction(handle, grounded_fraction, size) &
    bind(C, name='ISSM_NUOPC_ExportGroundedFraction')
    import :: c_ptr, c_double, c_int
    type(c_ptr), value, intent(in) :: handle
    real(c_double), intent(out) :: grounded_fraction(*)
    integer(c_int), value, intent(in) :: size
  end subroutine ISSM_NUOPC_ExportGroundedFraction

  subroutine ISSM_NUOPC_ExportSurface(handle, surface, size) bind(C, name='ISSM_NUOPC_ExportSurface')
    import :: c_ptr, c_double, c_int
    type(c_ptr), value, intent(in) :: handle
    real(c_double), intent(out) :: surface(*)
    integer(c_int), value, intent(in) :: size
  end subroutine ISSM_NUOPC_ExportSurface

  subroutine ISSM_NUOPC_ExportMask(handle, mask, size) bind(C, name='ISSM_NUOPC_ExportMask')
    import :: c_ptr, c_double, c_int
    type(c_ptr), value, intent(in) :: handle
    real(c_double), intent(out) :: mask(*)
    integer(c_int), value, intent(in) :: size
  end subroutine ISSM_NUOPC_ExportMask

  subroutine ISSM_NUOPC_Advance(handle, dt_seconds) bind(C, name='ISSM_NUOPC_Advance')
    import :: c_ptr, c_double
    type(c_ptr), value, intent(in) :: handle
    real(c_double), value, intent(in) :: dt_seconds
  end subroutine ISSM_NUOPC_Advance
end interface

contains

subroutine SetServices(gcomp, rc)
  type(ESMF_GridComp) :: gcomp
  integer, intent(out) :: rc

  rc = ESMF_SUCCESS

  call NUOPC_CompDerive(gcomp, model_routine_SS, rc=rc)
  if (rc /= ESMF_SUCCESS) return

  call ESMF_GridCompSetEntryPoint(gcomp, ESMF_METHOD_INITIALIZE, userRoutine=InitializeP0, phase=0, rc=rc)
  if (rc /= ESMF_SUCCESS) return

  call NUOPC_CompSetEntryPoint(gcomp, ESMF_METHOD_INITIALIZE, &
    phaseLabelList=(/'IPDv03p1'/), userRoutine=InitializeAdvertise, rc=rc)
  if (rc /= ESMF_SUCCESS) return

  call NUOPC_CompSetEntryPoint(gcomp, ESMF_METHOD_INITIALIZE, &
    phaseLabelList=(/'IPDv03p3'/), userRoutine=InitializeRealize, rc=rc)
  if (rc /= ESMF_SUCCESS) return

  call NUOPC_CompSpecialize(gcomp, specLabel=model_label_DataInitialize, specRoutine=DataInitialize, rc=rc)
  if (rc /= ESMF_SUCCESS) return

  call NUOPC_CompSpecialize(gcomp, specLabel=model_label_CheckImport, specRoutine=CheckImportNoOp, rc=rc)
  if (rc /= ESMF_SUCCESS) return

  call NUOPC_CompSpecialize(gcomp, specLabel=model_label_Advance, specRoutine=ModelAdvance, rc=rc)
  if (rc /= ESMF_SUCCESS) return

  call NUOPC_CompSpecialize(gcomp, specLabel=model_label_Finalize, specRoutine=FinalizeModel, rc=rc)
end subroutine SetServices

subroutine InitializeP0(gcomp, importState, exportState, clock, rc)
  type(ESMF_GridComp) :: gcomp
  type(ESMF_State) :: importState
  type(ESMF_State) :: exportState
  type(ESMF_Clock) :: clock
  integer, intent(out) :: rc

  rc = ESMF_SUCCESS
  call NUOPC_CompFilterPhaseMap(gcomp, ESMF_METHOD_INITIALIZE, acceptStringList=(/'IPDv03p'/), rc=rc)
end subroutine InitializeP0

subroutine InitializeAdvertise(gcomp, importState, exportState, clock, rc)
  type(ESMF_GridComp) :: gcomp
  type(ESMF_State) :: importState
  type(ESMF_State) :: exportState
  type(ESMF_Clock) :: clock
  integer, intent(out) :: rc

  type(ESMF_VM) :: vm
  logical :: is_present
  logical :: is_set
  integer :: mpi_comm_local
  integer :: local_element_count(1)
  integer :: global_element_count(1)
  character(len=512) :: message
  character(len=256) :: case_dir
  character(len=256) :: model_name
  character(len=256) :: solution_name
  character(len=256) :: restart_directory
  character(len=256) :: restart_pointer
  character(len=256) :: restart_basename
  character(len=32) :: value

  rc = ESMF_SUCCESS
  case_dir = ''
  model_name = ''
  solution_name = 'TransientSolution'
  restart_directory = ''
  restart_pointer = ''
  restart_basename = ''
  mpi_comm_local = 0

  call ESMF_GridCompGet(gcomp, vm=vm, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call ESMF_VMGet(vm, mpiCommunicator=mpi_comm_local, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  cap_state%mpi_comm = int(mpi_comm_local, c_int)

  call RequireAttribute(gcomp, 'case_dir', case_dir, rc)
  if (rc /= ESMF_SUCCESS) return
  call RequireAttribute(gcomp, 'model_name', model_name, rc)
  if (rc /= ESMF_SUCCESS) return

  call NUOPC_CompAttributeGet(gcomp, name='solution_name', value=solution_name, &
    isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (.not. is_present .or. .not. is_set) solution_name = 'TransientSolution'

  call ReadOptionalStringAttribute(gcomp, 'restart_directory', restart_directory, rc)
  if (len_trim(restart_directory)>0) &
    cap_state%sensitivity_restart_directory=restart_directory
  if (rc /= ESMF_SUCCESS) return
  call ReadOptionalStringAttribute(gcomp, 'restart_pointer', restart_pointer, rc)
  if (rc /= ESMF_SUCCESS) return
  call ReadOptionalStringAttribute(gcomp, 'restart_basename', restart_basename, rc)
  if (rc /= ESMF_SUCCESS) return

  call NUOPC_CompAttributeGet(gcomp, name='write_restart', value=value, isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  cap_state%write_restart = is_present .and. is_set .and. IsTrue(value)

  call NUOPC_CompAttributeGet(gcomp, name='restart_on_initialize', value=value, &
    isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  cap_state%restart_on_initialize = is_present .and. is_set .and. IsTrue(value)

  call NUOPC_CompAttributeGet(gcomp, name='M18VersionedCheckpoints', value=value, &
    isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  cap_state%versioned_checkpoints = is_present .and. is_set .and. IsTrue(value)

  call NUOPC_CompAttributeGet(gcomp, name='require_melt_import', value=value, isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (is_present .and. is_set) cap_state%require_melt_import = IsTrue(value)

  call NUOPC_CompAttributeGet(gcomp, name='require_thermo_import', value=value, &
    isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (is_present .and. is_set) cap_state%require_thermo_import = IsTrue(value)
  if (cap_state%require_thermo_import) cap_state%require_melt_import = .true.

  call NUOPC_CompAttributeGet(gcomp, name='M19AreaWeightedProjection', value=value, &
    isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (is_present .and. is_set) cap_state%area_weighted_melt_projection = IsTrue(value)

  call NUOPC_CompAttributeGet(gcomp, name='M19OperatorConsistentElementForcing', value=value, &
    isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (is_present .and. is_set) cap_state%operator_consistent_element_forcing = IsTrue(value)

  call NUOPC_CompAttributeGet(gcomp, name='melt_diagnostics', value=value, isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (is_present .and. is_set) cap_state%melt_diagnostics = IsTrue(value)
  call NUOPC_CompAttributeGet(gcomp, name='M20MappingDiagnostics', value=value, &
    isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (is_present .and. is_set) cap_state%mapping_diagnostics = IsTrue(value)
  call NUOPC_CompAttributeGet(gcomp, name='M20CartesianCouplingMesh', value=value, &
    isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (is_present .and. is_set) cap_state%cartesian_coupling_mesh = IsTrue(value)
  call NUOPC_CompAttributeGet(gcomp, name='M20FreezeGrounding', value=value, &
    isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (is_present .and. is_set) cap_state%m20_freeze_grounding = IsTrue(value)
  call NUOPC_CompAttributeGet(gcomp, name='SensitivityFixedGeometry', value=value, &
    isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (is_present .and. is_set) cap_state%sensitivity_fixed_geometry = IsTrue(value)
  call ReadOptionalStringAttribute(gcomp, 'SensitivityBaseExportFile', &
    cap_state%sensitivity_base_export_file, rc)
  if (rc /= ESMF_SUCCESS) return
  call ReadOptionalStringAttribute(gcomp, 'M20MeltRuleOverride', &
    cap_state%m20_melt_rule_override, rc)
  if (rc /= ESMF_SUCCESS) return
  call NUOPC_CompAttributeGet(gcomp, name='geometry_exports_are_elemental', value=value, &
    isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (is_present .and. is_set) cap_state%geometry_exports_are_elemental = IsTrue(value)
  call ReadOptionalIntegerAttribute(gcomp, 'melt_diagnostics_interval', &
    cap_state%melt_diagnostics_interval, rc)
  if (rc /= ESMF_SUCCESS) return
  if (cap_state%melt_diagnostics_interval <= 0) then
    rc = 1
    call LogError('ISSM_NUOPC: melt_diagnostics_interval must be positive')
    return
  end if
  call ReadOptionalIntegerAttribute(gcomp, 'status_diagnostics_interval', &
    cap_state%status_diagnostics_interval, rc)
  if (rc /= ESMF_SUCCESS) return
  if (cap_state%status_diagnostics_interval < 0) then
    rc = 1
    call LogError('ISSM_NUOPC: status_diagnostics_interval must be nonnegative')
    return
  end if
  call ReadOptionalIntegerAttribute(gcomp, 'restart_interval_steps', &
    cap_state%restart_interval_steps, rc)
  if (rc /= ESMF_SUCCESS) return
  if (cap_state%restart_interval_steps < 0) then
    rc = 1
    call LogError('ISSM_NUOPC: restart_interval_steps must be nonnegative')
    return
  end if
  call ReadOptionalIntegerAttribute(gcomp, 'issm_advance_seconds', cap_state%issm_advance_seconds, rc)
  if (rc /= ESMF_SUCCESS) return
  if (cap_state%issm_advance_seconds < 0) then
    rc = 1
    call LogError('ISSM_NUOPC: issm_advance_seconds must be positive when set')
    return
  end if
  call ReadOptionalRealAttribute(gcomp, 'mesh_coordinate_scale', cap_state%mesh_coordinate_scale, rc)
  if (rc /= ESMF_SUCCESS) return
  if (cap_state%mesh_coordinate_scale <= 0.0_c_double) then
    rc = 1
    call LogError('ISSM_NUOPC: mesh_coordinate_scale must be positive')
    return
  end if

  call NUOPC_CompAttributeGet(gcomp, name='ScalarFieldName', value=cap_state%scalar_field_name, &
    isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (.not. is_present .or. .not. is_set) cap_state%scalar_field_name = default_scalar_field_name
  call ReadOptionalIntegerAttribute(gcomp, 'ScalarFieldCount', cap_state%scalar_field_count, rc)
  if (rc /= ESMF_SUCCESS) return
  call ReadOptionalIntegerAttribute(gcomp, 'ScalarFieldIdxGridNX', cap_state%scalar_idx_grid_nx, rc)
  if (rc /= ESMF_SUCCESS) return
  call ReadOptionalIntegerAttribute(gcomp, 'ScalarFieldIdxGridNY', cap_state%scalar_idx_grid_ny, rc)
  if (rc /= ESMF_SUCCESS) return
  call ReadOptionalIntegerAttribute(gcomp, 'ScalarFieldIdxNextSwCday', cap_state%scalar_idx_next_sw_cday, rc)
  if (rc /= ESMF_SUCCESS) return
  call ReadOptionalIntegerAttribute(gcomp, 'ScalarFieldIdxPrecipFactor', cap_state%scalar_idx_precip_factor, rc)
  if (rc /= ESMF_SUCCESS) return

  cap_state%handle = ISSM_NUOPC_CreateFromCase( &
    trim(case_dir)//c_null_char, &
    trim(model_name)//c_null_char, &
    trim(solution_name)//c_null_char, &
    trim(restart_directory)//c_null_char, &
    trim(restart_pointer)//c_null_char, &
    trim(restart_basename)//c_null_char, &
    cap_state%mpi_comm, &
    merge(1_c_int, 0_c_int, cap_state%restart_on_initialize), &
    merge(1_c_int, 0_c_int, cap_state%versioned_checkpoints))
  if (.not. c_associated(cap_state%handle)) then
    call ESMF_LogWrite('ISSM_NUOPC: failed to create ISSM model handle', ESMF_LOGMSG_ERROR, rc=rc)
    return
  end if
  if (cap_state%m20_freeze_grounding .or. len_trim(cap_state%m20_melt_rule_override) > 0) then
    call ISSM_NUOPC_ConfigureM20Diagnostic(cap_state%handle, &
      trim(cap_state%m20_melt_rule_override)//c_null_char, &
      merge(1_c_int, 0_c_int, cap_state%m20_freeze_grounding))
  end if
  call ISSM_NUOPC_GetIceDensity(cap_state%handle, cap_state%native_rho_ice)
  if (.not. ieee_is_finite(cap_state%native_rho_ice) .or. &
      abs(cap_state%native_rho_ice-rho_ice) > 100.0_c_double*epsilon(rho_ice)*rho_ice) then
    rc = 1
    write(message,'(a,es14.6,a,es14.6)') 'ISSM_NUOPC: native ice density mismatch; native=', &
      cap_state%native_rho_ice, ' cap=', rho_ice
    call LogError(trim(message))
    return
  end if
  if (cap_state%require_melt_import) then
    call ISSM_NUOPC_RequireExternalFloatingMelt(cap_state%handle)
    call LogInfo('ISSM_NUOPC: validated generic prescribed floating melt forcing')
  end if

  call ISSM_NUOPC_GetMeshCounts(cap_state%handle, cap_state%node_count, cap_state%element_count)
  local_element_count(1) = int(cap_state%element_count)
  call ESMF_VMAllReduce(vm, sendData=local_element_count, recvData=global_element_count, count=1, &
    reduceflag=ESMF_REDUCE_SUM, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  cap_state%global_element_count = int(global_element_count(1), c_int)
  call AllocateCapState(rc)
  if (rc /= ESMF_SUCCESS) return

  write(message,'(a,a,a,a,a,i0,a,i0,a,i0,a,l1,a,l1,a,l1,a,l1)') &
    'ISSM_NUOPC: initialized model ', trim(model_name), &
    ' solution ', trim(solution_name), &
    ' nodes=', int(cap_state%node_count), &
    ' elements=', int(cap_state%element_count), &
    ' global_elements=', int(cap_state%global_element_count), &
    ' require_melt_import=', cap_state%require_melt_import, &
    ' require_thermo_import=', cap_state%require_thermo_import, &
    ' area_weighted_melt_projection=', cap_state%area_weighted_melt_projection, &
    ' operator_consistent_element_forcing=', cap_state%operator_consistent_element_forcing
  call LogInfo(trim(message))

  if (cap_state%scalar_field_count > 0) then
    call NUOPC_AddNestedState(importState, CplSet=glc_cplset_name, &
      nestedState=cap_state%glc_import_state, rc=rc)
    if (rc /= ESMF_SUCCESS) return
    call NUOPC_AddNestedState(exportState, CplSet=glc_cplset_name, &
      nestedState=cap_state%glc_export_state, rc=rc)
    if (rc /= ESMF_SUCCESS) return
  else
    cap_state%glc_import_state = importState
    cap_state%glc_export_state = exportState
  end if

  if (cap_state%scalar_field_count > 0) then
    call NUOPC_Advertise(cap_state%glc_import_state, standardName=trim(cap_state%scalar_field_name), &
      name=trim(cap_state%scalar_field_name), rc=rc)
    if (rc /= ESMF_SUCCESS) return
    call NUOPC_Advertise(cap_state%glc_export_state, standardName=trim(cap_state%scalar_field_name), &
      name=trim(cap_state%scalar_field_name), rc=rc)
    if (rc /= ESMF_SUCCESS) return
  end if

  if (cap_state%require_melt_import) then
    call NUOPC_Advertise( &
      cap_state%glc_import_state, &
      standardName=import_melt_stdname, &
      name=import_melt_name, &
      TransferOfferGeomObject='will provide', &
      SharePolicyField='share', &
      SharePolicyGeomObject='share', &
      rc=rc &
    )
    if (rc /= ESMF_SUCCESS) return
  end if
  if (cap_state%require_thermo_import) then
    call NUOPC_Advertise(cap_state%glc_import_state, standardName=import_mass_flux_stdname, &
      name=import_mass_flux_name, TransferOfferGeomObject='will provide', &
      SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
    if (rc /= ESMF_SUCCESS) return
    call NUOPC_Advertise(cap_state%glc_import_state, standardName=import_heat_flux_stdname, &
      name=import_heat_flux_name, TransferOfferGeomObject='will provide', &
      SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
    if (rc /= ESMF_SUCCESS) return
    call NUOPC_Advertise(cap_state%glc_import_state, standardName=import_salt_flux_stdname, &
      name=import_salt_flux_name, TransferOfferGeomObject='will provide', &
      SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
    if (rc /= ESMF_SUCCESS) return
    call NUOPC_Advertise(cap_state%glc_import_state, standardName=import_interface_temp_stdname, &
      name=import_interface_temp_name, TransferOfferGeomObject='will provide', &
      SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
    if (rc /= ESMF_SUCCESS) return
  end if
  call NUOPC_Advertise(cap_state%glc_export_state, standardName=export_thickness_stdname, &
    name=export_thickness_name, TransferOfferGeomObject='will provide', &
    SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call NUOPC_Advertise(cap_state%glc_export_state, standardName=export_base_stdname, &
    name=export_base_name, TransferOfferGeomObject='will provide', &
    SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call NUOPC_Advertise(cap_state%glc_export_state, standardName=export_bed_stdname, &
    name=export_bed_name, TransferOfferGeomObject='will provide', &
    SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call NUOPC_Advertise(cap_state%glc_export_state, standardName='IceSheetMeltRuleEligibility', &
    name=export_rule_name, TransferOfferGeomObject='will provide', &
    SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call NUOPC_Advertise(cap_state%glc_export_state, standardName=export_floating_fraction_stdname, &
    name=export_floating_fraction_name, TransferOfferGeomObject='will provide', &
    SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call NUOPC_Advertise(cap_state%glc_export_state, standardName=export_floating_load_stdname, &
    name=export_floating_load_name, TransferOfferGeomObject='will provide', &
    SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call NUOPC_Advertise(cap_state%glc_export_state, standardName=export_total_load_stdname, &
    name=export_total_load_name, TransferOfferGeomObject='will provide', &
    SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call NUOPC_Advertise(cap_state%glc_export_state, standardName=export_grounded_fraction_stdname, &
    name=export_grounded_fraction_name, TransferOfferGeomObject='will provide', &
    SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call NUOPC_Advertise(cap_state%glc_export_state, standardName=export_surface_stdname, &
    name=export_surface_name, TransferOfferGeomObject='will provide', &
    SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call NUOPC_Advertise(cap_state%glc_export_state, standardName=export_mask_stdname, &
    name=export_mask_name, TransferOfferGeomObject='will provide', &
    SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (cap_state%scalar_field_count > 0) then
    call NUOPC_Advertise(cap_state%glc_export_state, standardName=export_sg_area_stdname, &
      name=export_sg_area_name, TransferOfferGeomObject='will provide', &
      SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
    if (rc /= ESMF_SUCCESS) return
    call NUOPC_Advertise(cap_state%glc_export_state, standardName=export_sg_icemask_stdname, &
      name=export_sg_icemask_name, TransferOfferGeomObject='will provide', &
      SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
    if (rc /= ESMF_SUCCESS) return
    call NUOPC_Advertise(cap_state%glc_export_state, standardName=export_sg_icemask_fluxes_stdname, &
      name=export_sg_icemask_fluxes_name, TransferOfferGeomObject='will provide', &
      SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
    if (rc /= ESMF_SUCCESS) return
    call NUOPC_Advertise(cap_state%glc_export_state, standardName=export_sg_covered_stdname, &
      name=export_sg_covered_name, TransferOfferGeomObject='will provide', &
      SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
    if (rc /= ESMF_SUCCESS) return
    call NUOPC_Advertise(cap_state%glc_export_state, standardName=export_sg_topo_stdname, &
      name=export_sg_topo_name, TransferOfferGeomObject='will provide', &
      SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
    if (rc /= ESMF_SUCCESS) return
    call NUOPC_Advertise(cap_state%glc_export_state, standardName=export_flgg_hflx_stdname, &
      name=export_flgg_hflx_name, TransferOfferGeomObject='will provide', &
      SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
    if (rc /= ESMF_SUCCESS) return
    call NUOPC_Advertise(cap_state%glc_export_state, standardName=export_fgrg_rofl_stdname, &
      name=export_fgrg_rofl_name, TransferOfferGeomObject='will provide', &
      SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
    if (rc /= ESMF_SUCCESS) return
    call NUOPC_Advertise(cap_state%glc_export_state, standardName=export_fgrg_rofi_stdname, &
      name=export_fgrg_rofi_name, TransferOfferGeomObject='will provide', &
      SharePolicyField='share', SharePolicyGeomObject='share', rc=rc)
    if (rc /= ESMF_SUCCESS) return
  end if
end subroutine InitializeAdvertise

subroutine InitializeRealize(gcomp, importState, exportState, clock, rc)
  type(ESMF_GridComp) :: gcomp
  type(ESMF_State) :: importState
  type(ESMF_State) :: exportState
  type(ESMF_Clock) :: clock
  integer, intent(out) :: rc

  type(ESMF_VM) :: vm
  character(len=512) :: message
  integer :: local_max_node_id(1)
  integer :: global_max_node_id(1)
  integer :: node
  integer, allocatable :: local_node_owners(:)
  integer, allocatable :: global_node_owners(:)

  rc = ESMF_SUCCESS

  call ISSM_NUOPC_GetMeshNodes(cap_state%handle, cap_state%node_ids, cap_state%node_owners, &
    cap_state%node_coords)
  call ISSM_NUOPC_GetMeshElements(cap_state%handle, cap_state%element_ids, &
    cap_state%element_types, cap_state%element_conn)
  call BuildPhysicalElementAreas(rc)
  if (rc /= ESMF_SUCCESS) return

  ! ISSM includes shared partition-boundary vertices on more than one rank.
  ! The C API marks cloned copies with owner -1 and the unique native copy with
  ! its ISSM rank.  Propagate that native owner to every ESMF copy rather than
  ! assuming that the lowest rank containing a vertex is its owner.
  call ESMF_GridCompGet(gcomp, vm=vm, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call ESMF_VMGet(vm, localPet=cap_state%local_pet, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  local_max_node_id(1) = maxval(int(cap_state%node_ids))
  call ESMF_VMAllReduce(vm, sendData=local_max_node_id, recvData=global_max_node_id, count=1, &
    reduceflag=ESMF_REDUCE_MAX, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  cap_state%global_node_count = int(global_max_node_id(1), c_int)
  allocate(local_node_owners(global_max_node_id(1)))
  allocate(global_node_owners(global_max_node_id(1)))
  local_node_owners(:) = huge(cap_state%local_pet)
  do node = 1, int(cap_state%node_count)
    if (cap_state%node_owners(node) >= 0_c_int) then
      local_node_owners(cap_state%node_ids(node)) = int(cap_state%node_owners(node))
    end if
  end do
  call ESMF_VMAllReduce(vm, sendData=local_node_owners, recvData=global_node_owners, &
    count=global_max_node_id(1), reduceflag=ESMF_REDUCE_MIN, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (any(global_node_owners == huge(cap_state%local_pet))) then
    rc = 1
    call LogError('ISSM_NUOPC: native owner is missing for one or more mesh nodes')
    return
  end if
  do node = 1, int(cap_state%node_count)
    cap_state%node_owners(node) = int(global_node_owners(cap_state%node_ids(node)), c_int)
  end do
  deallocate(local_node_owners, global_node_owners)
  ! The idealized MOM mesh stores kilometer-valued Cartesian coordinates with
  ! spherical-degree metadata.  Apply the explicitly configured conversion to
  ! the ESMF representation while leaving ISSM's internal coordinates unchanged.
  cap_state%node_coords(:) = cap_state%node_coords(:) * cap_state%mesh_coordinate_scale
  write(message,'(a,es14.6,a,2(es14.6,a))') &
    'ISSM_NUOPC: mesh_coordinate_scale=', cap_state%mesh_coordinate_scale, &
    ' scaled_coordinate_range=[', minval(cap_state%node_coords), ',', &
    maxval(cap_state%node_coords), ']'
  call LogInfo(trim(message))
  call BuildElementCoordinates(rc)
  if (rc /= ESMF_SUCCESS) return

  if (cap_state%cartesian_coupling_mesh) then
    call LogInfo('ISSM_NUOPC: coupling mesh coordinate system=Cartesian')
    cap_state%mesh = ESMF_MeshCreate(parametricDim=2, spatialDim=2, coordSys=ESMF_COORDSYS_CART, &
         nodeIds=cap_state%node_ids, nodeCoords=cap_state%node_coords, &
         nodeOwners=cap_state%node_owners, elementIds=cap_state%element_ids, &
         elementTypes=cap_state%element_types, elementConn=cap_state%element_conn, &
         elementCoords=cap_state%element_coords, rc=rc)
  else
    call LogInfo('ISSM_NUOPC: coupling mesh coordinate system=spherical degrees')
    cap_state%mesh = ESMF_MeshCreate(parametricDim=2, spatialDim=2, coordSys=ESMF_COORDSYS_SPH_DEG, &
         nodeIds=cap_state%node_ids, nodeCoords=cap_state%node_coords, &
         nodeOwners=cap_state%node_owners, elementIds=cap_state%element_ids, &
         elementTypes=cap_state%element_types, elementConn=cap_state%element_conn, &
         elementCoords=cap_state%element_coords, rc=rc)
  end if
  if (rc /= ESMF_SUCCESS) return
  cap_state%mesh_created = .true.

  if (cap_state%scalar_field_count > 0) then
    call RealizeScalarField(cap_state%glc_import_state, rc)
    if (rc /= ESMF_SUCCESS) return
    call RealizeScalarField(cap_state%glc_export_state, rc)
    if (rc /= ESMF_SUCCESS) return
  end if

  if (cap_state%require_melt_import) then
    call RealizeField(cap_state%glc_import_state, import_melt_name, cap_state%mesh, rc)
    if (rc /= ESMF_SUCCESS) return
  end if
  if (cap_state%require_thermo_import) then
    call RealizeField(cap_state%glc_import_state, import_mass_flux_name, cap_state%mesh, rc)
    if (rc /= ESMF_SUCCESS) return
    call RealizeField(cap_state%glc_import_state, import_heat_flux_name, cap_state%mesh, rc)
    if (rc /= ESMF_SUCCESS) return
    call RealizeField(cap_state%glc_import_state, import_salt_flux_name, cap_state%mesh, rc)
    if (rc /= ESMF_SUCCESS) return
    call RealizeField(cap_state%glc_import_state, import_interface_temp_name, cap_state%mesh, rc)
    if (rc /= ESMF_SUCCESS) return
  end if
  call RealizeField(cap_state%glc_export_state, export_thickness_name, cap_state%mesh, rc)
  if (rc /= ESMF_SUCCESS) return
  call RealizeField(cap_state%glc_export_state, export_base_name, cap_state%mesh, rc)
  if (rc /= ESMF_SUCCESS) return
  call RealizeField(cap_state%glc_export_state, export_bed_name, cap_state%mesh, rc)
  if (rc /= ESMF_SUCCESS) return
  call RealizeField(cap_state%glc_export_state, export_rule_name, cap_state%mesh, rc)
  if (rc /= ESMF_SUCCESS) return
  call RealizeField(cap_state%glc_export_state, export_floating_fraction_name, cap_state%mesh, rc)
  if (rc /= ESMF_SUCCESS) return
  call RealizeField(cap_state%glc_export_state, export_floating_load_name, cap_state%mesh, rc)
  if (rc /= ESMF_SUCCESS) return
  call RealizeField(cap_state%glc_export_state, export_total_load_name, cap_state%mesh, rc)
  if (rc /= ESMF_SUCCESS) return
  call RealizeField(cap_state%glc_export_state, export_grounded_fraction_name, cap_state%mesh, rc)
  if (rc /= ESMF_SUCCESS) return
  call RealizeField(cap_state%glc_export_state, export_surface_name, cap_state%mesh, rc)
  if (rc /= ESMF_SUCCESS) return
  call RealizeField(cap_state%glc_export_state, export_mask_name, cap_state%mesh, rc)
  if (rc /= ESMF_SUCCESS) return
  if (cap_state%scalar_field_count > 0) then
    call RealizeField(cap_state%glc_export_state, export_sg_area_name, cap_state%mesh, rc)
    if (rc /= ESMF_SUCCESS) return
    call RealizeField(cap_state%glc_export_state, export_sg_icemask_name, cap_state%mesh, rc)
    if (rc /= ESMF_SUCCESS) return
    call RealizeField(cap_state%glc_export_state, export_sg_icemask_fluxes_name, cap_state%mesh, rc)
    if (rc /= ESMF_SUCCESS) return
    call RealizeField(cap_state%glc_export_state, export_sg_covered_name, cap_state%mesh, rc)
    if (rc /= ESMF_SUCCESS) return
    call RealizeField(cap_state%glc_export_state, export_sg_topo_name, cap_state%mesh, rc)
    if (rc /= ESMF_SUCCESS) return
    call RealizeField(cap_state%glc_export_state, export_flgg_hflx_name, cap_state%mesh, rc)
    if (rc /= ESMF_SUCCESS) return
    call RealizeField(cap_state%glc_export_state, export_fgrg_rofl_name, cap_state%mesh, rc)
    if (rc /= ESMF_SUCCESS) return
    call RealizeField(cap_state%glc_export_state, export_fgrg_rofi_name, cap_state%mesh, rc)
    if (rc /= ESMF_SUCCESS) return
  end if

  if (cap_state%scalar_field_count > 0) then
    call SetExportScalars(cap_state%glc_export_state, rc)
    if (rc /= ESMF_SUCCESS) return
  end if

  call RefreshExports(cap_state%glc_export_state, rc)
end subroutine InitializeRealize

subroutine DataInitialize(gcomp, rc)
  type(ESMF_GridComp) :: gcomp
  integer, intent(out) :: rc

  type(ESMF_Clock) :: clock
  type(ESMF_State) :: exportState

  rc = ESMF_SUCCESS
  call ESMF_GridCompGet(gcomp, clock=clock, exportState=exportState, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call ApplyAdvanceSecondsClock(gcomp, clock, rc)
  if (rc /= ESMF_SUCCESS) return
  call RefreshExports(cap_state%glc_export_state, rc)
  if (rc /= ESMF_SUCCESS) return
  call LogExportSummary('after initialize', rc)
  if (rc /= ESMF_SUCCESS) return
  call NUOPC_CompAttributeSet(gcomp, name='InitializeDataComplete', value='true', rc=rc)
end subroutine DataInitialize

subroutine ApplyAdvanceSecondsClock(gcomp, clock, rc)
  type(ESMF_GridComp) :: gcomp
  type(ESMF_Clock), intent(inout) :: clock
  integer, intent(out) :: rc

  type(ESMF_TimeInterval) :: time_step
  character(len=64) :: advance_seconds_text
  integer :: advance_seconds
  integer :: log_rc
  integer :: read_status
  logical :: is_present
  logical :: is_set

  rc = ESMF_SUCCESS

  call NUOPC_CompAttributeGet(gcomp, name='advance_seconds', value=advance_seconds_text, &
    isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (.not. is_present .or. .not. is_set) return

  read(advance_seconds_text, *, iostat=read_status) advance_seconds
  if (read_status /= 0 .or. advance_seconds <= 0) then
    rc = 1
    call ESMF_LogWrite('ISSM_NUOPC: invalid advance_seconds attribute', ESMF_LOGMSG_ERROR, rc=log_rc)
    return
  end if

  call ESMF_TimeIntervalSet(time_step, s=advance_seconds, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call ESMF_ClockSet(clock, timeStep=time_step, rc=rc)
end subroutine ApplyAdvanceSecondsClock

subroutine CheckImportNoOp(gcomp, rc)
  type(ESMF_GridComp) :: gcomp
  integer, intent(out) :: rc

  rc = ESMF_SUCCESS
end subroutine CheckImportNoOp

subroutine ModelAdvance(gcomp, rc)
  type(ESMF_GridComp) :: gcomp
  integer, intent(out) :: rc

  type(ESMF_Clock) :: clock
  type(ESMF_State) :: importState
  type(ESMF_State) :: exportState
  type(ESMF_TimeInterval) :: timeStep
  type(ESMF_Field) :: field
  real(ESMF_KIND_R8), pointer :: field_ptr(:)
  character(len=128) :: context
  character(len=1024) :: message
  character(len=64) :: advance_seconds_text
  integer :: clock_dt_seconds
  integer :: dt_seconds
  integer :: attr_dt_seconds
  integer :: log_rc
  integer :: read_status
  logical :: is_present
  logical :: is_set
  real(c_double) :: mapped_increment
  real(c_double) :: projected_increment
  real(c_double) :: cap_masked_increment
  real(c_double) :: native_increment
  real(c_double) :: fractional_pre_advance_proxy_increment
  real(c_double) :: rule_pre_advance_increment
  real(c_double) :: assembly_standard
  real(c_double) :: assembly_selected
  real(c_double) :: assembly_floating
  real(c_double) :: assembly_grounded
  real(c_double) :: assembly_fractional_proxy
  real(c_double) :: thickness_floor
  integer(c_int) :: assembly_samples
  integer(c_int) :: postsolve_samples
  integer(c_int) :: melt_style
  integer(c_int) :: stabilization

  rc = ESMF_SUCCESS

  call ESMF_GridCompGet(gcomp, clock=clock, importState=importState, exportState=exportState, rc=rc)
  if (rc /= ESMF_SUCCESS) return

  call ESMF_ClockGet(clock, timeStep=timeStep, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call ESMF_TimeIntervalGet(timeStep, s=clock_dt_seconds, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  dt_seconds = clock_dt_seconds

  call NUOPC_CompAttributeGet(gcomp, name='advance_seconds', value=advance_seconds_text, &
    isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (is_present .and. is_set) then
    read(advance_seconds_text, *, iostat=read_status) attr_dt_seconds
    if (read_status /= 0 .or. attr_dt_seconds <= 0) then
      rc = 1
      call ESMF_LogWrite('ISSM_NUOPC: invalid advance_seconds attribute', ESMF_LOGMSG_ERROR, rc=log_rc)
      return
    end if
    dt_seconds = attr_dt_seconds
  end if
  if (cap_state%issm_advance_seconds > 0) dt_seconds = cap_state%issm_advance_seconds

  if (cap_state%require_thermo_import) then
    call ESMF_StateGet(cap_state%glc_import_state, itemName=import_mass_flux_name, field=field, rc=rc)
    if (rc /= ESMF_SUCCESS) return
    call ESMF_FieldGet(field, farrayPtr=field_ptr, rc=rc)
    if (rc /= ESMF_SUCCESS) return
    if (size(field_ptr) /= int(cap_state%element_count)) then
      rc = 1
      call LogError('ISSM_NUOPC: IceSheetBasalMassFlux import has unexpected element count')
      return
    end if
    cap_state%import_mass_flux_elements(:) = field_ptr(:)

    call ESMF_StateGet(cap_state%glc_import_state, itemName=import_heat_flux_name, field=field, rc=rc)
    if (rc /= ESMF_SUCCESS) return
    call ESMF_FieldGet(field, farrayPtr=field_ptr, rc=rc)
    if (rc /= ESMF_SUCCESS) return
    if (size(field_ptr) /= int(cap_state%element_count)) then
      rc = 1
      call LogError('ISSM_NUOPC: IceSheetBasalHeatFlux import has unexpected element count')
      return
    end if
    cap_state%import_heat_flux_elements(:) = field_ptr(:)

    call ESMF_StateGet(cap_state%glc_import_state, itemName=import_salt_flux_name, field=field, rc=rc)
    if (rc /= ESMF_SUCCESS) return
    call ESMF_FieldGet(field, farrayPtr=field_ptr, rc=rc)
    if (rc /= ESMF_SUCCESS) return
    if (size(field_ptr) /= int(cap_state%element_count)) then
      rc = 1
      call LogError('ISSM_NUOPC: IceSheetBasalSaltFlux import has unexpected element count')
      return
    end if
    cap_state%import_salt_flux_elements(:) = field_ptr(:)

    call ESMF_StateGet(cap_state%glc_import_state, itemName=import_interface_temp_name, field=field, rc=rc)
    if (rc /= ESMF_SUCCESS) return
    call ESMF_FieldGet(field, farrayPtr=field_ptr, rc=rc)
    if (rc /= ESMF_SUCCESS) return
    if (size(field_ptr) /= int(cap_state%element_count)) then
      rc = 1
      call LogError('ISSM_NUOPC: IceSheetInterfaceTemperature import has unexpected element count')
      return
    end if
    cap_state%import_interface_temp_elements(:) = field_ptr(:)

    call ValidateThermoValues('IceSheetBasalMassFlux element import', &
      cap_state%import_mass_flux_elements, max_valid_mass_flux, rc)
    if (rc /= ESMF_SUCCESS) return
    call ValidateThermoValues('IceSheetBasalHeatFlux element import', &
      cap_state%import_heat_flux_elements, max_valid_heat_flux, rc)
    if (rc /= ESMF_SUCCESS) return
    call ValidateThermoValues('IceSheetBasalSaltFlux element import', &
      cap_state%import_salt_flux_elements, max_valid_salt_flux, rc)
    if (rc /= ESMF_SUCCESS) return
    call ValidateThermoValues('IceSheetInterfaceTemperature element import', &
      cap_state%import_interface_temp_elements, max_valid_interface_temperature, rc)
    if (rc /= ESMF_SUCCESS) return

    cap_state%import_melt_elements(:) = cap_state%import_mass_flux_elements(:) / rho_ice
    call ValidateSignedMeltValues('IceSheetBasalMassFlux-derived element melt', &
      cap_state%import_melt_elements, rc)
    if (rc /= ESMF_SUCCESS) return
    call AverageElementToNode(gcomp, cap_state%import_melt_elements, cap_state%import_melt, rc)
    if (rc /= ESMF_SUCCESS) return
    call ValidateSignedMeltValues('IceSheetBasalMassFlux-derived nodal melt', &
      cap_state%import_melt, rc)
    if (rc /= ESMF_SUCCESS) return
  else if (cap_state%require_melt_import) then
    call ESMF_StateGet(cap_state%glc_import_state, itemName=import_melt_name, field=field, rc=rc)
    if (rc /= ESMF_SUCCESS) return
    call ESMF_FieldGet(field, farrayPtr=field_ptr, rc=rc)
    if (rc /= ESMF_SUCCESS) return
    if (size(field_ptr) /= int(cap_state%element_count)) then
      rc = 1
      call LogError('ISSM_NUOPC: IceSheetBasalMeltRate import has unexpected element count')
      return
    end if
    cap_state%import_melt_elements(:) = field_ptr(:)
    call ValidateMeltValues('IceSheetBasalMeltRate element import', cap_state%import_melt_elements, rc)
    if (rc /= ESMF_SUCCESS) return
    call AverageElementToNode(gcomp, cap_state%import_melt_elements, cap_state%import_melt, rc)
    if (rc /= ESMF_SUCCESS) return
    call ValidateMeltValues('IceSheetBasalMeltRate nodal import', cap_state%import_melt, rc)
    if (rc /= ESMF_SUCCESS) return
  else
    cap_state%import_melt(:) = 0.0_c_double
    cap_state%import_melt_elements(:) = 0.0_c_double
  end if
  mapped_increment = sum(cap_state%import_melt_elements*cap_state%native_rho_ice* &
    cap_state%element_areas)*real(dt_seconds,c_double)
  projected_increment = NodalMassIncrement(cap_state%import_melt, dt_seconds)
  call ISSM_NUOPC_ExportElementFloatingFraction(cap_state%handle, &
    cap_state%element_floating_fraction, cap_state%element_count)
  if (.not. all(ieee_is_finite(cap_state%element_floating_fraction)) .or. &
      any(cap_state%element_floating_fraction < 0.0_c_double) .or. &
      any(cap_state%element_floating_fraction > 1.0_c_double)) then
    rc = 1
    call LogError('ISSM_NUOPC: invalid element floating fraction for basal-mass transfer')
    return
  end if
  fractional_pre_advance_proxy_increment = sum(cap_state%import_melt_elements*cap_state%native_rho_ice* &
    cap_state%element_areas*cap_state%element_floating_fraction)*real(dt_seconds,c_double)
  call ISSM_NUOPC_ExportElementMeltRuleEligibility(cap_state%handle, &
    cap_state%element_melt_rule_eligibility, cap_state%element_count, melt_style)
  if (.not. all(ieee_is_finite(cap_state%element_melt_rule_eligibility)) .or. &
      any(cap_state%element_melt_rule_eligibility < 0.0_c_double) .or. &
      any(cap_state%element_melt_rule_eligibility > 1.0_c_double)) then
    rc = 1
    call LogError('ISSM_NUOPC: invalid element melt-rule eligibility')
    return
  end if
  rule_pre_advance_increment = sum(cap_state%import_melt_elements*cap_state%native_rho_ice* &
    cap_state%element_areas*cap_state%element_melt_rule_eligibility)*real(dt_seconds,c_double)
  call WriteMappingDiagnostics(cap_state%advance_count + 1, rc)
  if (rc /= ESMF_SUCCESS) return
  if (cap_state%operator_consistent_element_forcing) then
    call ISSM_NUOPC_ImportFloatingMeltElements(cap_state%handle, &
      cap_state%import_melt_elements, cap_state%element_count)
    cap_masked_increment = mapped_increment
    native_increment = mapped_increment
  else
    call ISSM_NUOPC_ExportFloatingFraction(cap_state%handle, cap_state%export_floating_fraction, &
      cap_state%node_count)
    where (cap_state%export_floating_fraction <= 0.0_c_double)
      cap_state%import_melt = 0.0_c_double
    end where
    cap_masked_increment = NodalMassIncrement(cap_state%import_melt, dt_seconds)
    call ISSM_NUOPC_ImportFloatingMelt(cap_state%handle, cap_state%import_melt, cap_state%node_count)
    call ISSM_NUOPC_ExportFloatingMelt(cap_state%handle, cap_state%retained_melt, cap_state%node_count)
    call VerifyRetainedMelt(gcomp, rc)
    if (rc /= ESMF_SUCCESS) return
    native_increment = NodalMassIncrement(cap_state%retained_melt, dt_seconds)
  end if
  call LogCapMassLedger(gcomp, mapped_increment, projected_increment, cap_masked_increment, &
    native_increment, fractional_pre_advance_proxy_increment, rule_pre_advance_increment, &
    melt_style, dt_seconds, rc)
  if (rc /= ESMF_SUCCESS) return

  cap_state%advance_count = cap_state%advance_count + 1
  if (ShouldLogMeltDiagnostics()) then
    if (cap_state%require_thermo_import) then
      call LogThermoSummary('received element basal mass flux', &
        cap_state%import_mass_flux_elements, 'kg m-2 s-1', rc)
      if (rc /= ESMF_SUCCESS) return
      call LogThermoSummary('received element basal heat flux', &
        cap_state%import_heat_flux_elements, 'W m-2', rc)
      if (rc /= ESMF_SUCCESS) return
      call LogThermoSummary('received element basal salt flux', &
        cap_state%import_salt_flux_elements, 'kg m-2 s-1', rc)
      if (rc /= ESMF_SUCCESS) return
      call LogThermoSummary('received element interface temperature', &
        cap_state%import_interface_temp_elements, 'degC', rc)
      if (rc /= ESMF_SUCCESS) return
      call LogMeltSummary('signed element melt derived from mass flux', &
        cap_state%import_melt_elements, rc)
      if (rc /= ESMF_SUCCESS) return
    else if (cap_state%require_melt_import) then
      call LogMeltSummary('received element melt', cap_state%import_melt_elements, rc)
      if (rc /= ESMF_SUCCESS) return
    end if
    call LogMeltSummary('applied nodal melt before advance', cap_state%import_melt, rc)
    if (rc /= ESMF_SUCCESS) return
  end if

  if (ShouldLogStatusDiagnostics()) then
    write(message,'(a,i0,a,i0,a,i0,a,l1,a,l1)') &
      'ISSM_NUOPC: advance ', cap_state%advance_count, &
      ' clock_dt_seconds=', clock_dt_seconds, &
      ' issm_dt_seconds=', dt_seconds, &
      ' require_melt_import=', cap_state%require_melt_import, &
      ' require_thermo_import=', cap_state%require_thermo_import
    call LogInfo(trim(message))
  end if

  call ISSM_NUOPC_Advance(cap_state%handle, real(dt_seconds, c_double))
  call ISSM_NUOPC_GetLastMassLedger(cap_state%handle, assembly_standard, assembly_selected, &
    assembly_floating, assembly_grounded, assembly_fractional_proxy, thickness_floor, &
    assembly_samples, postsolve_samples, melt_style, stabilization)
  if (cap_state%local_pet == 0) then
    write(message,'(a,i0,a,i0,6(a,es24.16),a,i0,a,i0,a,i0,a,i0,a,es14.6)') &
      'M19_MASS_LEDGER interval=', cap_state%advance_count, &
      ' dt_seconds=', dt_seconds, &
      ' stage=issm_assembly standard_kg=', assembly_standard, &
      ' selected_kg=', assembly_selected, &
      ' floating_assembled_kg=', assembly_floating, &
      ' grounded_assembled_kg=', assembly_grounded, &
      ' fractional_step_proxy_kg=', assembly_fractional_proxy, &
      ' postsolve_thickness_floor_kg=', thickness_floor, &
      ' assembly_samples=', assembly_samples, &
      ' postsolve_samples=', postsolve_samples, &
      ' melt_style=', melt_style, &
      ' stabilization=', stabilization, &
      ' density_kg_m3=', cap_state%native_rho_ice
    call LogInfo(trim(message))
  end if
  call RefreshExports(cap_state%glc_export_state, rc)
  if (rc /= ESMF_SUCCESS) return
  if (ShouldLogStatusDiagnostics()) then
    write(context,'(a,i0)') 'after advance ', cap_state%advance_count
    call LogExportSummary(trim(context), rc)
    if (rc /= ESMF_SUCCESS) return
  end if
  if (ShouldWriteRestart()) then
    call WriteRestartCheckpoint(rc)
    if (rc /= ESMF_SUCCESS) return
  end if
end subroutine ModelAdvance

subroutine FinalizeModel(gcomp, rc)
  type(ESMF_GridComp) :: gcomp
  integer, intent(out) :: rc

  character(len=128) :: message

  rc = ESMF_SUCCESS

  write(message,'(a,i0)') 'ISSM_NUOPC: finalize after advances=', cap_state%advance_count
  call LogInfo(trim(message))

  if (c_associated(cap_state%handle)) then
    if (cap_state%write_restart .and. cap_state%last_restart_advance /= cap_state%advance_count) then
      call WriteRestartCheckpoint(rc)
      if (rc /= ESMF_SUCCESS) return
    end if
    call ISSM_NUOPC_Destroy(cap_state%handle)
  end if

  call ResetCapState()
end subroutine FinalizeModel

subroutine RequireAttribute(gcomp, name, value, rc)
  type(ESMF_GridComp), intent(in) :: gcomp
  character(len=*), intent(in) :: name
  character(len=*), intent(out) :: value
  integer, intent(out) :: rc

  logical :: is_present
  logical :: is_set

  value = ''
  rc = ESMF_SUCCESS
  call NUOPC_CompAttributeGet(gcomp, name=trim(name), value=value, isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (.not. is_present .or. .not. is_set) then
    rc = 1
    call ESMF_LogWrite('ISSM_NUOPC: missing required component attribute '//trim(name), ESMF_LOGMSG_ERROR, rc=rc)
  end if
end subroutine RequireAttribute

subroutine ReadOptionalStringAttribute(gcomp, name, target, rc)
  type(ESMF_GridComp), intent(in) :: gcomp
  character(len=*), intent(in) :: name
  character(len=*), intent(inout) :: target
  integer, intent(out) :: rc

  logical :: is_present
  logical :: is_set

  rc = ESMF_SUCCESS
  call NUOPC_CompAttributeGet(gcomp, name=trim(name), value=target, &
    isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (.not. is_present .or. .not. is_set) target = ''
end subroutine ReadOptionalStringAttribute

subroutine ReadOptionalIntegerAttribute(gcomp, name, target, rc)
  type(ESMF_GridComp), intent(in) :: gcomp
  character(len=*), intent(in) :: name
  integer, intent(inout) :: target
  integer, intent(out) :: rc

  character(len=64) :: value
  integer :: log_rc
  integer :: read_status
  logical :: is_present
  logical :: is_set

  rc = ESMF_SUCCESS
  value = ''
  call NUOPC_CompAttributeGet(gcomp, name=trim(name), value=value, isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (is_present .and. is_set) then
    read(value, *, iostat=read_status) target
    if (read_status /= 0) then
      rc = 1
      call ESMF_LogWrite('ISSM_NUOPC: invalid integer component attribute '//trim(name), &
        ESMF_LOGMSG_ERROR, rc=log_rc)
    end if
  end if
end subroutine ReadOptionalIntegerAttribute

subroutine ReadOptionalRealAttribute(gcomp, name, target, rc)
  type(ESMF_GridComp), intent(in) :: gcomp
  character(len=*), intent(in) :: name
  real(c_double), intent(inout) :: target
  integer, intent(out) :: rc

  character(len=64) :: value
  integer :: log_rc
  integer :: read_status
  logical :: is_present
  logical :: is_set

  rc = ESMF_SUCCESS
  value = ''
  call NUOPC_CompAttributeGet(gcomp, name=trim(name), value=value, isPresent=is_present, isSet=is_set, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (is_present .and. is_set) then
    read(value, *, iostat=read_status) target
    if (read_status /= 0) then
      rc = 1
      call ESMF_LogWrite('ISSM_NUOPC: invalid real component attribute '//trim(name), &
        ESMF_LOGMSG_ERROR, rc=log_rc)
    end if
  end if
end subroutine ReadOptionalRealAttribute

subroutine AllocateCapState(rc)
  integer, intent(out) :: rc

  rc = ESMF_SUCCESS

  if (allocated(cap_state%node_ids)) call ResetCapState()

  allocate(cap_state%node_ids(cap_state%node_count))
  allocate(cap_state%node_owners(cap_state%node_count))
  allocate(cap_state%node_coords(coord_dim * cap_state%node_count))
  allocate(cap_state%element_ids(cap_state%element_count))
  allocate(cap_state%element_types(cap_state%element_count))
  allocate(cap_state%element_conn(nodes_per_element * cap_state%element_count))
  allocate(cap_state%element_coords(coord_dim * cap_state%element_count))
  allocate(cap_state%element_areas(cap_state%element_count))
  allocate(cap_state%import_melt(cap_state%node_count))
  allocate(cap_state%import_melt_elements(cap_state%element_count))
  allocate(cap_state%import_mass_flux_elements(cap_state%element_count))
  allocate(cap_state%import_heat_flux_elements(cap_state%element_count))
  allocate(cap_state%import_salt_flux_elements(cap_state%element_count))
  allocate(cap_state%import_interface_temp_elements(cap_state%element_count))
  allocate(cap_state%element_floating_fraction(cap_state%element_count))
  allocate(cap_state%element_melt_rule_eligibility(cap_state%element_count))
  allocate(cap_state%retained_melt(cap_state%node_count))
  allocate(cap_state%export_thickness(cap_state%node_count))
  allocate(cap_state%export_base(cap_state%node_count))
  allocate(cap_state%export_bed(cap_state%node_count))
  allocate(cap_state%export_floating_fraction(cap_state%node_count))
  allocate(cap_state%export_floating_load(cap_state%node_count))
  allocate(cap_state%export_total_load(cap_state%node_count))
  allocate(cap_state%export_grounded_fraction(cap_state%node_count))
  allocate(cap_state%export_surface(cap_state%node_count))
  allocate(cap_state%export_mask(cap_state%node_count))
  allocate(cap_state%export_thickness_elements(cap_state%element_count))
  allocate(cap_state%export_base_elements(cap_state%element_count))
  allocate(cap_state%export_bed_elements(cap_state%element_count))
  allocate(cap_state%export_floating_fraction_elements(cap_state%element_count))
  allocate(cap_state%export_floating_load_elements(cap_state%element_count))
  allocate(cap_state%export_total_load_elements(cap_state%element_count))
  allocate(cap_state%export_grounded_fraction_elements(cap_state%element_count))
  allocate(cap_state%export_surface_elements(cap_state%element_count))
  allocate(cap_state%export_mask_elements(cap_state%element_count))

  cap_state%import_melt = 0.0_c_double
  cap_state%element_coords = 0.0_c_double
  cap_state%element_areas = 0.0_c_double
  cap_state%import_melt_elements = 0.0_c_double
  cap_state%import_mass_flux_elements = 0.0_c_double
  cap_state%import_heat_flux_elements = 0.0_c_double
  cap_state%import_salt_flux_elements = 0.0_c_double
  cap_state%import_interface_temp_elements = 0.0_c_double
  cap_state%element_floating_fraction = 0.0_c_double
  cap_state%element_melt_rule_eligibility = 0.0_c_double
  cap_state%retained_melt = 0.0_c_double
  cap_state%export_thickness = 0.0_c_double
  cap_state%export_base = 0.0_c_double
  cap_state%export_bed = 0.0_c_double
  cap_state%export_floating_fraction = 0.0_c_double
  cap_state%export_floating_load = 0.0_c_double
  cap_state%export_total_load = 0.0_c_double
  cap_state%export_grounded_fraction = 0.0_c_double
  cap_state%export_surface = 0.0_c_double
  cap_state%export_mask = 0.0_c_double
  cap_state%export_thickness_elements = 0.0_c_double
  cap_state%export_base_elements = 0.0_c_double
  cap_state%export_bed_elements = 0.0_c_double
  cap_state%export_floating_fraction_elements = 0.0_c_double
  cap_state%export_floating_load_elements = 0.0_c_double
  cap_state%export_total_load_elements = 0.0_c_double
  cap_state%export_grounded_fraction_elements = 0.0_c_double
  cap_state%export_surface_elements = 0.0_c_double
  cap_state%export_mask_elements = 0.0_c_double
end subroutine AllocateCapState

subroutine ResetCapState()
  if (allocated(cap_state%node_ids)) deallocate(cap_state%node_ids)
  if (allocated(cap_state%node_owners)) deallocate(cap_state%node_owners)
  if (allocated(cap_state%node_coords)) deallocate(cap_state%node_coords)
  if (allocated(cap_state%element_ids)) deallocate(cap_state%element_ids)
  if (allocated(cap_state%element_types)) deallocate(cap_state%element_types)
  if (allocated(cap_state%element_conn)) deallocate(cap_state%element_conn)
  if (allocated(cap_state%element_coords)) deallocate(cap_state%element_coords)
  if (allocated(cap_state%element_areas)) deallocate(cap_state%element_areas)
  if (allocated(cap_state%import_melt)) deallocate(cap_state%import_melt)
  if (allocated(cap_state%import_melt_elements)) deallocate(cap_state%import_melt_elements)
  if (allocated(cap_state%import_mass_flux_elements)) deallocate(cap_state%import_mass_flux_elements)
  if (allocated(cap_state%import_heat_flux_elements)) deallocate(cap_state%import_heat_flux_elements)
  if (allocated(cap_state%import_salt_flux_elements)) deallocate(cap_state%import_salt_flux_elements)
  if (allocated(cap_state%import_interface_temp_elements)) deallocate(cap_state%import_interface_temp_elements)
  if (allocated(cap_state%element_floating_fraction)) deallocate(cap_state%element_floating_fraction)
  if (allocated(cap_state%element_melt_rule_eligibility)) &
    deallocate(cap_state%element_melt_rule_eligibility)
  if (allocated(cap_state%retained_melt)) deallocate(cap_state%retained_melt)
  if (allocated(cap_state%export_thickness)) deallocate(cap_state%export_thickness)
  if (allocated(cap_state%export_base)) deallocate(cap_state%export_base)
  if (allocated(cap_state%export_bed)) deallocate(cap_state%export_bed)
  if (allocated(cap_state%export_floating_fraction)) deallocate(cap_state%export_floating_fraction)
  if (allocated(cap_state%export_floating_load)) deallocate(cap_state%export_floating_load)
  if (allocated(cap_state%export_total_load)) deallocate(cap_state%export_total_load)
  if (allocated(cap_state%export_grounded_fraction)) deallocate(cap_state%export_grounded_fraction)
  if (allocated(cap_state%export_surface)) deallocate(cap_state%export_surface)
  if (allocated(cap_state%export_mask)) deallocate(cap_state%export_mask)
  if (allocated(cap_state%export_thickness_elements)) deallocate(cap_state%export_thickness_elements)
  if (allocated(cap_state%export_base_elements)) deallocate(cap_state%export_base_elements)
  if (allocated(cap_state%export_bed_elements)) deallocate(cap_state%export_bed_elements)
  if (allocated(cap_state%export_floating_fraction_elements)) deallocate(cap_state%export_floating_fraction_elements)
  if (allocated(cap_state%export_floating_load_elements)) deallocate(cap_state%export_floating_load_elements)
  if (allocated(cap_state%export_total_load_elements)) deallocate(cap_state%export_total_load_elements)
  if (allocated(cap_state%export_grounded_fraction_elements)) deallocate(cap_state%export_grounded_fraction_elements)
  if (allocated(cap_state%export_surface_elements)) deallocate(cap_state%export_surface_elements)
  if (allocated(cap_state%export_mask_elements)) deallocate(cap_state%export_mask_elements)

  cap_state%handle = c_null_ptr
  cap_state%mpi_comm = 0_c_int
  cap_state%node_count = 0_c_int
  cap_state%global_node_count = 0_c_int
  cap_state%element_count = 0_c_int
  cap_state%global_element_count = 0_c_int
  cap_state%scalar_field_count = 0
  cap_state%scalar_idx_grid_nx = 0
  cap_state%scalar_idx_grid_ny = 0
  cap_state%scalar_idx_next_sw_cday = 0
  cap_state%scalar_idx_precip_factor = 0
  cap_state%mesh_created = .false.
  cap_state%write_restart = .false.
  cap_state%restart_on_initialize = .false.
  cap_state%versioned_checkpoints = .false.
  cap_state%require_melt_import = .true.
  cap_state%require_thermo_import = .false.
  cap_state%area_weighted_melt_projection = .false.
  cap_state%operator_consistent_element_forcing = .false.
  cap_state%melt_diagnostics = .false.
  cap_state%mapping_diagnostics = .false.
  cap_state%cartesian_coupling_mesh = .false.
  cap_state%geometry_exports_are_elemental = .false.
  cap_state%m20_freeze_grounding = .false.
  cap_state%sensitivity_fixed_geometry = .false.
  cap_state%sensitivity_exports_initialized = .false.
  cap_state%sensitivity_base_export_file = ''
  cap_state%advance_count = 0
  cap_state%last_restart_advance = -1
  cap_state%status_diagnostics_interval = 0
  cap_state%melt_diagnostics_interval = 1
  cap_state%restart_interval_steps = 0
  cap_state%issm_advance_seconds = 0
  cap_state%mesh_coordinate_scale = 1.0e-3_c_double
  cap_state%native_rho_ice = 0.0_c_double
  cap_state%scalar_field_name = default_scalar_field_name
  cap_state%m20_melt_rule_override = ''
end subroutine ResetCapState

subroutine LogInfo(message)
  character(len=*), intent(in) :: message

  integer :: log_rc

  call ESMF_LogWrite(trim(message), ESMF_LOGMSG_INFO, rc=log_rc)
  write(*,'(a)') trim(message)
end subroutine LogInfo

subroutine LogError(message)
  character(len=*), intent(in) :: message

  integer :: log_rc

  call ESMF_LogWrite(trim(message), ESMF_LOGMSG_ERROR, rc=log_rc)
  write(*,'(a)') trim(message)
end subroutine LogError

real(c_double) function NodalMassIncrement(node_melt, dt_seconds) result(increment)
  real(c_double), intent(in) :: node_melt(:)
  integer, intent(in) :: dt_seconds

  integer :: elem
  integer :: node
  integer :: vertex
  real(c_double) :: mean_melt

  increment = 0.0_c_double
  do elem = 1, int(cap_state%element_count)
    mean_melt = 0.0_c_double
    do vertex = 1, nodes_per_element
      node = cap_state%element_conn(nodes_per_element*(elem-1)+vertex)
      mean_melt = mean_melt + node_melt(node)
    end do
    mean_melt = mean_melt/real(nodes_per_element,c_double)
    increment = increment + cap_state%native_rho_ice*cap_state%element_areas(elem)* &
      mean_melt*real(dt_seconds,c_double)
  end do
end function NodalMassIncrement

subroutine LogCapMassLedger(gcomp, mapped, projected, cap_masked, native, fractional_proxy, &
    rule_pre_advance, melt_style, dt_seconds, rc)
  type(ESMF_GridComp), intent(in) :: gcomp
  real(c_double), intent(in) :: mapped, projected, cap_masked, native, fractional_proxy
  real(c_double), intent(in) :: rule_pre_advance
  integer(c_int), intent(in) :: melt_style
  integer, intent(in) :: dt_seconds
  integer, intent(out) :: rc

  type(ESMF_VM) :: vm
  real(c_double) :: local_values(6)
  real(c_double) :: global_values(6)
  character(len=1024) :: message
  character(len=32) :: transfer_mode

  rc = ESMF_SUCCESS
  local_values = (/mapped, projected, cap_masked, native, fractional_proxy, rule_pre_advance/)
  if (.not. all(ieee_is_finite(local_values))) then
    rc = 1
    call LogError('ISSM_NUOPC: nonfinite local M19 cap mass ledger')
    return
  end if
  call ESMF_GridCompGet(gcomp, vm=vm, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call ESMF_VMAllReduce(vm, sendData=local_values, recvData=global_values, count=6, &
    reduceflag=ESMF_REDUCE_SUM, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  if (cap_state%local_pet == 0) then
    if (cap_state%operator_consistent_element_forcing) then
      transfer_mode = 'element_p0_operator'
    else
      transfer_mode = 'nodal_p1'
    end if
    write(message,'(a,i0,a,i0,6(a,es24.16),a,es14.6,a,i0,3a)') &
      'M19_MASS_LEDGER interval=', cap_state%advance_count+1, &
      ' dt_seconds=', dt_seconds, &
      ' mapped_elements_kg=', global_values(1), &
      ' projected_nodes_kg=', global_values(2), &
      ' cap_masked_nodes_kg=', global_values(3), &
      ' native_imported_kg=', global_values(4), &
      ' fractional_pre_advance_proxy_kg=', global_values(5), &
      ' rule_pre_advance_kg=', global_values(6), &
      ' density_kg_m3=', cap_state%native_rho_ice, &
      ' melt_style=', melt_style, &
      ' transfer_mode=', trim(transfer_mode), &
      ' sign=positive_ice_mass_loss area=physical_cartesian_triangle ownership=owned_elements '// &
      'mask_time=pre_advance_geometry'
    call LogInfo(trim(message))
  end if
end subroutine LogCapMassLedger

subroutine ValidateExports(rc)
  integer, intent(out) :: rc

  rc = ESMF_SUCCESS

  if (.not. allocated(cap_state%export_thickness) .or. &
      .not. allocated(cap_state%export_base) .or. &
      .not. allocated(cap_state%export_bed) .or. &
      .not. allocated(cap_state%export_floating_fraction) .or. &
      .not. allocated(cap_state%export_floating_load) .or. &
      .not. allocated(cap_state%export_grounded_fraction) .or. &
      .not. allocated(cap_state%export_surface) .or. &
      .not. allocated(cap_state%export_mask)) then
    rc = 1
    call LogError('ISSM_NUOPC: export arrays are not allocated')
    return
  end if

  if (.not. all(ieee_is_finite(cap_state%export_thickness))) then
    rc = 1
    call LogError('ISSM_NUOPC: non-finite IceSheetThickness export')
    return
  end if
  if (.not. all(ieee_is_finite(cap_state%export_base))) then
    rc = 1
    call LogError('ISSM_NUOPC: non-finite IceSheetBaseElevation export')
    return
  end if
  if (.not. all(ieee_is_finite(cap_state%export_bed))) then
    rc = 1
    call LogError('ISSM_NUOPC: non-finite IceSheetBedElevation export')
    return
  end if
  if (.not. all(ieee_is_finite(cap_state%export_floating_fraction))) then
    rc = 1
    call LogError('ISSM_NUOPC: non-finite IceSheetFloatingFraction export')
    return
  end if
  if (.not. all(ieee_is_finite(cap_state%export_floating_load))) then
    rc = 1
    call LogError('ISSM_NUOPC: non-finite IceSheetFloatingLoadThickness export')
    return
  end if
  if (.not. all(ieee_is_finite(cap_state%export_grounded_fraction))) then
    rc = 1
    call LogError('ISSM_NUOPC: non-finite IceSheetGroundedFraction export')
    return
  end if
  if (any(cap_state%export_floating_fraction < 0.0_c_double) .or. &
      any(cap_state%export_floating_fraction > 1.0_c_double)) then
    rc = 1
    call LogError('ISSM_NUOPC: IceSheetFloatingFraction export outside [0,1]')
    return
  end if
  if (any(cap_state%export_grounded_fraction < 0.0_c_double) .or. &
      any(cap_state%export_grounded_fraction > 1.0_c_double)) then
    rc = 1
    call LogError('ISSM_NUOPC: IceSheetGroundedFraction export outside [0,1]')
    return
  end if
  if (.not. all(ieee_is_finite(cap_state%export_surface))) then
    rc = 1
    call LogError('ISSM_NUOPC: non-finite IceSheetSurfaceElevation export')
    return
  end if
  if (.not. all(ieee_is_finite(cap_state%export_mask))) then
    rc = 1
    call LogError('ISSM_NUOPC: non-finite IceSheetMask export')
    return
  end if
  if (any(cap_state%export_thickness < 0.0_c_double) .or. &
      any(cap_state%export_thickness > max_valid_ice_thickness) .or. &
      any(cap_state%export_floating_load < 0.0_c_double) .or. &
      any(cap_state%export_floating_load > cap_state%export_thickness) .or. &
      any(abs(cap_state%export_base) > max_valid_elevation) .or. &
      any(abs(cap_state%export_bed) > max_valid_elevation) .or. &
      any(abs(cap_state%export_surface) > max_valid_elevation)) then
    rc = 1
    call LogError('ISSM_NUOPC: geometry export exceeds physical range guard')
    return
  end if
  if (any(cap_state%export_floating_fraction + cap_state%export_grounded_fraction &
          > 1.0_c_double + 1.0e-10_c_double)) then
    rc = 1
    call LogError('ISSM_NUOPC: floating plus grounded export exceeds one')
    return
  end if
  if (any(abs(cap_state%export_floating_fraction + cap_state%export_grounded_fraction - &
          cap_state%export_mask) > ice_occupancy_tolerance)) then
    rc = 1
    call LogError('ISSM_NUOPC: nodal floating plus grounded ownership disagrees with ice mask')
    return
  end if
end subroutine ValidateExports

subroutine ValidateElementExports(rc)
  integer, intent(out) :: rc

  rc = ESMF_SUCCESS
  if (.not. all(ieee_is_finite(cap_state%export_thickness_elements)) .or. &
      .not. all(ieee_is_finite(cap_state%export_base_elements)) .or. &
      .not. all(ieee_is_finite(cap_state%export_bed_elements)) .or. &
      .not. all(ieee_is_finite(cap_state%export_floating_fraction_elements)) .or. &
      .not. all(ieee_is_finite(cap_state%export_floating_load_elements)) .or. &
      .not. all(ieee_is_finite(cap_state%export_grounded_fraction_elements)) .or. &
      .not. all(ieee_is_finite(cap_state%export_surface_elements)) .or. &
      .not. all(ieee_is_finite(cap_state%export_mask_elements))) then
    rc = 1
    call LogError('ISSM_NUOPC: non-finite direct element geometry export')
    return
  end if
  if (any(cap_state%export_floating_fraction_elements < 0.0_c_double) .or. &
      any(cap_state%export_floating_fraction_elements > 1.0_c_double) .or. &
      any(cap_state%export_grounded_fraction_elements < 0.0_c_double) .or. &
      any(cap_state%export_grounded_fraction_elements > 1.0_c_double)) then
    rc = 1
    call LogError('ISSM_NUOPC: direct element ice fraction export outside [0,1]')
    return
  end if
  if (any(cap_state%export_thickness_elements < 0.0_c_double) .or. &
      any(cap_state%export_thickness_elements > max_valid_ice_thickness) .or. &
      any(cap_state%export_floating_load_elements < 0.0_c_double) .or. &
      any(cap_state%export_floating_load_elements > cap_state%export_thickness_elements) .or. &
      any(abs(cap_state%export_base_elements) > max_valid_elevation) .or. &
      any(abs(cap_state%export_bed_elements) > max_valid_elevation) .or. &
      any(abs(cap_state%export_surface_elements) > max_valid_elevation) .or. &
      any(cap_state%export_floating_fraction_elements + &
          cap_state%export_grounded_fraction_elements > 1.0_c_double + 1.0e-10_c_double)) then
    rc = 1
    call LogError('ISSM_NUOPC: direct element geometry exceeds physical range guard')
    return
  end if
  if (any(abs(cap_state%export_floating_fraction_elements + &
          cap_state%export_grounded_fraction_elements - cap_state%export_mask_elements) &
          > ice_occupancy_tolerance)) then
    rc = 1
    call LogError('ISSM_NUOPC: element floating plus grounded ownership disagrees with ice mask')
  end if
end subroutine ValidateElementExports

subroutine EnforceMovingFrontExportContract()
  integer :: element_index

  do element_index = 1, cap_state%element_count
    if (cap_state%export_mask_elements(element_index) <= ice_occupancy_tolerance) then
      ! ISSM retains extrapolated positive geometry outside the moving front so
      ! the front can advance.  That numerical extension is not ice ownership
      ! and must not become an ocean load.
      cap_state%export_thickness_elements(element_index) = 0.0_c_double
      cap_state%export_floating_fraction_elements(element_index) = 0.0_c_double
      cap_state%export_floating_load_elements(element_index) = 0.0_c_double
      cap_state%export_total_load_elements(element_index) = 0.0_c_double
      cap_state%export_grounded_fraction_elements(element_index) = 0.0_c_double
      cap_state%export_base_elements(element_index) = cap_state%export_bed_elements(element_index)
      cap_state%export_surface_elements(element_index) = cap_state%export_bed_elements(element_index)
    end if
  end do
end subroutine EnforceMovingFrontExportContract

subroutine LogExportSummary(context, rc)
  character(len=*), intent(in) :: context
  integer, intent(out) :: rc

  character(len=512) :: message

  call ValidateExports(rc)
  if (rc /= ESMF_SUCCESS) return

  write(message,'(a,a,a,es14.6,a,es14.6,a,es14.6,a,es14.6,a)') &
    'ISSM_NUOPC: exports ', trim(context), &
    ' thickness=[', minval(cap_state%export_thickness), ',', maxval(cap_state%export_thickness), &
    '] base=[', minval(cap_state%export_base), ',', maxval(cap_state%export_base), ']'
  call LogInfo(trim(message))

  write(message,'(a,a,a,es14.6,a,es14.6,a,es14.6,a,es14.6,a)') &
    'ISSM_NUOPC: exports ', trim(context), &
    ' bed=[', minval(cap_state%export_bed), ',', maxval(cap_state%export_bed), &
    '] surface=[', minval(cap_state%export_surface), ',', maxval(cap_state%export_surface), ']'
  call LogInfo(trim(message))

  write(message,'(a,a,a,es14.6,a,es14.6,a,es14.6,a,es14.6,a)') &
    'ISSM_NUOPC: exports ', trim(context), &
    ' floating_fraction=[', minval(cap_state%export_floating_fraction), ',', &
    maxval(cap_state%export_floating_fraction), &
    '] grounded_fraction=[', minval(cap_state%export_grounded_fraction), ',', &
    maxval(cap_state%export_grounded_fraction), ']'
  call LogInfo(trim(message))

  write(message,'(a,a,a,es14.6,a,es14.6,a,i0,a,i0)') &
    'ISSM_NUOPC: exports ', trim(context), &
    ' mask=[', minval(cap_state%export_mask), ',', maxval(cap_state%export_mask), &
    '] floating_nodes=', count(cap_state%export_floating_fraction > 0.0_c_double), &
    ' grounded_nodes=', count(cap_state%export_grounded_fraction > 0.0_c_double)
  call LogInfo(trim(message))
end subroutine LogExportSummary

logical function ShouldLogStatusDiagnostics()

  ShouldLogStatusDiagnostics = .false.
  if (cap_state%status_diagnostics_interval > 0) then
    ShouldLogStatusDiagnostics = &
      mod(cap_state%advance_count, cap_state%status_diagnostics_interval) == 0
  end if
end function ShouldLogStatusDiagnostics

logical function ShouldLogMeltDiagnostics()

  ShouldLogMeltDiagnostics = cap_state%melt_diagnostics .and. &
    mod(cap_state%advance_count, cap_state%melt_diagnostics_interval) == 0
end function ShouldLogMeltDiagnostics

subroutine WriteMappingDiagnostics(interval, rc)
  integer, intent(in) :: interval
  integer, intent(out) :: rc

  character(len=256) :: filename
  integer :: element
  integer :: file_status
  integer :: file_unit
  real(c_double) :: mass_flux

  rc = ESMF_SUCCESS
  if (.not. cap_state%mapping_diagnostics) return

  write(filename,'("RESTART/M20_mapping_import_",i6.6,"_rank_",i6.6,".csv")') &
    interval, cap_state%local_pet
  open(newunit=file_unit, file=trim(filename), status='replace', action='write', &
    iostat=file_status)
  if (file_status /= 0) then
    rc = 1
    call LogError('ISSM_NUOPC: could not open M20 mapping diagnostic '//trim(filename))
    return
  end if
  write(file_unit,'(a)') &
    'local_index,element_id,owner_pet,center_x_m,center_y_m,cartesian_area_m2,'// &
    'mapped_mass_flux_kg_m-2_s-1,floating_fraction,rule_eligibility'
  do element = 1, int(cap_state%element_count)
    if (cap_state%require_thermo_import) then
      mass_flux = cap_state%import_mass_flux_elements(element)
    else
      mass_flux = cap_state%import_melt_elements(element)*cap_state%native_rho_ice
    end if
    write(file_unit,'(i0,",",i0,",",i0,6(",",es24.16))') element, &
      cap_state%element_ids(element), cap_state%local_pet, &
      cap_state%element_coords(coord_dim*(element-1)+1)/cap_state%mesh_coordinate_scale, &
      cap_state%element_coords(coord_dim*(element-1)+2)/cap_state%mesh_coordinate_scale, &
      cap_state%element_areas(element), mass_flux, &
      cap_state%element_floating_fraction(element), &
      cap_state%element_melt_rule_eligibility(element)
  end do
  flush(file_unit)
  close(file_unit)
end subroutine WriteMappingDiagnostics

logical function ShouldWriteRestart()

  ShouldWriteRestart = .false.
  if (cap_state%write_restart .and. cap_state%restart_interval_steps > 0) then
    ShouldWriteRestart = mod(cap_state%advance_count, cap_state%restart_interval_steps) == 0
  end if
end function ShouldWriteRestart


!> Persist fixed export buffers independently of evolving FEM transport state.
subroutine FixedGeometryCheckpoint(writing, rc)
  logical, intent(in) :: writing
  integer, intent(out) :: rc
  character(len=4096) :: filename, path
  character(len=24) :: magic
  integer :: unit, ios, nodes, elements
  integer(c_int), allocatable :: node_ids(:), element_ids(:)

  rc = ESMF_SUCCESS
  if (cap_state%geometry_exports_are_elemental) then
    rc = 1
    call LogError('Fixed geometry checkpoint requires native nodal exports')
    return
  endif
  write(filename,'("M18_fixed_geometry_rank",i6.6,".bin")') cap_state%local_pet
  if (writing) then
    if (.not.cap_state%sensitivity_exports_initialized) then
      rc = 1
      call LogError('Cannot checkpoint uninitialized fixed exports')
      return
    endif
    path = trim(cap_state%sensitivity_restart_directory)//'/'//trim(filename)
    open(newunit=unit, file=trim(path), access='stream', form='unformatted', status='replace', iostat=ios)
    if (ios /= 0) then
      rc = 1
      call LogError('Cannot write fixed export checkpoint')
      return
    endif
    magic = 'MELT_FIXED_GEOMETRY_V1'
    write(unit,iostat=ios) magic, int(cap_state%node_count), int(cap_state%element_count), &
        cap_state%node_ids, cap_state%element_ids
    if (ios == 0) write(unit,iostat=ios) cap_state%export_thickness, &
        cap_state%export_base, &
        cap_state%export_bed, &
        cap_state%export_floating_fraction, &
        cap_state%export_floating_load, &
        cap_state%export_grounded_fraction, &
        cap_state%export_surface, &
        cap_state%export_mask, &
        cap_state%export_total_load, &
        cap_state%export_thickness_elements, &
        cap_state%export_base_elements, &
        cap_state%export_bed_elements, &
        cap_state%export_floating_fraction_elements, &
        cap_state%export_floating_load_elements, &
        cap_state%export_grounded_fraction_elements, &
        cap_state%export_surface_elements, &
        cap_state%export_mask_elements, &
        cap_state%export_total_load_elements
    close(unit)
    if (ios /= 0) then
      rc = 1
      call LogError('Incomplete fixed export checkpoint write')
    endif
  else
    ! Payu stages sealed auxiliary restart payloads in the work directory.
    open(newunit=unit, file=trim(filename), access='stream', form='unformatted', status='old', iostat=ios)
    if (ios /= 0) then
      rc = 1
      call LogError('Fixed exports require their sealed restart payload; no geometry reconstruction is allowed')
      return
    endif
    read(unit,iostat=ios) magic, nodes, elements
    if (ios /= 0) then
      close(unit)
      rc = 1
      call LogError('Truncated fixed export checkpoint header')
      return
    endif
    if (magic /= 'MELT_FIXED_GEOMETRY_V1' .or. nodes /= cap_state%node_count .or. &
        elements /= cap_state%element_count) then
      close(unit)
      rc = 1
      call LogError('Fixed export checkpoint version or partition count differs')
      return
    endif
    allocate(node_ids(nodes), element_ids(elements))
    read(unit,iostat=ios) node_ids, element_ids
    if (ios /= 0) then
      close(unit)
      rc = 1
      call LogError('Truncated fixed export ownership record')
      return
    endif
    if (any(node_ids /= cap_state%node_ids) .or. any(element_ids /= cap_state%element_ids)) then
      close(unit)
      rc = 1
      call LogError('Fixed export checkpoint ownership differs')
      return
    endif
    read(unit,iostat=ios) cap_state%export_thickness, &
        cap_state%export_base, &
        cap_state%export_bed, &
        cap_state%export_floating_fraction, &
        cap_state%export_floating_load, &
        cap_state%export_grounded_fraction, &
        cap_state%export_surface, &
        cap_state%export_mask, &
        cap_state%export_total_load, &
        cap_state%export_thickness_elements, &
        cap_state%export_base_elements, &
        cap_state%export_bed_elements, &
        cap_state%export_floating_fraction_elements, &
        cap_state%export_floating_load_elements, &
        cap_state%export_grounded_fraction_elements, &
        cap_state%export_surface_elements, &
        cap_state%export_mask_elements, &
        cap_state%export_total_load_elements
    close(unit)
    if (ios /= 0) then
      rc = 1
      call LogError('Truncated fixed export checkpoint data')
      return
    endif
    call ValidateExports(rc)
    if (rc /= ESMF_SUCCESS) return
    call ValidateElementExports(rc)
    if (rc /= ESMF_SUCCESS) return
    cap_state%sensitivity_exports_initialized = .true.
    call LogInfo('ISSM_NUOPC: restored sealed fixed geometry exports')
  endif
end subroutine FixedGeometryCheckpoint

subroutine WriteRestartCheckpoint(rc)
  integer, intent(out) :: rc

  character(len=128) :: message

  rc = ESMF_SUCCESS
  call ISSM_NUOPC_WriteRestart(cap_state%handle)
  if (cap_state%sensitivity_fixed_geometry) then
    call FixedGeometryCheckpoint(.true., rc)
    if (rc /= ESMF_SUCCESS) return
  endif
  cap_state%last_restart_advance = cap_state%advance_count
  write(message,'(a,i0)') 'ISSM_NUOPC: wrote restart after advances=', cap_state%advance_count
  call LogInfo(trim(message))
end subroutine WriteRestartCheckpoint

subroutine LogMeltSummary(label, values, rc)
  character(len=*), intent(in) :: label
  real(c_double), intent(in) :: values(:)
  integer, intent(out) :: rc

  character(len=512) :: message

  rc = ESMF_SUCCESS
  if (.not. all(ieee_is_finite(values))) then
    rc = 1
    call LogError('ISSM_NUOPC: non-finite '//trim(label))
    return
  end if

  write(message,'(a,a,a,es14.6,a,es14.6,a,i0)') &
    'ISSM_NUOPC: ', trim(label), ' [m s-1] min=', minval(values), &
    ' max=', maxval(values), ' nonzero=', count(values /= 0.0_c_double)
  call LogInfo(trim(message))
end subroutine LogMeltSummary

subroutine LogThermoSummary(label, values, units, rc)
  character(len=*), intent(in) :: label
  real(c_double), intent(in) :: values(:)
  character(len=*), intent(in) :: units
  integer, intent(out) :: rc

  character(len=512) :: message

  rc = ESMF_SUCCESS
  if (.not. all(ieee_is_finite(values))) then
    rc = 1
    call LogError('ISSM_NUOPC: non-finite '//trim(label))
    return
  end if

  write(message,'(a,a,a,a,a,es14.6,a,es14.6,a,i0)') &
    'ISSM_NUOPC: ', trim(label), ' [', trim(units), '] min=', minval(values), &
    ' max=', maxval(values), ' nonzero=', count(values /= 0.0_c_double)
  call LogInfo(trim(message))
end subroutine LogThermoSummary

subroutine VerifyRetainedMelt(gcomp, rc)
  type(ESMF_GridComp), intent(in) :: gcomp
  integer, intent(out) :: rc

  type(ESMF_VM) :: vm
  character(len=512) :: message
  integer :: node
  real(c_double) :: global_values(4)
  real(c_double) :: local_values(4)
  real(c_double) :: tolerance

  rc = ESMF_SUCCESS
  call ESMF_GridCompGet(gcomp, vm=vm, rc=rc)
  if (rc /= ESMF_SUCCESS) return

  local_values(:) = 0.0_c_double
  if (.not. all(ieee_is_finite(cap_state%retained_melt))) then
    local_values(1) = 1.0_c_double
  else
    if (cap_state%require_thermo_import) then
      if (any(abs(cap_state%retained_melt) > max_valid_melt_rate)) &
        local_values(1) = 1.0_c_double
    else
      if (any(cap_state%retained_melt < 0.0_c_double) .or. &
          any(cap_state%retained_melt > max_valid_melt_rate)) &
        local_values(1) = 1.0_c_double
    end if
    local_values(4) = maxval(abs(cap_state%retained_melt-cap_state%import_melt))
    do node = 1, int(cap_state%node_count)
      if (cap_state%node_owners(node) == cap_state%local_pet) then
        local_values(2) = max(local_values(2), &
          abs(cap_state%retained_melt(node)-cap_state%import_melt(node)))
        local_values(3) = max(local_values(3), abs(cap_state%import_melt(node)))
      end if
    end do
  end if
  call ESMF_VMAllReduce(vm, sendData=local_values, recvData=global_values, count=4, &
    reduceflag=ESMF_REDUCE_MAX, rc=rc)
  if (rc /= ESMF_SUCCESS) return

  if (global_values(1) > 0.0_c_double) then
    rc = 1
    call LogError('ISSM_NUOPC: non-finite or implausible retained floating melt after import')
    return
  end if

  tolerance = 1.0e-14_c_double + 1.0e-10_c_double*max(1.0e-12_c_double, global_values(3))
  if (max(global_values(2),global_values(4)) > tolerance .and. cap_state%local_pet == 0) then
    write(message,'(a,es14.6,a,es14.6,a,es14.6,a)') &
      'ISSM_NUOPC: native synchronization changed partition-local projected melt; master_difference=', &
      global_values(2), ' all_copy_difference=', global_values(4), ' tolerance=', tolerance, &
      ' (native retained field is authoritative)'
    call LogInfo(trim(message))
  end if
end subroutine VerifyRetainedMelt

subroutine ValidateMeltValues(label, values, rc)
  character(len=*), intent(in) :: label
  real(c_double), intent(in) :: values(:)
  integer, intent(out) :: rc

  character(len=512) :: message

  rc = ESMF_SUCCESS
  if (.not. all(ieee_is_finite(values))) then
    rc = 1
    call LogError('ISSM_NUOPC: non-finite '//trim(label))
    return
  end if
  if (any(values < 0.0_c_double) .or. any(values > max_valid_melt_rate)) then
    rc = 1
    write(message,'(a,a,a,es14.6,a,es14.6)') &
      'ISSM_NUOPC: implausible ', trim(label), ' [m s-1] min=', minval(values), &
      ' max=', maxval(values)
    call LogError(trim(message))
  end if
end subroutine ValidateMeltValues

subroutine ValidateSignedMeltValues(label, values, rc)
  character(len=*), intent(in) :: label
  real(c_double), intent(in) :: values(:)
  integer, intent(out) :: rc

  character(len=512) :: message

  rc = ESMF_SUCCESS
  if (.not. all(ieee_is_finite(values))) then
    rc = 1
    call LogError('ISSM_NUOPC: non-finite '//trim(label))
    return
  end if
  if (any(abs(values) > max_valid_melt_rate)) then
    rc = 1
    write(message,'(a,a,a,es14.6,a,es14.6)') &
      'ISSM_NUOPC: implausible ', trim(label), ' [m s-1] min=', minval(values), &
      ' max=', maxval(values)
    call LogError(trim(message))
  end if
end subroutine ValidateSignedMeltValues

subroutine ValidateThermoValues(label, values, maximum_abs, rc)
  character(len=*), intent(in) :: label
  real(c_double), intent(in) :: values(:)
  real(c_double), intent(in) :: maximum_abs
  integer, intent(out) :: rc

  character(len=512) :: message

  rc = ESMF_SUCCESS
  if (.not. all(ieee_is_finite(values))) then
    rc = 1
    call LogError('ISSM_NUOPC: non-finite '//trim(label))
    return
  end if
  if (any(abs(values) >= thermo_missing_limit) .or. any(abs(values) > maximum_abs)) then
    rc = 1
    write(message,'(a,a,a,es14.6,a,es14.6)') &
      'ISSM_NUOPC: missing or implausible ', trim(label), ' min=', minval(values), &
      ' max=', maxval(values)
    call LogError(trim(message))
  end if
end subroutine ValidateThermoValues

subroutine RealizeField(state, field_name, mesh, rc)
  type(ESMF_State), intent(inout) :: state
  character(len=*), intent(in) :: field_name
  type(ESMF_Mesh), intent(in) :: mesh
  integer, intent(out) :: rc

  type(ESMF_Field) :: field
  real(ESMF_KIND_R8), pointer :: field_ptr(:)

  rc = ESMF_SUCCESS

  field = ESMF_FieldCreate(mesh=mesh, typekind=ESMF_TYPEKIND_R8, &
    meshloc=ESMF_MESHLOC_ELEMENT, name=trim(field_name), rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call ESMF_FieldGet(field, farrayPtr=field_ptr, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  field_ptr(:) = 0.0
  call NUOPC_Realize(state, field=field, rc=rc)
end subroutine RealizeField

subroutine RealizeScalarField(state, rc)
  type(ESMF_State), intent(inout) :: state
  integer, intent(out) :: rc

  type(ESMF_DistGrid) :: distgrid
  type(ESMF_Field) :: field
  type(ESMF_Grid) :: grid

  rc = ESMF_SUCCESS
  if (cap_state%scalar_field_count <= 0) then
    rc = 1
    call LogError('ISSM_NUOPC: ScalarFieldCount must be positive')
    return
  end if

  distgrid = ESMF_DistGridCreate(minIndex=(/1/), maxIndex=(/1/), rc=rc)
  if (rc /= ESMF_SUCCESS) return
  grid = ESMF_GridCreate(distgrid, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  field = ESMF_FieldCreate(name=trim(cap_state%scalar_field_name), grid=grid, &
    typekind=ESMF_TYPEKIND_R8, ungriddedLBound=(/1/), &
    ungriddedUBound=(/cap_state%scalar_field_count/), gridToFieldMap=(/2/), rc=rc)
  if (rc /= ESMF_SUCCESS) return

  call NUOPC_Realize(state, field=field, rc=rc)
end subroutine RealizeScalarField

subroutine RefreshExports(exportState, rc)
  type(ESMF_State), intent(inout) :: exportState
  integer, intent(out) :: rc

  rc = ESMF_SUCCESS
  if (.not. c_associated(cap_state%handle)) return

  if (cap_state%sensitivity_fixed_geometry .and. cap_state%restart_on_initialize .and. &
      .not.cap_state%sensitivity_exports_initialized) then
    call FixedGeometryCheckpoint(.false., rc)
    if (rc /= ESMF_SUCCESS) return
  endif
  if (.not.cap_state%sensitivity_fixed_geometry .or. &
      .not.cap_state%sensitivity_exports_initialized) then
  call ISSM_NUOPC_ExportThickness(cap_state%handle, cap_state%export_thickness, cap_state%node_count)
  call ISSM_NUOPC_ExportBase(cap_state%handle, cap_state%export_base, cap_state%node_count)
  call ISSM_NUOPC_ExportBed(cap_state%handle, cap_state%export_bed, cap_state%node_count)
  call ISSM_NUOPC_ExportFloatingFraction(cap_state%handle, cap_state%export_floating_fraction, &
    cap_state%node_count)
  call ISSM_NUOPC_ExportGroundedFraction(cap_state%handle, cap_state%export_grounded_fraction, &
    cap_state%node_count)
  call ISSM_NUOPC_ExportSurface(cap_state%handle, cap_state%export_surface, cap_state%node_count)
  call ISSM_NUOPC_ExportMask(cap_state%handle, cap_state%export_mask, cap_state%node_count)
  if (len_trim(cap_state%sensitivity_base_export_file)>0) then
    block
      integer :: unit, ios, count, node
      real(c_double), allocatable :: original_base(:)
      if (.not.cap_state%sensitivity_fixed_geometry .or. cap_state%geometry_exports_are_elemental) then
        rc=1
        call LogError('SensitivityBaseExportFile requires fixed native nodal geometry')
        return
      endif
      open(newunit=unit, file=trim(cap_state%sensitivity_base_export_file), status='old', iostat=ios)
      if (ios/=0) then
        rc=1
        call LogError('Cannot read P1 projection-control geometry')
        return
      endif
      count=0
      read(unit,*,iostat=ios) count
      if (ios/=0 .or. count/=cap_state%global_node_count) then
        close(unit)
        rc=1
        call LogError('Invalid P1 projection-control node count')
        return
      endif
      allocate(original_base(count))
      read(unit,*,iostat=ios) original_base
      close(unit)
      if (ios/=0) then
        rc=1
        call LogError('Incomplete P1 projection-control values')
        return
      endif
      if (.not.all(ieee_is_finite(original_base))) then
        rc=1
        call LogError('Invalid P1 projection-control values')
        return
      endif
      do node=1,cap_state%node_count
        cap_state%export_base(node)=original_base(cap_state%node_ids(node))
      enddo
      cap_state%export_surface=cap_state%export_base+cap_state%export_thickness
      call LogInfo('ISSM_NUOPC: fixed projection control exports retained P1 base')
    end block
  endif
  cap_state%export_floating_load(:) = &
    cap_state%export_thickness(:) * cap_state%export_floating_fraction(:)
  ! Multiply ice ownership at nodes before averaging to source elements.
  cap_state%export_total_load(:) = cap_state%export_thickness(:) * cap_state%export_mask(:)
  call ValidateExports(rc)
  if (rc /= ESMF_SUCCESS) return

  if (cap_state%geometry_exports_are_elemental) then
    ! This opt-in path is for controlled data/stub components whose C API can
    ! provide discontinuous cell data directly on mesh elements.  Real ISSM
    ! continues to export native nodal fields and use the averaging below.
    call ISSM_NUOPC_ExportThickness(cap_state%handle, cap_state%export_thickness_elements, &
      cap_state%element_count)
    call ISSM_NUOPC_ExportBase(cap_state%handle, cap_state%export_base_elements, cap_state%element_count)
    call ISSM_NUOPC_ExportBed(cap_state%handle, cap_state%export_bed_elements, cap_state%element_count)
    call ISSM_NUOPC_ExportFloatingFraction(cap_state%handle, cap_state%export_floating_fraction_elements, &
      cap_state%element_count)
    cap_state%export_floating_load_elements(:) = &
      cap_state%export_thickness_elements(:) * cap_state%export_floating_fraction_elements(:)
    call ISSM_NUOPC_ExportGroundedFraction(cap_state%handle, cap_state%export_grounded_fraction_elements, &
      cap_state%element_count)
    call ISSM_NUOPC_ExportSurface(cap_state%handle, cap_state%export_surface_elements, cap_state%element_count)
    call ISSM_NUOPC_ExportMask(cap_state%handle, cap_state%export_mask_elements, cap_state%element_count)
    cap_state%export_total_load_elements(:) = &
      cap_state%export_thickness_elements(:) * cap_state%export_mask_elements(:)
  else
    call AverageNodeToElement(cap_state%export_thickness, cap_state%export_thickness_elements, rc)
    if (rc /= ESMF_SUCCESS) return
    call AverageNodeToElement(cap_state%export_base, cap_state%export_base_elements, rc)
    if (rc /= ESMF_SUCCESS) return
    call AverageNodeToElement(cap_state%export_bed, cap_state%export_bed_elements, rc)
    if (rc /= ESMF_SUCCESS) return
    call AverageNodeToElement(cap_state%export_floating_fraction, cap_state%export_floating_fraction_elements, rc)
    if (rc /= ESMF_SUCCESS) return
    call AverageNodeToElement(cap_state%export_floating_load, cap_state%export_floating_load_elements, rc)
    if (rc /= ESMF_SUCCESS) return
    call AverageNodeToElement(cap_state%export_grounded_fraction, cap_state%export_grounded_fraction_elements, rc)
    if (rc /= ESMF_SUCCESS) return
    call AverageNodeToElement(cap_state%export_surface, cap_state%export_surface_elements, rc)
    if (rc /= ESMF_SUCCESS) return
    call AverageNodeToElement(cap_state%export_mask, cap_state%export_mask_elements, rc)
    if (rc /= ESMF_SUCCESS) return
  end if

  if (.not. cap_state%geometry_exports_are_elemental) then
    call AverageNodeToElement(cap_state%export_total_load, cap_state%export_total_load_elements, rc)
    if (rc /= ESMF_SUCCESS) return
  end if
  if (.not. all(ieee_is_finite(cap_state%export_total_load_elements)) .or. &
      any(cap_state%export_total_load_elements < 0.0_c_double) .or. &
      any(cap_state%export_total_load_elements > cap_state%export_thickness_elements + &
          1.0e-10_c_double * max(1.0_c_double, cap_state%export_thickness_elements))) then
    rc = 1
    call LogError("ISSM_NUOPC: invalid total ice load")
    return
  end if
  call EnforceMovingFrontExportContract()
  call ValidateElementExports(rc)
  if (rc /= ESMF_SUCCESS) return

    cap_state%sensitivity_exports_initialized = .true.
  endif

  if (cap_state%scalar_field_count > 0) then
    call SetExportScalars(exportState, rc)
    if (rc /= ESMF_SUCCESS) return
  end if

  call SetFieldData(exportState, export_thickness_name, cap_state%export_thickness_elements, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldUpdated(exportState, export_thickness_name, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldData(exportState, export_base_name, cap_state%export_base_elements, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldUpdated(exportState, export_base_name, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldData(exportState, export_bed_name, cap_state%export_bed_elements, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldUpdated(exportState, export_bed_name, rc)
  if (rc /= ESMF_SUCCESS) return
  block
    integer(c_int) :: sensitivity_melt_style
    call ISSM_NUOPC_ExportElementMeltRuleEligibility(cap_state%handle, &
      cap_state%element_melt_rule_eligibility, cap_state%element_count, sensitivity_melt_style)
  end block
  call SetFieldData(exportState, export_rule_name, cap_state%element_melt_rule_eligibility, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldUpdated(exportState, export_rule_name, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldData(exportState, export_floating_fraction_name, cap_state%export_floating_fraction_elements, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldUpdated(exportState, export_floating_fraction_name, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldData(exportState, export_floating_load_name, cap_state%export_floating_load_elements, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldUpdated(exportState, export_floating_load_name, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldData(exportState, export_total_load_name, cap_state%export_total_load_elements, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldUpdated(exportState, export_total_load_name, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldData(exportState, export_grounded_fraction_name, cap_state%export_grounded_fraction_elements, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldUpdated(exportState, export_grounded_fraction_name, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldData(exportState, export_surface_name, cap_state%export_surface_elements, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldUpdated(exportState, export_surface_name, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldData(exportState, export_mask_name, cap_state%export_mask_elements, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldUpdated(exportState, export_mask_name, rc)
  if (rc /= ESMF_SUCCESS) return
  if (cap_state%scalar_field_count > 0) then
    call SetFieldConstant(exportState, export_sg_area_name, 1.0_ESMF_KIND_R8, rc)
    if (rc /= ESMF_SUCCESS) return
    call SetFieldUpdated(exportState, export_sg_area_name, rc)
    if (rc /= ESMF_SUCCESS) return
    call SetFieldData(exportState, export_sg_icemask_name, cap_state%export_mask_elements, rc)
    if (rc /= ESMF_SUCCESS) return
    call SetFieldUpdated(exportState, export_sg_icemask_name, rc)
    if (rc /= ESMF_SUCCESS) return
    call SetFieldData(exportState, export_sg_icemask_fluxes_name, cap_state%export_mask_elements, rc)
    if (rc /= ESMF_SUCCESS) return
    call SetFieldUpdated(exportState, export_sg_icemask_fluxes_name, rc)
    if (rc /= ESMF_SUCCESS) return
    call SetFieldData(exportState, export_sg_covered_name, cap_state%export_mask_elements, rc)
    if (rc /= ESMF_SUCCESS) return
    call SetFieldUpdated(exportState, export_sg_covered_name, rc)
    if (rc /= ESMF_SUCCESS) return
    call SetFieldData(exportState, export_sg_topo_name, cap_state%export_surface_elements, rc)
    if (rc /= ESMF_SUCCESS) return
    call SetFieldUpdated(exportState, export_sg_topo_name, rc)
    if (rc /= ESMF_SUCCESS) return
    call SetFieldConstant(exportState, export_flgg_hflx_name, 0.0_ESMF_KIND_R8, rc)
    if (rc /= ESMF_SUCCESS) return
    call SetFieldUpdated(exportState, export_flgg_hflx_name, rc)
    if (rc /= ESMF_SUCCESS) return
    call SetFieldConstant(exportState, export_fgrg_rofl_name, 0.0_ESMF_KIND_R8, rc)
    if (rc /= ESMF_SUCCESS) return
    call SetFieldUpdated(exportState, export_fgrg_rofl_name, rc)
    if (rc /= ESMF_SUCCESS) return
    call SetFieldConstant(exportState, export_fgrg_rofi_name, 0.0_ESMF_KIND_R8, rc)
    if (rc /= ESMF_SUCCESS) return
    call SetFieldUpdated(exportState, export_fgrg_rofi_name, rc)
  end if
end subroutine RefreshExports

subroutine SetExportScalars(state, rc)
  type(ESMF_State), intent(inout) :: state
  integer, intent(out) :: rc

  rc = ESMF_SUCCESS

  call SetScalarValue(state, cap_state%scalar_idx_grid_nx, &
    real(cap_state%global_element_count, ESMF_KIND_R8), rc)
  if (rc /= ESMF_SUCCESS) return
  call SetScalarValue(state, cap_state%scalar_idx_grid_ny, 1.0_ESMF_KIND_R8, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetScalarValue(state, cap_state%scalar_idx_next_sw_cday, 0.0_ESMF_KIND_R8, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetScalarValue(state, cap_state%scalar_idx_precip_factor, 0.0_ESMF_KIND_R8, rc)
  if (rc /= ESMF_SUCCESS) return
  call SetFieldUpdated(state, cap_state%scalar_field_name, rc)
end subroutine SetExportScalars

subroutine SetScalarValue(state, scalar_id, value, rc)
  type(ESMF_State), intent(inout) :: state
  integer, intent(in) :: scalar_id
  real(ESMF_KIND_R8), intent(in) :: value
  integer, intent(out) :: rc

  type(ESMF_Field) :: field
  type(ESMF_VM) :: vm
  integer :: local_pet
  real(ESMF_KIND_R8), pointer :: scalar_ptr(:,:)

  rc = ESMF_SUCCESS
  if (scalar_id <= 0) return
  if (scalar_id > cap_state%scalar_field_count) then
    rc = 1
    call LogError('ISSM_NUOPC: scalar index exceeds ScalarFieldCount')
    return
  end if

  call ESMF_VMGetCurrent(vm, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call ESMF_VMGet(vm, localPet=local_pet, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call ESMF_StateGet(state, itemName=trim(cap_state%scalar_field_name), field=field, rc=rc)
  if (rc /= ESMF_SUCCESS) return

  if (local_pet == 0) then
    call ESMF_FieldGet(field, farrayPtr=scalar_ptr, rc=rc)
    if (rc /= ESMF_SUCCESS) return
    scalar_ptr(scalar_id, 1) = value
  end if
end subroutine SetScalarValue

subroutine BuildPhysicalElementAreas(rc)
  integer, intent(out) :: rc

  integer :: elem
  integer :: node(3)
  real(c_double) :: x(3), y(3)

  rc = ESMF_SUCCESS
  do elem = 1, int(cap_state%element_count)
    node(:) = cap_state%element_conn(nodes_per_element*(elem-1)+1:nodes_per_element*elem)
    if (minval(node) < 1 .or. maxval(node) > int(cap_state%node_count)) then
      rc = 1
      call LogError('ISSM_NUOPC: invalid connectivity while calculating physical element areas')
      return
    end if
    x(:) = cap_state%node_coords(coord_dim*(node(:)-1)+1)
    y(:) = cap_state%node_coords(coord_dim*(node(:)-1)+2)
    cap_state%element_areas(elem) = 0.5_c_double*abs( &
      (x(2)-x(1))*(y(3)-y(1))-(x(3)-x(1))*(y(2)-y(1)))
  end do
  if (.not. all(ieee_is_finite(cap_state%element_areas)) .or. &
      any(cap_state%element_areas <= 0.0_c_double)) then
    rc = 1
    call LogError('ISSM_NUOPC: nonpositive or nonfinite physical element area')
  end if
end subroutine BuildPhysicalElementAreas

subroutine BuildElementCoordinates(rc)
  integer, intent(out) :: rc

  integer :: coord
  integer :: elem
  integer :: node
  integer :: vertex

  rc = ESMF_SUCCESS
  if (.not. allocated(cap_state%element_coords)) then
    rc = 1
    call LogError('ISSM_NUOPC: element coordinate array is not allocated')
    return
  end if

  cap_state%element_coords(:) = 0.0_c_double
  do elem = 1, int(cap_state%element_count)
    do vertex = 1, nodes_per_element
      node = cap_state%element_conn(nodes_per_element * (elem - 1) + vertex)
      if (node < 1 .or. node > int(cap_state%node_count)) then
        rc = 1
        call LogError('ISSM_NUOPC: element connectivity references an invalid node')
        return
      end if
      do coord = 1, coord_dim
        cap_state%element_coords(coord_dim * (elem - 1) + coord) = &
          cap_state%element_coords(coord_dim * (elem - 1) + coord) + &
          cap_state%node_coords(coord_dim * (node - 1) + coord)
      end do
    end do
    do coord = 1, coord_dim
      cap_state%element_coords(coord_dim * (elem - 1) + coord) = &
        cap_state%element_coords(coord_dim * (elem - 1) + coord) / real(nodes_per_element, c_double)
    end do
  end do
end subroutine BuildElementCoordinates

subroutine AverageNodeToElement(node_values, element_values, rc)
  real(c_double), intent(in) :: node_values(:)
  real(c_double), intent(out) :: element_values(:)
  integer, intent(out) :: rc

  integer :: elem
  integer :: node
  integer :: vertex

  rc = ESMF_SUCCESS
  if (size(node_values) /= int(cap_state%node_count) .or. &
      size(element_values) /= int(cap_state%element_count)) then
    rc = 1
    call LogError('ISSM_NUOPC: node-to-element averaging received unexpected array size')
    return
  end if

  do elem = 1, int(cap_state%element_count)
    element_values(elem) = 0.0_c_double
    do vertex = 1, nodes_per_element
      node = cap_state%element_conn(nodes_per_element * (elem - 1) + vertex)
      if (node < 1 .or. node > int(cap_state%node_count)) then
        rc = 1
        call LogError('ISSM_NUOPC: element connectivity references an invalid node')
        return
      end if
      element_values(elem) = element_values(elem) + node_values(node)
    end do
    element_values(elem) = element_values(elem) / real(nodes_per_element, c_double)
  end do
end subroutine AverageNodeToElement

subroutine AverageElementToNode(gcomp, element_values, node_values, rc)
  type(ESMF_GridComp), intent(in) :: gcomp
  real(c_double), intent(in) :: element_values(:)
  real(c_double), intent(out) :: node_values(:)
  integer, intent(out) :: rc

  type(ESMF_VM) :: vm
  integer, allocatable :: node_counts(:)
  real(c_double), allocatable :: local_numerator(:)
  real(c_double), allocatable :: global_numerator(:)
  real(c_double), allocatable :: local_denominator(:)
  real(c_double), allocatable :: global_denominator(:)
  integer :: elem
  integer :: global_node
  integer :: node
  integer :: vertex

  rc = ESMF_SUCCESS
  if (size(element_values) /= int(cap_state%element_count) .or. &
      size(node_values) /= int(cap_state%node_count)) then
    rc = 1
    call LogError('ISSM_NUOPC: element-to-node averaging received unexpected array size')
    return
  end if

  node_values(:) = 0.0_c_double
  if (cap_state%area_weighted_melt_projection) then
    if (cap_state%global_node_count <= 0_c_int) then
      rc = 1
      call LogError('ISSM_NUOPC: global node count is unavailable for area-weighted projection')
      return
    end if
    allocate(local_numerator(cap_state%global_node_count))
    allocate(global_numerator(cap_state%global_node_count))
    allocate(local_denominator(cap_state%global_node_count))
    allocate(global_denominator(cap_state%global_node_count))
    local_numerator(:) = 0.0_c_double
    local_denominator(:) = 0.0_c_double

    do elem = 1, int(cap_state%element_count)
      do vertex = 1, nodes_per_element
        node = cap_state%element_conn(nodes_per_element * (elem - 1) + vertex)
        if (node < 1 .or. node > int(cap_state%node_count)) then
          rc = 1
          call LogError('ISSM_NUOPC: element connectivity references an invalid node')
          deallocate(local_numerator, global_numerator, local_denominator, global_denominator)
          return
        end if
        global_node = int(cap_state%node_ids(node))
        if (global_node < 1 .or. global_node > int(cap_state%global_node_count)) then
          rc = 1
          call LogError('ISSM_NUOPC: element connectivity references an invalid global node')
          deallocate(local_numerator, global_numerator, local_denominator, global_denominator)
          return
        end if
        local_numerator(global_node) = local_numerator(global_node) + &
          cap_state%element_areas(elem) * element_values(elem)
        local_denominator(global_node) = local_denominator(global_node) + &
          cap_state%element_areas(elem)
      end do
    end do

    call ESMF_GridCompGet(gcomp, vm=vm, rc=rc)
    if (rc /= ESMF_SUCCESS) then
      deallocate(local_numerator, global_numerator, local_denominator, global_denominator)
      return
    end if
    call ESMF_VMAllReduce(vm, sendData=local_numerator, recvData=global_numerator, &
      count=int(cap_state%global_node_count), reduceflag=ESMF_REDUCE_SUM, rc=rc)
    if (rc /= ESMF_SUCCESS) then
      deallocate(local_numerator, global_numerator, local_denominator, global_denominator)
      return
    end if
    call ESMF_VMAllReduce(vm, sendData=local_denominator, recvData=global_denominator, &
      count=int(cap_state%global_node_count), reduceflag=ESMF_REDUCE_SUM, rc=rc)
    if (rc /= ESMF_SUCCESS) then
      deallocate(local_numerator, global_numerator, local_denominator, global_denominator)
      return
    end if
    do node = 1, int(cap_state%node_count)
      global_node = int(cap_state%node_ids(node))
      if (global_denominator(global_node) <= 0.0_c_double) then
        rc = 1
        call LogError('ISSM_NUOPC: mesh node has no incident area in area-weighted projection')
        deallocate(local_numerator, global_numerator, local_denominator, global_denominator)
        return
      end if
      node_values(node) = global_numerator(global_node) / global_denominator(global_node)
    end do
    deallocate(local_numerator, global_numerator, local_denominator, global_denominator)
  else
    allocate(node_counts(cap_state%node_count))
    node_counts(:) = 0
    do elem = 1, int(cap_state%element_count)
      do vertex = 1, nodes_per_element
        node = cap_state%element_conn(nodes_per_element * (elem - 1) + vertex)
        if (node < 1 .or. node > int(cap_state%node_count)) then
          rc = 1
          call LogError('ISSM_NUOPC: element connectivity references an invalid node')
          deallocate(node_counts)
          return
        end if
        node_values(node) = node_values(node) + element_values(elem)
        node_counts(node) = node_counts(node) + 1
      end do
    end do
    do node = 1, int(cap_state%node_count)
      if (node_counts(node) > 0) then
        node_values(node) = node_values(node) / real(node_counts(node), c_double)
      end if
    end do
    deallocate(node_counts)
  end if

  if (.not. all(ieee_is_finite(node_values))) then
    rc = 1
    call LogError('ISSM_NUOPC: non-finite IceSheetBasalMeltRate import')
  end if
end subroutine AverageElementToNode

subroutine SetFieldData(state, field_name, values, rc)
  type(ESMF_State), intent(inout) :: state
  character(len=*), intent(in) :: field_name
  real(c_double), intent(in) :: values(:)
  integer, intent(out) :: rc

  type(ESMF_Field) :: field
  real(ESMF_KIND_R8), pointer :: field_ptr(:)

  rc = ESMF_SUCCESS

  call ESMF_StateGet(state, itemName=trim(field_name), field=field, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call ESMF_FieldGet(field, farrayPtr=field_ptr, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  field_ptr(:) = values(:)
end subroutine SetFieldData

subroutine SetFieldConstant(state, field_name, value, rc)
  type(ESMF_State), intent(inout) :: state
  character(len=*), intent(in) :: field_name
  real(ESMF_KIND_R8), intent(in) :: value
  integer, intent(out) :: rc

  type(ESMF_Field) :: field
  real(ESMF_KIND_R8), pointer :: field_ptr(:)

  rc = ESMF_SUCCESS
  call ESMF_StateGet(state, itemName=trim(field_name), field=field, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call ESMF_FieldGet(field, farrayPtr=field_ptr, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  field_ptr(:) = value
end subroutine SetFieldConstant

subroutine SetFieldUpdated(state, field_name, rc)
  type(ESMF_State), intent(inout) :: state
  character(len=*), intent(in) :: field_name
  integer, intent(out) :: rc

  type(ESMF_Field) :: field

  rc = ESMF_SUCCESS
  call ESMF_StateGet(state, itemName=trim(field_name), field=field, rc=rc)
  if (rc /= ESMF_SUCCESS) return
  call NUOPC_SetAttribute(field, name='Updated', value='true', rc=rc)
end subroutine SetFieldUpdated

logical function IsTrue(value)
  character(len=*), intent(in) :: value

  character(len=len(value)) :: lowered
  integer :: i

  lowered = adjustl(value)
  do i = 1, len_trim(lowered)
    select case (lowered(i:i))
    case ('A':'Z')
      lowered(i:i) = achar(iachar(lowered(i:i)) + 32)
    end select
  end do

  IsTrue = trim(lowered) == 'true' .or. trim(lowered) == '1' .or. trim(lowered) == 'yes'
end function IsTrue

end module ISSM_NUOPC_CapMod
