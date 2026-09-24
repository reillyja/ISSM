#ifndef _ISSM_NUOPC_CAPI_H_
#define _ISSM_NUOPC_CAPI_H_

#include "./issm.h"

#ifdef __cplusplus
extern "C" {
#endif

void* ISSM_NUOPC_CreateFromCase(const char* case_dir, const char* model_name, const char* solution_name,
	const char* restart_directory, const char* restart_pointer, const char* restart_basename,
	int mpi_comm_f, int restart_on_initialize, int versioned_checkpoints);
void  ISSM_NUOPC_Destroy(void* model_handle);
void  ISSM_NUOPC_WriteRestart(void* model_handle);
void  ISSM_NUOPC_ConfigureM20Diagnostic(void* model_handle, const char* melt_rule,
	int freeze_grounding);

void  ISSM_NUOPC_GetMeshCounts(void* model_handle, int* num_nodes, int* num_elements);
void  ISSM_NUOPC_GetMeshNodes(void* model_handle, int* node_ids, int* node_owners, double* node_coords);
void  ISSM_NUOPC_GetMeshElements(void* model_handle, int* elem_ids, int* elem_types, int* elem_conn);
void  ISSM_NUOPC_GetIceDensity(void* model_handle, double* rho_ice);
void  ISSM_NUOPC_GetLastMassLedger(void* model_handle, double* basal_standard_kg,
	double* basal_selected_kg, double* floating_assembled_kg,
	double* grounded_assembled_kg, double* fractional_proxy_kg,
	double* thickness_floor_kg, int* assembly_samples,
	int* postsolve_samples, int* melt_style, int* stabilization);

void  ISSM_NUOPC_ImportFloatingMelt(void* model_handle, const double* melt_rate, int size);
void  ISSM_NUOPC_ImportFloatingMeltElements(void* model_handle, const double* melt_rate, int size);
void  ISSM_NUOPC_RequireExternalFloatingMelt(void* model_handle);
void  ISSM_NUOPC_ExportFloatingMelt(void* model_handle, double* melt_rate, int size);
void  ISSM_NUOPC_ExportElementFloatingFraction(void* model_handle, double* floating_fraction, int size);
void  ISSM_NUOPC_ExportElementMeltRuleEligibility(void* model_handle, double* eligibility,
	int size, int* melt_style);
void  ISSM_NUOPC_ExportThickness(void* model_handle, double* thickness, int size);
void  ISSM_NUOPC_ExportBase(void* model_handle, double* base, int size);
void  ISSM_NUOPC_ExportBed(void* model_handle, double* bed, int size);
void  ISSM_NUOPC_ExportFloatingFraction(void* model_handle, double* floating_fraction, int size);
void  ISSM_NUOPC_ExportGroundedFraction(void* model_handle, double* grounded_fraction, int size);
void  ISSM_NUOPC_ExportSurface(void* model_handle, double* surface, int size);
void  ISSM_NUOPC_ExportMask(void* model_handle, double* mask, int size);
void  ISSM_NUOPC_Advance(void* model_handle, double dt_seconds);

#ifdef __cplusplus
}
#endif

#endif
