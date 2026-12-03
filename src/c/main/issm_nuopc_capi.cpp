/*!\file: issm_nuopc_capi.cpp
 * \brief: Minimal handle-based ISSM coupling API for an in-process NUOPC cap.
 */

#define _DO_NOT_LOAD_GLOBALS_
#include "./issm_nuopc_capi.h"

#include <string>
#include <vector>
#include <cmath>
#include <cstdio>
#include <cerrno>
#include <cstdlib>
#include <cstring>
#include <fcntl.h>
#include <iomanip>

#include <sched.h>
#include <sys/stat.h>
#include <unistd.h>

#ifdef _OPENMP
#include <omp.h>
#endif

#include <ESMC.h>

#include "../modules/ParseToolkitsOptionsx/ParseToolkitsOptionsx.h"
#include "../modules/GetVectorFromInputsx/GetVectorFromInputsx.h"
#include "../modules/InputUpdateFromVectorx/InputUpdateFromVectorx.h"
#include "../shared/Enum/Enum.h"
#include "../classes/Inputs/TriaInput.h"

struct ISSM_NUOPC_Model {
	FemModel* femmodel;
	std::string restart_directory;
	std::string restart_pointer;
	std::string restart_basename;
	std::string restart_filename;
	bool managed_restart;
	bool versioned_checkpoints;
	std::string case_directory;
	std::string model_name;
};

extern "C" void M19_ResetMasstransportLedger();
extern "C" void M19_GetMasstransportLedger(IssmDouble*, IssmDouble*, IssmDouble*,
	IssmDouble*, IssmDouble*, IssmDouble*, int*, int*, int*, int*);

static IssmDouble m19_last_basal_standard_kg = 0.;
static IssmDouble m19_last_basal_selected_kg = 0.;
static IssmDouble m20_last_floating_assembled_kg = 0.;
static IssmDouble m20_last_grounded_assembled_kg = 0.;
static IssmDouble m20_last_fractional_proxy_kg = 0.;
static IssmDouble m19_last_thickness_floor_kg = 0.;
static int m19_last_assembly_samples = 0;
static int m19_last_postsolve_samples = 0;
static int m19_last_melt_style = -1;
static int m19_last_stabilization = -1;

static std::string EnsureTrailingSlash(const char* path){/*{{{*/
	std::string root(path ? path : ".");
	if(root.empty()) root = ".";
	if(root[root.size()-1] != '/') root += "/";
	return root;
}/*}}}*/

static ISSM_MPI_Comm CommFromFortran(int mpi_comm_f){/*{{{*/
#if defined(_HAVE_MPI_)
	return MPI_Comm_f2c(mpi_comm_f);
#else
	return mpi_comm_f;
#endif
}/*}}}*/

static ISSM_NUOPC_Model* GetModel(void* model_handle){/*{{{*/
	if(!model_handle) _error_("ISSM_NUOPC received a null model handle");
	ISSM_NUOPC_Model* model = reinterpret_cast<ISSM_NUOPC_Model*>(model_handle);
	if(!model->femmodel) _error_("ISSM_NUOPC model handle is missing a FemModel instance");
	return model;
}/*}}}*/

static bool IsEmpty(const char* value){/*{{{*/
	return !value || value[0] == '\0';
}/*}}}*/

static bool ProfilingEnabled(){/*{{{*/
	const char* value = getenv("ISSM_NUOPC_PROFILE");
	return value && (strcmp(value,"1") == 0 || strcmp(value,"true") == 0 ||
		strcmp(value,"TRUE") == 0 || strcmp(value,"on") == 0 || strcmp(value,"ON") == 0);
}/*}}}*/

static void ReportParallelEnvironment(){/*{{{*/
	if(!ProfilingEnabled()) return;
	int omp_max_threads = 1;
	int omp_dynamic = 0;
	int omp_num_procs = 1;
#ifdef _OPENMP
	omp_max_threads = omp_get_max_threads();
	omp_dynamic = omp_get_dynamic();
	omp_num_procs = omp_get_num_procs();
#endif
	cpu_set_t cpu_set;
	CPU_ZERO(&cpu_set);
	int affinity_cpus = -1;
	if(sched_getaffinity(0,sizeof(cpu_set),&cpu_set) == 0) affinity_cpus = CPU_COUNT(&cpu_set);
	_printf_("ISSM_NUOPC_PARALLEL rank=" << IssmComm::GetRank()
		<< " size=" << IssmComm::GetSize()
		<< " omp_max_threads=" << omp_max_threads
		<< " omp_dynamic=" << omp_dynamic
		<< " omp_num_procs=" << omp_num_procs
		<< " affinity_cpus=" << affinity_cpus << "\n");
}/*}}}*/

static std::string JoinPath(const std::string& directory, const std::string& name){/*{{{*/
	return EnsureTrailingSlash(directory.c_str()) + name;
}/*}}}*/

static void EnsureRestartDirectory(const std::string& directory){/*{{{*/
	if(IssmComm::GetRank() == 0){
		if(mkdir(directory.c_str(), 0770) != 0 && errno != EEXIST){
			_error_("ISSM_NUOPC could not create restart directory " << directory
				<< ": " << strerror(errno));
		}
		struct stat info;
		if(stat(directory.c_str(), &info) != 0 || !S_ISDIR(info.st_mode)){
			_error_("ISSM_NUOPC restart path is not a directory: " << directory);
		}
	}
	ISSM_MPI_Barrier(IssmComm::GetComm());
}/*}}}*/

static std::string ManagedRankFilename(const std::string& directory,
	const std::string& basename, int rank){/*{{{*/
	return JoinPath(directory, basename + "_rank" + std::to_string(rank) + ".rst");
}/*}}}*/

static void CopyFileExclusive(const std::string& source, const std::string& destination){/*{{{*/
	int input = open(source.c_str(), O_RDONLY);
	if(input < 0) _error_("ISSM_NUOPC could not open checkpoint payload " << source
		<< ": " << strerror(errno));
	int output = open(destination.c_str(), O_WRONLY | O_CREAT | O_EXCL, 0440);
	if(output < 0){
		close(input);
		_error_("ISSM_NUOPC refused to replace versioned payload " << destination
			<< ": " << strerror(errno));
	}
	char buffer[1024 * 1024];
	for(;;){
		ssize_t count = read(input, buffer, sizeof(buffer));
		if(count < 0){ close(input); close(output); _error_("ISSM_NUOPC read failed for " << source); }
		if(count == 0) break;
		ssize_t written = 0;
		while(written < count){
			ssize_t part = write(output, buffer + written, static_cast<size_t>(count - written));
			if(part <= 0){ close(input); close(output); _error_("ISSM_NUOPC write failed for " << destination); }
			written += part;
		}
	}
	if(fsync(output) != 0){ close(input); close(output); _error_("ISSM_NUOPC fsync failed for " << destination); }
	close(input);
	if(close(output) != 0) _error_("ISSM_NUOPC close failed for " << destination);
}/*}}}*/

static void PublishVersionedCheckpoint(ISSM_NUOPC_Model* model){/*{{{*/
	IssmDouble time;
	int step;
	model->femmodel->parameters->FindParam(&time, TimeEnum);
	model->femmodel->parameters->FindParam(&step, StepEnum);
	long long seconds = llround(static_cast<double>(time));
	char generation_name[128];
	snprintf(generation_name, sizeof(generation_name), "M18_internal_issm_t%012lld_step%08d", seconds, step);
	std::string generation = JoinPath(model->restart_directory, generation_name);
	if(IssmComm::GetRank() == 0){
		/* Publication is immutable only after all collective writers finish and
		 * rank zero has flushed the marker.  The directory must remain writable
		 * while rank-local payloads are created. */
		if(mkdir(generation.c_str(), 0750) != 0){
			_error_("ISSM_NUOPC refused to replace versioned checkpoint " << generation
				<< ": " << strerror(errno));
		}
	}
	ISSM_MPI_Barrier(IssmComm::GetComm());

	std::string rank_name = model->restart_basename + "_rank" +
		std::to_string(IssmComm::GetRank()) + ".rst";
	CopyFileExclusive(JoinPath(model->restart_directory, rank_name), JoinPath(generation, rank_name));
	ISSM_MPI_Barrier(IssmComm::GetComm());

	if(IssmComm::GetRank() == 0){
		CopyFileExclusive(JoinPath(model->restart_directory, model->restart_pointer),
			JoinPath(generation, model->restart_pointer));
		char* output_filename = NULL;
		model->femmodel->parameters->FindParam(&output_filename, OutputFileNameEnum);
		CopyFileExclusive(output_filename, JoinPath(generation, model->model_name + ".outbin"));
		xDelete<char>(output_filename);
		CopyFileExclusive(JoinPath(model->case_directory, model->model_name + ".issm.nc"),
			JoinPath(generation, model->model_name + ".issm.nc"));
		std::string marker = JoinPath(generation, "COMPONENT_COMPLETE");
		int marker_fd = open(marker.c_str(), O_WRONLY | O_CREAT | O_EXCL, 0440);
		if(marker_fd < 0) _error_("ISSM_NUOPC could not publish component marker " << marker);
		char content[256];
		int length = snprintf(content, sizeof(content),
			"elapsed_seconds=%lld\nstep=%d\nranks=%d\n", seconds, step, IssmComm::GetSize());
		if(write(marker_fd, content, static_cast<size_t>(length)) != length || fsync(marker_fd) != 0){
			close(marker_fd);
			_error_("ISSM_NUOPC could not flush component marker " << marker);
		}
		close(marker_fd);
		if(chmod(generation.c_str(), 0550) != 0){
			_error_("ISSM_NUOPC could not make component generation immutable "
				<< generation << ": " << strerror(errno));
		}
	}
	ISSM_MPI_Barrier(IssmComm::GetComm());
}/*}}}*/

static void ReadManagedRestartPointer(ISSM_NUOPC_Model* model, double* pointer_time,
	int* pointer_step){/*{{{*/
	std::string pointer_path = JoinPath(model->restart_directory, model->restart_pointer);
	FILE* pointer_file = fopen(pointer_path.c_str(), "r");
	if(!pointer_file){
		_error_("ISSM_NUOPC continuation requested but restart pointer is missing: " << pointer_path);
	}
	char magic[64];
	char basename[512];
	int version = 0;
	int rank_count = 0;
	int matched = fscanf(pointer_file, "%63s %d %511s %d %lf %d", magic, &version,
		basename, &rank_count, pointer_time, pointer_step);
	fclose(pointer_file);
	if(matched != 6 || strcmp(magic, "ISSM_NUOPC_RESTART") != 0 || version != 1){
		_error_("ISSM_NUOPC invalid managed restart pointer: " << pointer_path);
	}
	if(model->restart_basename != basename){
		_error_("ISSM_NUOPC restart basename mismatch: pointer has " << basename
			<< " but configuration requests " << model->restart_basename);
	}
	if(rank_count != IssmComm::GetSize()){
		_error_("ISSM_NUOPC restart rank-count mismatch: pointer has " << rank_count
			<< " but component uses " << IssmComm::GetSize());
	}
}/*}}}*/

static void WriteManagedRestartPointer(ISSM_NUOPC_Model* model){/*{{{*/
	if(IssmComm::GetRank() != 0) return;

	for(int rank=0;rank<IssmComm::GetSize();rank++){
		std::string rank_path = ManagedRankFilename(model->restart_directory,
			model->restart_basename, rank);
		FILE* rank_file = fopen(rank_path.c_str(), "rb");
		if(!rank_file){
			_error_("ISSM_NUOPC restart checkpoint is missing after write: " << rank_path);
		}
		fclose(rank_file);
	}

	IssmDouble time;
	int step;
	model->femmodel->parameters->FindParam(&time, TimeEnum);
	model->femmodel->parameters->FindParam(&step, StepEnum);
	std::string pointer_path = JoinPath(model->restart_directory, model->restart_pointer);
	std::string temporary_path = pointer_path + ".tmp";
	FILE* pointer_file = fopen(temporary_path.c_str(), "w");
	if(!pointer_file){
		_error_("ISSM_NUOPC could not open temporary restart pointer: " << temporary_path);
	}
	if(fprintf(pointer_file, "ISSM_NUOPC_RESTART 1 %s %d %.17g %d\n",
		model->restart_basename.c_str(), IssmComm::GetSize(), static_cast<double>(time), step) < 0){
		fclose(pointer_file);
		_error_("ISSM_NUOPC could not write restart pointer: " << temporary_path);
	}
	if(fflush(pointer_file) != 0 || fsync(fileno(pointer_file)) != 0){
		fclose(pointer_file);
		_error_("ISSM_NUOPC could not flush restart pointer: " << temporary_path);
	}
	if(fclose(pointer_file) != 0){
		_error_("ISSM_NUOPC could not close restart pointer: " << temporary_path);
	}
	if(rename(temporary_path.c_str(), pointer_path.c_str()) != 0){
		_error_("ISSM_NUOPC could not publish restart pointer " << pointer_path
			<< ": " << strerror(errno));
	}
}/*}}}*/

static void ExportVertexField(FemModel* femmodel, int input_enum, double* values, int size){/*{{{*/
	IssmDouble* field_values = NULL;
	GetVectorFromInputsx(&field_values, femmodel, input_enum, VertexSIdEnum);
	for(int i=0;i<size;i++){
		Vertex* vertex = xDynamicCast<Vertex*>(femmodel->vertices->GetObjectByOffset(i));
		values[i] = static_cast<double>(field_values[vertex->Sid()]);
	}
	xDelete<IssmDouble>(field_values);
}/*}}}*/

void* ISSM_NUOPC_CreateFromCase(const char* case_dir, const char* model_name, const char* solution_name,
	const char* restart_directory, const char* restart_pointer, const char* restart_basename,
	int mpi_comm_f, int restart_on_initialize, int versioned_checkpoints){/*{{{*/
	ISSM_MPI_Comm comm = CommFromFortran(mpi_comm_f);
	std::string execution_dir(case_dir ? case_dir : ".");
	bool have_restart_directory = !IsEmpty(restart_directory);
	bool have_restart_pointer = !IsEmpty(restart_pointer);
	bool have_restart_basename = !IsEmpty(restart_basename);
	if((have_restart_directory || have_restart_pointer || have_restart_basename) &&
		!(have_restart_directory && have_restart_pointer && have_restart_basename)){
		_error_("ISSM_NUOPC managed restart requires restart_directory, restart_pointer, and restart_basename");
	}

	int solution_type = StringToEnumx(solution_name);
	if(solution_type != TransientSolutionEnum){
		_error_("ISSM_NUOPC first version only supports TransientSolution");
	}

	std::vector<std::string> arg_storage;
	arg_storage.emplace_back("issm_nuopc");
	arg_storage.emplace_back(solution_name ? solution_name : "TransientSolution");
	arg_storage.emplace_back(execution_dir);
	arg_storage.emplace_back(model_name ? model_name : "");

	std::vector<char*> argv;
	argv.reserve(arg_storage.size());
	for(size_t i = 0; i < arg_storage.size(); ++i){
		argv.push_back(const_cast<char*>(arg_storage[i].c_str()));
	}

	ISSM_NUOPC_Model* model = new ISSM_NUOPC_Model();
	model->femmodel = NULL;
	model->managed_restart = have_restart_directory;
	model->versioned_checkpoints = versioned_checkpoints != 0;
	model->case_directory = execution_dir;
	model->model_name = model_name ? model_name : "";
	if(model->managed_restart){
		model->restart_directory = restart_directory;
		model->restart_pointer = restart_pointer;
		model->restart_basename = restart_basename;
	}
	model->femmodel = new FemModel(static_cast<int>(argv.size()), argv.data(), comm);
	if(ProfilingEnabled()){
		model->femmodel->parameters->SetParam(true,DebugProfilingEnum);
		ReportParallelEnvironment();
	}
	if(model->managed_restart){
		/* FemModel installs the component communicator in IssmComm.  All
		 * communicator-dependent restart setup must therefore follow its
		 * construction. */
		EnsureRestartDirectory(model->restart_directory);
		model->restart_filename = ManagedRankFilename(model->restart_directory,
			model->restart_basename, IssmComm::GetRank());
		model->femmodel->parameters->AddObject(new StringParam(RestartFileNameEnum,
			const_cast<char*>(model->restart_filename.c_str())));
	}
	if(restart_on_initialize){
		double pointer_time = 0.0;
		int pointer_step = 0;
		if(model->managed_restart) ReadManagedRestartPointer(model, &pointer_time, &pointer_step);
		char* restart_filename = NULL;
		model->femmodel->parameters->FindParam(&restart_filename, RestartFileNameEnum);
		FILE* restart_file = fopen(restart_filename, "rb");
		if(!restart_file){
			_error_("ISSM_NUOPC continuation requested but restart file is missing: " << restart_filename);
		}
		fclose(restart_file);
		_printf0_("ISSM_NUOPC loading continuation checkpoint(s) from " << restart_filename << "\n");
		xDelete<char>(restart_filename);
		model->femmodel->Restart(1);
		if(model->managed_restart){
			IssmDouble restored_time;
			int restored_step;
			model->femmodel->parameters->FindParam(&restored_time, TimeEnum);
			model->femmodel->parameters->FindParam(&restored_step, StepEnum);
			if(fabs(static_cast<double>(restored_time) - pointer_time) > 1.e-8 ||
				restored_step != pointer_step){
				_error_("ISSM_NUOPC checkpoint metadata does not match managed restart pointer");
			}
		}
	}

	/* Explicitly reparse the private toolkit file AFTER native checkpoint restore.
	 * The default retains serialized settings for the legacy qualification pair. */
	const char* toolkit_override = std::getenv("MISOMIP_MATURE_TOOLKITS_OVERRIDE");
	if(toolkit_override && toolkit_override[0]){
		if(std::string(toolkit_override)!="case-file")
			_error_("ISSM_NUOPC unsupported mature toolkit override " << toolkit_override);
		std::string path = JoinPath(model->case_directory, model->model_name + ".toolkits");
		FILE* toolkit_file = NULL;
		if(IssmComm::GetRank()==0){
			toolkit_file = std::fopen(path.c_str(),"r");
			if(!toolkit_file) _error_("ISSM_NUOPC missing post-restore toolkit file " << path);
		}
		ParseToolkitsOptionsx(model->femmodel->parameters,toolkit_file);
		if(toolkit_file) std::fclose(toolkit_file);
		_printf0_("ISSM_NUOPC: mature post-restore toolkit override=case-file\n");
	}
	model->femmodel->parameters->AddObject(new IntParam(IsSlcCouplingEnum,0));

	int legacy_ocean_coupling = 0;
	model->femmodel->parameters->FindParam(&legacy_ocean_coupling, TransientIsoceancouplingEnum);
	if(legacy_ocean_coupling != 0){
		_error_("ISSM_NUOPC first version expects md.transient.isoceancoupling = 0 so that the cap owns the coupling exchange");
	}

	return reinterpret_cast<void*>(model);
}/*}}}*/

void ISSM_NUOPC_ConfigureM20Diagnostic(void* model_handle, const char* melt_rule,
		int freeze_grounding){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	if(!IsEmpty(melt_rule)){
		int melt_style = StringToEnumx(melt_rule);
		if(melt_style != NoMeltOnPartiallyFloatingEnum && melt_style != SubelementMelt1Enum){
			_error_("ISSM_NUOPC M20 diagnostic does not support melt rule " << melt_rule);
		}
		model->femmodel->parameters->SetParam(melt_style,GroundinglineMeltInterpolationEnum);
		int verified_melt_style = -1;
		model->femmodel->parameters->FindParam(&verified_melt_style,GroundinglineMeltInterpolationEnum);
		if(verified_melt_style!=melt_style) _error_("ISSM_NUOPC restored melt-rule override was not retained");

		_printf0_("ISSM_NUOPC: M20 diagnostic melt rule override="
			<<EnumToStringx(melt_style)<<"\n");
	}
	if(freeze_grounding){
		/* Retain the marshalled analysis set and its Bed input, but skip
		 * grounding-line migration during every transient step. */
		model->femmodel->parameters->SetParam(false,TransientIsgroundinglineEnum);
		model->femmodel->parameters->SetParam(NoneEnum,GroundinglineMigrationEnum);
		_printf0_("ISSM_NUOPC: M20 diagnostic grounding classification frozen\n");
	}
}/*}}}*/

void ISSM_NUOPC_Destroy(void* model_handle){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	OutputResultsx(model->femmodel);
	model->femmodel->CleanUp();
	delete model->femmodel;
	model->femmodel = NULL;
	delete model;
}/*}}}*/

void ISSM_NUOPC_WriteRestart(void* model_handle){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	model->femmodel->CheckPoint();
	if(model->managed_restart){
		ISSM_MPI_Barrier(IssmComm::GetComm());
		WriteManagedRestartPointer(model);
		ISSM_MPI_Barrier(IssmComm::GetComm());
	}
	if(model->versioned_checkpoints){
		/* OutputResultsx is collective and closes the native output before it
		 * is copied.  It also clears written results, so each generation has a
		 * real, parseable endpoint rather than a buffered/final-only surrogate. */
		OutputResultsx(model->femmodel);
		ISSM_MPI_Barrier(IssmComm::GetComm());
		PublishVersionedCheckpoint(model);
	}
}/*}}}*/

void ISSM_NUOPC_GetMeshCounts(void* model_handle, int* num_nodes, int* num_elements){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	*num_nodes    = model->femmodel->vertices->Size();
	*num_elements = model->femmodel->elements->Size();
}/*}}}*/

void ISSM_NUOPC_GetMeshNodes(void* model_handle, int* node_ids, int* node_owners, double* node_coords){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	int rank = IssmComm::GetRank();

	for(int i=0;i<model->femmodel->vertices->Size();i++){
		Vertex* vertex = xDynamicCast<Vertex*>(model->femmodel->vertices->GetObjectByOffset(i));
		node_ids[i]           = vertex->Sid() + 1;
		node_owners[i]        = vertex->clone ? -1 : rank;
		node_coords[2*i]      = static_cast<double>(vertex->x);
		node_coords[2*i + 1]  = static_cast<double>(vertex->y);
	}
}/*}}}*/

void ISSM_NUOPC_GetMeshElements(void* model_handle, int* elem_ids, int* elem_types, int* elem_conn){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	int num_vertices = model->femmodel->vertices->Size();
	int* offset_from_lid = xNew<int>(num_vertices);
	for(int i=0;i<num_vertices;i++){
		Vertex* vertex = xDynamicCast<Vertex*>(model->femmodel->vertices->GetObjectByOffset(i));
		offset_from_lid[vertex->Lid()] = i;
	}

	for(int i=0;i<model->femmodel->elements->Size();i++){
		Element* element = xDynamicCast<Element*>(model->femmodel->elements->GetObjectByOffset(i));
		elem_ids[i]      = element->Sid() + 1;
		elem_types[i]    = ESMC_MESHELEMTYPE_TRI;
		elem_conn[3*i]     = offset_from_lid[element->vertices[0]->Lid()] + 1;
		elem_conn[3*i + 1] = offset_from_lid[element->vertices[1]->Lid()] + 1;
		elem_conn[3*i + 2] = offset_from_lid[element->vertices[2]->Lid()] + 1;
	}
	xDelete<int>(offset_from_lid);
}/*}}}*/

void ISSM_NUOPC_GetIceDensity(void* model_handle, double* rho_ice){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	IssmDouble value;
	model->femmodel->parameters->FindParam(&value, MaterialsRhoIceEnum);
	*rho_ice = static_cast<double>(value);
}/*}}}*/

void ISSM_NUOPC_GetLastMassLedger(void* model_handle, double* basal_standard_kg,
		double* basal_selected_kg, double* floating_assembled_kg,
		double* grounded_assembled_kg, double* fractional_proxy_kg,
		double* thickness_floor_kg, int* assembly_samples,
		int* postsolve_samples, int* melt_style, int* stabilization){/*{{{*/
	GetModel(model_handle);
	*basal_standard_kg = static_cast<double>(m19_last_basal_standard_kg);
	*basal_selected_kg = static_cast<double>(m19_last_basal_selected_kg);
	*floating_assembled_kg = static_cast<double>(m20_last_floating_assembled_kg);
	*grounded_assembled_kg = static_cast<double>(m20_last_grounded_assembled_kg);
	*fractional_proxy_kg = static_cast<double>(m20_last_fractional_proxy_kg);
	*thickness_floor_kg = static_cast<double>(m19_last_thickness_floor_kg);
	*assembly_samples = m19_last_assembly_samples;
	*postsolve_samples = m19_last_postsolve_samples;
	*melt_style = m19_last_melt_style;
	*stabilization = m19_last_stabilization;
}/*}}}*/

void ISSM_NUOPC_ImportFloatingMelt(void* model_handle, const double* melt_rate, int size){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	if(size != model->femmodel->vertices->Size()){
		_error_("ISSM_NUOPC_ImportFloatingMelt received an array with the wrong size");
	}

	IssmDouble* thickness = NULL;
	IssmDouble* ocean_levelset = NULL;
	IssmDouble* ice_levelset = NULL;
	GetVectorFromInputsx(&thickness, model->femmodel, ThicknessEnum, VertexSIdEnum);
	GetVectorFromInputsx(&ocean_levelset, model->femmodel, MaskOceanLevelsetEnum, VertexSIdEnum);
	GetVectorFromInputsx(&ice_levelset, model->femmodel, MaskIceLevelsetEnum, VertexSIdEnum);
	IssmDouble* local_values = xNew<IssmDouble>(size);
	for(int i=0;i<size;i++){
		Vertex* vertex = xDynamicCast<Vertex*>(model->femmodel->vertices->GetObjectByOffset(i));
		int sid = vertex->Sid();
		local_values[vertex->Lid()] = (thickness[sid] > 0.0 && ice_levelset[sid] <= 0.0 && ocean_levelset[sid] < 0.0 ?
			static_cast<IssmDouble>(melt_rate[i]) : 0.0);
	}
	InputUpdateFromVectorx(model->femmodel, local_values,
		BasalforcingsFloatingiceMeltingRateEnum, VertexLIdEnum);
	xDelete<IssmDouble>(local_values);
	xDelete<IssmDouble>(thickness);
	xDelete<IssmDouble>(ocean_levelset);
	xDelete<IssmDouble>(ice_levelset);
}/*}}}*/

void ISSM_NUOPC_ImportFloatingMeltElements(void* model_handle, const double* melt_rate, int size){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	if(size != model->femmodel->elements->Size()){
		_error_("ISSM_NUOPC_ImportFloatingMeltElements received an array with the wrong size");
	}

	/* SetElementInput does not change an existing input's interpolation or
	 * storage dimensions. Refresh models initialize this field on vertices. */
	TriaInput* floating_input = model->femmodel->inputs->GetTriaInput(BasalforcingsFloatingiceMeltingRateEnum);
	if(floating_input && floating_input->GetInterpolation()!=P0Enum) floating_input->Reset(P0Enum);

	/* Preserve the conservative target-element field through the solver
	 * interface.  MasstransportAnalysis applies the configured grounding-line
	 * interpolation to this P0 value at its own quadrature points. */
	for(int i=0;i<size;i++){
		Element* element = xDynamicCast<Element*>(model->femmodel->elements->GetObjectByOffset(i));
		IssmDouble value = static_cast<IssmDouble>(melt_rate[i]);
		if(xIsNan<IssmDouble>(value) || xIsInf<IssmDouble>(value)){
			_error_("ISSM_NUOPC_ImportFloatingMeltElements received a non-finite value");
		}
		element->SetElementInput(BasalforcingsFloatingiceMeltingRateEnum,value,P0Enum);
	}
}/*}}}*/

void ISSM_NUOPC_RequireExternalFloatingMelt(void* model_handle){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	int basalforcing_model;
	model->femmodel->parameters->FindParam(&basalforcing_model, BasalforcingsEnum);
	if(basalforcing_model != FloatingMeltRateEnum){
		_error_("ISSM_NUOPC active melt import requires generic basalforcings "
			"(FloatingMeltRateEnum), but case uses " << EnumToStringx(basalforcing_model));
	}
}/*}}}*/

void ISSM_NUOPC_ExportFloatingMelt(void* model_handle, double* melt_rate, int size){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	if(size != model->femmodel->vertices->Size()){
		_error_("ISSM_NUOPC_ExportFloatingMelt received an array with the wrong size");
	}
	ExportVertexField(model->femmodel, BasalforcingsFloatingiceMeltingRateEnum, melt_rate, size);
}/*}}}*/

void ISSM_NUOPC_ExportElementFloatingFraction(void* model_handle, double* floating_fraction, int size){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	if(size != model->femmodel->elements->Size()){
		_error_("ISSM_NUOPC_ExportElementFloatingFraction received an array with the wrong size");
	}

	for(int i=0;i<size;i++){
		Element* element = xDynamicCast<Element*>(model->femmodel->elements->GetObjectByOffset(i));
		IssmDouble* xyz_list = NULL;
		element->GetVerticesCoordinates(&xyz_list);
		IssmDouble grounded = element->GetGroundedPortion(xyz_list);
		xDelete<IssmDouble>(xyz_list);
		if(grounded < -1.e-12 || grounded > 1.+1.e-12){
			_error_("ISSM_NUOPC_ExportElementFloatingFraction found an invalid grounded fraction");
		}
		grounded = max(0.,min(1.,grounded));
		floating_fraction[i] = static_cast<double>(1.-grounded);
	}
}/*}}}*/

void ISSM_NUOPC_ExportElementMeltRuleEligibility(void* model_handle, double* eligibility,
		int size, int* melt_style){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	if(size != model->femmodel->elements->Size()){
		_error_("ISSM_NUOPC_ExportElementMeltRuleEligibility received an array with the wrong size");
	}
	model->femmodel->parameters->FindParam(melt_style,GroundinglineMeltInterpolationEnum);

	for(int i=0;i<size;i++){
		Element* element = xDynamicCast<Element*>(model->femmodel->elements->GetObjectByOffset(i));
		if(!element->IsIceInElement() || !element->IsOnBase()){
			eligibility[i] = 0.;
			continue;
		}
		IssmDouble* xyz_list = NULL;
		element->GetVerticesCoordinates(&xyz_list);
		IssmDouble grounded = element->GetGroundedPortion(xyz_list);
		xDelete<IssmDouble>(xyz_list);
		if(grounded < -1.e-12 || grounded > 1.+1.e-12){
			_error_("ISSM_NUOPC_ExportElementMeltRuleEligibility found an invalid grounded fraction");
		}
		grounded = max(0.,min(1.,grounded));
		if(*melt_style==NoMeltOnPartiallyFloatingEnum){
			eligibility[i] = (grounded<0.00000001 ? 1. : 0.);
		}
		else if(*melt_style==FullMeltOnPartiallyFloatingEnum){
			eligibility[i] = (grounded<0.99999999 ? 1. : 0.);
		}
		else if(*melt_style==SubelementMelt1Enum){
			eligibility[i] = (grounded>0.999999999 ? 0. : 1.-grounded);
		}
		else{
			_error_("M20 pre-advance melt-rule diagnostic does not support "
				<<EnumToStringx(*melt_style));
		}
	}
}/*}}}*/

void ISSM_NUOPC_ExportThickness(void* model_handle, double* thickness, int size){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	if(size != model->femmodel->vertices->Size()){
		_error_("ISSM_NUOPC_ExportThickness received an array with the wrong size");
	}
	ExportVertexField(model->femmodel, ThicknessEnum, thickness, size);
}/*}}}*/

void ISSM_NUOPC_ExportBase(void* model_handle, double* base, int size){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	if(size != model->femmodel->vertices->Size()){
		_error_("ISSM_NUOPC_ExportBase received an array with the wrong size");
	}
	ExportVertexField(model->femmodel, BaseEnum, base, size);
}/*}}}*/

void ISSM_NUOPC_ExportBed(void* model_handle, double* bed, int size){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	if(size != model->femmodel->vertices->Size()){
		_error_("ISSM_NUOPC_ExportBed received an array with the wrong size");
	}
	ExportVertexField(model->femmodel, BedEnum, bed, size);
}/*}}}*/

void ISSM_NUOPC_ExportFloatingFraction(void* model_handle, double* floating_fraction, int size){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	if(size != model->femmodel->vertices->Size()){
		_error_("ISSM_NUOPC_ExportFloatingFraction received an array with the wrong size");
	}
	IssmDouble* thickness = NULL;
	IssmDouble* ocean_levelset = NULL;
	IssmDouble* ice_levelset = NULL;
	GetVectorFromInputsx(&thickness, model->femmodel, ThicknessEnum, VertexSIdEnum);
	GetVectorFromInputsx(&ocean_levelset, model->femmodel, MaskOceanLevelsetEnum, VertexSIdEnum);
	GetVectorFromInputsx(&ice_levelset, model->femmodel, MaskIceLevelsetEnum, VertexSIdEnum);
	for(int i=0;i<size;i++){
		Vertex* vertex = xDynamicCast<Vertex*>(model->femmodel->vertices->GetObjectByOffset(i));
		int sid = vertex->Sid();
		floating_fraction[i] = (thickness[sid] > 0.0 && ice_levelset[sid] <= 0.0 &&
			ocean_levelset[sid] < 0.0 ? 1.0 : 0.0);
	}
	xDelete<IssmDouble>(thickness);
	xDelete<IssmDouble>(ocean_levelset);
	xDelete<IssmDouble>(ice_levelset);
}/*}}}*/

void ISSM_NUOPC_ExportGroundedFraction(void* model_handle, double* grounded_fraction, int size){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	if(size != model->femmodel->vertices->Size()){
		_error_("ISSM_NUOPC_ExportGroundedFraction received an array with the wrong size");
	}
	IssmDouble* thickness = NULL;
	IssmDouble* ocean_levelset = NULL;
	IssmDouble* ice_levelset = NULL;
	GetVectorFromInputsx(&thickness, model->femmodel, ThicknessEnum, VertexSIdEnum);
	GetVectorFromInputsx(&ocean_levelset, model->femmodel, MaskOceanLevelsetEnum, VertexSIdEnum);
	GetVectorFromInputsx(&ice_levelset, model->femmodel, MaskIceLevelsetEnum, VertexSIdEnum);
	for(int i=0;i<size;i++){
		Vertex* vertex = xDynamicCast<Vertex*>(model->femmodel->vertices->GetObjectByOffset(i));
		int sid = vertex->Sid();
		grounded_fraction[i] = (thickness[sid] > 0.0 && ice_levelset[sid] <= 0.0 &&
			ocean_levelset[sid] >= 0.0 ? 1.0 : 0.0);
	}
	xDelete<IssmDouble>(thickness);
	xDelete<IssmDouble>(ocean_levelset);
	xDelete<IssmDouble>(ice_levelset);
}/*}}}*/

void ISSM_NUOPC_ExportSurface(void* model_handle, double* surface, int size){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	if(size != model->femmodel->vertices->Size()){
		_error_("ISSM_NUOPC_ExportSurface received an array with the wrong size");
	}
	ExportVertexField(model->femmodel, SurfaceEnum, surface, size);
}/*}}}*/

void ISSM_NUOPC_ExportMask(void* model_handle, double* mask, int size){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	if(size != model->femmodel->vertices->Size()){
		_error_("ISSM_NUOPC_ExportMask received an array with the wrong size");
	}
	IssmDouble* mask_levelset = NULL;
	GetVectorFromInputsx(&mask_levelset, model->femmodel, MaskIceLevelsetEnum, VertexSIdEnum);
	for(int i=0;i<size;i++){
		Vertex* vertex = xDynamicCast<Vertex*>(model->femmodel->vertices->GetObjectByOffset(i));
		mask[i] = (mask_levelset[vertex->Sid()] <= 0.0 ? 1.0 : 0.0);
	}
	xDelete<IssmDouble>(mask_levelset);
}/*}}}*/

void ISSM_NUOPC_Advance(void* model_handle, double dt_seconds){/*{{{*/
	ISSM_NUOPC_Model* model = GetModel(model_handle);
	IssmDouble start_time;
	IssmDouble final_time;
	IssmDouble internal_dt;
	IssmDouble requested_internal_dt;
	IssmDouble yts;
	int checkpoint_frequency;
	int step;

	model->femmodel->parameters->FindParam(&start_time, TimeEnum);
	model->femmodel->parameters->FindParam(&internal_dt, TimesteppingTimeStepEnum);
	model->femmodel->parameters->FindParam(&yts, ConstantsYtsEnum);
	model->femmodel->parameters->FindParam(&checkpoint_frequency, SettingsCheckpointFrequencyEnum);
	model->femmodel->parameters->FindParam(&step, StepEnum);
	if(dt_seconds <= 0.0 || !std::isfinite(dt_seconds)){
		_error_("ISSM_NUOPC_Advance received an invalid dt_seconds value");
	}
	requested_internal_dt = internal_dt;
	final_time = start_time + static_cast<IssmDouble>(dt_seconds);
	_printf0_("ISSM_NUOPC_Advance start [yr]: "<<start_time/yts
		<<" dt [s]: "<<dt_seconds
		<<" dt [yr]: "<<dt_seconds/yts
		<<" internal_dt [yr]: "<<internal_dt/yts
		<<" checkpoint_frequency: "<<checkpoint_frequency
		<<" start_step: "<<step
		<<" final [yr]: "<<final_time/yts<<"\n");
	model->femmodel->parameters->SetParam(final_time, TimesteppingFinalTimeEnum);
	model->femmodel->parameters->SetParam(0, SettingsCheckpointFrequencyEnum);
	M19_ResetMasstransportLedger();
	model->femmodel->Solve();
	IssmDouble local_values[6];
	IssmDouble global_values[6];
	int local_counts[2];
	int global_counts[2];
	int local_modes[2];
	int global_modes[2];
	M19_GetMasstransportLedger(&local_values[0], &local_values[1], &local_values[2],
		&local_values[3], &local_values[4], &local_values[5],
		&local_counts[0], &local_counts[1], &local_modes[0], &local_modes[1]);
	ISSM_MPI_Allreduce(local_values,global_values,6,ISSM_MPI_DOUBLE,ISSM_MPI_SUM,IssmComm::GetComm());
	ISSM_MPI_Allreduce(local_counts,global_counts,2,ISSM_MPI_INT,ISSM_MPI_SUM,IssmComm::GetComm());
	ISSM_MPI_Allreduce(local_modes,global_modes,2,ISSM_MPI_INT,ISSM_MPI_MAX,IssmComm::GetComm());
	m19_last_basal_standard_kg = global_values[0];
	m19_last_basal_selected_kg = global_values[1];
	m20_last_floating_assembled_kg = global_values[2];
	m20_last_grounded_assembled_kg = global_values[3];
	m20_last_fractional_proxy_kg = global_values[4];
	m19_last_thickness_floor_kg = global_values[5];
	m19_last_assembly_samples = global_counts[0];
	m19_last_postsolve_samples = global_counts[1];
	m19_last_melt_style = global_modes[0];
	m19_last_stabilization = global_modes[1];
	_printf0_(std::setprecision(17)
		<<"M19_MASS_LEDGER stage=issm_mass_transport_assembly sign=positive_ice_mass_loss"
		<<" standard_kg="<<m19_last_basal_standard_kg
		<<" selected_kg="<<m19_last_basal_selected_kg
		<<" floating_assembled_kg="<<m20_last_floating_assembled_kg
		<<" grounded_assembled_kg="<<m20_last_grounded_assembled_kg
		<<" fractional_step_proxy_kg="<<m20_last_fractional_proxy_kg
		<<" postsolve_thickness_floor_kg="<<m19_last_thickness_floor_kg
		<<" assembly_samples="<<m19_last_assembly_samples
		<<" postsolve_samples="<<m19_last_postsolve_samples
		<<" melt_style="<<m19_last_melt_style
		<<" melt_style_name="<<EnumToStringx(m19_last_melt_style)
		<<" stabilization="<<m19_last_stabilization
		<<" solver_name=CG_linear"
		<<" area=physical_cartesian_quadrature ownership=owned_elements mask=assembly_time\n");
	model->femmodel->parameters->SetParam(requested_internal_dt, TimesteppingTimeStepEnum);
	model->femmodel->parameters->SetParam(checkpoint_frequency, SettingsCheckpointFrequencyEnum);
	model->femmodel->parameters->FindParam(&start_time, TimeEnum);
	model->femmodel->parameters->FindParam(&step, StepEnum);
	_printf0_("ISSM_NUOPC_Advance completed time [yr]: "<<start_time/yts
		<<" step: "<<step<<"\n");
	model->femmodel->parameters->SetParam(final_time, TimesteppingStartTimeEnum);
}/*}}}*/
