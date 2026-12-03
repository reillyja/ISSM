#include "./MasstransportAnalysis.h"
#include "../toolkits/toolkits.h"
#include "../classes/classes.h"
#include "../shared/shared.h"
#include "../modules/modules.h"
#include "../classes/Inputs/TransientInput.h"

#include <iomanip>
#include <set>
#include <cstdio>
#include <cstdlib>
#include <string>

#define FINITEELEMENT P1Enum
//#define MELTPERTURBATION

/* M19 basal-mass ledger. Positive values are ice mass removed by basal melt. */
static IssmDouble m19_basal_standard_kg = 0.;
static IssmDouble m19_basal_selected_kg = 0.;
static IssmDouble m20_floating_assembled_kg = 0.;
static IssmDouble m20_grounded_assembled_kg = 0.;
static IssmDouble m20_fractional_proxy_kg = 0.;
static IssmDouble m19_thickness_floor_kg = 0.;
static int m19_assembly_samples = 0;
static int m19_postsolve_samples = 0;
static int m19_melt_style = -1;
static int m19_stabilization = -1;
static std::set<int> sensitivity_seen_elements;
static FILE* sensitivity_element_stream=NULL;
static bool m20_step_active = false;
static IssmDouble m20_step_floating_kg = 0.;
static IssmDouble sensitivity_step_melt_kg = 0.;
static IssmDouble sensitivity_step_freeze_kg = 0.;
static IssmDouble m20_step_grounded_kg = 0.;
static IssmDouble m20_step_standard_kg = 0.;
static IssmDouble m20_step_selected_kg = 0.;
static IssmDouble m20_step_fractional_proxy_kg = 0.;
static IssmDouble m20_step_rule_expected_kg = 0.;
static IssmDouble m20_step_start_seconds = 0.;
static IssmDouble m20_step_end_seconds = 0.;
static int m20_step_id = -1;
static int m20_step_expected_elements = 0;
static int m20_step_element_visits = 0;
static int m20_step_ice_absent_elements = 0;
static int m20_step_fully_floating_elements = 0;
static int m20_step_partial_elements = 0;
static int m20_step_fully_grounded_elements = 0;


/* Opt-in observations of the native CG operators; never replace an operand. */
static FILE* sensitivity_operator_stream=NULL;
static void SensitivityOperatorRecord(Element* element,const char* phase,const IssmDouble* values,int count){
    const char* enabled=std::getenv("MISOMIP_MELT_OPERATOR_AUDIT");
    if(!enabled || std::string(enabled)!="1") return;
    const char* directory=std::getenv("MISOMIP_MELT_ELEMENT_LEDGER");
    if(!directory || !directory[0]) _error_("Operator audit requires an explicit element ledger directory");
    const char* limit=std::getenv("MISOMIP_MELT_SPATIAL_END_S");
    if(limit && double(m20_step_end_seconds)>std::atof(limit)) return;
    if(!m20_step_active || count<1 || count>9 || element->GetNumberOfNodes()!=3)
        _error_("Operator observation requires an active native P1 transport step");
    if(!sensitivity_operator_stream){
        char filename[4096];
        int n=std::snprintf(filename,sizeof(filename),"%s/accepted_operators_rank%06d.csv",directory,IssmComm::GetRank());
        if(n<0 || n>=int(sizeof(filename))) _error_("Operator ledger path too long");
        sensitivity_operator_stream=std::fopen(filename,"a+");
        if(!sensitivity_operator_stream) _error_("Cannot open operator ledger");
        std::fseek(sensitivity_operator_stream,0,SEEK_END);
        if(std::ftell(sensitivity_operator_stream)==0)
            std::fprintf(sensitivity_operator_stream,"start_s,end_s,element_id,owner,phase,count,v0,v1,v2,v3,v4,v5,v6,v7,v8\n");
    }
    FILE* stream=sensitivity_operator_stream;
    if(std::fprintf(stream,"%.17g,%.17g,%d,%d,%s,%d",double(m20_step_start_seconds),
        double(m20_step_end_seconds),element->Sid()+1,IssmComm::GetRank(),phase,count)<0)
        _error_("Cannot write operator observation header");
    for(int i=0;i<9;i++){
        IssmDouble value=(i<count ? values[i] : 0.);
        if(xIsNan<IssmDouble>(value) || xIsInf<IssmDouble>(value)) _error_("Nonfinite native operator observation");
        if(std::fprintf(stream,",%.17g",double(value))<0) _error_("Cannot write operator operand");
    }
    if(std::fputc('\n',stream)==EOF) _error_("Cannot terminate operator observation");
}
static void SensitivityOperatorInputs(Element* element){
    const char* enabled=std::getenv("MISOMIP_MELT_OPERATOR_AUDIT");
    if(!enabled || std::string(enabled)!="1") return;
    const char* limit=std::getenv("MISOMIP_MELT_SPATIAL_END_S");
    if(limit && double(m20_step_end_seconds)>std::atof(limit)) return;
    IssmDouble values[3];
    const int enums[5]={ThicknessEnum,VxAverageEnum,VyAverageEnum,BaseEnum,SurfaceEnum};
    const char* phases[5]={"H_before_rhs","Vx_average","Vy_average","base_before","surface_before"};
    for(int field=0;field<5;field++){
        element->GetInputListOnVertices(values,enums[field]);
        SensitivityOperatorRecord(element,phases[field],values,3);
    }
    for(int set=0;set<3;set++){
        int which=(set==0 ? GsetEnum : set==1 ? FsetEnum : SsetEnum);
        for(int i=0;i<3;i++) values[i]=element->nodes[i]->GetDof(0,which);
        SensitivityOperatorRecord(element,set==0 ? "global_dof" : set==1 ? "free_dof" : "constraint_dof",values,3);
    }
    IssmDouble* xyz=NULL;element->GetVerticesCoordinates(&xyz);
    SensitivityOperatorRecord(element,"coordinates",xyz,9);xDelete<IssmDouble>(xyz);
}

extern "C" void M19_ResetMasstransportLedger(){/*{{{*/
	m19_basal_standard_kg = 0.;
	m19_basal_selected_kg = 0.;
	m20_floating_assembled_kg = 0.;
	m20_grounded_assembled_kg = 0.;
	m20_fractional_proxy_kg = 0.;
	m19_thickness_floor_kg = 0.;
	m19_assembly_samples = 0;
	m19_postsolve_samples = 0;
	m19_melt_style = -1;
	m19_stabilization = -1;
	m20_step_active = false;
}/*}}}*/

extern "C" void M19_GetMasstransportLedger(IssmDouble* basal_standard_kg,
		IssmDouble* basal_selected_kg, IssmDouble* floating_assembled_kg,
		IssmDouble* grounded_assembled_kg, IssmDouble* fractional_proxy_kg,
		IssmDouble* thickness_floor_kg,
		int* assembly_samples, int* postsolve_samples, int* melt_style,
		int* stabilization){/*{{{*/
	*basal_standard_kg = m19_basal_standard_kg;
	*basal_selected_kg = m19_basal_selected_kg;
	*floating_assembled_kg = m20_floating_assembled_kg;
	*grounded_assembled_kg = m20_grounded_assembled_kg;
	*fractional_proxy_kg = m20_fractional_proxy_kg;
	*thickness_floor_kg = m19_thickness_floor_kg;
	*assembly_samples = m19_assembly_samples;
	*postsolve_samples = m19_postsolve_samples;
	*melt_style = m19_melt_style;
	*stabilization = m19_stabilization;
}/*}}}*/

void M20_BeginMasstransportStep(FemModel* femmodel){/*{{{*/
	if(m20_step_active) _error_("M20 basal-mass ledger found a nested mass-transport step");

	int stabilization;
	IssmDouble dt;
	femmodel->parameters->FindParam(&stabilization,MasstransportStabilizationEnum);
	if(stabilization==3 || stabilization==4){
		_error_("M20 basal-mass ledger does not support "
			<<EnumToStringx(MasstransportStabilizationEnum)<<"="<<stabilization
			<<"; DG and FCT require dedicated operator instrumentation");
	}
	femmodel->parameters->FindParam(&m20_step_end_seconds,TimeEnum);
	femmodel->parameters->FindParam(&dt,TimesteppingTimeStepEnum);
	femmodel->parameters->FindParam(&m20_step_id,StepEnum);
	m20_step_start_seconds = m20_step_end_seconds-dt;
	m20_step_floating_kg = 0.;
	sensitivity_step_melt_kg = 0.;
	sensitivity_step_freeze_kg = 0.;
	m20_step_grounded_kg = 0.;
	m20_step_standard_kg = 0.;
	m20_step_selected_kg = 0.;
	m20_step_fractional_proxy_kg = 0.;
	m20_step_rule_expected_kg = 0.;
	m20_step_expected_elements = 0;
	m20_step_element_visits = 0;
	sensitivity_seen_elements.clear();
	m20_step_ice_absent_elements = 0;
	m20_step_fully_floating_elements = 0;
	m20_step_partial_elements = 0;
	m20_step_fully_grounded_elements = 0;

	for(Object* & object : femmodel->elements->objects){
		Element* element=xDynamicCast<Element*>(object);
		if(!element->IsIceInElement()){
			m20_step_ice_absent_elements++;
			continue;
		}
		if(!element->IsOnBase()) continue;
		m20_step_expected_elements++;

		Element* basalelement = element->SpawnBasalElement();
		IssmDouble* xyz_list = NULL;
		basalelement->GetVerticesCoordinates(&xyz_list);
		IssmDouble phi=basalelement->GetGroundedPortion(xyz_list);
		if(phi<=0.) m20_step_fully_floating_elements++;
		else if(phi>=1.) m20_step_fully_grounded_elements++;
		else m20_step_partial_elements++;

		int melt_style;
		basalelement->FindParam(&melt_style,GroundinglineMeltInterpolationEnum);
		IssmDouble eligibility;
		if(melt_style==NoMeltOnPartiallyFloatingEnum){
			eligibility=(phi<0.00000001 ? 1. : 0.);
		}
		else if(melt_style==FullMeltOnPartiallyFloatingEnum){
			eligibility=(phi<0.99999999 ? 1. : 0.);
		}
		else if(melt_style==SubelementMelt1Enum){
			eligibility=(phi>0.999999999 ? 0. : 1.-phi);
		}
		else{
			_error_("M20 independent per-step rule diagnostic does not support "
				<<EnumToStringx(melt_style));
		}
		Input* fmb_input=basalelement->GetInput(BasalforcingsFloatingiceMeltingRateEnum);
		_assert_(fmb_input);
		IssmDouble rho_ice=basalelement->FindParam(MaterialsRhoIceEnum);
		Gauss* gauss=basalelement->NewGauss(3);
		while(gauss->next()){
			IssmDouble Jdet,fmb;
			basalelement->JacobianDeterminant(&Jdet,xyz_list,gauss);
			fmb_input->GetInputValue(&fmb,gauss);
			m20_step_rule_expected_kg += rho_ice*Jdet*gauss->weight*dt*fmb*eligibility;
		}
		delete gauss;
		xDelete<IssmDouble>(xyz_list);
		if(basalelement->IsSpawnedElement()){
			basalelement->DeleteMaterials();
			delete basalelement;
		}
	}
	m20_step_active = true;
}/*}}}*/

void M20_EndMasstransportStep(){/*{{{*/
	if(!m20_step_active) _error_("M20 basal-mass ledger ended an inactive mass-transport step");

	IssmDouble local_values[8] = {m20_step_floating_kg,m20_step_grounded_kg,
		m20_step_standard_kg,m20_step_selected_kg,m20_step_fractional_proxy_kg,
		m20_step_rule_expected_kg,sensitivity_step_melt_kg,sensitivity_step_freeze_kg};
	IssmDouble global_values[8];
	int local_counts[6] = {m20_step_expected_elements,m20_step_element_visits,
		m20_step_ice_absent_elements,m20_step_fully_floating_elements,
		m20_step_partial_elements,m20_step_fully_grounded_elements};
	int global_counts[6];
	ISSM_MPI_Allreduce(local_values,global_values,8,ISSM_MPI_DOUBLE,ISSM_MPI_SUM,IssmComm::GetComm());
	ISSM_MPI_Allreduce(local_counts,global_counts,6,ISSM_MPI_INT,ISSM_MPI_SUM,IssmComm::GetComm());
	if(global_counts[0]!=global_counts[1]){
		_error_("M20 basal-mass ledger expected "<<global_counts[0]
			<<" owned ice/base element visits but observed "<<global_counts[1]);
	}
	if(global_counts[3]+global_counts[4]+global_counts[5]!=global_counts[0]){
		_error_("M20 basal-mass grounding classes do not cover the assembled elements");
	}
	_printf0_(std::setprecision(17)<<"M20_BASAL_STEP_LEDGER step="<<m20_step_id
		<<" start_seconds="<<m20_step_start_seconds
		<<" end_seconds="<<m20_step_end_seconds
		<<" expected_owned_ice_base_elements="<<global_counts[0]
		<<" assembled_element_visits="<<global_counts[1]
		<<" ice_absent_elements="<<global_counts[2]
		<<" fully_floating_elements="<<global_counts[3]
		<<" partially_grounded_elements="<<global_counts[4]
		<<" fully_grounded_elements="<<global_counts[5]
		<<" floating_assembled_kg="<<global_values[0]
		<<" grounded_assembled_kg="<<global_values[1]
		<<" standard_kg="<<global_values[2]
		<<" selected_kg="<<global_values[3]
		<<" fractional_floating_proxy_kg="<<global_values[4]
		<<" rule_expected_kg="<<global_values[5]
		<<" floating_melt_kg="<<global_values[6]
		<<" floating_freeze_kg="<<global_values[7]
		<<" floating_absolute_kg="<<(global_values[6]+global_values[7])
		<<" melt_style="<<m19_melt_style
		<<" melt_style_name="<<EnumToStringx(m19_melt_style)
		<<" stabilization="<<m19_stabilization
		<<" solver_name=CG_linear"
		<<" ownership=owned_elements mask_time=assembly_time invocation=mass_transport_linear\n");
	if(sensitivity_operator_stream && std::fflush(sensitivity_operator_stream)!=0)
		_error_("Cannot flush native operator observations");
	if(sensitivity_element_stream && std::fflush(sensitivity_element_stream)!=0)
		_error_("Cannot flush accepted element ledger");
	m20_step_active = false;
}/*}}}*/

/*Model processing*/
void MasstransportAnalysis::CreateConstraints(Constraints* constraints,IoModel* iomodel){/*{{{*/

	/*Fetch parameters: */
	int stabilization;
	iomodel->FindConstant(&stabilization,"md.masstransport.stabilization");

	/*Do not add constraints in DG,  they are weakly imposed*/
	if(stabilization!=3){
		IoModelToConstraintsx(constraints,iomodel,"md.masstransport.spcthickness",MasstransportAnalysisEnum,FINITEELEMENT);
	}

	/*FCT, constraints are imposed using penalties*/
	if(stabilization==4){
		constraints->ActivatePenaltyMethod(MasstransportAnalysisEnum);
	}
}/*}}}*/
void MasstransportAnalysis::CreateLoads(Loads* loads, IoModel* iomodel){/*{{{*/

	/*Intermediaries*/
	int penpair_ids[2];
	int count=0;
	int stabilization;
	int numvertex_pairing;

	/*Fetch parameters: */
	iomodel->FindConstant(&stabilization,"md.masstransport.stabilization");

	/*Loads only in DG*/
	if(stabilization==3){

		/*Get faces and elements*/
		CreateFaces(iomodel);
		iomodel->FetchData(1,"md.geometry.thickness");

		/*First load data:*/
		for(int i=0;i<iomodel->numberoffaces;i++){

			/*Get left and right elements*/
			int element=iomodel->faces[4*i+2]-1; //faces are [node1 node2 elem1 elem2]

			/*Now, if this element is not in the partition, pass: */
			if(!iomodel->my_elements[element]) continue;
			loads->AddObject(new Numericalflux(i+1,i,i,iomodel));
		}

		/*Free data: */
		iomodel->DeleteData(1,"md.geometry.thickness");
	}

	/*Create Penpair for vertex_pairing: */
	IssmDouble *vertex_pairing=NULL;
	IssmDouble *nodeonbase=NULL;
	iomodel->FetchData(&vertex_pairing,&numvertex_pairing,NULL,"md.masstransport.vertex_pairing");
	if(iomodel->domaintype!=Domain2DhorizontalEnum && iomodel->domaintype!=Domain3DsurfaceEnum) iomodel->FetchData(&nodeonbase,NULL,NULL,"md.mesh.vertexonbase");

	for(int i=0;i<numvertex_pairing;i++){

		if(iomodel->my_vertices[reCast<int>(vertex_pairing[2*i+0])-1]){

			/*In debugging mode, check that the second node is in the same cpu*/
			_assert_(iomodel->my_vertices[reCast<int>(vertex_pairing[2*i+1])-1]);

			/*Skip if one of the two is not on the bed*/
			if(iomodel->domaintype!=Domain2DhorizontalEnum){
				if(!(reCast<bool>(nodeonbase[reCast<int>(vertex_pairing[2*i+0])-1])) || !(reCast<bool>(nodeonbase[reCast<int>(vertex_pairing[2*i+1])-1]))) continue;
			}

			/*Get node ids*/
			penpair_ids[0]=reCast<int>(vertex_pairing[2*i+0]);
			penpair_ids[1]=reCast<int>(vertex_pairing[2*i+1]);

			/*Create Load*/
			loads->AddObject(new Penpair(count+1,&penpair_ids[0]));
			count++;
		}
	}

	/*Free resources: */
	iomodel->DeleteData(vertex_pairing,"md.masstransport.vertex_pairing");
	iomodel->DeleteData(nodeonbase,"md.mesh.vertexonbase");
}/*}}}*/
void MasstransportAnalysis::CreateNodes(Nodes* nodes,IoModel* iomodel,bool isamr){/*{{{*/

	/*Fetch parameters: */
	int  stabilization;
	iomodel->FindConstant(&stabilization,"md.masstransport.stabilization");

	/*Check in 3d*/
	if(stabilization==3 && iomodel->domaintype==Domain3DEnum) _error_("DG 3d not implemented yet");

	/*Create Nodes either DG or CG depending on stabilization*/
	if(iomodel->domaintype!=Domain2DhorizontalEnum && iomodel->domaintype!=Domain3DsurfaceEnum) iomodel->FetchData(2,"md.mesh.vertexonbase","md.mesh.vertexonsurface");
	if(stabilization!=3){
		::CreateNodes(nodes,iomodel,MasstransportAnalysisEnum,FINITEELEMENT,isamr);
	}
	else{
		::CreateNodes(nodes,iomodel,MasstransportAnalysisEnum,P1DGEnum,isamr);
	}
	iomodel->DeleteData(2,"md.mesh.vertexonbase","md.mesh.vertexonsurface");
}/*}}}*/
int  MasstransportAnalysis::DofsPerNode(int** doflist,int domaintype,int approximation){/*{{{*/
	return 1;
}/*}}}*/
void MasstransportAnalysis::UpdateElements(Elements* elements,Inputs* inputs,IoModel* iomodel,int analysis_counter,int analysis_type){/*{{{*/

	int    stabilization,finiteelement;
	bool   dakota_analysis;
	bool   isgroundingline;
	bool   ismovingfront;
	bool   issmb;
	int    isoceancoupling;
	int    grdmodel;

	/*Fetch data needed: */
	iomodel->FindConstant(&stabilization,"md.masstransport.stabilization");
	iomodel->FindConstant(&dakota_analysis,"md.qmu.isdakota");
	iomodel->FindConstant(&isgroundingline,"md.transient.isgroundingline");
	iomodel->FindConstant(&ismovingfront,"md.transient.ismovingfront");
	iomodel->FindConstant(&isoceancoupling,"md.transient.isoceancoupling");
	iomodel->FindConstant(&issmb,"md.transient.issmb");

	/*Finite element type*/
	finiteelement = FINITEELEMENT;
	if(stabilization==3){
		finiteelement = P1DGEnum;
		//finiteelement = P0DGEnum;
	}

	/*Update elements: */
	int counter=0;
	for(int i=0;i<iomodel->numberofelements;i++){
		if(iomodel->my_elements[i]){
			Element* element=(Element*)elements->GetObjectByOffset(counter);
			element->Update(inputs,i,iomodel,analysis_counter,analysis_type,finiteelement);
			counter++;
		}
	}

	iomodel->FetchDataToInput(inputs,elements,"md.geometry.thickness",ThicknessEnum);
	iomodel->FetchDataToInput(inputs,elements,"md.geometry.surface",SurfaceEnum);
	iomodel->FetchDataToInput(inputs,elements,"md.geometry.base",BaseEnum);
	iomodel->FetchDataToInput(inputs,elements,"md.initialization.sealevel",SealevelEnum,0);
	iomodel->FetchDataToInput(inputs,elements,"md.mask.ice_levelset",MaskIceLevelsetEnum);
	iomodel->FetchDataToInput(inputs,elements,"md.mask.ocean_levelset",MaskOceanLevelsetEnum);
	iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.groundedice_melting_rate",BasalforcingsGroundediceMeltingRateEnum);
	iomodel->FetchDataToInput(inputs,elements,"md.initialization.vx",VxEnum);
	iomodel->FetchDataToInput(inputs,elements,"md.initialization.vy",VyEnum);
	iomodel->FetchDataToInput(inputs,elements,"md.groundingline.intrusion_distance",GroundinglineIntrusionDistanceEnum);

	if(isgroundingline) 	iomodel->FetchDataToInput(inputs,elements,"md.geometry.bed",BedEnum);
	/*Initialize ThicknessResidual input*/
	InputUpdateFromConstantx(inputs,elements,0.,ThicknessResidualEnum);

	/*Get what we need for ocean-induced basal melting*/
	bool isstochastic;
	int basalforcing_model;
	int melt_parameterization;
	iomodel->FindConstant(&basalforcing_model,"md.basalforcings.model");
	iomodel->FindConstant(&isstochastic,"md.stochasticforcing.isstochasticforcing");
	iomodel->FindConstant(&melt_parameterization,"md.frontalforcings.parameterization");
	switch(basalforcing_model){
		case FloatingMeltRateEnum:
			iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.floatingice_melting_rate",BasalforcingsFloatingiceMeltingRateEnum);
			iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.perturbation_melting_rate",BasalforcingsPerturbationMeltingRateEnum,0.);
			if(isstochastic){
            iomodel->FetchDataToInput(inputs,elements,"md.stochasticforcing.default_id",StochasticForcingDefaultIdEnum);
            iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.floatingice_melting_rate",BaselineBasalforcingsFloatingiceMeltingRateEnum);
         }
			break;
		case LinearFloatingMeltRateEnum:
			iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.perturbation_melting_rate",BasalforcingsPerturbationMeltingRateEnum,0.);
			break;
		case MismipFloatingMeltRateEnum:
			iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.meltrate_factor",BasalforcingsMeltrateFactorEnum);
			break;
		case MantlePlumeGeothermalFluxEnum:
			break;
		case SpatialLinearFloatingMeltRateEnum:
			iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.deepwater_melting_rate",BasalforcingsSpatialDeepwaterMeltingRateEnum);
			iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.deepwater_elevation",BasalforcingsSpatialDeepwaterElevationEnum);
			iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.upperwater_melting_rate",BasalforcingsSpatialUpperwaterMeltingRateEnum);
			iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.upperwater_elevation",BasalforcingsSpatialUpperwaterElevationEnum);
			iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.perturbation_melting_rate",BasalforcingsPerturbationMeltingRateEnum,0.);
			if(isstochastic){
            iomodel->FetchDataToInput(inputs,elements,"md.stochasticforcing.default_id",StochasticForcingDefaultIdEnum);
            iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.deepwater_melting_rate",BaselineBasalforcingsSpatialDeepwaterMeltingRateEnum);
         }
			break;
		case BasalforcingsPicoEnum:
			iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.basin_id",BasalforcingsPicoBasinIdEnum);
			iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.overturning_coeff",BasalforcingsPicoOverturningCoeffEnum);
			break;
		case BasalforcingsIsmip6Enum:{
			iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.basin_id",BasalforcingsIsmip6BasinIdEnum);
			iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.melt_anomaly",BasalforcingsIsmip6MeltAnomalyEnum,0.);

			/*Deal with tf...*/
			IssmDouble* array2d = NULL; int M,N,K; IssmDouble* temp = NULL;
			iomodel->FetchData(&temp,&M,&K,"md.basalforcings.tf_depths"); xDelete<IssmDouble>(temp);
			_assert_(M==1); _assert_(K>=1);
			for(int kk=0;kk<K;kk++){

				/*Fetch TF for this depth*/
				iomodel->FetchData(&array2d, &M, &N, kk, "md.basalforcings.tf");
				if(!array2d) _error_("md.basalforcings.tf not found in binary file");
				for(Object* & object : elements->objects){
					Element*  element = xDynamicCast<Element*>(object);
					if(iomodel->domaintype!=Domain2DhorizontalEnum && !element->IsOnBase()) continue;
					element->DatasetInputAdd(BasalforcingsIsmip6TfEnum,array2d,inputs,iomodel,M,N,1,BasalforcingsIsmip6TfEnum,kk);
				}
			xDelete<IssmDouble>(array2d);
			}
											  }
			break;
		case BeckmannGoosseFloatingMeltRateEnum:
			bool isthermalforcing;
			iomodel->FindConstant(&isthermalforcing,"md.basalforcings.isthermalforcing");
			iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.meltrate_factor",BasalforcingsMeltrateFactorEnum);
			if(isthermalforcing==0){
				iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.ocean_salinity",BasalforcingsOceanSalinityEnum);
				iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.ocean_temp",BasalforcingsOceanTempEnum);
			}
			else if(melt_parameterization!=FrontalForcingsRignotarmaEnum){
				iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.ocean_thermalforcing",ThermalForcingEnum);
			}
			break;
		case LinearFloatingMeltRatearmaEnum:
			iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.basin_id",BasalforcingsLinearBasinIdEnum);
			if(isstochastic) iomodel->FetchDataToInput(inputs,elements,"md.stochasticforcing.default_id",StochasticForcingDefaultIdEnum);
			break;
		case BasalforcingsIsmip7Enum:{
			/*TODO: Update for ISMIP7*/
			iomodel->FetchDataToInput(inputs,elements,"md.basalforcings.coriolis_f",BasalforcingsCoriolisFEnum);
			
			/*Deal with tf...*/
			IssmDouble* array2d = NULL; int M,N,K; IssmDouble* temp = NULL;
			iomodel->FetchData(&temp,&M,&K,"md.basalforcings.tf_depths"); xDelete<IssmDouble>(temp);
			_assert_(M==1); _assert_(K>=1);
			for(int kk=0;kk<K;kk++){

				/*Fetch TF for this depth*/
				iomodel->FetchData(&array2d, &M, &N, kk, "md.basalforcings.tf");
				if(!array2d) _error_("md.basalforcings.tf not found in binary file");
				for(Object* & object : elements->objects){
					Element*  element = xDynamicCast<Element*>(object);
					if(iomodel->domaintype!=Domain2DhorizontalEnum && !element->IsOnBase()) continue;
					element->DatasetInputAdd(BasalforcingsIsmip7TfEnum,array2d,inputs,iomodel,M,N,1,BasalforcingsIsmip7TfEnum,kk);
				}
				xDelete<IssmDouble>(array2d);
			}
			
			/*Deal with salinity...*/
			for(int kk=0;kk<K;kk++){

				/*Fetch Salinity for this depth*/
				iomodel->FetchData(&array2d, &M, &N, kk, "md.basalforcings.salinity");
				if(!array2d) _error_("md.basalforcings.salinity not found in binary file");
				for(Object* & object : elements->objects){
					Element*  element = xDynamicCast<Element*>(object);
					if(iomodel->domaintype!=Domain2DhorizontalEnum && !element->IsOnBase()) continue;
					element->DatasetInputAdd(BasalforcingsIsmip7SalinityEnum,array2d,inputs,iomodel,M,N,1,BasalforcingsIsmip7SalinityEnum,kk);
				}
				xDelete<IssmDouble>(array2d);
			}
												}
			break;
		default:
			_error_("Basal forcing model "<<EnumToStringx(basalforcing_model)<<" not supported yet");
	}

	if(!issmb){
		iomodel->FetchDataToInput(inputs,elements,"md.smb.mass_balance",SmbMassBalanceEnum);
	}
	if(stabilization==3){
		iomodel->FetchDataToInput(inputs,elements,"md.masstransport.spcthickness",MasstransportSpcthicknessEnum); //for DG, we need the spc in the element
	}
	if(stabilization==4){
		iomodel->FetchDataToInput(inputs,elements,"md.masstransport.spcthickness",MasstransportSpcthicknessEnum); //for FCT, we need the spc in the element (penlaties)
	}

	if(iomodel->domaintype!=Domain2DhorizontalEnum && iomodel->domaintype!=Domain3DsurfaceEnum){
		iomodel->FetchDataToInput(inputs,elements,"md.mesh.vertexonbase",MeshVertexonbaseEnum);
		iomodel->FetchDataToInput(inputs,elements,"md.mesh.vertexonsurface",MeshVertexonsurfaceEnum);
	}

	/*Initialize sea level cumulated sea level loads :*/
	iomodel->ConstantToInput(inputs,elements,0,AccumulatedDeltaIceThicknessEnum,P1Enum);
	iomodel->ConstantToInput(inputs,elements,0,OldAccumulatedDeltaIceThicknessEnum,P1Enum);

	/*for Ivins deformation model, initialize history of ice thickness changes:*/
	iomodel->FindConstant(&grdmodel,"md.solidearth.settings.grdmodel");
	if(grdmodel==IvinsEnum) inputs->SetTransientInput(TransientAccumulatedDeltaIceThicknessEnum,NULL,0);

}/*}}}*/
void MasstransportAnalysis::UpdateParameters(Parameters* parameters,IoModel* iomodel,int solution_enum,int analysis_enum){/*{{{*/

	int     numoutputs;
	char**  requestedoutputs = NULL;

	parameters->AddObject(iomodel->CopyConstantObject("md.flowequation.isFS",FlowequationIsFSEnum));
	parameters->AddObject(iomodel->CopyConstantObject("md.masstransport.isfreesurface",MasstransportIsfreesurfaceEnum));
	parameters->AddObject(iomodel->CopyConstantObject("md.masstransport.hydrostatic_adjustment",MasstransportHydrostaticAdjustmentEnum));
	parameters->AddObject(iomodel->CopyConstantObject("md.masstransport.stabilization",MasstransportStabilizationEnum));
	parameters->AddObject(iomodel->CopyConstantObject("md.masstransport.min_thickness",MasstransportMinThicknessEnum));
	parameters->AddObject(iomodel->CopyConstantObject("md.masstransport.penalty_factor",MasstransportPenaltyFactorEnum));
	//parameters->AddObject(iomodel->CopyConstantObject("md.groundingline.intrusion_distance",GroundinglineIntrusionDistanceEnum));

	iomodel->FindConstant(&requestedoutputs,&numoutputs,"md.masstransport.requested_outputs");
	parameters->AddObject(new IntParam(MasstransportNumRequestedOutputsEnum,numoutputs));
	if(numoutputs)parameters->AddObject(new StringArrayParam(MasstransportRequestedOutputsEnum,requestedoutputs,numoutputs));
	iomodel->DeleteData(&requestedoutputs,numoutputs,"md.masstransport.requested_outputs");

}/*}}}*/

/*Finite Element Analysis*/
void           MasstransportAnalysis::Core(FemModel* femmodel){/*{{{*/
	_error_("not implemented");
}/*}}}*/
void           MasstransportAnalysis::PreCore(FemModel* femmodel){/*{{{*/
	_error_("not implemented");
}/*}}}*/
ElementVector* MasstransportAnalysis::CreateDVector(Element* element){/*{{{*/
	/*Default, return NULL*/
	return NULL;
}/*}}}*/
ElementMatrix* MasstransportAnalysis::CreateJacobianMatrix(Element* element){/*{{{*/
_error_("Not implemented");
}/*}}}*/
ElementMatrix* MasstransportAnalysis::CreateKMatrix(Element* element){/*{{{*/

	/* Check if ice in element */
	if(!element->IsIceInElement()) return NULL;

	if(!element->IsOnBase()) return NULL;
	Element* basalelement = element->SpawnBasalElement();

	ElementMatrix* Ke = NULL;
	switch(element->FiniteElement()){
		case P1Enum: case P2Enum:
			Ke = CreateKMatrixCG(basalelement);
			break;
		case P0DGEnum:
		case P1DGEnum:
			Ke = CreateKMatrixDG(basalelement);
			break;
		default:
			_error_("Element type " << EnumToStringx(element->FiniteElement()) << " not supported yet");
	}

	int domaintype;
	element->FindParam(&domaintype,DomainTypeEnum);
	if(basalelement->IsSpawnedElement()){basalelement->DeleteMaterials(); delete basalelement;};
	return Ke;
}/*}}}*/
ElementMatrix* MasstransportAnalysis::CreateKMatrixCG(Element* element){/*{{{*/

	/* Check if ice in element */
	if(!element->IsIceInElement()) return NULL;

	/*Intermediaries */
	int        stabilization;
	int        domaintype,dim;
	IssmDouble Jdet,D_scalar,dt,h,factor;
	IssmDouble vel,vx,vy,dvxdx,dvydy;
	IssmDouble xi,tau;
	IssmDouble dvx[2],dvy[2];
	IssmDouble D[4];
	IssmDouble* xyz_list = NULL;

	/*Get problem dimension*/
	element->FindParam(&domaintype,DomainTypeEnum);
	switch(domaintype){
		case Domain2DverticalEnum:   dim = 1; break;
		case Domain2DhorizontalEnum: dim = 2; break;
		case Domain3DEnum:           dim = 2; break;
		default: _error_("mesh "<<EnumToStringx(domaintype)<<" not supported yet");
	}

	/*Fetch number of nodes and dof for this finite element*/
	int numnodes = element->GetNumberOfNodes();

	/*Initialize Element vector and other vectors*/
	ElementMatrix* Ke     = element->NewElementMatrix();
	IssmDouble*    basis  = xNew<IssmDouble>(numnodes);
	IssmDouble*		dbasis = xNew<IssmDouble>(dim*numnodes);

	/*Retrieve all inputs and parameters*/
	element->GetVerticesCoordinates(&xyz_list);
	element->FindParam(&dt,TimesteppingTimeStepEnum);
	element->FindParam(&domaintype,DomainTypeEnum);
	element->FindParam(&stabilization,MasstransportStabilizationEnum);
	Input* vxaverage_input=element->GetInput(VxAverageEnum); _assert_(vxaverage_input);
	Input* vyaverage_input=NULL;
	if(dim==2){
		vyaverage_input=element->GetInput(VyAverageEnum); _assert_(vyaverage_input);
	}

	h = element->CharacteristicLength();

	/* Start  looping on the number of gaussian points: */
	Gauss* gauss=element->NewGauss(2);
	while(gauss->next()){

		element->JacobianDeterminant(&Jdet,xyz_list,gauss);
		element->NodalFunctions(basis,gauss);
		element->NodalFunctionsDerivatives(dbasis,xyz_list,gauss);

		/*Transient term*/
		D_scalar=gauss->weight*Jdet;
		for(int i=0;i<numnodes;i++) for(int j=0;j<numnodes;j++) Ke->values[i*numnodes+j] += D_scalar*basis[i]*basis[j];

		/*Advection terms*/
		vxaverage_input->GetInputValue(&vx,gauss);
		vxaverage_input->GetInputDerivativeValue(&dvx[0],xyz_list,gauss);
		D_scalar=dt*gauss->weight*Jdet;
		if(dim==2){
			vyaverage_input->GetInputValue(&vy,gauss);
			vyaverage_input->GetInputDerivativeValue(&dvy[0],xyz_list,gauss);
			dvxdx=dvx[0];
			dvydy=dvy[1];
			for(int i=0;i<numnodes;i++){
				for(int j=0;j<numnodes;j++){
					/*\phi_i \phi_j \nabla\cdot v*/
					Ke->values[i*numnodes+j] += D_scalar*basis[i]*basis[j]*(dvxdx+dvydy);
					/*\phi_i v\cdot\nabla\phi_j*/
					Ke->values[i*numnodes+j] += D_scalar*basis[i]*(vx*dbasis[0*numnodes+j] + vy*dbasis[1*numnodes+j]);
				}
			}
		}
		else{
			dvxdx=dvx[0];
			for(int i=0;i<numnodes;i++){
				for(int j=0;j<numnodes;j++){
					Ke->values[i*numnodes+j] += D_scalar*dvxdx*basis[i]*basis[j];
					Ke->values[i*numnodes+j] += D_scalar*vx*dbasis[0*numnodes+j]*basis[i];
				}
			}
		}

		for(int i=0;i<4;i++) D[i]=0.;
		switch(stabilization){
			case 0:
				/*Nothing to be done*/
				break;
			case 1:
				/*SSA*/
				vxaverage_input->GetInputAverage(&vx);
				if(dim==2) vyaverage_input->GetInputAverage(&vy);
				D[0*dim+0]=h/2.0*fabs(vx);
				if(dim==2) D[1*dim+1]=h/2.0*fabs(vy);
				break;
			case 2:
				/*Streamline upwinding*/
				vxaverage_input->GetInputAverage(&vx);
				if(dim==1){
					vel=fabs(vx)+1.e-8;
				}
				else{
					vyaverage_input->GetInputAverage(&vy);
					vel=sqrt(vx*vx+vy*vy)+1.e-8;
				}
				tau=h/(2*vel);
				break;
			case 5:
				/*SUPG*/
				if(dim!=2) _error_("Stabilization "<<stabilization<<" not supported yet for dim != 2");
				vxaverage_input->GetInputAverage(&vx);
				vyaverage_input->GetInputAverage(&vy);
				vel=sqrt(vx*vx+vy*vy)+1.e-8;
				//xi=0.3130;
				xi=1;
				tau=xi*h/(2*vel);
				//tau=dt/6; // as implemented in Ua
				break;
			default:
				_error_("Stabilization "<<stabilization<<" not supported yet");
		}
		if(stabilization==1){
			/*SSA*/
			if(dim==1) D[0]=D_scalar*D[0];
			else{
				D[0*dim+0]=D_scalar*D[0*dim+0];
				D[1*dim+0]=D_scalar*D[1*dim+0];
				D[0*dim+1]=D_scalar*D[0*dim+1];
				D[1*dim+1]=D_scalar*D[1*dim+1];
			}

			if(dim==2){
				for(int i=0;i<numnodes;i++){
					for(int j=0;j<numnodes;j++){
						Ke->values[i*numnodes+j] += (
									dbasis[0*numnodes+i] *(D[0*dim+0]*dbasis[0*numnodes+j] + D[0*dim+1]*dbasis[1*numnodes+j]) +
									dbasis[1*numnodes+i] *(D[1*dim+0]*dbasis[0*numnodes+j] + D[1*dim+1]*dbasis[1*numnodes+j])
									);
					}
				}
			}
			else{
				for(int i=0;i<numnodes;i++){
					for(int j=0;j<numnodes;j++){
						Ke->values[i*numnodes+j] += dbasis[0*numnodes+i]*D[0]*dbasis[0*numnodes+j];
					}
				}
			}
		}
		if(stabilization==2){
			/*Streamline upwind*/
			_assert_(dim==2);
			factor = dt*gauss->weight*Jdet*tau;
			for(int i=0;i<numnodes;i++){
				for(int j=0;j<numnodes;j++){
					Ke->values[i*numnodes+j]+=factor*(vx*dbasis[0*numnodes+i]+vy*dbasis[1*numnodes+i])*(vx*dbasis[0*numnodes+j]+vy*dbasis[1*numnodes+j]);
				}
			}
		}
		if(stabilization==5){/*{{{*/
			 /*Mass matrix - part 2*/
			factor = gauss->weight*Jdet*tau;
			for(int i=0;i<numnodes;i++){
				for(int j=0;j<numnodes;j++){
					Ke->values[i*numnodes+j]+=factor*basis[j]*(vx*dbasis[0*numnodes+i]+vy*dbasis[1*numnodes+i]);
				}
			}
			/*Mass matrix - part 3*/
			factor = gauss->weight*Jdet*tau;
			for(int i=0;i<numnodes;i++){
				for(int j=0;j<numnodes;j++){
					Ke->values[i*numnodes+j]+=factor*basis[j]*(basis[i]*dvxdx+basis[i]*dvydy);
				}
			}

			/*Advection matrix - part 2, A*/
			factor = dt*gauss->weight*Jdet*tau;
			for(int i=0;i<numnodes;i++){
            for(int j=0;j<numnodes;j++){
               Ke->values[i*numnodes+j]+=factor*(vx*dbasis[0*numnodes+j]+vy*dbasis[1*numnodes+j])*(vx*dbasis[0*numnodes+i]+vy*dbasis[1*numnodes+i]);
            }
         }
			/*Advection matrix - part 3, A*/
			factor = dt*gauss->weight*Jdet*tau;
			for(int i=0;i<numnodes;i++){
            for(int j=0;j<numnodes;j++){
					Ke->values[i*numnodes+j]+=factor*(vx*dbasis[0*numnodes+j]+vy*dbasis[1*numnodes+j])*(basis[i]*dvxdx+basis[i]*dvydy);
				}
         }

			/*Advection matrix - part 2, B*/
			factor = dt*gauss->weight*Jdet*tau;
			for(int i=0;i<numnodes;i++){
            for(int j=0;j<numnodes;j++){
					Ke->values[i*numnodes+j]+=factor*(basis[j]*dvxdx+basis[j]*dvydy)*(vx*dbasis[0*numnodes+i]+vy*dbasis[1*numnodes+i]);
				}
         }
			/*Advection matrix - part 3, B*/
			factor = dt*gauss->weight*Jdet*tau;
			for(int i=0;i<numnodes;i++){
            for(int j=0;j<numnodes;j++){
					Ke->values[i*numnodes+j]+=factor*(basis[j]*dvxdx+basis[j]*dvydy)*(basis[i]*dvxdx+basis[i]*dvydy);
				}
			}
		}/*}}}*/
	}

	/*Clean up and return*/
	xDelete<IssmDouble>(xyz_list);
	xDelete<IssmDouble>(basis);
	xDelete<IssmDouble>(dbasis);
	delete gauss;
	SensitivityOperatorRecord(element,"K",Ke->values,numnodes*numnodes);
	return Ke;
}/*}}}*/
ElementMatrix* MasstransportAnalysis::CreateKMatrixDG(Element* element){/*{{{*/

	/* Check if ice in element */
	if(!element->IsIceInElement()) return NULL;

	/*Intermediaries */
	int        domaintype;
	IssmDouble Jdet,D_scalar,dt,vx,vy;
	IssmDouble* xyz_list = NULL;

	/*Fetch number of nodes and dof for this finite element*/
	int numnodes = element->GetNumberOfNodes();

	/*Initialize Element vector and other vectors*/
	ElementMatrix* Ke     = element->NewElementMatrix();
	IssmDouble*    basis  = xNew<IssmDouble>(numnodes);
	IssmDouble*    dbasis = xNew<IssmDouble>(3*numnodes);

	/*Retrieve all inputs and parameters*/
	element->GetVerticesCoordinates(&xyz_list);
	element->FindParam(&dt,TimesteppingTimeStepEnum);
	element->FindParam(&domaintype,DomainTypeEnum);
	Input* vxaverage_input=element->GetInput(VxAverageEnum); _assert_(vxaverage_input);
	Input* vyaverage_input=element->GetInput(VyAverageEnum); _assert_(vyaverage_input);

	/* Start  looping on the number of gaussian points: */
	Gauss* gauss=element->NewGauss(2);
	while(gauss->next()){

		element->JacobianDeterminant(&Jdet,xyz_list,gauss);
		element->NodalFunctions(basis,gauss);
		element->NodalFunctionsDerivatives(dbasis,xyz_list,gauss);

		vxaverage_input->GetInputValue(&vx,gauss);
		vyaverage_input->GetInputValue(&vy,gauss);

		D_scalar=gauss->weight*Jdet;
		for(int i=0;i<numnodes;i++){
			for(int j=0;j<numnodes;j++){
				Ke->values[i*numnodes+j] += D_scalar*basis[i]*basis[j];
			}
		}

		/*WARNING: basis and dbasis are inverted compared to CG*/
		D_scalar = - dt*gauss->weight*Jdet;
		for(int i=0;i<numnodes;i++){
			for(int j=0;j<numnodes;j++){
				Ke->values[i*numnodes+j] += D_scalar*(vx*dbasis[0*numnodes+i]*basis[j] + vy*dbasis[1*numnodes+i]*basis[j]);
			}
		}
	}

	/*Clean up and return*/
	xDelete<IssmDouble>(xyz_list);
	xDelete<IssmDouble>(basis);
	xDelete<IssmDouble>(dbasis);
	delete gauss;
	return Ke;
}/*}}}*/
ElementVector* MasstransportAnalysis::CreatePVector(Element* element){/*{{{*/

	/* Check if ice in element */
	if(!element->IsIceInElement()) return NULL;

	if(!element->IsOnBase()) return NULL;
	Element* basalelement = element->SpawnBasalElement();

	ElementVector* pe = NULL;
	switch(element->FiniteElement()){
		case P1Enum: case P2Enum:
			pe = CreatePVectorCG(basalelement);
			break;
		case P0DGEnum:
		case P1DGEnum:
			pe = CreatePVectorDG(basalelement);
			break;
		default:
			_error_("Element type " << EnumToStringx(element->FiniteElement()) << " not supported yet");
	}

	if(basalelement->IsSpawnedElement()){basalelement->DeleteMaterials(); delete basalelement;};
	return pe;
}/*}}}*/
ElementVector* MasstransportAnalysis::CreatePVectorCG(Element* element){/*{{{*/

	/* Check if ice in element */
	if(!element->IsIceInElement()) return NULL;

	/*Intermediaries */
	int			stabilization,dim,domaintype;
	int         melt_style,point1;
	bool        mainlyfloating;
	IssmDouble  fraction1,fraction2;
	IssmDouble  Jdet,dt,intrusiondist_avg;
	IssmDouble  ms,mb,gmb,fmb,thickness,fmb_pert,gldistance;
	IssmDouble  floating_mb,grounded_mb;
	IssmDouble  vx,vy,vel,dvxdx,dvydy,xi,h,tau;
	IssmDouble  dvx[2],dvy[2];
	IssmDouble  gllevelset,phi=1.;
	IssmDouble* xyz_list = NULL;
	Gauss*      gauss     = NULL;

	/*Get problem dimension*/
	element->FindParam(&domaintype,DomainTypeEnum);
	switch(domaintype){
		case Domain2DverticalEnum:   dim = 1; break;
		case Domain2DhorizontalEnum: dim = 2; break;
		case Domain3DEnum:           dim = 2; break;
		default: _error_("mesh "<<EnumToStringx(domaintype)<<" not supported yet");
	}

	/*Fetch number of nodes and dof for this finite element*/
	int numnodes = element->GetNumberOfNodes();

	/*Initialize Element vector and other vectors*/
	ElementVector* pe    = element->NewElementVector();
	IssmDouble*    basis = xNew<IssmDouble>(numnodes);
	IssmDouble*    dbasis= xNew<IssmDouble>(dim*numnodes);

	/*Retrieve all inputs and parameters*/
	element->GetVerticesCoordinates(&xyz_list);
	element->FindParam(&melt_style,GroundinglineMeltInterpolationEnum);
	element->FindParam(&dt,TimesteppingTimeStepEnum);
	element->FindParam(&stabilization,MasstransportStabilizationEnum);

	Input* gmb_input        = element->GetInput(BasalforcingsGroundediceMeltingRateEnum);  _assert_(gmb_input);
	Input* fmb_input        = element->GetInput(BasalforcingsFloatingiceMeltingRateEnum);  _assert_(fmb_input);
	#ifdef MELTPERTURBATION
	Input* fmb_pert_input   = element->GetInput(BasalforcingsPerturbationMeltingRateEnum); _assert_(fmb_pert_input);
	#endif
	Input* gllevelset_input = element->GetInput(MaskOceanLevelsetEnum);              _assert_(gllevelset_input);
	Input* ms_input         = element->GetInput(SmbMassBalanceEnum);                 _assert_(ms_input);
	Input* thickness_input  = element->GetInput(ThicknessEnum);                      _assert_(thickness_input);
	Input* vxaverage_input  = element->GetInput(VxAverageEnum);						 _assert_(vxaverage_input);
	Input* vyaverage_input  = element->GetInput(VyAverageEnum);						 _assert_(vyaverage_input);

	IssmDouble rho_ice = element->FindParam(MaterialsRhoIceEnum);
	if(m19_melt_style < 0) m19_melt_style = melt_style;
	else if(m19_melt_style != melt_style) m19_melt_style = -2;
	if(m19_stabilization < 0) m19_stabilization = stabilization;
	else if(m19_stabilization != stabilization) m19_stabilization = -2;

	h=element->CharacteristicLength();

	/*Recover portion of element that is grounded*/
	phi=element->GetGroundedPortion(xyz_list);
	if(!m20_step_active) _error_("M20 basal-mass assembly occurred outside an active step");
	#pragma omp critical(sensitivity_element_ownership)
	{
		if(!sensitivity_seen_elements.insert(element->Sid()).second)
			_error_("Duplicate owned element in accepted basal assembly");
	}
	#pragma omp atomic
	m20_step_element_visits += 1;
	if(melt_style==SubelementMelt2Enum){
		element->GetGroundedPart(&point1,&fraction1,&fraction2,&mainlyfloating,MaskOceanLevelsetEnum,0);
	    gauss = element->NewGauss(point1,fraction1,fraction2,3);
	}
	else if(melt_style==IntrusionMeltEnum){
		/* Calculate here the average intrusion distance value over the element to pass to GetGroundedPart*/
		Input* intrusiondist_input = element->GetInput(GroundinglineIntrusionDistanceEnum); _assert_(intrusiondist_input);
		intrusiondist_input->GetInputAverage(&intrusiondist_avg);
		element->GetGroundedPart(&point1,&fraction1,&fraction2,&mainlyfloating,DistanceToGroundinglineEnum,intrusiondist_avg);
       	gauss = element->NewGauss(point1,fraction1,fraction2,3);
	}
	else{
		gauss = element->NewGauss(3);
	}

	IssmDouble sens_input=0.,sens_float=0.,sens_ground=0.,sens_area=0.;
	IssmDouble sens_melt=0.,sens_freeze=0.;
	/* Start  looping on the number of gaussian points: */
	while(gauss->next()){
		floating_mb = 0.;
		grounded_mb = 0.;

		element->JacobianDeterminant(&Jdet,xyz_list,gauss);
		element->NodalFunctions(basis,gauss);

		ms_input->GetInputValue(&ms,gauss);
		gmb_input->GetInputValue(&gmb,gauss);
		fmb_input->GetInputValue(&fmb,gauss);
		#ifdef MELTPERTURBATION
		fmb_pert_input->GetInputValue(&fmb_pert,gauss);
		#endif
		gllevelset_input->GetInputValue(&gllevelset,gauss);
		thickness_input->GetInputValue(&thickness,gauss);

		if(melt_style==SubelementMelt1Enum){
			if (phi>0.999999999) grounded_mb=gmb;
			else{
				floating_mb=(1-phi)*fmb;
				grounded_mb=phi*gmb;
			}
		}
		else if(melt_style==SubelementMelt2Enum){
			if(gllevelset>0.) grounded_mb=gmb;
			else floating_mb=fmb;
		}
		else if(melt_style==NoMeltOnPartiallyFloatingEnum){
			if (phi<0.00000001){
				floating_mb=fmb;
				#ifdef MELTPERTURBATION
				floating_mb += +fmb_pert;
				#endif
			}
			else grounded_mb=gmb;
		}
		else if(melt_style==FullMeltOnPartiallyFloatingEnum){
			if (phi<0.99999999) floating_mb=fmb;
			else grounded_mb=gmb;
		}
		else if(melt_style==IntrusionMeltEnum){
			Input* gldistance_input = element->GetInput(DistanceToGroundinglineEnum);              	_assert_(gldistance_input); 
			gldistance_input->GetInputValue(&gldistance,gauss);
			if(intrusiondist_avg==0){
				if(gllevelset>0.) grounded_mb=gmb;
				else floating_mb=fmb;
			}
			else if(gldistance>intrusiondist_avg) {
				grounded_mb=gmb;
			}
			else if(gldistance<=intrusiondist_avg && gldistance>0) {
				floating_mb=fmb*(1-gldistance/intrusiondist_avg);
			}
			else{
				floating_mb=fmb;
			}
		}
		else{
			_error_("melt interpolation "<<EnumToStringx(melt_style)<<" not implemented yet");
		}
		mb=floating_mb+grounded_mb;

		/* This is the basal part of the same quadrature assembly below. The
		 * selected total includes the SUPG test-function factor when active. */
		IssmDouble standard_mass = rho_ice*Jdet*gauss->weight*dt*mb;
		/* Physical source signs precede signed native quadrature weights. */
		IssmDouble floating_mass = rho_ice*Jdet*gauss->weight*dt*floating_mb;
		IssmDouble grounded_mass = rho_ice*Jdet*gauss->weight*dt*grounded_mb;
		IssmDouble fractional_proxy_mass = rho_ice*Jdet*gauss->weight*dt*(1.-phi)*fmb;
		IssmDouble selected_factor = 1.;
		if(stabilization==5){
			element->NodalFunctionsDerivatives(dbasis,xyz_list,gauss);
			vxaverage_input->GetInputAverage(&vx);
			vyaverage_input->GetInputAverage(&vy);
			vxaverage_input->GetInputDerivativeValue(&dvx[0],xyz_list,gauss);
			vyaverage_input->GetInputDerivativeValue(&dvy[0],xyz_list,gauss);
			vel=sqrt(vx*vx+vy*vy)+1.e-8;
			xi=1.;
			tau=xi*h/(2*vel);
			dvxdx=dvx[0];
			dvydy=dvy[1];
			selected_factor = 0.;
			for(int i=0;i<numnodes;i++){
				selected_factor += basis[i] + tau*vx*dbasis[0*numnodes+i]
					+ tau*vy*dbasis[1*numnodes+i]
					+ tau*basis[i]*(dvxdx+dvydy);
			}
		}
		#pragma omp atomic
		m19_basal_standard_kg += standard_mass;
		#pragma omp atomic
		m19_basal_selected_kg += standard_mass*selected_factor;
		#pragma omp atomic
		m20_floating_assembled_kg += floating_mass;
		#pragma omp atomic
		m20_grounded_assembled_kg += grounded_mass;
		#pragma omp atomic
		m20_fractional_proxy_kg += fractional_proxy_mass;
		#pragma omp atomic
		m20_step_floating_kg += floating_mass;
		#pragma omp atomic
		sensitivity_step_melt_kg += rho_ice*Jdet*gauss->weight*dt*(floating_mb>0. ? floating_mb : 0.);
		#pragma omp atomic
		sensitivity_step_freeze_kg += rho_ice*Jdet*gauss->weight*dt*(floating_mb<0. ? -floating_mb : 0.);
		#pragma omp atomic
		m20_step_grounded_kg += grounded_mass;
		#pragma omp atomic
		m20_step_standard_kg += standard_mass;
		#pragma omp atomic
		m20_step_selected_kg += standard_mass*selected_factor;
		#pragma omp atomic
		m20_step_fractional_proxy_kg += fractional_proxy_mass;
		#pragma omp atomic
		m19_assembly_samples += 1;

		sens_area += Jdet*gauss->weight;
		sens_input += rho_ice*Jdet*gauss->weight*dt*fmb;
		sens_float += rho_ice*Jdet*gauss->weight*dt*floating_mb;
		sens_melt += rho_ice*Jdet*gauss->weight*dt*(floating_mb>0. ? floating_mb : 0.);
		sens_freeze += rho_ice*Jdet*gauss->weight*dt*(floating_mb<0. ? -floating_mb : 0.);
		sens_ground += rho_ice*Jdet*gauss->weight*dt*grounded_mb;
		IssmDouble factor = Jdet*gauss->weight*(thickness+dt*(ms-mb));
		for(int i=0;i<numnodes;i++) pe->values[i]+=factor*basis[i];

		if(stabilization==5){ //SUPG
			element->NodalFunctionsDerivatives(dbasis,xyz_list,gauss);
			vxaverage_input->GetInputAverage(&vx);
			vyaverage_input->GetInputAverage(&vy);
			vxaverage_input->GetInputDerivativeValue(&dvx[0],xyz_list,gauss);
			vyaverage_input->GetInputDerivativeValue(&dvy[0],xyz_list,gauss);
			vel=sqrt(vx*vx+vy*vy)+1.e-8;
			dvxdx=dvx[0];
			dvydy=dvy[1];
			//xi=0.3130;
			xi=1;
			tau=xi*h/(2*vel);
			//tau=dt/6; // as implemented in Ua

			/*Force vector - part 2*/
			factor = Jdet*gauss->weight*(thickness+dt*(ms-mb));
			for(int i=0;i<numnodes;i++){
				pe->values[i]+=factor*(tau*vx*dbasis[0*numnodes+i]+tau*vy*dbasis[1*numnodes+i]);
			}
			/*Force vector - part 3*/
			for(int i=0;i<numnodes;i++){
				pe->values[i]+=factor*(tau*basis[i]*dvxdx+tau*basis[i]*dvydy);
			}
		}

	}

	const char* sens_dir=std::getenv("MISOMIP_MELT_ELEMENT_LEDGER");
	const char* sens_end=std::getenv("MISOMIP_MELT_SPATIAL_END_S");
	if(sens_dir && sens_end && m20_step_end_seconds<=std::strtod(sens_end,NULL)){
		char filename[4096];
		int n=std::snprintf(filename,sizeof(filename),"%s/accepted_elements_rank%06d.csv",sens_dir,IssmComm::GetRank());
		if(n<0 || n>=int(sizeof(filename))) _error_("Element ledger path too long");
		if(!sensitivity_element_stream){
			sensitivity_element_stream=std::fopen(filename,"a+");
			if(!sensitivity_element_stream) _error_("Cannot open accepted element ledger");
			std::fseek(sensitivity_element_stream,0,SEEK_END);
			if(std::ftell(sensitivity_element_stream)==0) std::fprintf(sensitivity_element_stream,"start_s,end_s,element_id,owner,grounded_fraction,area_m2,input_integral_kg,floating_assembled_kg,grounded_assembled_kg,floating_melt_kg,floating_freeze_kg,ocean_ls0,ocean_ls1,ocean_ls2,ice_ls0,ice_ls1,ice_ls2\n");
		}
		if(numnodes!=3) _error_("Spatial melt audit requires native P1 triangles");
		IssmDouble sens_ocean[3],sens_ice[3];
		element->GetInputListOnVertices(sens_ocean,MaskOceanLevelsetEnum);
		element->GetInputListOnVertices(sens_ice,MaskIceLevelsetEnum);
		FILE* f=sensitivity_element_stream;
		if(std::fprintf(f,"%.17g,%.17g,%d,%d,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g,%.17g\n",
			double(m20_step_start_seconds),double(m20_step_end_seconds),element->Sid()+1,IssmComm::GetRank(),
			double(phi),double(sens_area),double(sens_input),double(sens_float),double(sens_ground),
			double(sens_melt),double(sens_freeze),double(sens_ocean[0]),double(sens_ocean[1]),double(sens_ocean[2]),
			double(sens_ice[0]),double(sens_ice[1]),double(sens_ice[2]))<0)
			_error_("Cannot write accepted element ledger");
	}
	/*Clean up and return*/
	xDelete<IssmDouble>(xyz_list);
	xDelete<IssmDouble>(basis);
	xDelete<IssmDouble>(dbasis);
	delete gauss;
	SensitivityOperatorRecord(element,"P",pe->values,numnodes);
	SensitivityOperatorInputs(element);
	return pe;
}/*}}}*/
ElementVector* MasstransportAnalysis::CreatePVectorDG(Element* element){/*{{{*/

	/* Check if ice in element */
	if(!element->IsIceInElement()) return NULL;

	/*Intermediaries */
	int melt_style, point1;
	bool mainlyfloating;
	IssmDouble  fraction1,fraction2,gllevelset;
	IssmDouble  Jdet,dt,intrusiondist_avg;
	IssmDouble  ms,mb,gmb,fmb,thickness,phi=1.,gldistance;
	IssmDouble* xyz_list = NULL;

	/*Fetch number of nodes and dof for this finite element*/
	int numnodes = element->GetNumberOfNodes();

	/*Initialize Element vector and other vectors*/
	ElementVector* pe    = element->NewElementVector();
	IssmDouble*    basis = xNew<IssmDouble>(numnodes);

	/*Retrieve all inputs and parameters*/
	element->GetVerticesCoordinates(&xyz_list);
	element->FindParam(&dt,TimesteppingTimeStepEnum);
	element->FindParam(&melt_style,GroundinglineMeltInterpolationEnum);

	Input* gmb_input        = element->GetInput(BasalforcingsGroundediceMeltingRateEnum); _assert_(gmb_input);
	Input* fmb_input        = element->GetInput(BasalforcingsFloatingiceMeltingRateEnum); _assert_(fmb_input);
	Input* ms_input         = element->GetInput(SmbMassBalanceEnum);                      _assert_(ms_input);
	Input* gllevelset_input = element->GetInput(MaskOceanLevelsetEnum);             _assert_(gllevelset_input);
	Input* thickness_input  = element->GetInput(ThicknessEnum);                           _assert_(thickness_input);
	//Input* gldistance_input = element->GetInput(DistanceToGroundinglineEnum);              _assert_(gldistance_input); 
	Input* intrusiondist_input = element->GetInput(GroundinglineIntrusionDistanceEnum);		_assert_(intrusiondist_input);

   /*Recover portion of element that is grounded*/
   Gauss* gauss=NULL;
   phi=element->GetGroundedPortion(xyz_list);
   if(melt_style==SubelementMelt2Enum){
      element->GetGroundedPart(&point1,&fraction1,&fraction2,&mainlyfloating,MaskOceanLevelsetEnum,0);
      gauss = element->NewGauss(point1,fraction1,fraction2,3);
   }
   else if(melt_style==IntrusionMeltEnum){		
		/* Calculate here the average intrusion distance value over the element to pass to GetGroundedPart*/
		intrusiondist_input->GetInputAverage(&intrusiondist_avg);
		element->GetGroundedPart(&point1,&fraction1,&fraction2,&mainlyfloating,DistanceToGroundinglineEnum,intrusiondist_avg);
       	gauss = element->NewGauss(point1,fraction1,fraction2,3);
	}
   else{
      gauss = element->NewGauss(3);
   }

	/* Start  looping on the number of gaussian points: */
	while(gauss->next()){

		element->JacobianDeterminant(&Jdet,xyz_list,gauss);
		element->NodalFunctions(basis,gauss);

		ms_input->GetInputValue(&ms,gauss);
		gmb_input->GetInputValue(&gmb,gauss);
		fmb_input->GetInputValue(&fmb,gauss);
		gllevelset_input->GetInputValue(&gllevelset,gauss);
		thickness_input->GetInputValue(&thickness,gauss);

 		if(melt_style==SubelementMelt1Enum){
         if (phi>0.999999999) mb=gmb;
         else mb=(1-phi)*fmb+phi*gmb; // phi is the fraction of grounded ice so (1-phi) is floating
      }
      	else if(melt_style==SubelementMelt2Enum){
         if(gllevelset>0.) mb=gmb;
         else mb=fmb;
      }
      	else if(melt_style==NoMeltOnPartiallyFloatingEnum){
         if (phi<0.00000001) mb=fmb;
         else mb=gmb;
      }
      	else if(melt_style==FullMeltOnPartiallyFloatingEnum){
         if (phi<0.99999999) mb=fmb;
         else mb=gmb;
      	}
	  	else if(melt_style==IntrusionMeltEnum){
			Input* gldistance_input = element->GetInput(DistanceToGroundinglineEnum);              	_assert_(gldistance_input); 
			gldistance_input->GetInputValue(&gldistance,gauss);
			if (intrusiondist_avg==0)
				if(gllevelset>0.) mb=gmb;
				else mb=fmb;
	        else if(gldistance>intrusiondist_avg) 
				mb=gmb;
			else if(gldistance<=intrusiondist_avg && gldistance>0) 
				mb=fmb*(1-gldistance/intrusiondist_avg); 
			else
				mb=fmb;
    	}
      	else  _error_("melt interpolation "<<EnumToStringx(melt_style)<<" not implemented yet");

		IssmDouble factor = Jdet*gauss->weight*(thickness+dt*(ms-mb));
		for(int i=0;i<numnodes;i++) pe->values[i]+=factor*basis[i];
	}

	/*Clean up and return*/
	xDelete<IssmDouble>(xyz_list);
	xDelete<IssmDouble>(basis);
	delete gauss;
	return pe;
}/*}}}*/
void           MasstransportAnalysis::GetSolutionFromInputs(Vector<IssmDouble>* solution,Element* element){/*{{{*/
	element->GetSolutionFromInputsOneDof(solution,ThicknessEnum);
}/*}}}*/
void           MasstransportAnalysis::GradientJ(Vector<IssmDouble>* gradient,Element*  element,int control_type,int control_interp,int control_index){/*{{{*/
	_error_("Not implemented yet");
}/*}}}*/
void           MasstransportAnalysis::InputUpdateFromSolution(IssmDouble* solution,Element* element){/*{{{*/

	/*Only update if on base*/
	if(!element->IsOnBase()) return;

	/*deal with logic of accumulating thickness if we are coupled to a 
	 * sea level core:*/
	int frequency,count,isgrd;
	element->FindParam(&isgrd,SolidearthSettingsGRDEnum);
	if(isgrd){
		element->FindParam(&frequency,SolidearthSettingsRunFrequencyEnum);
		element->FindParam(&count,SealevelchangeRunCountEnum);
	}

	/*Fetch dof list and allocate solution vector*/
	int *doflist = NULL;
	element->GetDofListLocal(&doflist,NoneApproximationEnum,GsetEnum);

	int numnodes = element->GetNumberOfNodes();
	IssmDouble* newthickness = xNew<IssmDouble>(numnodes);
	IssmDouble* thicknessresidual = xNew<IssmDouble>(numnodes);

	/*Use the dof list to index into the solution vector: */
	IssmDouble raw_observed[3];
	if(numnodes==3){
		for(int i=0;i<3;i++) raw_observed[i]=solution[doflist[i]];
		SensitivityOperatorRecord(element,"H_raw_solution",raw_observed,3);
	}
	IssmDouble minthickness = element->FindParam(MasstransportMinThicknessEnum);
	for(int i=0;i<numnodes;i++){
		newthickness[i]=solution[doflist[i]];
		thicknessresidual[i]=0.;
		/*Check solution*/
		if(xIsNan<IssmDouble>(newthickness[i])) _error_("NaN found in solution vector");
		if(xIsInf<IssmDouble>(newthickness[i])) _error_("Inf found in solution vector");
		if(newthickness[i]<minthickness){
			thicknessresidual[i]=minthickness-newthickness[i];
			newthickness[i]=minthickness;
		}
	}
	element->AddBasalInput(ThicknessEnum,newthickness,element->GetElementType());
	element->AddBasalInput(ThicknessResidualEnum,thicknessresidual,element->GetElementType());

	/* The minimum-thickness floor is a post-solve inventory correction, not a
	 * basal source. Integrate it separately on the selected 2-D mesh. */
	int domaintype;
	element->FindParam(&domaintype,DomainTypeEnum);
	if(domaintype==Domain2DhorizontalEnum){
		IssmDouble* xyz_list = NULL;
		IssmDouble rho_ice = element->FindParam(MaterialsRhoIceEnum);
		IssmDouble* basis = xNew<IssmDouble>(numnodes);
		IssmDouble Jdet;
		element->GetVerticesCoordinates(&xyz_list);
		Gauss* gauss = element->NewGauss(2);
		while(gauss->next()){
			element->JacobianDeterminant(&Jdet,xyz_list,gauss);
			element->NodalFunctions(basis,gauss);
			IssmDouble residual = 0.;
			for(int i=0;i<numnodes;i++) residual += thicknessresidual[i]*basis[i];
			#pragma omp atomic
			m19_thickness_floor_kg += rho_ice*Jdet*gauss->weight*residual;
			#pragma omp atomic
			m19_postsolve_samples += 1;
		}
		delete gauss;
		xDelete<IssmDouble>(basis);
		xDelete<IssmDouble>(xyz_list);
	}

	xDelete<int>(doflist);
	xDelete<IssmDouble>(newthickness);
 	xDelete<IssmDouble>(thicknessresidual);

	/*Update bed and surface accordingly*/

	/*Get basal element*/
	element->FindParam(&domaintype,DomainTypeEnum);
	Element* basalelement=element;
	if(domaintype!=Domain2DhorizontalEnum) basalelement = element->SpawnBasalElement();

	/*Fetch number of nodes and dof for this finite element*/
	int numvertices = basalelement->GetNumberOfVertices();

	/*Now, we need to do some "processing"*/
	newthickness  = xNew<IssmDouble>(numvertices);
	IssmDouble* oldthickness      = xNew<IssmDouble>(numvertices);
	IssmDouble* newbase           = xNew<IssmDouble>(numvertices);
	IssmDouble* bed               = xNew<IssmDouble>(numvertices);
	IssmDouble* newsurface        = xNew<IssmDouble>(numvertices);
	IssmDouble* oldbase           = xNew<IssmDouble>(numvertices);
	IssmDouble* oldsurface        = xNew<IssmDouble>(numvertices);
	IssmDouble* phi               = xNew<IssmDouble>(numvertices);
	IssmDouble* sealevel          = xNew<IssmDouble>(numvertices);

	/*Get previous base, thickness, surfac and current sealevel and bed:*/
	basalelement->GetInputListOnVertices(&newthickness[0],ThicknessEnum);
	basalelement->GetInputListOnVertices(&oldthickness[0],ThicknessOldEnum);
	basalelement->GetInputListOnVertices(&oldbase[0],BaseOldEnum);
	basalelement->GetInputListOnVertices(&oldsurface[0],SurfaceOldEnum);
	basalelement->GetInputListOnVertices(&phi[0],MaskOceanLevelsetEnum);
	basalelement->GetInputListOnVertices(&sealevel[0],SealevelEnum);

	/*Do we do grounding line migration?*/
	bool isgroundingline;
	element->FindParam(&isgroundingline,TransientIsgroundinglineEnum);
	if(isgroundingline) basalelement->GetInputListOnVertices(&bed[0],BedEnum);

	/*Find MasstransportHydrostaticAdjustment to figure out how to update the geometry:*/
	int hydroadjustment;
	basalelement->FindParam(&hydroadjustment,MasstransportHydrostaticAdjustmentEnum);
	IssmDouble rho_ice   = basalelement->FindParam(MaterialsRhoIceEnum);
	IssmDouble rho_water = basalelement->FindParam(MaterialsRhoSeawaterEnum);

	for(int i=0;i<numvertices;i++) {
		if (phi[i]>0.){ //this is grounded ice: just add thickness to base.
			if(isgroundingline){
				newsurface[i] = bed[i]+newthickness[i]; //surface = bed + newthickness
				newbase[i]    = bed[i];                 //new base at new bed
			}
			else{
				 newsurface[i] = oldbase[i]+newthickness[i]; //surface = oldbase + newthickness
				 newbase[i]    = oldbase[i];                 //same base: do nothing
			}
		}
		else{ //this is an ice shelf: hydrostatic equilibrium*/
			if(hydroadjustment==AbsoluteEnum){
				newsurface[i] = newthickness[i]*(1.-rho_ice/rho_water)+sealevel[i];
				newbase[i]    = newthickness[i]*(-rho_ice/rho_water)+sealevel[i];
			}
			else if(hydroadjustment==IncrementalEnum){
				newsurface[i] = oldsurface[i]+(1.0-rho_ice/rho_water)*(newthickness[i]-oldthickness[i])+sealevel[i]; //surface = oldsurface + (1-di) * dH
				newbase[i]    = oldbase[i]-rho_ice/rho_water*(newthickness[i]-oldthickness[i])+sealevel[i]; //base               = oldbed + di * dH
			}
			else _error_("Hydrostatic adjustment " << hydroadjustment << " (" << EnumToStringx(hydroadjustment) << ") not supported yet");
		}
	}

	/*Add input to the element: */
	element->AddBasalInput(SurfaceEnum,newsurface,P1Enum);
	element->AddBasalInput(BaseEnum,newbase,P1Enum);

	/*Free resources:*/
	xDelete<IssmDouble>(newthickness);
	xDelete<IssmDouble>(newbase);
	xDelete<IssmDouble>(newsurface);
	xDelete<IssmDouble>(oldthickness);
	xDelete<IssmDouble>(oldbase);
	xDelete<IssmDouble>(oldsurface);
	xDelete<IssmDouble>(phi);
	xDelete<IssmDouble>(sealevel);
	xDelete<IssmDouble>(bed);
	xDelete<int>(doflist);
	if(basalelement->IsSpawnedElement()){basalelement->DeleteMaterials(); delete basalelement;};
}/*}}}*/
void           MasstransportAnalysis::UpdateConstraints(FemModel* femmodel){/*{{{*/
	SetActiveNodesLSMx(femmodel);
}/*}}}*/

/*Flux Correction Transport*/
ElementMatrix* MasstransportAnalysis::CreateFctKMatrix(Element* element){/*{{{*/

	/* Check if ice in element */
	if(!element->IsIceInElement()) return NULL;

	/*Intermediaries */
	IssmDouble Jdet,D_scalar;
	IssmDouble vx,vy,dvxdx,dvydy;
	IssmDouble* xyz_list = NULL;
	IssmDouble dvx[2],dvy[2];

	/*Fetch number of nodes and dof for this finite element*/
	int numnodes = element->GetNumberOfNodes();
	int dim      = 2;

	/*Initialize Element vector and other vectors*/
	ElementMatrix* Ke     = element->NewElementMatrix();
	IssmDouble*    basis  = xNew<IssmDouble>(numnodes);
	IssmDouble*    dbasis = xNew<IssmDouble>(dim*numnodes);
	IssmDouble*    D      = xNewZeroInit<IssmDouble>(dim*dim);

	/*Retrieve all inputs and parameters*/
	element->GetVerticesCoordinates(&xyz_list);
	Input* vxaverage_input=element->GetInput(VxEnum); _assert_(vxaverage_input);
	Input* vyaverage_input=element->GetInput(VyEnum); _assert_(vyaverage_input);

	/* Start  looping on the number of gaussian points: */
	Gauss* gauss=element->NewGauss(2);
	while(gauss->next()){

		element->JacobianDeterminant(&Jdet,xyz_list,gauss);
		element->NodalFunctions(basis,gauss);
		element->NodalFunctionsDerivatives(dbasis,xyz_list,gauss);
		vxaverage_input->GetInputValue(&vx,gauss);
		vyaverage_input->GetInputValue(&vy,gauss);
		vxaverage_input->GetInputDerivativeValue(&dvx[0],xyz_list,gauss);
		vyaverage_input->GetInputDerivativeValue(&dvy[0],xyz_list,gauss);
		dvxdx=dvx[0];
		dvydy=dvy[1];

		D_scalar = gauss->weight*Jdet;
		for(int i=0;i<numnodes;i++){
			for(int j=0;j<numnodes;j++){
				/*\phi_i \phi_j \nabla\cdot v*/
				Ke->values[i*numnodes+j] += -D_scalar*basis[i]*basis[j]*(dvxdx+dvydy);
				/*\phi_i v\cdot\nabla\phi_j*/
				Ke->values[i*numnodes+j] += -D_scalar*(vx*dbasis[0*numnodes+j]*basis[i] + vy*dbasis[1*numnodes+j]*basis[i]);
			}
		}
	}

	/*Clean up and return*/
	xDelete<IssmDouble>(xyz_list);
	xDelete<IssmDouble>(D);
	xDelete<IssmDouble>(basis);
	xDelete<IssmDouble>(dbasis);
	delete gauss;
	return Ke;
}/*}}}*/
ElementMatrix* MasstransportAnalysis::CreateMassMatrix(Element* element){/*{{{*/

	/* Check if ice in element */
	if(!element->IsIceInElement()) return NULL;

	/*Intermediaries*/
	IssmDouble  D,Jdet;
	IssmDouble* xyz_list = NULL;

	/*Fetch number of nodes and dof for this finite element*/
	int numnodes = element->GetNumberOfNodes();

	/*Initialize Element vector and other vectors*/
	ElementMatrix* Me     = element->NewElementMatrix();
	IssmDouble*    basis  = xNew<IssmDouble>(numnodes);

	/*Retrieve all inputs and parameters*/
	element->GetVerticesCoordinates(&xyz_list);

	/* Start  looping on the number of gaussian points: */
	Gauss* gauss=element->NewGauss(2);
	while(gauss->next()){

		element->JacobianDeterminant(&Jdet,xyz_list,gauss);
		element->NodalFunctions(basis,gauss);

		D=gauss->weight*Jdet;
		for(int i=0;i<numnodes;i++) for(int j=0;j<numnodes;j++) Me->values[i*numnodes+j] += D*basis[i]*basis[j];
	}

	/*Clean up and return*/
	xDelete<IssmDouble>(xyz_list);
	xDelete<IssmDouble>(basis);
	delete gauss;
	return Me;
}/*}}}*/
ElementVector* MasstransportAnalysis::CreateFctPVector(Element* element){/*{{{*/

	/* Check if ice in element */
	if(!element->IsIceInElement()) return NULL;

	/*Intermediaries */
	int			stabilization,dim,domaintype;
	int         melt_style,point1;
	bool        mainlyfloating;
	IssmDouble  fraction1,fraction2;
	IssmDouble  Jdet;
	IssmDouble  ms,mb,gmb,fmb;
	IssmDouble  vx,vy,dvxdx,dvydy;
	IssmDouble  dvx[2],dvy[2];
	IssmDouble  gllevelset,phi=1.;
	IssmDouble* xyz_list = NULL;
	Gauss*      gauss     = NULL;

	/*Get problem dimension*/
	element->FindParam(&domaintype,DomainTypeEnum);
	switch(domaintype){
		case Domain2DverticalEnum:   dim = 1; break;
		case Domain2DhorizontalEnum: dim = 2; break;
		case Domain3DEnum:           dim = 2; break;
		default: _error_("mesh "<<EnumToStringx(domaintype)<<" not supported yet");
	}

	/*Fetch number of nodes and dof for this finite element*/
	int numnodes = element->GetNumberOfNodes();

	/*Initialize Element vector and other vectors*/
	ElementVector* pe    = element->NewElementVector();
	IssmDouble*    basis = xNew<IssmDouble>(numnodes);
	IssmDouble*    dbasis= xNew<IssmDouble>(dim*numnodes);

	/*Retrieve all inputs and parameters*/
	element->GetVerticesCoordinates(&xyz_list);
	element->FindParam(&melt_style,GroundinglineMeltInterpolationEnum);
	element->FindParam(&stabilization,MasstransportStabilizationEnum);
	Input* gmb_input        = element->GetInput(BasalforcingsGroundediceMeltingRateEnum);  _assert_(gmb_input);
	Input* fmb_input        = element->GetInput(BasalforcingsFloatingiceMeltingRateEnum);  _assert_(fmb_input);
	Input* gllevelset_input = element->GetInput(MaskOceanLevelsetEnum);              _assert_(gllevelset_input);
	Input* ms_input         = element->GetInput(SmbMassBalanceEnum);                       _assert_(ms_input);
	Input* vxaverage_input  = element->GetInput(VxAverageEnum);										_assert_(vxaverage_input);
	Input* vyaverage_input  = element->GetInput(VyAverageEnum);										_assert_(vyaverage_input);

	/*Recover portion of element that is grounded*/
	phi=element->GetGroundedPortion(xyz_list);
	if(melt_style==SubelementMelt2Enum){
		element->GetGroundedPart(&point1,&fraction1,&fraction2,&mainlyfloating,MaskOceanLevelsetEnum,0);
	   gauss = element->NewGauss(point1,fraction1,fraction2,3);
	}
	else{
		gauss = element->NewGauss(3);
	}

	/* Start  looping on the number of gaussian points: */
	while(gauss->next()){

		element->JacobianDeterminant(&Jdet,xyz_list,gauss);
		element->NodalFunctions(basis,gauss);

		ms_input->GetInputValue(&ms,gauss);
		gmb_input->GetInputValue(&gmb,gauss);
		fmb_input->GetInputValue(&fmb,gauss);
		gllevelset_input->GetInputValue(&gllevelset,gauss);

		if(melt_style==SubelementMelt1Enum){
			if (phi>0.999999999) mb=gmb;
			else mb=(1-phi)*fmb+phi*gmb; // phi is the fraction of grounded ice so (1-phi) is floating
		}
		else if(melt_style==SubelementMelt2Enum){
			if(gllevelset>0.) mb=gmb;
			else mb=fmb;
		}
		else if(melt_style==NoMeltOnPartiallyFloatingEnum){
			if (phi<0.00000001) mb=fmb;
			else mb=gmb;
		}
		else if(melt_style==FullMeltOnPartiallyFloatingEnum){
			if (phi<0.99999999) mb=fmb;
			else mb=gmb;
		}
		else  _error_("melt interpolation "<<EnumToStringx(melt_style)<<" not implemented yet");

		IssmDouble factor = Jdet*gauss->weight*(ms-mb);
		for(int i=0;i<numnodes;i++) pe->values[i]+=factor*basis[i];

	}

	/*Clean up and return*/
	xDelete<IssmDouble>(xyz_list);
	xDelete<IssmDouble>(basis);
	xDelete<IssmDouble>(dbasis);
	delete gauss;
	return pe;
}/*}}}*/
void           MasstransportAnalysis::FctKMatrix(Matrix<IssmDouble>** pKff,Matrix<IssmDouble>** pKfs,FemModel* femmodel){/*{{{*/

	int domaintype;
	femmodel->parameters->FindParam(&domaintype,DomainTypeEnum);
	if(domaintype!=Domain2DhorizontalEnum) _error_("domain type "<<EnumToStringx(domaintype)<<" not supported yet");

	/*Output*/
	Matrix<IssmDouble>* Kff = NULL;
	Matrix<IssmDouble>* Kfs = NULL;

	/*Initialize Jacobian Matrix*/
	AllocateSystemMatricesx(&Kff,&Kfs,NULL,NULL,femmodel);

	/*Create and assemble matrix*/
	for(Object* & object : femmodel->elements->objects){
		Element*       element = xDynamicCast<Element*>(object);
		ElementMatrix* Ke     = this->CreateFctKMatrix(element);
		if(Ke) Ke->AddToGlobal(Kff,Kfs);
		delete Ke;
	}
	Kff->Assemble();
	Kfs->Assemble();

	/*Assign output pointer*/
	*pKff=Kff;
	if(pKfs){
		*pKfs=Kfs;
	}
	else{
		delete Kfs;
	}
}/*}}}*/
void           MasstransportAnalysis::FctPVector(Vector<IssmDouble>** ppf,FemModel* femmodel){/*{{{*/

	/*Output*/
	Vector<IssmDouble>* pf = NULL;

	/*Initialize P vector*/
	AllocateSystemMatricesx(NULL,NULL,NULL,&pf,femmodel);

	/*Create and assemble matrix*/
	for(Object* & object : femmodel->elements->objects){
		Element*       element = xDynamicCast<Element*>(object);
		ElementVector* pe      = this->CreateFctPVector(element);
		if(pe) pe->AddToGlobal(pf);
		delete pe;
	}
	pf->Assemble();

	/*Assign output pointer*/
	*ppf=pf;
}/*}}}*/
void           MasstransportAnalysis::MassMatrix(Matrix<IssmDouble>** pMff,FemModel* femmodel){/*{{{*/

	/*Initialize Mass matrix*/
	Matrix<IssmDouble> *Mff = NULL;
	AllocateSystemMatricesx(&Mff,NULL,NULL,NULL,femmodel);

	/*Create and assemble matrix*/
	for(Object* & object : femmodel->elements->objects){
		Element*       element = xDynamicCast<Element*>(object);
		ElementMatrix* MLe     = this->CreateMassMatrix(element);
		if(MLe){
			MLe->AddToGlobal(Mff);
		}
		delete MLe;
	}
	Mff->Assemble();

	/*Assign output pointer*/
	*pMff=Mff;
}/*}}}*/
