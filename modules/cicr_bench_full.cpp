#include <algorithm>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <map>
#include <string>

/************** Start of cellmodel.hpp *******************/
#ifndef CELLMODEL_HPP
#define CELLMODEL_HPP

class Cellmodel
{
protected:
  // avoid to create this object
  // since this is an abstract class.
  Cellmodel(){}
public:
  bool is_s1; // used for multicell simulation (1D/2D/3D simulations)
  short algebraic_size;
  short constants_size;
  short states_size;
  double *ALGEBRAIC;
  double *CONSTANTS;
  double *RATES;
  double *STATES;
#ifdef ON_CONSTRUCTION_DO_NOT_REMOVE
  short gates_size;
  short current_size;
  short concs_size;
  char gates_header[255];
  short gates_indices[255];
  char current_header[255];
  short current_indices[255];
  char concs_header[255];
  short concs_indices[255];
#endif
  virtual ~Cellmodel() {}
  virtual void initConsts() = 0;
  virtual void initConsts(double type){}
  virtual void initConsts(double type, bool is_dutta){}
  virtual void initConsts(double type, double conc, const double *hill){}
  virtual void initConsts(double type, double conc, const double *hill, bool is_dutta){}
  virtual void initConsts(double type, double conc, const double *hill, bool is_dutta, const double *cvar) {}
  virtual void initConsts(double type, double conc, const double *hill, const double* herg){}
  virtual void initConsts(double type, double conc, const double *hill, const double* herg, const double* cvar){}
  virtual void initConsts( bool is_skinned, bool BETA, double* y){}
  virtual void computeRates(double TIME, double *CONSTANTS, double *RATES, double *STATES, double *ALGEBRAIC) = 0;
  virtual void computeRates(double TIME, double *CONSTANTS, double *RATES, double *STATES, double *ALGEBRAIC, double *y){};
  virtual void solveAnalytical(double dt) {};
  virtual void solveEuler( double dt, double t, double Cai_input ){};
  virtual double set_time_step(double TIME,double time_point, 
    double min_time_step, double max_time_step, 
    double min_dV, double max_dV) {return 0.005;};
};


#endif


/************** Start of lumped_systemic.hpp *******************/
#ifndef LUMPED_SYSTEMIC_HPP
#define LUMPED_SYSTEMIC_HPP

class lumped_systemic : public Cellmodel
{
public:
  lumped_systemic();
  ~lumped_systemic();
  void initConsts ();
  void computeRates( double TIME, double *CONSTANTS, double *RATES, double *STATES, double *ALGEBRAIC );
  void solveAnalytical( double dt );
};


#endif

/************** End of lumped_systemic.hpp *******************/

/************** Start of lumped_systemic.cpp *******************/


lumped_systemic::lumped_systemic()
{
algebraic_size = 17;
constants_size = 32;
states_size = 7;
ALGEBRAIC = new double[algebraic_size];
CONSTANTS = new double[constants_size];
RATES = new double[states_size];
STATES = new double[states_size];
}

lumped_systemic::~lumped_systemic()
{
delete []ALGEBRAIC;
delete []CONSTANTS;
delete []RATES;
delete []STATES;
}

void lumped_systemic::initConsts()
{
CONSTANTS[0] = 350.;
CONSTANTS[1] = 1.0;
CONSTANTS[2] = 5.0;
CONSTANTS[3] = 500;
CONSTANTS[4] = 400.;
CONSTANTS[5] = 1.0;
CONSTANTS[6] = 4.0;
CONSTANTS[7] = 20;
CONSTANTS[8] = 2.5;
CONSTANTS[9] = 0.1;
CONSTANTS[10] = 1.0;
CONSTANTS[11] = 0.3;
CONSTANTS[12] = 0.45;
CONSTANTS[13] = 0.25;
CONSTANTS[14] = 0.15;
CONSTANTS[15] = 0.92;
CONSTANTS[16] = 0.09;
CONSTANTS[17] = 0.003;
CONSTANTS[18] = 0.08;
CONSTANTS[19] = 0.000062;
CONSTANTS[20] = 100.;
CONSTANTS[21] = 0.;
CONSTANTS[22] = 0.05;
CONSTANTS[23] = 1.6;
CONSTANTS[24] = 0.0017;
CONSTANTS[25] = 100.;
CONSTANTS[26] = 0.;
CONSTANTS[27] = 0.5;
CONSTANTS[28] = 0.52;
CONSTANTS[29] = 0.075;
CONSTANTS[30] = 20.5;
CONSTANTS[31] = 0.;
STATES[0] = CONSTANTS[20];
STATES[1] = CONSTANTS[3];
STATES[2] = CONSTANTS[7];
STATES[3] = CONSTANTS[25];
STATES[4] = CONSTANTS[21];
STATES[5] = CONSTANTS[26];
STATES[6] = CONSTANTS[31];
}


void lumped_systemic::computeRates( double TIME, double *CONSTANTS, double *RATES, double *STATES, double *ALGEBRAIC )
{
RATES[4] = ((STATES[0] - STATES[3]) -  CONSTANTS[17]*STATES[4])/CONSTANTS[19];
RATES[3] = (STATES[4] - STATES[5])/CONSTANTS[23];
ALGEBRAIC[0] = TIME -  CONSTANTS[10]*floor(TIME/CONSTANTS[10]);
ALGEBRAIC[1] = (ALGEBRAIC[0]>=0.00000&&ALGEBRAIC[0]<= CONSTANTS[11]*CONSTANTS[10] ? 1.00000 - cos(( 3.14159*ALGEBRAIC[0])/( CONSTANTS[11]*CONSTANTS[10])) : ALGEBRAIC[0]> CONSTANTS[11]*CONSTANTS[10]&&ALGEBRAIC[0]<= CONSTANTS[12]*CONSTANTS[10] ? 1.00000+cos(( 3.14159*(ALGEBRAIC[0] -  CONSTANTS[11]*CONSTANTS[10]))/( (CONSTANTS[12] - CONSTANTS[11])*CONSTANTS[10])) : ALGEBRAIC[0]> CONSTANTS[12]*CONSTANTS[10]&&ALGEBRAIC[0]<CONSTANTS[10] ? 0.00000 : 0.0/0.0);
ALGEBRAIC[2] = CONSTANTS[9]+( ALGEBRAIC[1]*(CONSTANTS[8] - CONSTANTS[9]))/2.00000;
ALGEBRAIC[3] = CONSTANTS[1]+ ALGEBRAIC[2]*(STATES[1] - CONSTANTS[2]);
ALGEBRAIC[4] = (ALGEBRAIC[3]>=STATES[0] ? 1.00000 : ALGEBRAIC[3]<STATES[0] ? 0.00000 : 0.0/0.0);
ALGEBRAIC[5] = (ALGEBRAIC[3]>=STATES[0] ?  CONSTANTS[0]*ALGEBRAIC[4]*pow(fabs(ALGEBRAIC[3] - STATES[0]), 0.500000) : ALGEBRAIC[3]<STATES[0] ?  -1.00000*CONSTANTS[0]*ALGEBRAIC[4]*pow(fabs(STATES[0] - ALGEBRAIC[3]), 0.500000) : 0.0/0.0);
RATES[0] = (ALGEBRAIC[5] - STATES[4])/CONSTANTS[18];
ALGEBRAIC[6] = TIME -  CONSTANTS[10]*floor(TIME/CONSTANTS[10]);
ALGEBRAIC[7] = (ALGEBRAIC[6]>=0.00000&&ALGEBRAIC[6]<= ((CONSTANTS[15]+CONSTANTS[16]) - 1.00000)*CONSTANTS[10] ? 1.00000 - cos(( 2.00000*3.14159*(ALGEBRAIC[6] -  (CONSTANTS[15] - 1.00000)*CONSTANTS[10]))/( CONSTANTS[16]*CONSTANTS[10])) : ALGEBRAIC[6]> ((CONSTANTS[15]+CONSTANTS[16]) - 1.00000)*CONSTANTS[10]&&ALGEBRAIC[6]<= CONSTANTS[15]*CONSTANTS[10] ? 0.00000 : ALGEBRAIC[6]> CONSTANTS[15]*CONSTANTS[10]&&ALGEBRAIC[6]<=CONSTANTS[10] ? 1.00000 - cos(( 2.00000*3.14159*(ALGEBRAIC[6] -  CONSTANTS[15]*CONSTANTS[10]))/( CONSTANTS[16]*CONSTANTS[10])) : 0.0/0.0);
ALGEBRAIC[8] = CONSTANTS[14]+( ALGEBRAIC[7]*(CONSTANTS[13] - CONSTANTS[14]))/2.00000;
ALGEBRAIC[9] = CONSTANTS[5]+ ALGEBRAIC[8]*(STATES[2] - CONSTANTS[6]);
ALGEBRAIC[10] = (ALGEBRAIC[9]>=ALGEBRAIC[3] ? 1.00000 : ALGEBRAIC[9]<ALGEBRAIC[3] ? 0.00000 : 0.0/0.0);
ALGEBRAIC[11] = (ALGEBRAIC[9]>=ALGEBRAIC[3] ?  CONSTANTS[4]*ALGEBRAIC[10]*pow(fabs(ALGEBRAIC[9] - ALGEBRAIC[3]), 0.500000) : ALGEBRAIC[9]<ALGEBRAIC[3] ?  -1.00000*CONSTANTS[4]*ALGEBRAIC[10]*pow(fabs(ALGEBRAIC[3] - ALGEBRAIC[9]), 0.500000) : 0.0/0.0);
RATES[1] = ALGEBRAIC[11] - ALGEBRAIC[5];
ALGEBRAIC[15] = (STATES[6] - ALGEBRAIC[9])/CONSTANTS[29];
RATES[2] = ALGEBRAIC[15] - ALGEBRAIC[11];
ALGEBRAIC[12] = STATES[5];
ALGEBRAIC[14] = STATES[6]+ CONSTANTS[28]*ALGEBRAIC[12];
ALGEBRAIC[16] = ALGEBRAIC[14]+ CONSTANTS[27]*STATES[5];
RATES[5] = ((STATES[3] - ALGEBRAIC[16]) -  CONSTANTS[22]*STATES[5])/CONSTANTS[24];
ALGEBRAIC[13] = ALGEBRAIC[12];
RATES[6] = (ALGEBRAIC[13] - ALGEBRAIC[15])/CONSTANTS[30];
}

void lumped_systemic::solveAnalytical(double dt)
{
}

/************** End of lumped_systemic.cpp *******************/


// #include <types/solvers/forwardeulersolver.hpp>

/************** Start of odesolver.hpp *******************/

#ifndef ODESOLVER_HPP
#define ODESOLVER_HPP

class OdeSolver{
protected:
  // avoid to create this object
  // since this is an abstract class.
  OdeSolver(){}
public:
  Cellmodel *cell_object;
  virtual void initialize( Cellmodel *cell_object ) = 0;
  virtual void initialize( double tstart, double dt, Cellmodel *cell_object ){};
  // only solve for one step at a time.
  virtual void solve( double dt ) = 0;
};

#endif

/************** Start of forwardeulersolver.hpp *******************/

#ifndef FORWARDEULERSOLVER_HPP
#define FORWARDEULERSOLVER_HPP

class ForwardEulerSolver : public OdeSolver
{
public:
  ForwardEulerSolver();
  ~ForwardEulerSolver();
  void initialize( Cellmodel *cell_object );
  void solve( double tcurr );
};


#endif

/************** Start of forwardeulersolver.cpp *******************/

ForwardEulerSolver::ForwardEulerSolver()
{

}

void ForwardEulerSolver::initialize( Cellmodel *cell_object )
{
  this->cell_object = cell_object;
}

void ForwardEulerSolver::solve( double dt )
{
  short idx;
  for(idx = 0; idx < this->cell_object->states_size; idx++) {
    this->cell_object->STATES[idx] += (this->cell_object->RATES[idx]*dt);
  }
}



#include <functions/inputoutput.hpp>

/************** Start of function/inputoutput.hpp *******************/

#ifndef INPUTOUTPUT_HPP
#define INPUTOUTPUT_HPP

#include "../types/parameter.hpp"
#include "../types/drug_block_input.hpp"
#include "../types/cvar_input.hpp"

#include <cstdio>
#include <vector>

// inputoutput.hpp
// Describes function related to
// I/O capabilities and 
// file/folder manipulations.
// Commonly used POSIX functions, so
// most of the libs only works in *NIX system.

// custom printf for MPI
// to avoid duplicate printing.
// In Windows, this function will be same
// as your usual printf() or fprintf().
// Will be defined for the sake of portability.
void mpi_printf(short node_id, const char *fmt, ...);
void mpi_fprintf(short node_id, FILE *stream, const char *fmt, ...);

// create a directory.
// supporting different OS.
int make_directory(const char* dirname );

// checking file availability
// supporting different OS.
int is_file_existed(const char* pathname);

// parsing drug sample data.
// using generic function
// for both IC50-Hill and hERG vectors.
template <typename RowType, typename InputType>
int get_data_from_file(const char *filename, InputType &vec);
int check_drug_data_content(const Drug_Block_Input &vec, const Parameter *p_param);

// parameter assignment
int assign_params(int *argc, char **argv, Parameter *p_param);

// create concentration directories
int create_concs_directories( std::vector<double> &concs, const char *drug_name );

#endif



/************** Start of types/parameter.hpp *******************/
#ifndef PARAMETER_HPP
#define PARAMETER_HPP

struct Parameter
{
  double bcl; // basic cycle length
  short pace_max; // maximum pace
  short solver_type; // 0: Euler, 1: CVode, 2: Analytical, 3: BDF
  short celltype;  // 0: endo, 1: epi, 2: M
  short prior_risk; // 0: low, 1: intermediate, 2: high
  double dt;        // time step
  double dt_min;    // minimum time step (for adaptive dt)
  double dt_max;    // maximum time step (for adaptive dt)
  double dvm_min;    // minimum dVm/dt
  double dvm_max;    // maximum dVm/dt
  double dtw;       // writing step
  double stim_dur;
  double stim_amp_scale;
  bool is_postprocessing;
  bool is_cvar;

  // begin conductance scaling vars
  double gks_scale;
  double gkr_scale;
  double gk1_scale;
  double gto_scale;
  double pca_scale;
  double gna_scale;
  double gnal_scale;
  double gnab_scale;
  double gcab_scale;
  double gncx_scale;
  double tau_h_scale;
  // end conductance scaling vars
  char mutation_type[20];
  char hill_file[100];
  char herg_file[100];
  char cvar_file[100]; // CVAR
  char drug_name[100];
  char concs[50];
  char user_name[20];
  char cell_name[20];
  char steady_states_init_vals_file[100];
  // restitution protocol
  double cl_decrement;
  double cl_end;
  double rest_pace_max;
#ifdef TISSUE
  // from this point on,
  // these parameters are belonging to
  // the 2D/3D simulations.
  bool is_crt;
  bool is_ecg;
  bool is_bspm;
  bool is_lbbb;
  bool is_rbbb;
  bool is_s1s2;
  bool is_using_output;
  char fiber_mesh_dir[255];
  char fiber_mesh_file[255];
  char heart_mesh_file[255];
  char torso_mesh_file[255];
  char mesh_type[50];
  char s1_nodes_file[255];
  char s2_nodes_file[255];
  char surface_mesh_file[255];
  char output_mesh_type[50];
  double diffusion_scale;
  double diffusion_scale_fiber;
  double apd_fiber;
  double erp_fiber;
  double twrite_vtk;
  double tmax; // maximum simulation time for 2D/3D
  int dimension;
  int ecgnode[9];
#endif  

  void init();
  void show_val();
};

#endif


/************** Start of cmlconsts.hpp *******************/
#ifndef CML_CONSTS_HPP
#define CML_CONSTS_HPP

#include <string>
#include <unordered_map>
#include <vector>

// Collection of namespaces to define global constants.
// Please put your constants variable according 
// to the category provided below.
// If you need to define a new category, let me know.

// Naming of namespace should be one word and simple.
// Namespace name only have small letters, short, and concise.
// Constants name should have only capital letters and underscore
// as the separator.

namespace cml{
  
  namespace math{
    // Usually used for unit conversion/
    static const int METER_TO_MICROMETER = 1000000;
    static const int MILLI_TO_NANO = 1000000;
    static const int MICRO_TO_NANO = 1000;
    static const int DAYS_TO_SECONDS = 86400;
    static const double SECONDS_TO_DAYS = 0.0000115741;
    static const double SECONDS_TO_MINUTES = 0.01666666667;
    static const double MILLISECONDS_TO_SECONDS = 0.001;
  }
  
  namespace commons{
    // the default constants of result folder
    static const char *RESULT_FOLDER = "./result/";
    // master node that usually used in the MPI program
    static const int MASTER_NODE = 0;
    static const std::unordered_map<std::string, std::string> MAP_CELL_NAME = {
        {"ordstatic", "O'Hara-Rudy (ORd) (2011)"},
        {"ord", "O'Hara-Rudy IKr-dynamic (2017)"},
        {"tomek", "Tomek et al. (ToR-ORd) (2019)"},
        {"tomekdyncl","Tomek Cl-dynamic  (ToR-ORd-dynCl) (2020) "}
    };
    static const std::vector<std::string> VECTOR_CELL_TYPE = {"endocardium", "epicardium", "mid-myocardium"};
  }

  namespace parameter{
    static const int MAXIMUM_SAMPLE_SIZE = 10000;
    static const int MINIMUM_PACE = 750;
    static const int MAXIMUM_PACE = 1000;
  }

  namespace network{
    static const char *TIME_API_URL = "https://timeapi.io/api/Time/current/zone?timeZone=Asia/Seoul";
  }

  namespace security{
    static const char *MACHINE_UUID_FILE = "/etc/machine-id";
    static const char *MACHINE_UUID_BACKUP_FILE = "/var/lib/dbus/machine-id";
    static const char *SYSTEM_UUID_FILE = "/sys/class/dmi/id/product_uuid";
    static const int TRIAL_PERIOD_DAYS = 30;
  }

  namespace tissue{
    static const int VTK_SCALAR_OUTPUT_SIZE = 4;
    static const char* VTK_SCALAR_OUTPUT_LABEL[4] = {"V","cai","qnet","qnet_apd"};
  }

}


#endif
/************** Start of types/parameter.cpp *******************/

void Parameter::init()
{
  bcl = 2000.;
  pace_max = 1000;
  celltype = 0;
  solver_type = 0;
  dt = 0.005;
  dt_min = 0.005;
  dt_max = 1.;
  dvm_min = 0.2;
  dvm_max = 0.8;
  dtw = 2.0;
  stim_dur = 0.5;
  stim_amp_scale = 1.0;
  prior_risk = 2;
  gks_scale = 1.;
  gkr_scale = 1.;
  gk1_scale = 1.;
  gto_scale = 1.;
  pca_scale = 1.;
  gna_scale = 1.;
  gnal_scale = 1.;
  gnab_scale = 1.;
  gcab_scale = 1.;
  gncx_scale = 1.;
  tau_h_scale = 1.;
  is_postprocessing = 0;
  is_cvar = 0;
  // restitution protocol
  cl_decrement = 10;
  cl_end = 100;
  rest_pace_max = 20;
  snprintf(mutation_type, sizeof(mutation_type), "%s", "CTL");
  snprintf(user_name, sizeof(user_name), "%s", "johndoe");
  snprintf(hill_file, sizeof(hill_file), "%s", "./chantest_hill/bepridil/IC50_samples10.csv");
  snprintf(herg_file, sizeof(herg_file), "%s", "./chantest_herg/bepridil/boot_pars10.csv");
  snprintf(cell_name, sizeof(cell_name), "%s", "ordstatic");
// CVAR
  snprintf(cvar_file, sizeof(cvar_file), "%s", "./population/control.csv");
  snprintf(drug_name, sizeof(drug_name), "%s", "bepridil");
  snprintf(steady_states_init_vals_file, sizeof(steady_states_init_vals_file), "last_states_%hd_paces_ord.dat", pace_max);
  snprintf(concs, sizeof(concs), "%s", "99.0");

#ifdef TISSUE
  is_crt = false;
  is_ecg = false;
  is_bspm = false;
  is_lbbb = false;
  is_rbbb = false;
  is_s1s2 = false;
  is_using_output = false;
  diffusion_scale = 1.5;
  diffusion_scale_fiber = 0.4;
  apd_fiber = 300.;
  erp_fiber = 350.;
  twrite_vtk = 0.0;
  tmax = 2000.0;
  dimension = 3;
  ecgnode[0]   = 472; // ECG nodes
  ecgnode[1]   = 393;
  ecgnode[2]   = 239;
  ecgnode[3]   = 28;
  ecgnode[4]   = 29;
  ecgnode[5]   = 30;
  ecgnode[6]   = 480;
  ecgnode[7]   = 254;
  ecgnode[8]   = 252;
  snprintf(mesh_type, sizeof(mesh_type), "%s", "tet");
  snprintf(output_mesh_type, sizeof(output_mesh_type), "%s", "surface");
  snprintf(fiber_mesh_dir, sizeof(fiber_mesh_dir), "%s", "./mesh/human_hf_214319/purkinje");
  snprintf(fiber_mesh_file, sizeof(fiber_mesh_file), "%s", "./mesh/human_hf_214319/purkinje/line.inp");
  snprintf(heart_mesh_file, sizeof(fiber_mesh_file), "%s", "./mesh/human_hf_214319/heart_het.inp");
  snprintf(torso_mesh_file, sizeof(fiber_mesh_file), "%s", "./mesh/torso/p+torso48_closed.inp");
  snprintf(surface_mesh_file, sizeof(surface_mesh_file), "%s", "./mesh/human_hf_214319/surf.inp");
  snprintf(s1_nodes_file, sizeof(s1_nodes_file), "%s", "./mesh/human_hf_214319/heart_apex.dat");
  snprintf(s2_nodes_file, sizeof(s2_nodes_file), "%s", "./mesh/human_hf_214319/heart_L.dat");
#endif
}

void Parameter::show_val()
{
  mpi_printf( 0, "%s -- %s\n", "user_name", user_name);
  mpi_printf( 0, "%s -- %s\n", "hill_file", hill_file );
  mpi_printf( 0, "%s -- %s\n", "herg_file", herg_file );
  mpi_printf( 0, "%s -- %s\n", "is_cvar", is_cvar ? "true" : "false" );
  mpi_printf( 0, "%s -- %s\n", "cvar_file", cvar_file );
  mpi_printf( 0, "%s -- %s\n", "steady-state_init_values_file", steady_states_init_vals_file );
  mpi_printf( 0, "%s -- %hd\n", "celltype", celltype);
  mpi_printf( 0, "%s -- %hd\n", "solver_type", solver_type);
  mpi_printf( 0, "%s -- %s\n", "is_postprocessing", is_postprocessing ? "true" : "false" );
  mpi_printf( 0, "%s -- %lf\n", "basic_cycle_length", bcl);
  mpi_printf( 0, "%s -- %hd\n", "number_of_pacing", pace_max);
  mpi_printf( 0, "-------- Restitution Protocol (if applied) -------------\n");
  mpi_printf( 0, "%s -- %hd\n", "cl_decrement", cl_decrement);
  mpi_printf( 0, "%s -- %hd\n", "cl_end", cl_end);
  mpi_printf( 0, "%s -- %hd\n", "rest_pace_max", rest_pace_max);
  mpi_printf( 0, "--------------------------------------------------------\n");
  mpi_printf( 0, "%s -- %lf\n", "time_step", dt);
  mpi_printf( 0, "%s -- %lf\n", "time_step_min", dt_min);
  mpi_printf( 0, "%s -- %lf\n", "time_step_max", dt_max);
  mpi_printf( 0, "%s -- %lf\n", "dvm/dt_min", dvm_min);
  mpi_printf( 0, "%s -- %lf\n", "dvm/dt_max", dvm_max);
  mpi_printf( 0, "%s -- %lf\n", "writing_step", dtw);
  mpi_printf( 0, "%s -- %lf\n", "stimulus_duration", stim_dur);
  mpi_printf( 0, "%s -- %lf\n", "stimulus_amplitude_scale", stim_amp_scale);
  mpi_printf( 0, "%s -- %lf\n", "gks_scale", gks_scale);
  mpi_printf( 0, "%s -- %lf\n", "gkr_scale", gkr_scale);
  mpi_printf( 0, "%s -- %lf\n", "gk1_scale", gk1_scale);
  mpi_printf( 0, "%s -- %lf\n", "gto_scale", gto_scale);
  mpi_printf( 0, "%s -- %lf\n", "pca_scale", pca_scale);
  mpi_printf( 0, "%s -- %lf\n", "gna_scale", gna_scale);
  mpi_printf( 0, "%s -- %lf\n", "gnaL_scale", gnal_scale);
  mpi_printf( 0, "%s -- %lf\n", "gnab_scale", gnab_scale);
  mpi_printf( 0, "%s -- %lf\n", "gcab_scale", gcab_scale);
  mpi_printf( 0, "%s -- %lf\n", "gncx_scale", gncx_scale);
  mpi_printf( 0, "%s -- %lf\n", "tau_h_scale", tau_h_scale);
  mpi_printf( 0, "%s -- %s\n", "mutation_type", mutation_type);
  mpi_printf( 0, "%s -- %s\n", "drug_name", drug_name);
  mpi_printf( 0, "%s -- %s\n", "cell_name", cell_name);
  mpi_printf( 0, "%s -- %hd\n", "prior_risk", prior_risk);
  mpi_printf( 0, "%s -- %s\n", "concentrations", concs);
#ifdef TISSUE
  mpi_printf( 0, "%s -- %s\n", "is_crt", is_crt ? "true" : "false" );
  mpi_printf( 0, "%s -- %s\n", "is_ecg", is_ecg ? "true" : "false" );
  mpi_printf( 0, "%s -- %s\n", "is_bspm", is_bspm ? "true" : "false" );
  mpi_printf( 0, "%s -- %s\n", "is_lbbb", is_lbbb ? "true" : "false" );
  mpi_printf( 0, "%s -- %s\n", "is_rbbb", is_rbbb ? "true" : "false" );
  mpi_printf( 0, "%s -- %s\n", "is_s1s2", is_s1s2 ? "true" : "false" );
  mpi_printf( 0, "%s -- %s\n", "is_using_output", is_using_output ? "true" : "false" );
  mpi_printf( 0, "%s -- %.2lf\n", "diffusion_scale", diffusion_scale );
  mpi_printf( 0, "%s -- %.2lf\n", "diffusion_scale_fiber", diffusion_scale_fiber );
  mpi_printf( 0, "%s -- %.2lf\n", "apd_fiber", apd_fiber );
  mpi_printf( 0, "%s -- %.2lf\n", "erp_fiber", erp_fiber );
  mpi_printf( 0, "%s -- %.2lf\n", "twrite_vtk", twrite_vtk );
  mpi_printf( 0, "%s -- %.2lf\n", "tmax", tmax );
  mpi_printf( 0, "%s -- %d\n", "dimension", dimension );
  for( int idx = 0; idx < 9; idx++  ){
    mpi_printf( 0, "ecgnode[%d] -- %d\n", idx, ecgnode[idx] );
  }
  mpi_printf( 0, "%s -- %s\n", "mesh_type", mesh_type );
  mpi_printf( 0, "%s -- %s\n", "output_mesh_type", output_mesh_type );
  mpi_printf( 0, "%s -- %s\n", "fiber_mesh_dir", fiber_mesh_dir );
  mpi_printf( 0, "%s -- %s\n", "fiber_mesh_file", fiber_mesh_file );
  mpi_printf( 0, "%s -- %s\n", "heart_mesh_file", heart_mesh_file );
  mpi_printf( 0, "%s -- %s\n", "torso_mesh_file", torso_mesh_file );
  mpi_printf( 0, "%s -- %s\n", "surface_mesh_file", surface_mesh_file );
  mpi_printf( 0, "%s -- %s\n", "s1_nodes_file", s1_nodes_file );
  mpi_printf( 0, "%s -- %s\n", "s2_nodes_file", s2_nodes_file );
#endif
}


/************** Start of inputoutput.cpp *******************/

#include <cstdarg>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <ctime>
#include <vector>

// to make it more "portable" between OSes.
#if defined _WIN32
  #include <direct.h>
  #define snprintf _snprintf
  #define vsnprintf _vsnprintf
  #define strcasecmp _stricmp
  #define strncasecmp _strnicmp
#else
  #include <dirent.h>
#endif
#include <sys/types.h>
#include <sys/stat.h>
#ifdef _WIN32
#include <io.h>
#define access _access
#else
#include <unistd.h>
#endif


void mpi_printf(short node_id, const char *fmt, ...)
{
#ifndef _WIN32
  if(MPI_Profile::rank == node_id){
    va_list args;
    va_start(args, fmt);
    vprintf(fmt, args);
    va_end(args);
  }
#else
  va_list args;
  va_start(args, fmt);
  vprintf(fmt, args);
  va_end(args);  
#endif
}

void mpi_fprintf(short node_id, FILE *stream, const char *fmt, ...)
{
#ifndef _WIN32
  if(MPI_Profile::rank == node_id){
    va_list args;
    va_start(args, fmt);
    vfprintf(stream, fmt, args);
    va_end(args);
  }
#else
  va_list args;
  va_start(args, fmt);
  vfprintf(stream, fmt, args);
  va_end(args);  
#endif
}

int make_directory(const char* dirname )
{
#if defined _WIN32
  return _mkdir(dirname);
#else
  return mkdir(dirname, 0775);
#endif  
}

int is_file_existed(const char* pathname)
{
#if defined _WIN32
  struct _stat buf;
  return _stat( pathname, &buf );
#else
  struct stat st = {0};
  return stat(pathname, &st);
#endif
}

// Templated function implementation
template <typename RowType, typename InputType>
int get_data_from_file(const char *file_name, InputType &vec)
{
  FILE *fp_drugs;
  char *token, buffer[255];
  RowType temp_array;
  short idx;

  if ((fp_drugs = fopen(file_name, "r")) == NULL) {
    printf("Cannot open file %s\n", file_name);
    return 1;
  }

  fgets(buffer, sizeof(buffer), fp_drugs); // skip header
  while (fgets(buffer, sizeof(buffer), fp_drugs) != NULL) { // begin line reading
    token = strtok(buffer, ",");
    idx = 0;
    while (token != NULL) { // begin data tokenizing
      temp_array.data[idx++] = strtod(token, NULL);
      token = strtok(NULL, ",");
    } // end data tokenizing
    vec.push_back(temp_array);
  } // end line reading

  fclose(fp_drugs);
  return 0;
}

// Explicit instantiation for specific types
template int get_data_from_file<Drug_Row, Drug_Block_Input>(const char *file_name, Drug_Block_Input &vec);
template int get_data_from_file<Cvar_Row, Cvar_Input>(const char *file_name, Cvar_Input &vec);

int check_drug_data_content(const Drug_Block_Input &vec, const Parameter *p_param)
{
  if(vec.size() == 0){
    mpi_printf(0, "Something problem with the drug file!\n");
    return 1;
  }
  else if(vec.size() > cml::parameter::MAXIMUM_SAMPLE_SIZE){
    mpi_printf(0, "Too much input! Maximum sample data is %d!\n", cml::parameter::MAXIMUM_SAMPLE_SIZE);
    return 1;
  }
  else if(p_param->pace_max < cml::parameter::MINIMUM_PACE && p_param->pace_max > cml::parameter::MAXIMUM_PACE){
    mpi_printf(0, "Make sure the maximum pace is around %d to %d!\n", cml::parameter::MINIMUM_PACE, cml::parameter::MAXIMUM_PACE);
    return 1;
  }
  else if(MPI_Profile::size > vec.size()){
    mpi_printf(0, "%s\n%s\n",
                "Overflow of MPI Process!",
                "Make sure MPI Size is less than or equal the number of sample");
    return 1;
  }
  return 0;
}

int assign_params(int *argc, char *argv[], Parameter *p_param)
{
  bool is_default;
  char buffer[100];
  char key[100];
  char value[100];
  char file_name[150] = "nofile";
  FILE *fp_inputdeck;

  // parameters from arguments
  for (int idx = 1; idx < *argc; idx += 2) {
  if (!strcasecmp(argv[idx], "-input_deck"))
    strncpy(file_name, argv[idx + 1], sizeof(file_name));
  }  

  is_default = false;
  fp_inputdeck = fopen( file_name, "r");
  if(fp_inputdeck == NULL){
  mpi_fprintf(0, stderr, "Cannot open input deck file %s!!!\nUse default value as the failsafe.\n", file_name);
  is_default = true;
  }

  // read input_deck line by line
  // and store each line to the buffer
  while ( is_default == false && fgets( buffer, 100, fp_inputdeck ) != NULL ) {
    sscanf( buffer, "%s %*s %s", key, value );
    if (strcasecmp(key, "celltype") == 0) {
      p_param->celltype = strtol( value, NULL, 10 );
    }
    else if (strcasecmp(key, "solver_type") == 0) {
      p_param->solver_type = strtol( value, NULL, 10 );
    }
    else if (strcasecmp(key, "user_name") == 0) {
      strncpy( p_param->user_name, value, sizeof(p_param->user_name));
    }
    else if (strcasecmp(key, "basic_cycle_length") == 0) {
      p_param->bcl = strtod( value, NULL );
    }
    else if (strcasecmp(key, "cl_decrement") == 0) {
      p_param->cl_decrement = strtod( value, NULL );
    }
    else if (strcasecmp(key, "cl_end") == 0) {
      p_param->cl_end = strtod( value, NULL );
    }
    else if (strcasecmp(key, "rest_max_pacing") == 0) {
      p_param->rest_pace_max = strtod( value, NULL );
    }
    else if (strcasecmp(key, "number_of_pacing") == 0) {
      p_param->pace_max = strtol( value, NULL, 10 );
    }
    else if (strcasecmp(key, "time_step") == 0) {
      p_param->dt = strtod( value, NULL );
    }
    else if (strcasecmp(key, "time_step_min") == 0) {
      p_param->dt_min = strtod( value, NULL );
    }
    else if (strcasecmp(key, "time_step_max") == 0) {
      p_param->dt_max = strtod( value, NULL );
    }
    else if (strcasecmp(key, "dvm/dt_min") == 0) {
      p_param->dvm_min = strtod( value, NULL );
    }
    else if (strcasecmp(key, "dvm/dt_max") == 0) {
      p_param->dvm_max = strtod( value, NULL );
    }
    else if (strcasecmp(key, "writing_step") == 0) {
      p_param->dtw = strtod( value, NULL );
    }
    else if (strcasecmp(key, "drug_name") == 0) {
      strncpy( p_param->drug_name, value, sizeof(p_param->concs) );
    }
    else if (strcasecmp(key, "cell_name") == 0) {
      strncpy( p_param->cell_name, value, sizeof(p_param->cell_name) );
    }
    else if (strcasecmp(key, "concentrations") == 0) {
      strncpy( p_param->concs, value, sizeof(p_param->concs) );
    }
    else if (strcasecmp(key, "prior_risk") == 0) {
      p_param->prior_risk = strtol( value, NULL, 10 );;
    }
    else if (strcasecmp(key, "gks_scale") == 0) {
      p_param->gks_scale = strtod( value, NULL);
    }
    else if (strcasecmp(key, "gkr_scale") == 0) {
      p_param->gkr_scale = strtod( value, NULL);
    }
    else if (strcasecmp(key, "gk1_scale") == 0) {
      p_param->gk1_scale = strtod( value, NULL);
    }
    else if (strcasecmp(key, "gto_scale") == 0) {
      p_param->gto_scale = strtod( value, NULL);
    }
    else if (strcasecmp(key, "pca_scale") == 0) {
      p_param->pca_scale = strtod( value, NULL);
    }
    else if (strcasecmp(key, "gna_scale") == 0) {
      p_param->gna_scale = strtod( value, NULL);
    }
    else if (strcasecmp(key, "gnal_scale") == 0) {
      p_param->gnal_scale = strtod( value, NULL);
    }
    else if (strcasecmp(key, "gnab_scale") == 0) {
      p_param->gnab_scale = strtod( value, NULL);
    }
    else if (strcasecmp(key, "gcab_scale") == 0) {
      p_param->gcab_scale = strtod( value, NULL);
    }
    else if (strcasecmp(key, "gncx_scale") == 0) {
      p_param->gncx_scale = strtod( value, NULL);
    }
    else if (strcasecmp(key, "tau_h_scale") == 0) {
      p_param->tau_h_scale = strtod( value, NULL);
    }
    else if (strcasecmp(key, "hill_file") == 0){
      strncpy( p_param->hill_file, value, sizeof(p_param->hill_file));
    }
    else if (strcasecmp(key, "herg_file") == 0){
      strncpy( p_param->herg_file, value, sizeof(p_param->herg_file));
    }
    else if (strcasecmp(key, "cvar_file") == 0){
      strncpy( p_param->cvar_file, value, sizeof(p_param->cvar_file));
    }
    else if (strcasecmp(key, "mutation_type") == 0){
      strncpy( p_param->mutation_type, value, sizeof(p_param->mutation_type));
    }
    else if (strcasecmp(key, "steady_states_init_vals_file") == 0 && strlen(value) > 0){
      strncpy( p_param->steady_states_init_vals_file, value, sizeof(p_param->steady_states_init_vals_file));
    }
    else if (strcasecmp(key, "is_postprocessing") == 0){
      p_param->is_postprocessing = strtol( value, NULL, 10 );
    }
    else if (strcasecmp(key, "is_cvar") == 0){
      p_param->is_cvar = strtol( value, NULL, 10 );
    }
    else if (strcasecmp(key, "stimulus_duration") == 0) {
      p_param->stim_dur = strtod( value, NULL);
    }
    else if (strcasecmp(key, "stimulus_amplitude_scale") == 0) {
      p_param->stim_amp_scale = strtod( value, NULL);
    }
#ifdef TISSUE
    else if (strcasecmp(key, "diffusion_scale") == 0) {
      p_param->diffusion_scale = strtod( value, NULL);
    }
    else if (strcasecmp(key, "diffusion_scale_fiber") == 0) {
      p_param->diffusion_scale_fiber = strtod( value, NULL);
    }
    else if (strcasecmp(key, "tmax") == 0) {
      p_param->tmax = strtod( value, NULL);
    }
    else if (strcasecmp(key, "dimension") == 0) {
      p_param->dimension = strtol( value, NULL, 10);
    }
    else if (strcasecmp(key, "mesh_type") == 0){
      strncpy( p_param->mesh_type, value, sizeof(p_param->mesh_type));
    }
    else if (strcasecmp(key, "output_mesh_type") == 0){
      strncpy( p_param->output_mesh_type, value, sizeof(p_param->output_mesh_type));
    }
    else if (strcasecmp(key, "fiber_mesh_file") == 0){
      strncpy( p_param->fiber_mesh_file, value, sizeof(p_param->fiber_mesh_file));
    }
    else if (strcasecmp(key, "heart_mesh_file") == 0){
      strncpy( p_param->heart_mesh_file, value, sizeof(p_param->heart_mesh_file));
    }
    else if (strcasecmp(key, "torso_mesh_file") == 0){
      strncpy( p_param->torso_mesh_file, value, sizeof(p_param->torso_mesh_file));
    }
    else if (strcasecmp(key, "surface_mesh_file") == 0){
      strncpy( p_param->surface_mesh_file, value, sizeof(p_param->surface_mesh_file));
    }
    else if (strcasecmp(key, "s1_nodes_file") == 0){
      strncpy( p_param->s1_nodes_file, value, sizeof(p_param->s1_nodes_file));
    }
    else if (strcasecmp(key, "s2_nodes_file") == 0){
      strncpy( p_param->s2_nodes_file, value, sizeof(p_param->s2_nodes_file));
    }
#endif
  }

  if( is_default == false ) fclose( fp_inputdeck );
  
  return 0;
}

int create_concs_directories( std::vector<double> &concs, const char *drug_name )
{
  // constants to avoid magic values
  static const char *RESULT_FOLDER_PATH = "result";
  static const double CONTROL_CONC = 0.;
  char buffer[900];
  char create_time_str[9];
  int idx;

  make_directory(RESULT_FOLDER_PATH);
  snprintf( buffer, sizeof(buffer), "%s/%s", RESULT_FOLDER_PATH, drug_name);
  if(is_file_existed(RESULT_FOLDER_PATH) == 0) make_directory(buffer);
  snprintf( buffer, sizeof(buffer), "%s/%s/%.2lf", RESULT_FOLDER_PATH, drug_name, CONTROL_CONC);
  if(is_file_existed(RESULT_FOLDER_PATH) == 0) make_directory(buffer);
  for( idx = 0; idx < concs.size(); idx++ )
  { // begin concentration loop
    snprintf( buffer, sizeof(buffer), "%s/%s/%.2lf", RESULT_FOLDER_PATH, drug_name, concs[idx] );
    if(is_file_existed(RESULT_FOLDER_PATH) == 0) make_directory(buffer);
  } // end concentration loop

  return 0;
}




/************** Start of types/drug_block_input.hpp *******************/
/************** Start of types/cvar_input.hpp *******************/


#include <functions/helper_cvode.hpp>
#include <functions/helper_math.hpp>
#include <types/cml_consts.hpp>



#include <cvode/cvode.h>

using std::map;
using std::pair;
using std::string;

std::vector<DataPoint> circ_bench(const Parameter *p_param, double Rsas, double Csas, double Lsas, double Rsat, double Csat, double Lsat, double Elvmax, double Elvmin, double meanABP, bool saved_flag)
{
    const double bcl = p_param->bcl;
    const short pace_max = p_param->pace_max;
    const short solver_type = p_param->solver_type;
    const char *user_name = p_param->user_name;
    const double dt = p_param->dt;
    const double dtw = p_param->dtw;

    Cellmodel *p_cell = new lumped_systemic();
    p_cell->initConsts();
    p_cell->CONSTANTS[10] = bcl;
    p_cell->CONSTANTS[17] = Rsas;
    p_cell->CONSTANTS[18] = Csas;
    p_cell->CONSTANTS[19] = Lsas;
    p_cell->CONSTANTS[22] = Rsat;
    p_cell->CONSTANTS[23] = Csat;
    p_cell->CONSTANTS[24] = Lsat;
    p_cell->CONSTANTS[8] = Elvmax;
    p_cell->CONSTANTS[9] = Elvmin;
    p_cell->STATES[0] = 100;
    p_cell->STATES[3] = 100;


    FILE *fp_time_series = nullptr, *fp_elastance = nullptr, *fp_last_states = nullptr, *fp_time_series_last_pace = nullptr;

    if (saved_flag) {
        char buffer[255];
        snprintf(buffer, sizeof(buffer), "result/time_series_%s.csv", user_name);
        fp_time_series = fopen(buffer, "w");

        snprintf(buffer, sizeof(buffer), "result/elastance_%s.csv", user_name);
        fp_elastance = fopen(buffer, "w");

        snprintf(buffer, sizeof(buffer), "result/last_states_%hdpaces_%s_%s.dat", pace_max, "systemic", user_name);
        fp_last_states = fopen(buffer, "w");

        snprintf(buffer, sizeof(buffer), "result/time_series_last_pace_%s.csv", user_name);
        fp_time_series_last_pace = fopen(buffer, "w");

        if (!fp_time_series || !fp_elastance || !fp_last_states || !fp_time_series_last_pace) {
            std::cerr << "File open error! Disabling saved_flag.\n";
            saved_flag = false;
        } else {
            fprintf(fp_elastance, "Time(second),EVentricle(UnitE),EAtrium(UnitE)\n");
            fprintf(fp_time_series, "Time(second),Pressure_in(TempRLC),Volume(TempCDv),Volume(TempCDa),Pressure_in(TempRLC),Q_out(TempRLC),Q_out(TempRLC),Pressure_in(TempRC)\n");
            fprintf(fp_time_series_last_pace, "Time(second),Value\n");        
        }
    }

    CVodeSolverData *p_cvode = nullptr;
    if (solver_type == 1) {
        p_cvode = new CVodeSolverData();
        init_cvode_circ(p_cvode, p_cell, 0.0, dt);
    }

    std::vector<DataPoint> raw_last_pace_data;  // Raw simulation values during last pacing
    std::vector<DataPoint> last_pace_data;      // Final aligned version (to return)

    double tcurr = 0.0;
    short pace_count = 0;
    long icount = 0;
    long imax = static_cast<long>((pace_max * bcl) / dt);
    short idx;

    double next_print_time = dtw;

    while (icount < imax) {
        if (solver_type == 0) {
            p_cell->computeRates(tcurr, p_cell->CONSTANTS, p_cell->RATES, p_cell->STATES, p_cell->ALGEBRAIC);
            solveEuler(dt, p_cell);
            tcurr += dt;
        } else if (solver_type == 1) {
          if (solve_cvode(p_cvode, p_cell, tcurr + dt, &tcurr) != 0) {
            std::cerr << "CVODE failed at t = " << tcurr << ". Returning empty result.\n";
            if (p_cvode) { clean_cvode(p_cvode); delete p_cvode; }
            delete p_cell;
            return {}; // return empty vector immediately
        }
        
        }

        if (floor(tcurr / bcl) != pace_count) pace_count++;

        if (saved_flag && tcurr >= next_print_time) {
            fprintf(fp_time_series, "%.4lf,", tcurr);
            for (idx = 0; idx < p_cell->states_size - 1; idx++)
                fprintf(fp_time_series, "%lf,", p_cell->STATES[idx]);
            fprintf(fp_time_series, "%lf\n", p_cell->STATES[idx]);

            fprintf(fp_elastance, "%.4lf,%lf,%lf\n", tcurr, p_cell->ALGEBRAIC[2], p_cell->ALGEBRAIC[8]);

            next_print_time += dtw;
        }

        
        // Collect raw last pacing data
        if (pace_count >= pace_max - 2) {
            raw_last_pace_data.push_back({std::round(tcurr * 1000.0) / 1000.0, p_cell->STATES[0]}); // 0 for Psas and 3 for Psat
        }

        icount++;
    }

    // Write final state
    if (saved_flag && fp_last_states) {
        for (idx = 0; idx < p_cell->states_size; idx++) {
            fprintf(fp_last_states, "%.16lf\n", p_cell->STATES[idx]);
        }
    }

    if(saved_flag){
        printf("pace_count = %hd\n", pace_count);
    }
    // Interpolate dtw-aligned samples from raw_last_pace_data
    if (!raw_last_pace_data.empty()) {
        double t_start = raw_last_pace_data.front().time;
        double t_end = raw_last_pace_data.back().time;
        double t_target = 0.0; // Relative time

        size_t i = 0;
        while ((t_start + t_target) <= t_end && i + 1 < raw_last_pace_data.size()) {
            // Move to correct segment
            while (i + 1 < raw_last_pace_data.size() && raw_last_pace_data[i + 1].time < t_start + t_target) {
                ++i;
            }

            if (i + 1 >= raw_last_pace_data.size()) break;

            const auto& dp1 = raw_last_pace_data[i];
            const auto& dp2 = raw_last_pace_data[i + 1];

            double t0 = dp1.time;
            double t1 = dp2.time;
            double v0 = dp1.value;
            double v1 = dp2.value;

            double alpha = (t_start + t_target - t0) / (t1 - t0);
            double v_interp = v0 + alpha * (v1 - v0);

            last_pace_data.push_back({t_target, v_interp});
            if(saved_flag) fprintf(fp_time_series_last_pace, "%.3f,%.6f\n", t_target, v_interp);
            t_target += dtw;
        }
    }

    if (p_cvode) {
        clean_cvode(p_cvode);
        delete p_cvode;
    }

    if (saved_flag) {
        fclose(fp_time_series);
        fclose(fp_elastance);
        fclose(fp_last_states);
        fclose(fp_time_series_last_pace);
    }

    delete p_cell;

    return last_pace_data;
}

void end_of_cycle_funct(short *pace_count)
{
  *pace_count += 1;
}
