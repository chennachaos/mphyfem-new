
#ifndef incl_SimulationConfig_h
#define incl_SimulationConfig_h


#include <vector>
#include <string>
#include <optional>
#include <memory>
#include <yaml-cpp/yaml.h>
#include "myMathFunction.h"
#include "TimeFunction.h"
#include "MyTime.h"

using namespace std;


struct BodyForce
{
    int timeFunction = -1;
    myMathFunction  fx, fy, fz;

};


struct BoundaryCondition
{
    string           patch_label;         // label of the boundary patch
    string           dof_name;            // specified DOF
    string           expression;          // expressions for specified boundary conditions
    int              timeFunction = -1;   // time function numbers
};



struct  TractionCondition
{
    string           patch_label;
    vector<string>   expressions;         // expressions for specified traction values
    int              timeFunction = -1;   // time function numbers
};



struct InitialCondition
{
    string           dof_name;
    myMathFunction   function;           // expressions for specified value
};



struct SolverParameters
{
    int schemeType = 0;
    bool newtonLineSearch = true; // 2D primitive-variable Newton backtracking

    std::string solver_type;

    std::string timeScheme = "STEADY";

    double spectralRadius = 0.0;

    double  abs_tol = 1.0e-6;
    double  rel_tol = 1.0e-6;

    double timeFinal = 0.0;

    int stepsMax = 0;
    int iterationsMax = 0;

    double tolerance = 0.0;

    int outputFrequency = 1;

    //MyTime  myTime;
};


struct StabilisationParameters
{
    double tauSUPG = 1.0;
    double tauDC   = 1.0; // Dimensionless residual-based discontinuity-capturing strength
    double tauPSPG = 0.0;
    double tauLSIC = 0.0;
};



class SimulationConfig
{
public:

    // General
    std::string  project_name;
    std::string  meshprefix;
    std::string  restartfile;


    // Fluid
    double rho = 0.0;
    double mu  = 0.0;

    // Calorically perfect gas, constant transport properties.
    double gasConstant = 287.05;
    double heatCapacityRatio = 1.4;
    double prandtl = 0.72;
    double thermalConductivity = 0.0; // zero: derive mu*cp/Pr



    // Stabilisation parameters
    StabilisationParameters  stabilisation;


    // Body force
    BodyForce bodyForce;


    // Elements
    std::string elementType;


    // Boundary conditions
    std::vector<BoundaryCondition>  boundaryConditions;


    // Traction conditions
    std::vector<TractionCondition>  tractionConditions;


    // Time functions
    //std::map<int, TimeFunction>  timeFunctions;
    vector<unique_ptr<TimeFunction> > timeFunctions;


    // Solver
    SolverParameters solverparams;


    // Initial conditions
    //std::vector<myMathFunction>   initialConitions;
    std::vector<InitialCondition>   initialConitions;
  

    // Output
    std::vector<std::string>  patches_output;


    SimulationConfig();

    ~SimulationConfig();

    void read(const std::string& filename, const std::string& PROBLEM_TYPE);

    // Resolve pressure and velocity DOFs using the mesh dimension.
    //static int dofIndex(const std::string& name, int dimension);

private:

    void readFiles(const YAML::Node& root);

    void readFluidProperties(const YAML::Node& root, bool allowInviscid = false);

    void readStabilisationParameters(const YAML::Node& root);

    void readBodyForce(const YAML::Node& root);

    void readElementProperties(const YAML::Node& root);

    void readBoundaryConditions(const YAML::Node& root);

    void readTractionConditions(const YAML::Node& root);

    void readTimeFunctions(const YAML::Node& root);

    void readSolver(const YAML::Node& root);

    void readInitialConditions(const YAML::Node& root);

    void readPatchOutput(const YAML::Node& root);


};




#endif

