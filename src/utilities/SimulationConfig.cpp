
#include "SimulationConfig.h"
#include <iostream>
#include <cmath>
#include <set>
#include <stdexcept>
#include <boost/algorithm/string.hpp>
#include "YamlUtils.h"
#include "MyTime.h"



using namespace std;

using YamlUtils::required;
using YamlUtils::optional;
using YamlUtils::getOrDefault;

extern  MyTime  myTime;
extern  bool    debug;



namespace
{
int timeFunctionIndex(const YAML::Node& node)
{
    if (!node["time_function"])
        return -1;
    const int id = required<int>(node, "time_function");
    if (id == -1)
        return -1;
    if (id <= 0)
        throw std::runtime_error("time_function must be a positive ID or -1");
    return id - 1;
}

void requireFinite(double value, const std::string& name)
{
    if (!std::isfinite(value))
        throw std::runtime_error(name + " must be finite");
}
}


/*
int SimulationConfig::dofIndex(const std::string& name, int dimension)
{
    if (dimension != 2 && dimension != 3)
        throw std::runtime_error("Spatial dimension must be 2 or 3");
    if (name == "ux") return 0;
    if (name == "uy") return 1;
    if (name == "uz" && dimension == 3) return 2;
    if (name == "p") return dimension;
    throw std::runtime_error("Invalid DOF '" + name + "' for dimension " + std::to_string(dimension));
}
*/



SimulationConfig::SimulationConfig()
{
}



SimulationConfig::~SimulationConfig()
{

}



void SimulationConfig::read(const std::string& filename, const std::string& PROBLEM_TYPE)
{
    YAML::Node root;

    try
    {
        root = YAML::LoadFile(filename);
    }
    catch (const YAML::Exception& e)
    {
        std::cout << "Error reading YAML file in SimulationConfig::read" << std::endl;
        throw std::runtime_error("Unable to read input file '" + filename + "': " + e.what() );
    }


    project_name = YamlUtils::getOrDefault<std::string>(root, "project", "untitled");


    readFiles(root);

    if(PROBLEM_TYPE == "NavierStokes_Stabilised" || PROBLEM_TYPE == "NavierStokes_Mixed" || PROBLEM_TYPE == "CompressibleFlows")
      readFluidProperties(root, PROBLEM_TYPE == "CompressibleFlows");

    readStabilisationParameters(root);

    readBodyForce(root);

    if(PROBLEM_TYPE == "NavierStokes_Mixed")
    {
        readElementProperties(root);
    }

    readBoundaryConditions(root);

    readTractionConditions(root);

    readTimeFunctions(root);

    const auto validateTimeFunction = [this](int index)
    {
        if (index != -1 && (index < 0 || static_cast<size_t>(index) >= timeFunctions.size()))
            throw std::runtime_error("Undefined time_function reference: " + std::to_string(index + 1));
    };
    validateTimeFunction(bodyForce.timeFunction);
    for (const auto& bc : boundaryConditions) validateTimeFunction(bc.timeFunction);
    for (const auto& tc : tractionConditions) validateTimeFunction(tc.timeFunction);

    readSolver(root);

    readInitialConditions(root);

    readPatchOutput(root);
}



void SimulationConfig::readFiles(const YAML::Node& root)
{
    const YAML::Node node = root["files"];

    if (!node)
    {
        throw std::runtime_error("Missing 'files' section");
    }

    meshprefix = required<std::string>(node, "mesh");

    restartfile.clear();
    if(node["restart"])
    {
        restartfile = node["restart"].as<string>();
    }

    return;
}




void SimulationConfig::readFluidProperties(const YAML::Node& root, bool allowInviscid)
{
    const YAML::Node node = root["fluid_properties"];

    if (!node)
    {
        throw std::runtime_error("Missing 'fluid_properties' section in config file");
    }

    rho = required<double>(node, "rho");
    mu  = required<double>(node, "mu");

    gasConstant = getOrDefault<double>(node, "gas_constant", 287.05);
    heatCapacityRatio = getOrDefault<double>(node, "gamma", 1.4);
    prandtl = getOrDefault<double>(node, "prandtl", 0.72);
    thermalConductivity = getOrDefault<double>(node, "thermal_conductivity", 0.0);
    requireFinite(gasConstant, "gas_constant");
    requireFinite(heatCapacityRatio, "gamma");
    requireFinite(prandtl, "prandtl");
    requireFinite(thermalConductivity, "thermal_conductivity");
    if(gasConstant <= 0.0 || heatCapacityRatio <= 1.0 || prandtl <= 0.0 || thermalConductivity < 0.0)
        throw std::runtime_error("Invalid compressible gas/thermal properties");

    requireFinite(rho, "rho");
    requireFinite(mu, "mu");

    if (rho <= 0.0)
    {
        throw std::runtime_error("rho must be positive");
    }

    if (mu < 0.0 || (!allowInviscid && mu == 0.0))
    {
        throw std::runtime_error(allowInviscid ? "mu must be nonnegative" : "mu must be positive");
    }

    return;
}


void SimulationConfig::readStabilisationParameters(const YAML::Node& root)
{
    const YAML::Node node = root["stabilisation_parameters"];

    stabilisation.tauSUPG = 1.0;
    stabilisation.tauDC   = 1.0;
    stabilisation.tauPSPG = 1.0;
    stabilisation.tauLSIC = 0.0;
    
    if (!node)
    {
        return;
    }

    if(node["tau_SUPG"])
    {
        stabilisation.tauSUPG = node["tau_SUPG"].as<double>();
    }
    if(node["tau_PSPG"])
    {
        stabilisation.tauPSPG = node["tau_PSPG"].as<double>();
    }
    if(node["tau_LSIC"])
    {
        stabilisation.tauLSIC = node["tau_LSIC"].as<double>();
    }

    stabilisation.tauDC = getOrDefault<double>(node, "tau_DC", 1.0);
    requireFinite(stabilisation.tauDC, "tau_DC");
    requireFinite(stabilisation.tauSUPG, "tau_SUPG");
    requireFinite(stabilisation.tauPSPG, "tau_PSPG");
    requireFinite(stabilisation.tauLSIC, "tau_LSIC");
    if (stabilisation.tauSUPG < 0 || stabilisation.tauPSPG < 0 || stabilisation.tauLSIC < 0 || stabilisation.tauDC < 0)
        throw std::runtime_error("Stabilisation parameters must be nonnegative");
    return;
}



void SimulationConfig::readBodyForce(const YAML::Node& root)
{
    const YAML::Node node = root["body_force"];

    bodyForce.fx.initialise("0.0") ;
    bodyForce.fy.initialise("0.0") ;
    bodyForce.fz.initialise("0.0") ;
    bodyForce.timeFunction = -1;

    if (!node)
    {
        return;
    }


    if(node["fx"])
    {
        bodyForce.fx.initialise(node["fx"].as<string>());
    }
    if(node["fy"])
    {
        bodyForce.fy.initialise(node["fy"].as<string>());
    }
    if(node["fz"])
    {
        bodyForce.fz.initialise(node["fz"].as<string>());
    }

    // C++ uses 0-based indexing, but the YAML config file uses 1-based indexing.
    bodyForce.timeFunction = timeFunctionIndex(node);

    return;
}



void SimulationConfig::readElementProperties(const YAML::Node& root)
{
    const YAML::Node node = root["element_properties"];

    if (!node)
    {
        throw std::runtime_error("Missing 'element_properties' section");
    }

    if (!node["type"])
    {
        throw std::runtime_error("Missing 'element_properties.type'");
    }

    elementType = node["type"].as<std::string>();

    return;
}





void SimulationConfig::readBoundaryConditions(const YAML::Node& root)
{
    const YAML::Node boundaries = root["boundary_conditions"];

    if (!boundaries)
    {
        throw std::runtime_error("Missing 'boundary_conditions' section");
    }

    boundaryConditions.clear();


    if (!boundaries.IsMap())
        throw std::runtime_error("boundary_conditions must be a map");

    for(const auto& entry : boundaries)
    {
        const std::string label = entry.first.as<std::string>();

        const YAML::Node boundary = entry.second;

        // wall BC (for CFD)
        // -----------------------------------------
        if (boundary["wall"])
        {
            BoundaryCondition bc;

            bc.patch_label = label;
            bc.dof_name     = "wall";

            boundaryConditions.emplace_back(std::move(bc));

            // A wall may also prescribe temperature.
        }

        // fixed BC (for solid mechanics)
        // -----------------------------------------
        if (boundary["fixed"])
        {
            BoundaryCondition bc;

            bc.patch_label = label;
            bc.dof_name    = "fixed";

            boundaryConditions.emplace_back(std::move(bc));

            continue;
        }

        // Velocity
        // -----------------------------------------
        if(boundary["ux"])
        {
            const YAML::Node bcNode = boundary["ux"];

            BoundaryCondition bc;

            bc.patch_label        = label;
            bc.dof_name     = "ux";
            bc.expression   = required<std::string>(bcNode, "value");
            myMathFunction expressionCheck(bc.expression);
            bc.timeFunction = timeFunctionIndex(bcNode);

            boundaryConditions.emplace_back(std::move(bc));
        }
        if(boundary["uy"])
        {
            const YAML::Node bcNode = boundary["uy"];

            BoundaryCondition bc;

            bc.patch_label        = label;
            bc.dof_name     = "uy";
            bc.expression   = required<std::string>(bcNode, "value");
            myMathFunction expressionCheck(bc.expression);
            bc.timeFunction = timeFunctionIndex(bcNode);

            boundaryConditions.emplace_back(std::move(bc));
        }
        if(boundary["uz"])
        {
            const YAML::Node bcNode = boundary["uz"];

            BoundaryCondition bc;

            bc.patch_label        = label;
            bc.dof_name     = "uz";
            bc.expression   = required<std::string>(bcNode, "value");
            myMathFunction expressionCheck(bc.expression);
            bc.timeFunction = timeFunctionIndex(bcNode);

            boundaryConditions.emplace_back(std::move(bc));
        }

        if(boundary["p"])
        {
            const YAML::Node bcNode = boundary["p"];

            BoundaryCondition bc;

            bc.patch_label        = label;
            bc.dof_name     = "p";
            bc.expression   = required<std::string>(bcNode, "value");
            myMathFunction expressionCheck(bc.expression);
            bc.timeFunction = timeFunctionIndex(bcNode);

            boundaryConditions.emplace_back(std::move(bc));
        }


        if(boundary["T"])
        {
            const YAML::Node bcNode = boundary["T"];
            BoundaryCondition bc;
            bc.patch_label = label;
            bc.dof_name = "T";
            bc.expression = required<std::string>(bcNode, "value");
            myMathFunction expressionCheck(bc.expression);
            bc.timeFunction = timeFunctionIndex(bcNode);
            boundaryConditions.emplace_back(std::move(bc));
        }

        if(boundary["q1"])
        {
            const YAML::Node bcNode = boundary["q1"];

            BoundaryCondition bc;

            bc.patch_label        = label;
            bc.dof_name     = "q1";
            bc.expression   = required<std::string>(bcNode, "value");
            myMathFunction expressionCheck(bc.expression);
            bc.timeFunction = timeFunctionIndex(bcNode);

            boundaryConditions.emplace_back(std::move(bc));
        }
        if(boundary["q2"])
        {
            const YAML::Node bcNode = boundary["q2"];

            BoundaryCondition bc;

            bc.patch_label        = label;
            bc.dof_name     = "q2";
            bc.expression   = required<std::string>(bcNode, "value");
            myMathFunction expressionCheck(bc.expression);
            bc.timeFunction = timeFunctionIndex(bcNode);

            boundaryConditions.emplace_back(std::move(bc));
        }
        if(boundary["q3"])
        {
            const YAML::Node bcNode = boundary["q3"];

            BoundaryCondition bc;

            bc.patch_label        = label;
            bc.dof_name     = "q3";
            bc.expression   = required<std::string>(bcNode, "value");
            myMathFunction expressionCheck(bc.expression);
            bc.timeFunction = timeFunctionIndex(bcNode);

            boundaryConditions.emplace_back(std::move(bc));
        }
        if(boundary["q4"])
        {
            const YAML::Node bcNode = boundary["q4"];

            BoundaryCondition bc;

            bc.patch_label        = label;
            bc.dof_name     = "q4";
            bc.expression   = required<std::string>(bcNode, "value");
            myMathFunction expressionCheck(bc.expression);
            bc.timeFunction = timeFunctionIndex(bcNode);

            boundaryConditions.emplace_back(std::move(bc));
        }
        if(boundary["q5"])
        {
            const YAML::Node bcNode = boundary["q5"];

            BoundaryCondition bc;

            bc.patch_label        = label;
            bc.dof_name     = "q5";
            bc.expression   = required<std::string>(bcNode, "value");
            myMathFunction expressionCheck(bc.expression);
            bc.timeFunction = timeFunctionIndex(bcNode);

            boundaryConditions.emplace_back(std::move(bc));
        }



    }

    return;
}




void SimulationConfig::readTractionConditions(const YAML::Node& root)
{
    tractionConditions.clear();
    const YAML::Node tractions = root["traction_conditions"];

    if (!tractions)
    {
        return;
    }

    tractionConditions.clear();

    if (!tractions.IsMap())
        throw std::runtime_error("traction_conditions must be a map");

    for(const auto& entry : tractions)
    {
        const std::string label = entry.first.as<std::string>();

        const YAML::Node traction = entry.second;

        TractionCondition tc;

        tc.patch_label = label;

        if (!traction["expressions"])
        {
            throw std::runtime_error("Missing 'expressions' for traction condition '" + label + "'");
        }

        if (!traction["expressions"].IsSequence() || traction["expressions"].size() < 2 || traction["expressions"].size() > 3)
            throw std::runtime_error("Traction expressions must contain 2 or 3 components");

        for (const auto& exprNode : traction["expressions"])
        {
            const auto expression = exprNode.as<std::string>();
            myMathFunction expressionCheck(expression);
            tc.expressions.push_back(expression);
        }

        tc.timeFunction = timeFunctionIndex(traction);

        tractionConditions.push_back(std::move(tc));
    }

    return;
}




void SimulationConfig::readSolver(const YAML::Node& root)
{
    const YAML::Node node = root["solver"];

    if(!node)
    {
        throw std::runtime_error("Missing 'solver' section in the config file");
    }


    if(node["solver_type"])
    {
        solverparams.solver_type = node["solver_type"].as<std::string>();
    }

    solverparams.newtonLineSearch = getOrDefault<bool>(node, "newton_line_search", true);

    solverparams.schemeType = 0;
    if(node["scheme_type"])
    {
        solverparams.schemeType = node["scheme_type"].as<int>();
    }


    if(!node["time_scheme"])
    {
        throw std::runtime_error("Missing 'time_scheme' section in the config file");
    }
    solverparams.timeScheme = node["time_scheme"].as<std::string>();


    solverparams.spectralRadius = 0.0;
    if (node["spectral_radius"])
    {
        solverparams.spectralRadius = node["spectral_radius"].as<double>();
    }


    solverparams.abs_tol = 1.0e-6;
    if (node["abs_tol"])
    {
        solverparams.abs_tol = node["abs_tol"].as<double>();
    }


    solverparams.rel_tol = 1.0e-6;
    if (node["rel_tol"])
    {
        solverparams.rel_tol = node["rel_tol"].as<double>();
    }


    solverparams.timeFinal = 1.0;
    if (node["final_time"])
    {
        solverparams.timeFinal = node["final_time"].as<double>();
    }


    if (node["time_step"])
    {
        const auto timesteps = node["time_step"];

        if (!timesteps.IsSequence())
        {
            throw std::runtime_error("time_step must be a sequence of time step values : [dt, dt_min, dt_max]");
        }

        myTime.set(timesteps[0].as<double>(), timesteps.size() > 1 ? timesteps[1].as<double>() : timesteps[0].as<double>()
            , timesteps.size() > 2 ? timesteps[2].as<double>() : timesteps[0].as<double>());
    }

    solverparams.stepsMax = 1000;
    if (node["maximum_steps"])
    {
        solverparams.stepsMax = node["maximum_steps"].as<int>();
    }


    solverparams.iterationsMax = 10;
    if (node["maximum_iterations"])
    {
        solverparams.iterationsMax = node["maximum_iterations"].as<int>();
    }


    solverparams.tolerance = 1e-6;
    if (node["tolerance"])
    {
        solverparams.tolerance = node["tolerance"].as<double>();
    }


    solverparams.outputFrequency = 1;
    if (node["output_frequency"])
    {
        solverparams.outputFrequency = node["output_frequency"].as<int>();
    }


    debug = false;
    if (node["debug"])
    {
        debug = ( node["debug"].as<int>() == 1 );
    }


    requireFinite(solverparams.spectralRadius, "spectral_radius");
    requireFinite(solverparams.abs_tol, "abs_tol");
    requireFinite(solverparams.rel_tol, "rel_tol");
    requireFinite(solverparams.tolerance, "tolerance");
    requireFinite(solverparams.timeFinal, "final_time");
    if (solverparams.outputFrequency <= 0)
        throw std::runtime_error("output_frequency must be positive");
    if (solverparams.timeFinal < 0)
        throw std::runtime_error("time_step must be positive and final_time nonnegative");
    if (solverparams.stepsMax <= 0 || solverparams.iterationsMax <= 0)
        throw std::runtime_error("maximum_steps and maximum_iterations must be positive");
    if (solverparams.abs_tol <= 0 || solverparams.rel_tol <= 0 || solverparams.tolerance <= 0)
        throw std::runtime_error("Solver tolerances must be positive");
    if (solverparams.spectralRadius < 0 || solverparams.spectralRadius > 1)
        throw std::runtime_error("spectral_radius must be between 0 and 1");

    // update time functions
    for(auto& tmf : timeFunctions)
      tmf->update();

    return;
}







void SimulationConfig::readInitialConditions(const YAML::Node& root)
{
    initialConitions.clear();
    const YAML::Node node = root["initial_conditions"];

    if (!node)
    {
        // Zero initial velocity by default.
        return;
    }

    if (!node.IsMap())
        throw std::runtime_error("initial_conditions must be a map");
    std::set<std::string> seen;

    for(auto& entry : node)
    {
        InitialCondition ic;

        ic.dof_name = entry.first.as<std::string>();

        ic.function.initialise(entry.second.as<std::string>());

        initialConitions.push_back(std::move(ic));
    }

    return;
}



void SimulationConfig::readPatchOutput(const YAML::Node& root)
{
    const YAML::Node node = root["patches_output"];

    patches_output.clear();

    if (!node)
    {
        return;
    }


    if (!node.IsSequence())
    {
        throw std::runtime_error("'patches_output' must be a sequence");
    }


    for (const auto& patch : node)
    {
        cout << "patch = " << patch << endl;

        patches_output.push_back(patch.as<std::string>());
    }

    return;
}



void SimulationConfig::readTimeFunctions(const YAML::Node& root)
{
    const YAML::Node node = root["time_functions"];

    timeFunctions.clear();

    if (!node)
    {
        throw std::runtime_error("Missing 'time_functions' section in the config file");
    }

    if (!node.IsMap())
    {
        throw std::runtime_error("'time_functions' must be a map");
    }


    timeFunctions.resize(node.size());

    for (const auto& entry : node)
    {
        int id = entry.first.as<int>();

        if(id <= 0)
        {
            throw std::runtime_error("Time function ID must be positive: " + std::to_string(id));
        }

        id -= 1; // C++ uses 0-based indexing, but the YAML config file uses 1-based indexing.

        if (static_cast<size_t>(id) >= timeFunctions.size())
            throw std::runtime_error("Time function IDs must be contiguous from 1");
        if (timeFunctions[id])
            throw std::runtime_error("Duplicate time function ID: " + std::to_string(id + 1));
        timeFunctions[id] = make_unique<TimeFunction>();
        timeFunctions[id]->setID(id);


        const YAML::Node intervals = entry.second;


        if (!intervals.IsSequence())
        {
            throw std::runtime_error("Time function " + std::to_string(id + 1) + " must be a sequence");
        }


        for (const auto& row : intervals)
        {
            // t0 + t1 + 8 parameters = 10
            if (!row.IsSequence() || row.size() != 10)
            {
                throw std::runtime_error("Each interval in time function " + std::to_string(id + 1) + " must contain exactly 10 values");
            }

            const auto values = row.as<std::vector<double>>();
            for (double value : values) requireFinite(value, "Time function parameter");
            if (values[0] >= values[1])
                throw std::runtime_error("Time function interval must have t0 < t1");
            for (size_t i = 0; i < timeFunctions[id]->t0.size(); ++i)
                if (values[0] < timeFunctions[id]->tf[i] && values[1] > timeFunctions[id]->t0[i])
                    throw std::runtime_error("Time function intervals must not overlap");
            timeFunctions[id]->addTimeBlock(values);
        }

    }

    return;
}