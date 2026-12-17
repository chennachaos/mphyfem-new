#include "femStructures.h"
#include <algorithm>
#include <chrono>
#include "util.h"
#include <boost/algorithm/string.hpp>
#include <unordered_map>
#include "MyTime.h"
#include "TimeFunction.h"
#include "QuadratureUtil.h"
#include "BasisFunctionsLagrange.h"
#include "myIDmaps.h"
#include "NewLagrangeElement.h"


extern  MyTime  myTime;
extern  bool    debug;

using namespace std;



femStructures::femStructures()
{
    MPI_Comm_size(MPI_COMM_WORLD, &n_mpi_procs);
    MPI_Comm_rank(MPI_COMM_WORLD, &this_mpi_proc);

    PROBLEM_TYPE = "Structural_Mechanics";

    ndof = 0; fileCount = 0;
    ntotdofs = 0;

    computerTimeAssembly = computerTimeSolver = computerTimePostprocess = computerTimePattern = computerTimeTimeLoop = 0.0;

    BEZIER_ELEMENTS = false;

    SOLVER_TYPE = SOLVER_TYPE_SOLIDS_IMPLICIT;

    dir_name = get_current_dir_name();
    vector<string>  stringlist;
    boost::algorithm::split(stringlist, dir_name, boost::is_any_of("/"), boost::token_compress_on);
    for(auto& str: stringlist)  boost::trim(str);
    dir_name = stringlist[stringlist.size()-1];

}


femStructures::~femStructures()
{
    //cout << " femStructures::~femStructures() " << this_mpi_proc << endl;

    //deallocatePetscObjects();

    //cout << " femStructures::~femStructures() " << this_mpi_proc << endl;
}




int  femStructures::deallocatePetscObjects()
{
  //solverPetsc->free();

  return 0;
}






int femStructures::readConfiguration(string& config_fname)
{
    PetscPrintf(MPI_COMM_WORLD, " femStructures::readConfiguration \n");

    ifstream  infile(config_fname);

    if(infile.fail())
    {
       cout << " Could not open config file in femStructures::readConfiguration " << endl;
       exit(-1);
    }

    config.read(config_fname, PROBLEM_TYPE);

    string fname = "./inputs/" + config.meshprefix + ".msh";
    readInputGMSH(fname);


    YAML::Node root = YAML::LoadFile(config_fname);

    readDomains(root);

    readElementProps(root);

    readMaterialProps(root);

    readNodalForces(root);


    PetscPrintf(MPI_COMM_WORLD, " Configuration file is successfully read \n");

    return 0;
}




int  femStructures::readDomains(const YAML::Node& root)
{
    const auto& domains = root["domains"];

    if(!domains)
    {
        throw std::runtime_error("Missing 'domains' section in config file");
    }

    for(const auto&  entry : domains)
    {
        string  name = entry.first.as<string>();
        cout << "name = " << name << endl;

        for(auto& dom : mesh->Domains)
        {
          cout << " domain label = " << name << '\t' << dom->getLabel() << endl;
          if( name.compare( dom->getLabel() ) == 0 )
          {
            dom->matId  = entry.second["material"].as<int>();
            dom->elemId = entry.second["element"].as<int>();
          }
        }
    }


    return 0;
}





int  femStructures::readElementProps(const YAML::Node& root)
{
    const auto& elements = root["elements"];

    if(!elements)
    {
        throw std::runtime_error("Missing 'elements' section in config file");
    }

    if(!elements.IsSequence())
    {
        throw std::runtime_error("'elements' must be a YAML sequence");
    }

    std::set<int> usedIds;

    for(std::size_t i = 0; i < elements.size(); ++i)
    {
        const YAML::Node elem = elements[i];

        const std::string context = "elements[" + std::to_string(i) + "]";

        if(!elem.IsMap())
        {
          throw std::runtime_error(context + " must be a YAML mapping.");
        }

        // check mandatory fields
        for(const auto& key : {"id", "type", "data"})
        {
          if(!elem[key] || elem[key].IsNull())
          {
            throw std::runtime_error(context + ": missing mandatory field '" + key + "'.");
          }
        }
        
        ElementTypeData *ed = new ElementTypeData();

        try
        {
            ed->id            = elem["id"].as<int>();
            ed->elemTypeName  = elem["type"].as<std::string>();
            ed->elemData      = elem["data"].as<std::vector<double>>();

            ed->elemTypeNameNum = getElementID_Standard(ed->elemTypeName);
        }
        catch(const YAML::Exception& e)
        {
          throw std::runtime_error(context + ": invalid mandatory field: " + e.what());
        }

        // validate ID
        if(ed->id < 1)
        {
          throw std::runtime_error(context + ": id must be positive.");
        }


        if (!usedIds.insert(ed->id).second)
        {
            throw std::runtime_error(context + ": duplicate element id " + std::to_string(ed->id));
        }

        // Validate element type
        if (ed->elemTypeName.empty())
        {
            throw std::runtime_error(context + ": elemTypeName cannot be empty.");
        }

        // Validate data
        if (!elem["data"].IsSequence() || ed->elemData.empty())
        {
            throw std::runtime_error(context + ": data must be a non-empty sequence.");
        }

        // Optional fields
        try
        {
            if (elem["behaviour"])
            {
                ed->behaviour = elem["behaviour"].as<std::string>();
            }

            if (elem["thickness"])
            {
                ed->thickness = elem["thickness"].as<double>();

                // overwrite thickness to 1.0 if the 2D behaviour is plane-strain
                if(ed->behaviour == "pstrain")
                  ed->thickness = 1.0;
            }
        }
        catch (const YAML::Exception& e)
        {
            throw std::runtime_error(context + ": invalid optional field: " + e.what());
        }

        if(elem["thickness"] && ed->thickness <= 0.0)
        {
            throw std::runtime_error(context + ": thickness must be positive.");
        }

        ElementTypeDataList.push_back(std::move(ed));
    }


    for (const auto& elem : ElementTypeDataList)
    {
        elementTypeMap.emplace(elem->id, elem);
    }

    // Access
    const auto& elem = elementTypeMap.at(1);

    /*
    for (const auto& elem : ElementTypeDataList)
    {
        std::cout << "Element ID: " << elem.id << '\n';
        std::cout << "Element Type: " << elem.type << '\n';
    
        for (double value : elem.data)
        {
            std::cout << value << " ";
        }
    
        std::cout << '\n';
    }
    */

    return 0;
}



int  femStructures::readMaterialProps(const YAML::Node& root)
{
    // TODO : complete this function by adding materials folder
    /*
    const auto& matls = root["materials"];

    if(!matls)
    {
        throw std::runtime_error("Missing 'materials' section in config file");
    }

    if(!matls.IsSequence())
    {
        throw std::runtime_error("'materials' must be a YAML sequence");
    }

    std::set<int> usedIds;



    for(std::size_t i = 0; i < matls.size(); ++i)
    {
        const YAML::Node mat = matls[i];

        const std::string context = "materials[" + std::to_string(i) + "]";

        if (!mat.IsMap())
        {
            throw std::runtime_error(context + " must be a YAML mapping.");
        }

        // Check mandatory fields
        for (const auto& key : {"id", "name", "density", "data"})
        {
            if (!mat[key] || mat[key].IsNull())
            {
                throw std::runtime_error(context + ": missing mandatory field '" + key + "'.");
            }
        }

        MaterialData md;

        try
        {
            md.id = mat["id"].as<int>();
            md.name = mat["name"].as<std::string>();
            md.density = mat["density"].as<double>();
            md.data = mat["data"].as<std::vector<double>>();
        }
        catch (const YAML::Exception& e)
        {
            throw std::runtime_error(
                context + ": invalid material field: " +
                e.what());
        }

        // Validate ID
        if (md.id < 1)
        {
            throw std::runtime_error(context + ": id must be positive.");
        }

        if (!usedIds.insert(md.id).second)
        {
            throw std::runtime_error(context + ": duplicate material id " +std::to_string(md.id));
        }

        // Validate material name
        if (md.name.empty())
        {
            throw std::runtime_error(context + ": name cannot be empty.");
        }

        // Validate density
        if (!std::isfinite(md.density) || md.density < 0.0)
        {
            throw std::runtime_error(context + ": density must be finite and non-negative.");
        }

        // Validate data
        if (!mat["data"].IsSequence() || md.data.empty())
        {
            throw std::runtime_error(context + ": data must be a non-empty sequence.");
        }

        for (double value : md.data)
        {
            if (!std::isfinite(value))
            {
                throw std::runtime_error(context + ": data contains a non-finite value.");
            }
        }

        materials.push_back(std::move(md));
    }
    */

    return 0;
}



int  femStructures::readNodalForces(const YAML::Node& root)
{
    const auto& groups = root["nodal_forces"];

    if (groups && groups.IsSequence())
    {
        for (const auto& group : groups)
        {
            NodalForces nf;
    
            nf.timeFunction = group["time_function"].as<int>();

            for (const auto& force : group["forces"])
            {
                nf.data.emplace_back(
                    force[0].as<int>() - 1, // 0-based indexing
                    force[1].as<int>() - 1, // 0-based indexing
                    force[2].as<double>()
                );
            }
    
            nodalForceGroups.push_back(std::move(nf));
        }
    }

    /*
    // Code for accessing the nodalForceGroups
    //
    for (const auto& group : nodalForceGroups)
    {
        int timeFunctionNum = group.timeFunctionNum;
    
        for (const auto& [nodeId, dof, value] : group.data)
        {
            // Apply force using timeFunctionNum
        }
    }
    
    for (std::size_t i = 0; i < nodalForceGroups.size(); ++i)
    {
        const auto& group = nodalForceGroups[i];
    
        for (const auto& force : group.data)
        {
            int nodeId = std::get<0>(force);
            int dof    = std::get<1>(force);
            double val = std::get<2>(force);
    
            // Process nodal force
        }
    }
    */

    return 0;
}





int  femStructures::readInputGMSH(string& fname)
{
    PetscPrintf(MPI_COMM_WORLD, " femStructures::readInputGMSH \n");

    mesh = make_shared<myMesh>();

    mesh->readInputGMSH(fname);

    ndim = mesh->getDimension();
    if(ndim == 1) ndim += 1;

    PetscPrintf(MPI_COMM_WORLD, " femStructures::readInputGMSH \n");

    return 0;
}






int femStructures::prepareInputData()
{
    if(debug)  PetscPrintf(MPI_COMM_WORLD, "\n\n  femStructures::prepareInputData()  .... STARTED ...\n\n");


    mesh->plotMesh();
    mesh->checkBoundaryElementQuadraturePoints();
    mesh->plotBoundaryElements();


    // prepare data for working with boundary patches
    for (const auto& patch : mesh->BoundaryPatches)
      patchesByLabel.emplace(patch->getLabel(), patch.get());

    cout << "patch_label = ";
    printVector(config.patches_output);

    for(const auto& patch_label : config.patches_output)
    {
      cout << "patch_label = " << patch_label << endl;

        const auto it = patchesByLabel.find(patch_label);
        if (it == patchesByLabel.end())
            throw std::runtime_error("Boundary patch not found: " + patch_label);
        it->second->openOutputFile();
    }


    if(debug && (this_mpi_proc == 0) )
    {
        cout << " Boundary patches ...... " << endl;
        cout << " -------------------------- " << endl;
        cout << endl;
        // add boundary Conditions
        //for(auto& bpt : mesh->BoundaryPatches)
          //bpt->printData();

        cout << " Boundary conditions ...... " << endl;
        cout << " -------------------------- " << endl;
        cout << endl;

        for(auto&  bc : config.boundaryConditions)
        {
            cout << " Patch              = " << bc.patch_label << endl;
            cout << " dof_name           = " << bc.dof_name << endl;
            cout << " expression         = " << bc.expression << endl;
            cout << " timeFunction       = " << bc.timeFunction << endl;
            cout << endl;
            cout << endl;
        }
    }

    ///////////////////////////////////////////////////////////////////
    //
    // set solution variables
    //
    ///////////////////////////////////////////////////////////////////

    int  idd = ElementTypeDataList[0]->getElemTypeNameNum();
    //cout << "idd = " << idd << endl;

    // ndof = ndim for continuum elements
    ndof = ndim;

    if( idd == ELEM_TRUSS_2D )
    {
      ndof = 2;
    }
    else if( idd == ELEM_TRUSS_3D )
    {
      ndof = 3;
    }
    else if( (idd == ELEM_BEAM_2D_2NODED) || (idd == ELEM_BEAM_2D_3NODED) )
    {
      ndim = 2;
      ndof = 3;
    }
    else if( (idd == ELEM_BEAM_3D_2NODED) || (idd == ELEM_BEAM_3D_3NODED) )
    {
      ndim = 3;
      ndof = 6;
    }
    else if( idd == ELEM_SHELL_FLAT_QUAD4 )
    {
      ndof = 6;
    }

    PetscPrintf(MPI_COMM_WORLD, " nElem_global       = %d \n", mesh->nElem_global);
    PetscPrintf(MPI_COMM_WORLD, " nNode_global       = %d \n", mesh->nNode_global);
    PetscPrintf(MPI_COMM_WORLD, " ndim               = %d \n", ndim);
    PetscPrintf(MPI_COMM_WORLD, " ndof               = %d \n", ndof);



    DofLayout.insert({"ux", 0});
    DofLayout.insert({"vx", 0});
    DofLayout.insert({"uy", 1});
    DofLayout.insert({"vy", 1});

    if(ndim == 3)
    {
      DofLayout.insert({"uz", 2});
      DofLayout.insert({"vz", 2});
    }

    ///////////////////////////////////////////////////////////////////
    //
    ///////////////////////////////////////////////////////////////////

    // Build domain tag-to-index mapping
    std::unordered_map<int, int> domainMap;

    cout << " mesh->Domains.size() = " << mesh->Domains.size() << endl;
  
    domainMap.reserve(mesh->Domains.size());
  
    for(int ii=0; ii<mesh->Domains.size(); ++ii)
    {
      cout << " ii = " << mesh->Domains[ii]->getTag() << endl;
      domainMap.emplace(mesh->Domains[ii]->getTag(), ii);
    }

    int ii, jj, kk, ee, nn, ind, n1, n2, dof, tag, index, matId=0, elemId=0, npElem;

    vector<int>  nodeNums, vecTemp;

    elems.reserve(mesh->getNumElemGlobal());

    for(ee=0;ee<mesh->getNumElemGlobal();ee++)
    {
      nodeNums = mesh->elemConn[ee];
      //printVector(elemConn[ee]);

      tag = mesh->domainElemTag[ee];

      cout << "ee = " << ee << '\t' << tag << endl;

      const auto it = domainMap.find(tag);
  
      if (it == domainMap.end())
      {
          throw std::runtime_error("Invalid domain tag: " + std::to_string(tag));
      }
      const auto& domain = *mesh->Domains[it->second];

      matId  = domain.matId - 1; // Convert to 0-based index
      elemId = domain.elemId - 1; // Convert to 0-based index

      cout << "matId  = " << matId  << endl;
      cout << "elemId = " << elemId << endl;

      auto* elemTypeData = ElementTypeDataList.at(elemId);
      // TODO: read material data from the config file and create a MaterialBase object for each material type.
      // For now, we will just set matlData to nullptr. 
      //auto* matlData     = MatlDataList.at(matId);

      // Create the element
      std::unique_ptr<ElementBase> elem( NewLagrangeElement(elemTypeData->getElemTypeNameNum()) );
  
      if (!elem)
      {
          throw std::runtime_error("Element creation failed");
      }

      elem->elenum       = ee;
      elem->nodeNums     = nodeNums;

      elem->elmType      = elemId;
      elem->matType      = matId;
      elem->secType      = 1;

      elem->SolnData     = &(SolnData);
      //elem->MatlData     = matlData;
      elem->ElemTypeData = elemTypeData;
      elem->mesh         = mesh;

      cout << "elem->elmType = " << elem->elmType << endl;

      elem->prepareElemData();

      elems.push_back(std::move(elem));
    }

    PetscPrintf(MPI_COMM_WORLD, "\n elements are created and prepared \n");


    ntotdofs = mesh->getNumNodeGlobal()*ndof;
    SolnData.initialise(ntotdofs, mesh->getNumNodeGlobal(), 0, 0);

    ForceVecFluid.resize(ntotdofs);
    ForceVecFluid.setZero();

    /*
    disp.resize(ntotdofs);    disp.setZero();

    dispInit  = disp;
    dispPrev  = disp;
    dispPrev2 = disp;
    dispPrev3 = disp;
    dispCur   = disp;
    dispApplied = disp;

    
    dispDot     = disp;
    dispDotInit = disp;
    dispDotCur  = disp;
    dispDotPrev = disp;

    velo      = disp;
    veloPrev  = velo;
    veloPrev2 = velo;
    veloCur   = velo;
    veloInit  = disp;

    acce      = disp;
    accePrev  = acce;
    accePrev2 = acce;
    acceCur   = acce;
    acceInit  = acce;
    */


    SolnData.tisdata.setPhysicsType( std::string("solid") );
    SolnData.tisdata.scheme_type = config.solverparams.timeScheme;

    if(config.solverparams.solver_type.empty())
    {
      throw runtime_error("'solver_type' not specified in the solver parameters!...");
    }

    if(config.solverparams.solver_type == "newton")
      SOLVER_TYPE = SOLVER_TYPE_SOLIDS_IMPLICIT;
    else if(config.solverparams.solver_type == "explicit")
      SOLVER_TYPE = SOLVER_TYPE_SOLIDS_EXPLICIT;
    else if(config.solverparams.solver_type == "arclength")
      SOLVER_TYPE = SOLVER_TYPE_SOLIDS_ARCLENGH;
    else
    {
      throw runtime_error("Invalid 'solver_type' in solver parameters!...Must be one of 'newton', 'arclength', 'explicit'");
    }

    
    if(debug)  PetscPrintf(MPI_COMM_WORLD, "\n\n  femStructures::prepareInputData()  .... FINISHED ...\n\n");

    return 0;
}



int femStructures::setSpecifiedDOFs()
{
    if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femStructures::setSpecifiedDOFs() ... STARTED \n");

    int  ii, nn, dof, ind;

    dofs_specified.clear();
    dofs_specified_bool.resize(ntotdofs, false);

    // set specified DOFs
    for(auto&  bc : config.boundaryConditions)
    {
        if(debug)
        {
          PetscPrintf(MPI_COMM_WORLD, " Patch              = %20s \n", bc.patch_label.c_str());
          PetscPrintf(MPI_COMM_WORLD, " dof_name           = %20s \n", bc.dof_name.c_str());
          PetscPrintf(MPI_COMM_WORLD, " expression         = %20s \n", bc.expression.c_str());
          PetscPrintf(MPI_COMM_WORLD, " timeFunction       = %5d  \n", bc.timeFunction);
          PetscPrintf(MPI_COMM_WORLD, "\n\n\n\n");
        }

        const auto it = patchesByLabel.find(bc.patch_label);
        if (it == patchesByLabel.end())
            throw std::runtime_error("Boundary patch not found: " + bc.patch_label);

        const auto& nodeNums = it->second->nodeNums;

        if(bc.dof_name == "specified")
        {
            dof = DofLayout.at(bc.dof_name);
            
            for(ii=0; ii<nodeNums.size(); ++ii)
            {
                nn = nodeNums[ii];

                ind = nn*ndof+dof;
                dofs_specified.push_back(ind);
                dofs_specified_bool[ind] = true;
            }
        }
        else if( (bc.dof_name == "wall") || (bc.dof_name == "fixed") )
        {
            for(ii=0; ii<nodeNums.size(); ++ii)
            {
              nn = nodeNums[ii];
              for(dof=0; dof<ndof; ++dof)
              {
                ind = nn*ndof+dof;
                dofs_specified.push_back(ind);
                dofs_specified_bool[ind] = true;
              }
            }
        }
        else
        {
            throw runtime_error("Patch type not available in femStructures::setSpecifiedDOFs");
        }
    }
    findUnique(dofs_specified);
    //printVector(dofs_specified);

    if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femStructures::setSpecifiedDOFs() ... ENDED \n");

    return 0;
}




int femStructures::setBoundaryConditions()
{
    int  i, nn, dof, index=-1;
    double xc, yc, zc, value, timeFactor;

    SolnData.dispApplied.setZero();

    // set boundary conditions
    for(auto&  bc : config.boundaryConditions)
    {
        if(debug)
        {
          PetscPrintf(MPI_COMM_WORLD, " Patch              = %20s \n", bc.patch_label.c_str());
          PetscPrintf(MPI_COMM_WORLD, " dof_main           = %20s \n", bc.dof_name.c_str());
          PetscPrintf(MPI_COMM_WORLD, " expression         = %20s \n", bc.expression.c_str());
          PetscPrintf(MPI_COMM_WORLD, " timeFunction       = %5d  \n", bc.timeFunction);
          PetscPrintf(MPI_COMM_WORLD, "\n\n\n\n");
        }
        // nodeNums contains new node numbers which are used for the solution
        // NodePosOrig contains coordinates of nodes with numbers before domain decompositions

        const auto it = patchesByLabel.find(bc.patch_label);
        if (it == patchesByLabel.end())
            throw std::runtime_error("Boundary patch not found: " + bc.patch_label);

        const auto& nodeNums = it->second->nodeNums;

        if(bc.dof_name == "specified")
        {
            if(bc.timeFunction == -1)
              timeFactor = 1.0;
            else
              timeFactor = config.timeFunctions[bc.timeFunction]->getValue();

            PetscPrintf(MPI_COMM_WORLD, " bc.label = %10s ...  bc.timeFunction = %d ... time Factor = %12.6f \n", bc.patch_label.c_str(), bc.timeFunction,  timeFactor);

            myMathFunction  mathfun;
            mathfun.initialise(bc.expression);

            dof = DofLayout.at(bc.dof_name);

            for(i=0; i<nodeNums.size(); ++i)
            {
                nn = nodeNums[i];

                xc = mesh->NodePosOrig[nn][0];
                yc = mesh->NodePosOrig[nn][1];
                zc = mesh->NodePosOrig[nn][2];

                value = mathfun.getValue(xc, yc, zc, myTime.cur) * timeFactor;

                //cout << xc << '\t' << yc << '\t' << zc << '\t' << timeFactor << '\t' << value << endl;

                SolnData.dispApplied[nodeNums[i]*ndof+dof] = value;
            }
        }
        else if( (bc.dof_name == "wall") || (bc.dof_name == "fixed") )
        {
            for(i=0; i<nodeNums.size(); ++i)
            {
              for(dof=0; dof<mesh->getDimension(); ++dof)
              {
                SolnData.dispApplied[nodeNums[i]*ndof+dof] = 0.0;
              }
            }
        }
        else
        {
            throw runtime_error("Patch type not available in femStructures::setBoundaryConditions");
        }
    }

    for(int ii=0; ii<dofs_specified.size(); ii++)
      SolnData.dispApplied[dofs_specified[ii]] -= SolnData.disp[dofs_specified[ii]];

    //printVector(SolnData.dispApplied);

    return 0;
}




int femStructures::setInitialConditions()
{
    if(debug)  PetscPrintf(MPI_COMM_WORLD, "femStructures::setInitialConditions() ... \n");

    SolnData.dispPrev.setZero();
    SolnData.veloPrev.setZero();
    SolnData.accePrev.setZero();

    if(config.initialConitions.size() == 0)
      return 0;

    double  xx=0.0, yy=0.0, zz=0.0;


    for(auto& ic : config.initialConitions)
    {
        auto it = DofLayout.find(ic.dof_name);
    
        if (it == DofLayout.end())
        {
            throw std::runtime_error("Unsupported initial condition DOF: " + ic.dof_name);
        }

        const int dof = it->second;

        const bool isDisp = (ic.dof_name[0] == 'u');
        const bool isVelo = (ic.dof_name[0] == 'v');

        //cout << "ic.dof_name = " << ic.dof_name << '\t' << dof << '\t' << isDisp << '\t' << isVelo << endl;

        if (!isDisp && !isVelo)
        {
            throw std::runtime_error("Invalid initial condition type: " + ic.dof_name);
        }
    
        for(int ii=0; ii<mesh->getNumNodeGlobal(); ++ii)
        {
            const double xx = mesh->NodePosOrig[ii][0];
            const double yy = mesh->NodePosOrig[ii][1];

            const double zz = (ndim == 3)
                            ? mesh->NodePosOrig[ii][2]
                            : 0.0;

            const int index = ii * ndof + dof;
    
            const double value = ic.function.getValue(xx, yy, zz, 0.0);

            //cout << ii << '\t' << index << '\t' << value << endl;

            if (isDisp)
                SolnData.dispPrev[index] = value;
            else
                SolnData.veloPrev[index] = value;
        }
    }

    // add boundary Conditions
    setBoundaryConditions();

    for(const int dof : dofs_specified)
    {
        SolnData.dispPrev[dof] = SolnData.dispApplied[dof];
    }

    printVector(SolnData.veloPrev);

    SolnData.disp = SolnData.dispPrev;
    SolnData.velo = SolnData.veloPrev;
    SolnData.acce = SolnData.accePrev;

    if(debug)  PetscPrintf(MPI_COMM_WORLD, "femStructures::setInitialConditions() ... \n");

    return 0;
}




int femStructures::timeUpdate()
{
  myTime.update();

  // set parameters for the time integration scheme.
  // need to be done every time step to account for adaptive time stepping
  SolnData.setTimeParameters();

  // update time functions
  for(auto& tmf : config.timeFunctions)
    tmf->update();

  return 0;
}



int femStructures::updateIterStep()
{
    //ForceCur    = tisdata.alpha_f*disp    + (1.0-tisdata.alpha_f)*dispPrev;

    SolnData.updateIterStep();
  
    return 0;
}




int  femStructures::reset()
{
  SolnData.reset();

  return 0;
}



int  femStructures::saveSolution()
{
  SolnData.saveSolution();

  return 0;
}




int femStructures::getVelocity(VectorXd& velocity)
{
    assert(velocity.size() == ndim*mesh->getNumNodeGlobal());
    
    int  ii, jj, ind1, ind2;
    for(ii=0; ii<mesh->getNumNodeGlobal(); ii++)
    {
        ind1 = ii*ndim;
        ind2 = ii*ndof;

        for(jj=0; jj<ndim; jj++)
        {
          velocity[ind1+jj]  = SolnData.velo[ind2+jj];
        }
    }
    
    return 0;
}





int femStructures::writeOutputData()
{
    PetscPrintf(MPI_COMM_WORLD, "femStructures::writeOutputData() ... \n");

    return 0;
}






int femStructures::printComputerTimes()
{
    PetscPrintf(MPI_COMM_WORLD, "\n====================================================================\n");
    PetscPrintf(MPI_COMM_WORLD, "\n       Computer time in seconds \n");
    PetscPrintf(MPI_COMM_WORLD, "\n====================================================================\n");

    PetscPrintf(MPI_COMM_WORLD, "\n\n     (1) Matrix Pattern                  = %12.6f \n", computerTimePattern );
    PetscPrintf(MPI_COMM_WORLD, "\n\n     (2) Matrix Assembly                 = %12.6f \n", computerTimeAssembly );
    PetscPrintf(MPI_COMM_WORLD, "\n\n     (3) Matrix Solver                   = %12.6f \n", computerTimeSolver );
    PetscPrintf(MPI_COMM_WORLD, "\n\n     (4) Post process                    = %12.6f \n", computerTimePostprocess );
    PetscPrintf(MPI_COMM_WORLD, "\n\n     (5) Total time in time loop         = %12.6f \n", computerTimeTimeLoop );
    PetscPrintf(MPI_COMM_WORLD, "\n\n     (6) Difference (5-2-3-4)            = %12.6f \n", (computerTimeTimeLoop-computerTimeAssembly-computerTimeSolver-computerTimePostprocess) );

    PetscPrintf(MPI_COMM_WORLD, "\n\n====================================================================\n\n");

    return 0;
}




int  femStructures::postProcess()
{
    if(debug)  PetscPrintf(MPI_COMM_WORLD, " \n femStructures::postProcess \n");

    vtkSmartPointer<vtkUnstructuredGrid>     uGridVTK      =  vtkSmartPointer<vtkUnstructuredGrid>::New();
    vtkSmartPointer<vtkPoints>               pointsVTK     =  vtkSmartPointer<vtkPoints>::New();
    vtkSmartPointer<vtkVertex>               vertexVTK     =  vtkSmartPointer<vtkVertex>::New();

    vtkSmartPointer<vtkLine>                 lineVTK       =  vtkSmartPointer<vtkLine>::New();
    vtkSmartPointer<vtkTriangle>             triaVTK       =  vtkSmartPointer<vtkTriangle>::New();
    vtkSmartPointer<vtkQuad>                 quadVTK       =  vtkSmartPointer<vtkQuad>::New();
    vtkSmartPointer<vtkTetra>                tetraVTK      =  vtkSmartPointer<vtkTetra>::New();
    vtkSmartPointer<vtkWedge>                wedgeVTK      =  vtkSmartPointer<vtkWedge>::New();
    vtkSmartPointer<vtkHexahedron>           hexaVTK       =  vtkSmartPointer<vtkHexahedron>::New();

    vtkSmartPointer<vtkQuadraticTriangle>    tria6VTK      =  vtkSmartPointer<vtkQuadraticTriangle>::New();
    vtkSmartPointer<vtkBiQuadraticQuad>      quad9VTK      =  vtkSmartPointer<vtkBiQuadraticQuad>::New();
    vtkSmartPointer<vtkQuadraticTetra>       tetra10VTK    =  vtkSmartPointer<vtkQuadraticTetra>::New();
    vtkSmartPointer<vtkBiQuadraticQuadraticWedge>  wedge18VTK = vtkSmartPointer<vtkBiQuadraticQuadraticWedge>::New();
    vtkSmartPointer<vtkTriQuadraticHexahedron>  hexa27VTK     =  vtkSmartPointer<vtkTriQuadraticHexahedron>::New();

    vtkSmartPointer<vtkFloatArray>           vecVTK        =  vtkSmartPointer<vtkFloatArray>::New();
    vtkSmartPointer<vtkFloatArray>           vecVTK2       =  vtkSmartPointer<vtkFloatArray>::New();
    //vtkSmartPointer<vtkFloatArray>           scaVTK        =  vtkSmartPointer<vtkFloatArray>::New();
    vtkSmartPointer<vtkDoubleArray>          timeVTK       =  vtkSmartPointer<vtkDoubleArray>::New();

    vtkSmartPointer<vtkXMLUnstructuredGridWriter>  writerUGridVTK =  vtkSmartPointer<vtkXMLUnstructuredGridWriter>::New();

    //                       {0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
    int  tria10nodemap[10] = {0, 2, 1, 8, 7, 6, 5, 4, 3, 9};

    //                       {0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15};
    int  quad16nodemap[16] = {0, 1, 2, 3, 4, 5, 6, 7, 9, 8, 11, 10, 12, 13, 15, 14};

    //                        {0,1,2,3,4,5,6,7,8,9, 10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26};
    int  hexa27nodemap[27] =  {0,1,2,3,4,5,6,7,8,11,16, 9,17,10,18,19,12,15,13,14,24,22,20,21,23,25,26};

    //                        {0,1,2,3,4,5,6,7, 8,9,10,11,12,13,14,15,16,17};
    int  wedge18nodemap[18] = {0,1,2,3,4,5,6,8,12,7,13,14, 9,11,10,15,17,16};

    //                        {0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
    int  tetra10nodemap[10] = {0, 1, 2, 3, 4, 5, 6, 7, 9, 8};

    //                        {0, 1, 2, 3, 4, 5, 6, 7, 8, 9,10,11,12,13,14,15,16,17,18,19};
    int  tetra20nodemap[20] = {0, 2, 3, 1, 9, 8, 14, 15,11,10, 5, 4,12,13,6,7,18,19,16,17};

    int  ee, ii, jj, kk, nn, n1, n2, npElem;
    double  val, vec[3]={0.0,0.0,0.0};
    vector<int> nodeNums;

    // Each rank writes only its owned elements. Points shared by elements on
    // different ranks are intentionally duplicated in the VTU pieces.
    vector<int> globalToLocal(mesh->nNode_global, -1);
    vector<int> localToGlobal;
    localToGlobal.reserve(mesh->nNode_local);

    for(int elem : mesh->elemlist_local)
    {
      for(int globalNode : mesh->elemConn[elem])
      {
        if(globalToLocal[globalNode] == -1)
        {
          globalToLocal[globalNode] = static_cast<int>(localToGlobal.size());
          localToGlobal.push_back(globalNode);
        }
      }
    }

    vecVTK->SetName("disp");
    vecVTK->SetNumberOfTuples(localToGlobal.size());
    vecVTK->SetNumberOfComponents(3);

    vecVTK2->SetName("velo");
    vecVTK2->SetNumberOfTuples(localToGlobal.size());
    vecVTK2->SetNumberOfComponents(3);

    timeVTK->SetName("TimeValue");
    timeVTK->SetNumberOfComponents(1);
    timeVTK->SetNumberOfTuples(1);
    timeVTK->SetValue(0, std::round(myTime.cur * 1e8) / 1e8);

    vtkIdType pt[10];

    if(mesh->ndim == 2)
    {
      for(ii=0; ii<localToGlobal.size(); ii++)
      {
        //const int globalNode = localToGlobal[ii];
        const int globalNode = ii;
        pt[0] = pointsVTK->InsertNextPoint(mesh->NodePosOrig[globalNode][0], mesh->NodePosOrig[globalNode][1], 0.0);

        kk = globalNode*ndof;

        vec[0] = SolnData.disp[kk];
        vec[1] = SolnData.disp[kk+1];

        vecVTK->InsertTuple(ii, vec);

        vec[0] = SolnData.velo[kk];
        vec[1] = SolnData.velo[kk+1];

        vecVTK2->InsertTuple(ii, vec);
        //scaVTK->SetTuple1(ii, val);
      }

      for(int ee : mesh->elemlist_local)
      {
        nodeNums = mesh->elemConn[ee];
        npElem   = nodeNums.size();

        if(npElem == 2)
        {
          for(ii=0; ii<npElem; ii++)
            lineVTK->GetPointIds()->SetId(ii, globalToLocal[nodeNums[ii]] );

          uGridVTK->InsertNextCell(lineVTK->GetCellType(), lineVTK->GetPointIds());
        }
        else if(npElem == 3)
        {
          for(ii=0; ii<npElem; ii++)
            triaVTK->GetPointIds()->SetId(ii, globalToLocal[nodeNums[ii]] );

          uGridVTK->InsertNextCell(triaVTK->GetCellType(), triaVTK->GetPointIds());
        }
        else if(npElem == 6)
        {
          for(ii=0; ii<npElem; ii++)
            tria6VTK->GetPointIds()->SetId(ii, globalToLocal[nodeNums[ii]] );

          uGridVTK->InsertNextCell(tria6VTK->GetCellType(), tria6VTK->GetPointIds());
        }
        else if(npElem == 4)
        {
          for(ii=0; ii<npElem; ii++)
            quadVTK->GetPointIds()->SetId(ii, globalToLocal[nodeNums[ii]] );

          uGridVTK->InsertNextCell(quadVTK->GetCellType(), quadVTK->GetPointIds());
        }
        else if(npElem == 9)
        {
          for(ii=0; ii<npElem; ii++)
            quad9VTK->GetPointIds()->SetId(ii, globalToLocal[nodeNums[ii]] );

          uGridVTK->InsertNextCell(quad9VTK->GetCellType(), quad9VTK->GetPointIds());
        }
      }
    }
    else // (ndim == 3)
    {
      for(ii=0; ii<localToGlobal.size(); ii++)
      {
        const int globalNode = localToGlobal[ii];
        pt[0] = pointsVTK->InsertNextPoint(mesh->NodePosOrig[globalNode][0], mesh->NodePosOrig[globalNode][1], mesh->NodePosOrig[globalNode][2]);

        kk = globalNode*ndof;

        vec[0] = SolnData.disp[kk];
        vec[1] = SolnData.disp[kk+1];
        vec[2] = SolnData.disp[kk+2];

        vecVTK->InsertTuple(ii, vec);

        vec[0] = SolnData.velo[kk];
        vec[1] = SolnData.velo[kk+1];
        vec[2] = SolnData.velo[kk+2];

        vecVTK2->InsertTuple(ii, vec);
      }

      for(int ee : mesh->elemlist_local)
      {
        nodeNums = mesh->elemConn[ee];
        npElem   = nodeNums.size();

        assert(npElem > 0);

        if(npElem == 2)
        {
          for(ii=0; ii<npElem; ii++)
            lineVTK->GetPointIds()->SetId(ii, globalToLocal[nodeNums[ii]] );

          uGridVTK->InsertNextCell(lineVTK->GetCellType(), lineVTK->GetPointIds());
        }
        else if(npElem == 4)
        {
          for(ii=0; ii<npElem; ii++)
            tetraVTK->GetPointIds()->SetId(ii, globalToLocal[nodeNums[ii]] );

          uGridVTK->InsertNextCell(tetraVTK->GetCellType(), tetraVTK->GetPointIds());
        }
        else if(npElem == 6)
        {
          for(ii=0; ii<npElem; ii++)
            wedgeVTK->GetPointIds()->SetId(ii, globalToLocal[nodeNums[ii]] );

          uGridVTK->InsertNextCell(wedgeVTK->GetCellType(), wedgeVTK->GetPointIds());
        }
        else if(npElem == 8)
        {
          for(ii=0; ii<npElem; ii++)
            hexaVTK->GetPointIds()->SetId(ii, globalToLocal[nodeNums[ii]] );

          uGridVTK->InsertNextCell(hexaVTK->GetCellType(), hexaVTK->GetPointIds());
        }
        else if(npElem == 10)
        {
          for(ii=0; ii<npElem; ii++)
            tetra10VTK->GetPointIds()->SetId(tetra10nodemap[ii], globalToLocal[nodeNums[ii]] );

          uGridVTK->InsertNextCell(tetra10VTK->GetCellType(), tetra10VTK->GetPointIds());
        }
        else if(npElem == 18)
        {
          for(ii=0; ii<npElem; ii++)
            wedge18VTK->GetPointIds()->SetId(wedge18nodemap[ii], globalToLocal[nodeNums[ii]] );

          uGridVTK->InsertNextCell(wedge18VTK->GetCellType(), wedge18VTK->GetPointIds());
        }
        else if(npElem == 27)
        {
          for(ii=0; ii<npElem; ii++)
            hexa27VTK->GetPointIds()->SetId(hexa27nodemap[ii], globalToLocal[nodeNums[ii]] );

          uGridVTK->InsertNextCell(hexa27VTK->GetCellType(), hexa27VTK->GetPointIds());
        }
      }
    }

    uGridVTK->SetPoints(pointsVTK);
    //uGridVTK->GetPointData()->SetScalars(scaVTK);
    uGridVTK->GetPointData()->SetVectors(vecVTK);
    uGridVTK->GetPointData()->AddArray(vecVTK2);
    uGridVTK->GetFieldData()->AddArray(timeVTK);

    // Write one VTU piece on each rank. Preserve the historical filename for
    // serial runs; parallel runs are opened through the PVTU descriptor.
    char VTKfilename[512];
    if(n_mpi_procs == 1)
      snprintf(VTKfilename, sizeof(VTKfilename), "%s-%06d.vtu", config.project_name.c_str(), fileCount);
    else
      snprintf(VTKfilename, sizeof(VTKfilename), "%s-%06d-rank%06d.vtu", config.project_name.c_str(), fileCount, this_mpi_proc);

    writerUGridVTK->SetFileName(VTKfilename);
    writerUGridVTK->SetInputData(uGridVTK);
    int localWriteFailed = (writerUGridVTK->Write() == 0);
    int anyWriteFailed = 0;
    MPI_Allreduce(&localWriteFailed, &anyWriteFailed, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if(anyWriteFailed)
      throw runtime_error("At least one MPI rank failed to write its VTU piece");

    MPI_Barrier(MPI_COMM_WORLD);

    int manifestWriteFailed = 0;
    if((n_mpi_procs > 1) && (this_mpi_proc == 0))
    {
      char PVTUfilename[512];
      snprintf(PVTUfilename, sizeof(PVTUfilename), "%s-%06d.pvtu", config.project_name.c_str(), fileCount);

      ofstream pvtu(PVTUfilename);
      if(!pvtu)
        manifestWriteFailed = 1;
      else
      {
        pvtu << "<?xml version=\"1.0\"?>\n"
             << "<VTKFile type=\"PUnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
             << "  <PUnstructuredGrid GhostLevel=\"0\">\n"
             << "    <PPointData Scalars=\"pressure\" Vectors=\"velocity\">\n"
             << "      <PDataArray type=\"Float32\" Name=\"pressure\" NumberOfComponents=\"1\"/>\n"
             << "      <PDataArray type=\"Float32\" Name=\"velocity\" NumberOfComponents=\"3\"/>\n"
             << "    </PPointData>\n"
             << "    <PCellData/>\n"
             << "    <PPoints>\n"
             << "      <PDataArray type=\"Float32\" NumberOfComponents=\"3\"/>\n"
             << "    </PPoints>\n";

        for(int rank=0; rank<n_mpi_procs; rank++)
        {
          char pieceFilename[512];
          snprintf(pieceFilename, sizeof(pieceFilename), "%s-%06d-rank%06d.vtu", config.project_name.c_str(), fileCount, rank);
          string pieceSource(pieceFilename);
          const auto lastSeparator = pieceSource.find_last_of("/\\");
          if(lastSeparator != string::npos)
            pieceSource.erase(0, lastSeparator+1);
          pvtu << "    <Piece Source=\"" << pieceSource << "\"/>\n";
        }

        pvtu << "  </PUnstructuredGrid>\n"
             << "</VTKFile>\n";

        if(!pvtu)
          manifestWriteFailed = 1;
      }
    }

    if(n_mpi_procs > 1)
      MPI_Bcast(&manifestWriteFailed, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if(manifestWriteFailed)
      throw runtime_error("Failed to write the parallel VTU descriptor");

    // Keep a valid ParaView time-series index throughout the run. Only rank 0
    // owns this history and writes the collection file.
    int collectionWriteFailed = 0;
    if(this_mpi_proc == 0)
    {
      char datasetFilename[512];
      if(n_mpi_procs == 1)
        snprintf(datasetFilename, sizeof(datasetFilename), "%s", VTKfilename);
      else
        snprintf(datasetFilename, sizeof(datasetFilename), "%s-%06d.pvtu", config.project_name.c_str(), fileCount);

      string datasetSource(datasetFilename);
      const auto lastSeparator = datasetSource.find_last_of("/\\");
      if(lastSeparator != string::npos)
        datasetSource.erase(0, lastSeparator+1);

      outputTimes.push_back(myTime.cur);
      outputFiles.push_back(datasetSource);

      const string collectionFilename = config.project_name + ".pvd";
      ofstream pvd(collectionFilename);
      if(!pvd)
        collectionWriteFailed = 1;
      else
      {
        pvd.precision(8);
        pvd << "<?xml version=\"1.0\"?>\n"
            << "<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
            << "  <Collection>\n";

        for(size_t output=0; output<outputTimes.size(); output++)
        {
          pvd << "    <DataSet timestep=\"" << outputTimes[output]
              << "\" group=\"\" part=\"0\" file=\""
              << outputFiles[output] << "\"/>\n";
        }

        pvd << "  </Collection>\n"
            << "</VTKFile>\n";

        if(!pvd)
          collectionWriteFailed = 1;
      }
    }

    if(n_mpi_procs > 1)
      MPI_Bcast(&collectionWriteFailed, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if(collectionWriteFailed)
      throw runtime_error("Failed to write the PVD time-series index");

    fileCount++;

    if(debug)  PetscPrintf(MPI_COMM_WORLD, " \n femStructures::postProcess \n");

    return 0;
}




