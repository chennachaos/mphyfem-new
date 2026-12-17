#include <algorithm>
#include <chrono>
#include <filesystem>
#include <iomanip>
#include <locale>
#include <sstream>
#include "vtkErrorCode.h"
#include "femCompressibleFlows.h"
#include "KimMoinFlow.h"
#include "util.h"
#include <boost/algorithm/string.hpp>
#include <unordered_map>
#include "MyTime.h"
#include "TimeFunction.h"
#include "QuadratureUtil.h"
#include "BasisFunctionsLagrange.h"

extern  MyTime  myTime;
extern  bool    debug;

using namespace std;



femCompressibleFlows::femCompressibleFlows()
{
    MPI_Comm_size(MPI_COMM_WORLD, &n_mpi_procs);
    MPI_Comm_rank(MPI_COMM_WORLD, &this_mpi_proc);

    PROBLEM_TYPE = "CompressibleFlows";

    ndof = 0; fileCount = 0;
    ntotdofs_local = ntotdofs_global = 0;

    computerTimeAssembly = computerTimeSolver = computerTimePostprocess = computerTimePattern = computerTimeTimeLoop = 0.0;

    BEZIER_ELEMENTS = false;

    SCHEME_TYPE = SCHEME_TYPE_LINEARISED;

    dir_name = get_current_dir_name();
    vector<string>  stringlist;
    boost::algorithm::split(stringlist, dir_name, boost::is_any_of("/"), boost::token_compress_on);
    for(auto& str: stringlist)  boost::trim(str);
    dir_name = stringlist[stringlist.size()-1];

}


femCompressibleFlows::~femCompressibleFlows()
{
    //cout << " femCompressibleFlows::~femCompressibleFlows() " << this_mpi_proc << endl;

    //deallocatePetscObjects();

    //cout << " femCompressibleFlows::~femCompressibleFlows() " << this_mpi_proc << endl;
}




int  femCompressibleFlows::deallocatePetscObjects()
{
  solverPetsc->free();

  return 0;
}






int femCompressibleFlows::readConfiguration(string& config_fname)
{
    PetscPrintf(MPI_COMM_WORLD, " femCompressibleFlows::readConfiguration \n");

    ifstream  infile(config_fname);

    if(infile.fail())
    {
       cout << " Could not open config file in femCompressibleFlows::readConfiguration " << endl;
       exit(-1);
    }

    config.read(config_fname, PROBLEM_TYPE);


    PetscPrintf(MPI_COMM_WORLD, " Configuration file is successfully read \n");

    return 0;
}





int  femCompressibleFlows::readInputGMSH(string& fname)
{
    PetscPrintf(MPI_COMM_WORLD, " femCompressibleFlows::readInputGMSH \n");

    Mesh = make_shared<myMesh>();

    Mesh->readInputGMSH(fname);

    ndim = Mesh->getDimension();
    ndof = ndim + 2;

    PetscPrintf(MPI_COMM_WORLD, " femCompressibleFlows::readInputGMSH \n");

    return 0;
}






int femCompressibleFlows::prepareInputData()
{
    if(debug)  PetscPrintf(MPI_COMM_WORLD, "\n\n  femCompressibleFlows::prepareInputData()  .... STARTED ...\n\n");

    string fname = "./inputs/" + config.meshprefix + ".msh";
    readInputGMSH(fname);


    Mesh->plotMesh();
    Mesh->checkBoundaryElementQuadraturePoints();
    Mesh->plotBoundaryElements();


    // prepare data for working with boundary patches
    for (const auto& patch : Mesh->BoundaryPatches)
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


    // femCompressibleFlows uses the fixed reference coordinates in NodePosOrig.
    // Release the unused current and updated coordinate arrays.
    std::vector<myPoint>().swap(Mesh->NodePosNew);
    std::vector<myPoint>().swap(Mesh->NodePosCur);

    if(debug && (this_mpi_proc == 0) )
    {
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
    // set SolnData details
    //
    ///////////////////////////////////////////////////////////////////

    // primitive variables are :  p, ux, uy, uz, T
    DofLayout.insert({"p",  0});
    DofLayout.insert({"ux", 1});
    DofLayout.insert({"uy", 2});
    if(ndim == 2)
    {
      DofLayout.insert({"T",  3});
    }
    else if(ndim == 3)
    {
      DofLayout.insert({"uz", 3});
      DofLayout.insert({"T",  4});
    }


    // conservative variables are :  rho, rho*ux, rho*uy, rho*uz, rho*e
    DofLayout.insert({"q1", 0});
    DofLayout.insert({"q2", 1});
    DofLayout.insert({"q3", 2});
    if(ndim == 2)
    {
      DofLayout.insert({"q4",  3});
    }
    else if(ndim == 3)
    {
      DofLayout.insert({"q4", 3});
      DofLayout.insert({"q5", 4});
    }


    int  ind = Mesh->getNumNodeGlobal()*ndof;

    soln.resize(ind);
    soln.setZero();

    solnInit  = soln;
    solnPrev  = soln;
    solnPrev2 = soln;
    solnPrev3 = soln;
    solnCur   = soln;

    solnDot     = soln;
    solnDotPrev = soln;
    solnDotCur  = soln;
    solnApplied = soln;


    tisdata.setPhysicsType( std::string("fluid") );
    tisdata.scheme_type = config.solverparams.timeScheme;


    // update time functions
    // This is important to update the time functions before the first time step, so that the initial values are set correctly.
    for(auto& tmf : config.timeFunctions)
      tmf->update();

    if(debug)  PetscPrintf(MPI_COMM_WORLD, "\n\n  femCompressibleFlows::prepareInputData()  .... FINISHED ...\n\n");

    return 0;
}





int femCompressibleFlows::setSpecifiedDOFs()
{
    if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femCompressibleFlows::setSpecifiedDOFs() ... STARTED \n");

    int  ii, nn, dof, ind;

    dofs_specified.clear();
    dofs_specified_bool.resize(ntotdofs_global, false);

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

        if( !( (bc.dof_name == "wall") ||
               (bc.dof_name == "ux") ||
               (bc.dof_name == "uy") ||
               (bc.dof_name == "uz") ||
               (bc.dof_name == "p")  || 
               (bc.dof_name == "T")  ||
               (bc.dof_name == "q1") ||
               (bc.dof_name == "q2") ||
               (bc.dof_name == "q3") ||
               (bc.dof_name == "q4") ||
               (bc.dof_name == "q5")
              )
          )
        {
          throw std::runtime_error("femCompressibleFlows::setSpecifiedDOFs() ... Invalid dof_name in the boundary condition for the patch : " + bc.patch_label);
        }

        const auto it = patchesByLabel.find(bc.patch_label);
        if (it == patchesByLabel.end())
            throw std::runtime_error("femCompressibleFlows::setSpecifiedDOFs() ... Boundary patch not found : " + bc.patch_label);

        const auto& nodeNums = it->second->nodeNums;

        if( (bc.dof_name == "p")  ||
            (bc.dof_name == "ux") ||
            (bc.dof_name == "uy") ||
            (bc.dof_name == "uz") ||
            (bc.dof_name == "T")  ||
            (bc.dof_name == "q1") ||
            (bc.dof_name == "q2") ||
            (bc.dof_name == "q3") ||
            (bc.dof_name == "q4") ||
            (bc.dof_name == "q5")
          )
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
        else if(bc.dof_name == "wall")
        {
            for(ii=0; ii<nodeNums.size(); ++ii)
            {
              nn = nodeNums[ii];
              for(dof=1; dof<=Mesh->getDimension(); ++dof)
              {
                ind = nn*ndof+dof;
                dofs_specified.push_back(ind);
                dofs_specified_bool[ind] = true;
              }
            }
        }
        else
        {
            throw runtime_error("Patch type not available in femCompressibleFlows::setSpecifiedDOFs");
        }
    }
    findUnique(dofs_specified);
    //printVector(dofs_specified);

    if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femCompressibleFlows::setSpecifiedDOFs() ... ENDED \n");

    return 0;
}




int femCompressibleFlows::setBoundaryConditions()
{
    int  i, nn, dof, index=-1;
    double xc, yc, zc, value, timeFactor;

    solnApplied.setZero();

    cout << "config.boundaryConditions .size() = " << config.boundaryConditions.size() << endl;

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

        if( (bc.dof_name == "p")  ||
            (bc.dof_name == "ux") ||
            (bc.dof_name == "uy") ||
            (bc.dof_name == "uz") ||
            (bc.dof_name == "T")  ||
            (bc.dof_name == "q1") ||
            (bc.dof_name == "q2") ||
            (bc.dof_name == "q3") ||
            (bc.dof_name == "q4") ||
            (bc.dof_name == "q5")
          )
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

                xc = Mesh->NodePosOrig[nn][0];
                yc = Mesh->NodePosOrig[nn][1];
                zc = Mesh->NodePosOrig[nn][2];

                value = mathfun.getValue(xc, yc, zc, myTime.cur) * timeFactor;

                //cout << xc << '\t' << yc << '\t' << zc << '\t' << timeFactor << '\t' << value << endl;

                solnApplied[nodeNums[i]*ndof+dof] = value;
            }
        }
        else if(bc.dof_name == "wall")
        {
            for(i=0; i<nodeNums.size(); ++i)
            {
              for(dof=1; dof<=Mesh->getDimension(); ++dof)
              {
                solnApplied[nodeNums[i]*ndof+dof] = 0.0;
              }
            }
        }
        else
        {
            throw runtime_error("Patch type not available in femCompressibleFlows::setBoundaryConditions");
        }
    }

    for(int ii=0; ii<dofs_specified.size(); ii++)
      solnApplied[dofs_specified[ii]] -= soln[dofs_specified[ii]];

    //printVector(solnApplied);

    return 0;
}




int femCompressibleFlows::setInitialConditions()
{
    if(debug)  PetscPrintf(MPI_COMM_WORLD, "femCompressibleFlows::setInitialConditions() ... \n");

    double  xx=0.0, yy=0.0, zz=0.0;

    solnPrev.setZero();
    for(int ii=0; ii<Mesh->getNumNodeGlobal(); ++ii)
    {
        xx = Mesh->NodePosOrig[ii][0];
        yy = Mesh->NodePosOrig[ii][1];
        zz = Mesh->NodePosOrig[ii][2];

        for (auto& ic : config.initialConitions)
        {
            const int dof = DofLayout.at(ic.dof_name);

            solnPrev(ii*ndof + dof) = ic.function.getValue(xx, yy, zz, 0.0);
        }
    }

    // add boundary Conditions
    setBoundaryConditions();

    int ii, jj;
    for(ii=0; ii<dofs_specified.size(); ++ii)
    {
        jj = dofs_specified[ii];

        solnPrev[jj] = solnApplied[jj];
    }

    soln = solnPrev;

    if(debug)  PetscPrintf(MPI_COMM_WORLD, "femCompressibleFlows::setInitialConditions() ... \n");

    return 0;
}




int femCompressibleFlows::timeUpdate()
{
  myTime.update();

  // set parameters for the time integration scheme.
  // need to be done every time step to account for adaptive time stepping
  tisdata.setTimeParameters(myTime.dt);

  // update time functions
  for(auto& tmf : config.timeFunctions)
    tmf->update();

  return 0;
}



int femCompressibleFlows::updateIterStep()
{
  auto& coeffs = tisdata.coeffs;

  solnDot    = coeffs[9]*soln + coeffs[10]*solnPrev + coeffs[11]*solnPrev2 + coeffs[12]*solnPrev3 + coeffs[15]*solnDotPrev ;

  const  double  af = tisdata.alpha_f;
  const  double  am = tisdata.alpha_m;

  solnCur    = af * soln    + (1.0-af) * solnPrev;
  solnDotCur = am * solnDot + (1.0-am) * solnDotPrev;
  
  return 0;
}




int  femCompressibleFlows::reset()
{
  soln      = solnPrev;

  solnDot   = solnDotPrev;

  return 0;
}



int  femCompressibleFlows::saveSolution()
{
  solnPrev3  = solnPrev2;
  solnPrev2  = solnPrev;
  solnPrev   = soln;

  solnDotPrev  = solnDot;

  return 0;
}




int femCompressibleFlows::getVelocity(VectorXd& velocity)
{
    assert(velocity.size() == ndim*Mesh->getNumNodeGlobal());
    
    int  ii, jj, ind1, ind2;
    for(ii=0; ii<Mesh->getNumNodeGlobal(); ii++)
    {
        ind1 = ii*ndim;
        ind2 = ii*ndof;

        for(jj=0; jj<ndim; jj++)
        {
          velocity[ind1+jj]  = soln[ind2+jj+(ndim == 2 ? 1 : 0)];
        }
    }
    
    return 0;
}





int femCompressibleFlows::printComputerTimes()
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




int  femCompressibleFlows::postProcess()
{
    if(debug)  PetscPrintf(MPI_COMM_WORLD, " \n femCompressibleFlows::postProcess \n");

    vtkSmartPointer<vtkUnstructuredGrid>     uGridVTK      =  vtkSmartPointer<vtkUnstructuredGrid>::New();
    vtkSmartPointer<vtkPoints>               pointsVTK     =  vtkSmartPointer<vtkPoints>::New();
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

    vtkSmartPointer<vtkFloatArray>           veloVTK        =  vtkSmartPointer<vtkFloatArray>::New();
    vtkSmartPointer<vtkFloatArray>           presVTK        =  vtkSmartPointer<vtkFloatArray>::New();
    vtkSmartPointer<vtkFloatArray>           tempVTK       =  vtkSmartPointer<vtkFloatArray>::New();
    vtkSmartPointer<vtkDoubleArray>          timeVTK       =  vtkSmartPointer<vtkDoubleArray>::New();

    vtkSmartPointer<vtkXMLUnstructuredGridWriter>  writerUGridVTK =  vtkSmartPointer<vtkXMLUnstructuredGridWriter>::New();

    //                        {0,1,2,3,4,5,6,7,8,9, 10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26};
    int  hexa27nodemap[27] =  {0,1,2,3,4,5,6,7,8,11,16, 9,17,10,18,19,12,15,13,14,24,22,20,21,23,25,26};

    //                        {0,1,2,3,4,5,6,7, 8,9,10,11,12,13,14,15,16,17};
    int  wedge18nodemap[18] = {0,1,2,3,4,5,6,8,12,7,13,14, 9,11,10,15,17,16};

    //                        {0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
    int  tetra10nodemap[10] = {0, 1, 2, 3, 4, 5, 6, 7, 9, 8};

    int ii;

    // Each rank writes only its owned elements. Points shared by elements on
    // different ranks are intentionally duplicated in the VTU pieces.
    vector<int> globalToLocal(Mesh->nNode_global, -1);
    vector<int> localToGlobal;
    localToGlobal.reserve(Mesh->nNode_local);

    for(int elem : Mesh->elemlist_local)
    {
      for(int globalNode : Mesh->elemConn[elem])
      {
        if(globalToLocal[globalNode] == -1)
        {
          globalToLocal[globalNode] = static_cast<int>(localToGlobal.size());
          localToGlobal.push_back(globalNode);
        }
      }
    }

    veloVTK->SetName("Velo");
    veloVTK->SetNumberOfComponents(3);
    veloVTK->SetNumberOfTuples(localToGlobal.size());

    presVTK->SetName("Pres");
    presVTK->SetNumberOfTuples(localToGlobal.size());
    presVTK->SetNumberOfComponents(1);

    tempVTK->SetName("Temp");
    tempVTK->SetNumberOfTuples(localToGlobal.size());
    tempVTK->SetNumberOfComponents(1);

    timeVTK->SetName("TimeValue");
    timeVTK->SetNumberOfComponents(1);
    timeVTK->SetNumberOfTuples(1);
    timeVTK->SetValue(0, myTime.cur);

    const bool is2D = Mesh->ndim == 2;
    pointsVTK->SetDataTypeToFloat();
    for(size_t localNode = 0; localNode < localToGlobal.size(); ++localNode)
    {
      const int globalNode = localToGlobal[localNode];
      const auto& point = Mesh->NodePosOrig[globalNode];
      pointsVTK->InsertNextPoint(point[0], point[1], is2D ? 0.0 : point[2]);

      const PetscInt offset = static_cast<PetscInt>(globalNode)*ndof;
      presVTK->SetValue(localNode, soln[offset]);
      tempVTK->SetValue(localNode, soln[offset + Mesh->ndim + 1]);
      veloVTK->SetTuple3(localNode, soln[offset+1], soln[offset+2],
                        is2D ? 0.0 : soln[offset+3]);
    }

    if(is2D)
    {
      for(int ee : Mesh->elemlist_local)
      {
        const auto& nodeNums = Mesh->elemConn[ee];
        const int npElem = nodeNums.size();

        if(npElem == 3)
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
      for(int ee : Mesh->elemlist_local)
      {
        const auto& nodeNums = Mesh->elemConn[ee];
        const int npElem = nodeNums.size();

        assert(npElem > 0);

        if(npElem == 4)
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
    uGridVTK->GetPointData()->SetScalars(presVTK);
    uGridVTK->GetPointData()->AddArray(tempVTK);
    uGridVTK->GetPointData()->SetVectors(veloVTK);
    uGridVTK->GetFieldData()->AddArray(timeVTK);


    if((n_mpi_procs > 1) && (this_mpi_proc == 0))
    {
      char fnameMaster[500];
      sprintf(fnameMaster,"%s%s%06d%s", config.project_name.c_str(),"-",fileCount,".pvtu");

      vtkSmartPointer<vtkXMLPUnstructuredGridWriter> writeruGridP  =  vtkSmartPointer<vtkXMLPUnstructuredGridWriter>::New();

      writeruGridP->SetFileName(fnameMaster);
      writeruGridP->SetInputData(uGridVTK);
      writeruGridP->SetNumberOfPieces(n_mpi_procs);
      writeruGridP->SetStartPiece(0);
      writeruGridP->SetEndPiece(n_mpi_procs-1);
      writeruGridP->Write();
    }

    // this barrier is important. Without it all the sub-files contain the mesh from processor 0.
    MPI_Barrier(MPI_COMM_WORLD);

    // write individual vtu files
    char fnameLocal[500];
    if(n_mpi_procs > 1)
      sprintf(fnameLocal,"%s%s%06d%s%d%s", config.project_name.c_str(),"-",fileCount,"_",this_mpi_proc,".vtu"); 
    else
      sprintf(fnameLocal,"%s%s%06d%s", config.project_name.c_str(),"-",fileCount,".vtu"); 

    writerUGridVTK->SetFileName(fnameLocal);
    writerUGridVTK->SetInputData(uGridVTK);
    writerUGridVTK->Write();

    /*
    // Write one VTU piece on each rank. Preserve the historical filename for
    // serial runs; parallel runs are opened through the PVTU descriptor.
    ostringstream stepName;
    stepName.imbue(locale::classic());
    stepName << config.project_name << '-' << setfill('0') << setw(6) << fileCount;
    const string stepBase = stepName.str();
    const string datasetFilename = stepBase + (n_mpi_procs == 1 ? ".vtu" : ".pvtu");
    const auto pieceFilename = [&](int rank)
    {
      ostringstream name;
      name.imbue(locale::classic());
      name << stepBase << "-rank" << setfill('0') << setw(6) << rank << ".vtu";
      return name.str();
    };
    const auto xmlAttribute = [](const string& value)
    {
      string escaped;
      for(char c : value)
      {
        switch(c)
        {
          case '&': escaped += "&amp;"; break;
          case '<': escaped += "&lt;"; break;
          case '"': escaped += "&quot;"; break;
          case '\t': escaped += "&#9;"; break;
          case '\n': escaped += "&#10;"; break;
          case '\r': escaped += "&#13;"; break;
          default: escaped += c; break;
        }
      }
      return escaped;
    };

    const string vtuFilename = n_mpi_procs == 1 ? datasetFilename : pieceFilename(this_mpi_proc);
    writerUGridVTK->SetFileName(vtuFilename.c_str());
    writerUGridVTK->SetInputData(uGridVTK);
    const int localWriteFailed = (writerUGridVTK->Write() == 0 ||
                                  writerUGridVTK->GetErrorCode() != vtkErrorCode::NoError);
    int anyWriteFailed = 0;
    MPI_Allreduce(&localWriteFailed, &anyWriteFailed, 1, MPI_INT, MPI_MAX, MPI_COMM_WORLD);
    if(anyWriteFailed)
      throw runtime_error("At least one MPI rank failed to write its VTU piece");

    int manifestWriteFailed = 0;
    if((n_mpi_procs > 1) && (this_mpi_proc == 0))
    {
      ofstream pvtu(datasetFilename);
      if(!pvtu)
        manifestWriteFailed = 1;
      else
      {
        pvtu << "<?xml version=\"1.0\"?>\n"
             << "<VTKFile type=\"PUnstructuredGrid\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
             << "  <PUnstructuredGrid GhostLevel=\"0\">\n"
             << "    <PPointData Scalars=\"" << presVTK->GetName()
             << "\" Vectors=\"" << veloVTK->GetName() << "\">\n";

        for(vtkFloatArray* array : {presVTK.GetPointer(), tempVTK.GetPointer(), veloVTK.GetPointer()})
        {
          pvtu << "      <PDataArray type=\"Float32\" Name=\"" << array->GetName()
               << "\" NumberOfComponents=\"" << array->GetNumberOfComponents() << "\"/>\n";
        }

        pvtu << "    </PPointData>\n"
             << "    <PPoints>\n"
             << "      <PDataArray type=\"Float32\" NumberOfComponents=\"3\"/>\n"
             << "    </PPoints>\n";

        for(int rank=0; rank<n_mpi_procs; rank++)
        {
          const string source = filesystem::path(pieceFilename(rank)).filename().string();
          pvtu << "    <Piece Source=\"" << xmlAttribute(source) << "\"/>\n";
        }

        pvtu << "  </PUnstructuredGrid>\n"
             << "</VTKFile>\n";

        pvtu.close();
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
      const string datasetSource = filesystem::path(datasetFilename).filename().string();

      outputTimes.push_back(myTime.cur);
      outputFiles.push_back(datasetSource);

      const string collectionFilename = config.project_name + ".pvd";
      ofstream pvd(collectionFilename);
      if(!pvd)
        collectionWriteFailed = 1;
      else
      {
        pvd.imbue(locale::classic());
        pvd.precision(17);
        pvd << "<?xml version=\"1.0\"?>\n"
            << "<VTKFile type=\"Collection\" version=\"0.1\" byte_order=\"LittleEndian\">\n"
            << "  <Collection>\n";

        for(size_t output=0; output<outputTimes.size(); output++)
        {
          pvd << "    <DataSet timestep=\"" << outputTimes[output]
              << "\" group=\"\" part=\"0\" file=\""
              << xmlAttribute(outputFiles[output]) << "\"/>\n";
        }

        pvd << "  </Collection>\n"
            << "</VTKFile>\n";

        pvd.close();
        if(!pvd)
          collectionWriteFailed = 1;
      }
    }

    if(n_mpi_procs > 1)
      MPI_Bcast(&collectionWriteFailed, 1, MPI_INT, 0, MPI_COMM_WORLD);
    if(collectionWriteFailed)
    {
      if(this_mpi_proc == 0)
      {
        outputTimes.pop_back();
        outputFiles.pop_back();
      }
      throw runtime_error("Failed to write the PVD time-series index");
    }
    */

    fileCount++;

    if(debug)  PetscPrintf(MPI_COMM_WORLD, " \n femCompressibleFlows::postProcess \n");

    return 0;
}







int femCompressibleFlows::calcForcesOnBoundaries()
{
    if(debug) printf("femCompressibleFlows::calcForcesOnBoundaries() ... \n");

    double  Jac, dvol, b1, b2, b3, b4, presGP, param[3], xi, xi1, xi2;
    double  grad[3][3], stress[3][3], traction[3], normal[3], tangent1[3], tangent2[3], tarpoint[3], Np[27];
    double  xx, yy, fact, fact2, curvature;

    int npElemVelo = 27;
    double  xNode[npElemVelo], yNode[npElemVelo], zNode[npElemVelo], xNodeEdge[10], yNodeEdge[10], zNodeEdge[10], Nedge[10];

    VectorXd  Nv(npElemVelo), dNvdx(npElemVelo), dNvdy(npElemVelo), dNvdz(npElemVelo);
    Nv.setZero();    dNvdx.setZero();    dNvdy.setZero();    dNvdz.setZero();

    int  gp, nGP=-1, ii, jj, TI, TIp1, TIp2, TIp3, npElemEdge;
    int  nn, dof, ind, size, domain_elem_num, domain_elem_side;

    double  rho = config.rho;
    double  mu  = config.mu;

    vector<int> nodeNums, nodeNumsPres, nodeNumsEdgeLocal;
    vector<double>  gausspoints1, gausspoints2, gaussweights;
    VectorXd  totalForce(3), totalMoment(3);

    ElementShape  elShape;
    if(ndim == 2)
    {
      for(const auto& patch_label : config.patches_output)
      {
        //cout << "patch_label = " << patch_label << endl;

        const auto it = patchesByLabel.find(patch_label);
        if (it == patchesByLabel.end())
            throw std::runtime_error("Boundary patch not found: " + patch_label);

        auto  bpt = it->second;


          totalForce.setZero();
          totalMoment.setZero();

          for(int bound_elem_id=0; bound_elem_id<bpt->boundelem_domainelem_map.size(); bound_elem_id++)
          {
            const auto& boundelem_domainelem_map = bpt->boundelem_domainelem_map[bound_elem_id];

            domain_elem_num  = get<0>(boundelem_domainelem_map);
            domain_elem_side = get<1>(boundelem_domainelem_map);
            //cout << "domain_elem_num = " << domain_elem_num << '\t' << domain_elem_side << endl;

          if(domain_elem_num >= 0)
          {
            nodeNums = Mesh->elemConn[domain_elem_num];
            nodeNumsPres = nodeNums;

            npElemVelo = nodeNums.size();

            nodeNumsEdgeLocal = bpt->nodeNumsEdgeLocal[bound_elem_id];
            npElemEdge = nodeNumsEdgeLocal.size();

            //cout << "npElemVelo = " << npElemVelo << '\t' << npElemEdge << endl;

            if( npElemVelo == 3 )
            {
              nGP = 2;
              elShape = ELEM_SHAPE_TRIA;
    
              if(BEZIER_ELEMENTS)
                elShape = ELEM_SHAPE_TRIA_BERNSTEIN;
            }
            else if( (npElemVelo == 6) || (npElemVelo == 7) )
            {
              nGP = 3;
              elShape = ELEM_SHAPE_TRIA;
    
              if(BEZIER_ELEMENTS)
                elShape = ELEM_SHAPE_TRIA_BERNSTEIN;
            }
            else if( npElemVelo == 10 )
            {
              nGP = 4;
              elShape = ELEM_SHAPE_TRIA;
            }
            else if( npElemVelo == 4 )
            {
              nGP = 2;
              elShape = ELEM_SHAPE_QUAD;
    
              if(BEZIER_ELEMENTS)
                elShape = ELEM_SHAPE_QUAD_BERNSTEIN;
            }
            else if( npElemVelo == 9 )
            {
              nGP = 3;
              elShape = ELEM_SHAPE_QUAD;
    
              if(BEZIER_ELEMENTS)
                elShape = ELEM_SHAPE_QUAD_BERNSTEIN;
            }
            else if( npElemVelo == 16 )
            {
              nGP = 4;
              elShape = ELEM_SHAPE_QUAD;
    
              if(BEZIER_ELEMENTS)
                elShape = ELEM_SHAPE_QUAD_BERNSTEIN;
            }

            getGaussPoints1D(nGP, gausspoints1, gaussweights);

            for(ii=0; ii<npElemVelo; ii++)
            {
              nn = nodeNums[ii];
              xNode[ii] = Mesh->NodePosOrig[nn][0];
              yNode[ii] = Mesh->NodePosOrig[nn][1];
            }

            for(ii=0; ii<npElemEdge; ii++)
            {
              nn = nodeNumsEdgeLocal[ii];
              xNodeEdge[ii] = xNode[nn];
              yNodeEdge[ii] = yNode[nn];
            }

            for(gp=0; gp<nGP; gp++)
            {
                // compute the normal and the Jacobian
                param[0] = gausspoints1[gp];

                LagrangeBasisFunsEdge2D(npElemEdge, param, xNodeEdge, yNodeEdge, Nedge, &dNvdx[0], &dNvdy[0], normal, curvature, Jac);

                dvol = gaussweights[gp]*Jac;
                //cout << "normal = " << normal[0] << '\t' << normal[1] << '\t' << dvol << endl;

                tarpoint[0] = tarpoint[1] = 0.0;
                for(ii=0; ii<npElemEdge; ii++)
                {
                  tarpoint[0] += xNodeEdge[ii]*Nedge[ii];
                  tarpoint[1] += yNodeEdge[ii]*Nedge[ii];
                }
                //cout << "geom = " << tarpoint[0] << '\t' << tarpoint[1] << endl;

                //pointInverseTria6node(xNode, yNode, tarpoint, param);

                xi = param[0];
                getVolumeElementGaussPointsForBoundaryElements2D(elShape, domain_elem_side, xi, param);

                //cout << "param = " << param[0] << '\t' << param[1] << endl;
                //compute the basis functions of calculating the stress
                computeBasisFunctions2D(false, elShape, npElemVelo, param, xNode, yNode, &Nv[0], &dNvdx[0], &dNvdy[0], Jac);

                // calculate the velocity gradient
                grad[0][0] = grad[0][1] = grad[1][0] = grad[1][1] = 0.0;
                presGP = 0.0;
                for(ii=0; ii<npElemVelo; ii++)
                {
                    TI   = nodeNums[ii]*ndof;
                    TIp1 = TI+1;
                    TIp2 = TI+2;

                    b1 = soln[TIp1];
                    b2 = soln[TIp2];

                    grad[0][0] += b1*dNvdx[ii];
                    grad[0][1] += b1*dNvdy[ii];
                    grad[1][0] += b2*dNvdx[ii];
                    grad[1][1] += b2*dNvdy[ii];

                    presGP += soln[TI]*Nv[ii];
                }

                fact = 2.0*mu*(grad[0][0]+grad[1][1])/3.0;
                stress[0][0] = 2.0*mu*grad[0][0] - fact - presGP;
                stress[0][1] = mu*(grad[0][1]+grad[1][0]);
                stress[1][0] = stress[0][1];
                stress[1][1] = 2.0*mu*grad[1][1] - fact - presGP;

                traction[0] = stress[0][0]*normal[0] + stress[0][1]*normal[1];
                traction[1] = stress[1][0]*normal[0] + stress[1][1]*normal[1];

                for(ii=0; ii<npElemEdge; ii++)
                {
                    b4 = Nedge[ii]*dvol;

                    totalForce[0] += (b4*traction[0]);
                    totalForce[1] += (b4*traction[1]);
                }
            }//for(gp=0;...
          }
          }

          errpetsc = MPI_Allreduce(MPI_IN_PLACE, totalForce.data(),  3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);  CHKERRQ(errpetsc);
          errpetsc = MPI_Allreduce(MPI_IN_PLACE, totalMoment.data(), 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);  CHKERRQ(errpetsc);
          if (this_mpi_proc == 0)
          {
            bpt->forcedata << myTime.cur << '\t' << totalForce[0]  << '\t' << totalForce[1]  << '\t' << totalForce[2]
                                         << '\t' << totalMoment[0] << '\t' << totalMoment[1] << '\t' << totalMoment[2] << endl;
          }
      }
    }
    else if(ndim == 3)
    {
      for(const auto& patch_label : config.patches_output)
      {
        cout << "patch_label = " << patch_label << endl;

        const auto it = patchesByLabel.find(patch_label);
        if (it == patchesByLabel.end())
            throw std::runtime_error("Boundary patch not found: " + patch_label);

        auto  bpt = it->second;

          totalForce.setZero();
          totalMoment.setZero();

          for(int bound_elem_id=0; bound_elem_id<bpt->boundelem_domainelem_map.size(); bound_elem_id++)
          {
            const auto& boundelem_domainelem_map = bpt->boundelem_domainelem_map[bound_elem_id];

            domain_elem_num  = get<0>(boundelem_domainelem_map);
            domain_elem_side = get<1>(boundelem_domainelem_map);
            //cout << "domain_elem_num = " << domain_elem_num << '\t' << domain_elem_side << endl;

          if(domain_elem_num >= 0)
          {
            nodeNums = Mesh->elemConn[domain_elem_num];
            nodeNumsPres = nodeNums;

            npElemVelo = nodeNums.size();

            nodeNumsEdgeLocal = bpt->nodeNumsEdgeLocal[bound_elem_id];
            npElemEdge = nodeNumsEdgeLocal.size();

            if( npElemVelo == 4 )
            {
              elShape = ELEM_SHAPE_TETRA;
              nGP = getGaussPoints2D(3, gausspoints1, gausspoints2, gaussweights);
            }
            else if( (npElemVelo == 10) || (npElemVelo == 11) )
            {
              elShape = ELEM_SHAPE_TETRA;
              nGP = getGaussPoints2D(6, gausspoints1, gausspoints2, gaussweights);
            }
            else if( npElemVelo == 20 )
            {
              elShape = ELEM_SHAPE_TETRA;
              nGP = getGaussPoints2D(10, gausspoints1, gausspoints2, gaussweights);
            }
            else if( npElemVelo == 8 )
            {
              elShape = ELEM_SHAPE_HEXA;
              nGP = getGaussPoints2D(4, gausspoints1, gausspoints2, gaussweights);
            }
            else if( npElemVelo == 27 )
            {
              elShape = ELEM_SHAPE_HEXA;
              nGP = getGaussPoints2D(9, gausspoints1, gausspoints2, gaussweights);
            }

            for(ii=0; ii<npElemVelo; ii++)
            {
              nn = nodeNums[ii];
              xNode[ii] = Mesh->NodePosOrig[nn][0];
              yNode[ii] = Mesh->NodePosOrig[nn][1];
              zNode[ii] = Mesh->NodePosOrig[nn][2];
            }

            for(ii=0; ii<npElemEdge; ii++)
            {
              nn = nodeNumsEdgeLocal[ii];
              xNodeEdge[ii] = xNode[nn];
              yNodeEdge[ii] = yNode[nn];
              zNodeEdge[ii] = zNode[nn];
            }

            for(gp=0; gp<nGP; gp++)
            {
                // compute the normal and the Jacobian
                param[0] = gausspoints1[gp];
                param[1] = gausspoints2[gp];

                LagrangeBasisFunsFace(npElemEdge, param, xNodeEdge, yNodeEdge, zNodeEdge, Nedge, normal, tangent1, tangent2, Jac);

                dvol = gaussweights[gp]*Jac;
                //cout << "normal = " << normal[0] << '\t' << normal[1] << '\t' << dvol << endl;

                tarpoint[0] = tarpoint[1] = tarpoint[2] = 0.0;
                for(ii=0; ii<npElemEdge; ii++)
                {
                  tarpoint[0] += xNodeEdge[ii]*Nedge[ii];
                  tarpoint[1] += yNodeEdge[ii]*Nedge[ii];
                  tarpoint[2] += zNodeEdge[ii]*Nedge[ii];
                }

                xi1 = param[0];
                xi2 = param[1];
                getVolumeElementGaussPointsForBoundaryElements3D(elShape, domain_elem_side, xi1, xi2, param);

                //compute the basis functions of calculating the stress
                computeBasisFunctions3D(false, elShape, npElemVelo, param, xNode, yNode, zNode, &Nv[0], &dNvdx[0], &dNvdy[0], &dNvdz[0], Jac);

                // calculate the velocity gradient
                grad[0][0] = grad[0][1] = grad[0][2] = 0.0;
                grad[1][0] = grad[1][1] = grad[1][2] = 0.0;
                grad[2][0] = grad[2][1] = grad[2][2] = 0.0;
                presGP = 0.0;
                for(ii=0; ii<npElemVelo; ii++)
                {
                    TI   = nodeNums[ii]*ndof;
                    TIp1 = TI+1;
                    TIp2 = TI+2;
                    TIp3 = TI+3;

                    b1 = soln[TI];
                    b2 = soln[TIp1];
                    b3 = soln[TIp2];

                    grad[0][0] += b1*dNvdx[ii];
                    grad[0][1] += b1*dNvdy[ii];
                    grad[0][2] += b1*dNvdz[ii];

                    grad[1][0] += b2*dNvdx[ii];
                    grad[1][1] += b2*dNvdy[ii];
                    grad[1][2] += b2*dNvdz[ii];

                    grad[2][0] += b3*dNvdx[ii];
                    grad[2][1] += b3*dNvdy[ii];
                    grad[2][2] += b3*dNvdz[ii];

                    presGP += soln[TIp3]*Nv[ii];
                }

                stress[0][0] = mu*grad[0][0] - presGP;
                stress[0][1] = mu*grad[0][1] ;
                stress[0][2] = mu*grad[0][2] ;

                stress[1][0] = mu*grad[1][0] ;
                stress[1][1] = mu*grad[1][1] - presGP;
                stress[1][2] = mu*grad[1][2] ;

                stress[2][0] = mu*grad[2][0] ;
                stress[2][1] = mu*grad[2][1] ;
                stress[2][2] = mu*grad[2][2] - presGP;

                traction[0] = stress[0][0]*normal[0] + stress[0][1]*normal[1] + stress[0][2]*normal[2];
                traction[1] = stress[1][0]*normal[0] + stress[1][1]*normal[1] + stress[1][2]*normal[2];
                traction[2] = stress[2][0]*normal[0] + stress[2][1]*normal[1] + stress[2][2]*normal[2];

                for(ii=0; ii<npElemEdge; ii++)
                {
                    b4 = Nedge[ii]*dvol;

                    totalForce[0] += (b4*traction[0]);
                    totalForce[1] += (b4*traction[1]);
                    totalForce[2] += (b4*traction[2]);
                }
            }//for(gp=0;...
          }
          }

          errpetsc = MPI_Allreduce(MPI_IN_PLACE, totalForce.data(),  3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);  CHKERRQ(errpetsc);
          errpetsc = MPI_Allreduce(MPI_IN_PLACE, totalMoment.data(), 3, MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);  CHKERRQ(errpetsc);
          if (this_mpi_proc == 0)
          {
            bpt->forcedata << myTime.cur << '\t' << totalForce[0]  << '\t' << totalForce[1]  << '\t' << totalForce[2]
                                         << '\t' << totalMoment[0] << '\t' << totalMoment[1] << '\t' << totalMoment[2] << endl;
          }
      }
    }

    if(debug) printf("femCompressibleFlows::calcForcesOnBoundaries() ... \n");

    return 0;
}




