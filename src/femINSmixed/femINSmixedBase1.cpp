#include <algorithm>
#include <chrono>
#include "femINSmixedBase.h"
#include "KimMoinFlow.h"
#include "elementutilitiescfd.h"
#include "FunctionsSolver.h"
#include "util.h"
#include "ImmersedIntegrationElement.h"
#include "ImmersedSolid.h"
#include "QuadratureUtil.h"
#include "BasisFunctionsLagrange.h"
#include "BasisFunctionsBernstein.h"

#include <boost/algorithm/string.hpp>
#include <unordered_map>
#include <unistd.h>
#include <tuple>
#include "MyTime.h"


extern  MyTime  myTime;
extern  bool    debug;


using namespace std;



femINSmixedBase::femINSmixedBase()
{
    MPI_Comm_size(MPI_COMM_WORLD, &n_mpi_procs);
    MPI_Comm_rank(MPI_COMM_WORLD, &this_mpi_proc);

    PROBLEM_TYPE = "NavierStokes_Mixed";

    ndof = 0; fileCount = 0;

    veloDOF = 0;  dispDOF = 0;  presDOF = 0;  lambdaDOF = 0;  totalDOF = 0;  solidDOF = 0;

    computerTimeAssembly = computerTimeSolver = computerTimePostprocess = computerTimePattern = computerTimeTimeLoop = 0.0;
    
    GRID_CHANGED = false; IB_MOVED = false;
    USER_CFL = false;
    debug = true;
    BEZIER_ELEMENTS = false;

    DofLayout.insert({"ux", 0});
    DofLayout.insert({"uy", 1});
    DofLayout.insert({"uz", 2});
    DofLayout.insert({"p",  0});

    dir_name = get_current_dir_name();
    vector<string> stringlist;
    boost::algorithm::split(stringlist, dir_name, boost::is_any_of("/"), boost::token_compress_on);
    for(auto& str: stringlist)  boost::trim(str);
    dir_name = stringlist[stringlist.size()-1];

}





femINSmixedBase::~femINSmixedBase()
{

}




int femINSmixedBase::readConfiguration(string& config_fname)
{
    PetscPrintf(MPI_COMM_WORLD, " femINSmixedBase::readConfiguration \n");

    ifstream  infile(config_fname);

    if(infile.fail())
    {
       cout << " Could not open input file " << endl;
       exit(-1);
    }

    config.read(config_fname, PROBLEM_TYPE);


    // Read ELEMENT_TYPE from config file
    YAML::Node root = YAML::LoadFile(config_fname);

    const auto& element_props = root["element_properties"];

    if(!element_props)
    {
        throw std::runtime_error("Missing 'element_properties' section in config file");
    }

    if(!element_props["type"])
    {
        throw std::runtime_error("Missing 'type' in element_properties section in config file");
    }

    ELEMENT_TYPE = element_props["type"].as<std::string>();



    PetscPrintf(MPI_COMM_WORLD, " femINSmixedBase::readConfiguration ... Configuration file is successfully read \n");

    return 0;
}





int  femINSmixedBase::readInputGMSH(string& fname)
{
    cout << " femINSmixedBase::readInputGMSH " << endl;

    Mesh = make_shared<myMesh>();

    Mesh->readInputGMSH(fname);

    ndim = Mesh->getDimension();
    ndof = ndim;

    return 0;
}








int femINSmixedBase::prepareInputData()
{
    printf("\n     femINSmixedBase::prepareInputData()  .... STARTED ...\n");

    int ii, jj, kk, ee, nn, ind, n1, n2, dof, npElem, nsize;

    string fname = "./inputs/" + config.meshprefix + ".msh";
    readInputGMSH(fname);
    assert(ndim > 0 && ndim < 4);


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


    // femINSstabilised uses the fixed reference coordinates in NodePosOrig.
    // Release the unused current and updated coordinate arrays.
    std::vector<myPoint>().swap(Mesh->NodePosNew);
    std::vector<myPoint>().swap(Mesh->NodePosCur);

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


    tisdata.setPhysicsType( std::string("fluid") );
    tisdata.scheme_type = config.solverparams.timeScheme;


    npElemVelo = Mesh->elemConn[0].size();

    cout << "ELEMENT_TYPE = " << '\t' << ELEMENT_TYPE << endl;

    if( (ELEMENT_TYPE == "P2P1") || (ELEMENT_TYPE == "p2p1") )
    {
      if(ndim == 2)
      {
          npElemVelo = 6;
          npElemPres = 3;
      }
      else
      {
          npElemVelo = 10;
          npElemPres = 4;
      }
    }
    else if( (ELEMENT_TYPE == "P2bP1dc") || (ELEMENT_TYPE == "p2bp1dc") )
    {
      if(ndim == 2)
      {
          npElemVelo = 7;
          npElemPres = 3;
      }
      else
      {
          npElemVelo = 11;
          npElemPres = 4;
      }

      Mesh->addBubbleNodes();
    }
    else if( (ELEMENT_TYPE == "P3P1dc") || (ELEMENT_TYPE == "p3p1dc") )
    {
      if(ndim == 2)
      {
          npElemVelo = 10;
          npElemPres = 3;
      }
      else
      {
          npElemVelo = 20;
          npElemPres = 4;
      }
    }
    else if( (ELEMENT_TYPE == "Q2Q1") || (ELEMENT_TYPE == "q2q1") )
    {
      if(ndim == 2)
      {
          npElemVelo = 9;
          npElemPres = 4;
      }
      else
      {
          npElemVelo = 27;
          npElemPres = 8;
      }
    }
    else if( (ELEMENT_TYPE == "Q3Q1dc") || (ELEMENT_TYPE == "q3q1dc") )
    {
      if(ndim == 2)
      {
          npElemVelo = 16;
          npElemPres = 4;
      }
      else
      {
          npElemVelo = 64;
          npElemPres = 8;
      }
    }
    else
    {
        throw  runtime_error("Invalid ELEMENT_TYPE in femINSmixedBase::prepareInputData");
    }

    cout << " npElemVelo        =  " << npElemVelo << endl;
    cout << " npElemPres        =  " << npElemPres << endl;

    assert(Mesh->elemConn[0].size() == npElemVelo);

    nNode_Velo = Mesh->nNode_global;
    nNode_Pres = Mesh->nNode_global;


    vector<int> nodeNums, nodeNumsPres, globalDOFnums, vecTemp, forAssyVec;

    globalDOFnumsAll.resize(Mesh->nElem_global);
    forAssyVecVeloAll.resize(Mesh->nElem_global);
    forAssyVecPresAll.resize(Mesh->nElem_global);
    nodeNumsPresAll.resize(Mesh->nElem_global);

    for(ee=0; ee<Mesh->nElem_global; ++ee)
    {
        nodeNums = Mesh->elemConn[ee];
        npElem = nodeNums.size();

        nsize = ndof*npElem;

        globalDOFnums.resize(nsize);
        forAssyVec.resize(nsize);

        for(ii=0; ii<npElem; ++ii)
        {
          n1 = ndof*ii;
          n2 = ndof*nodeNums[ii];

          for(dof=0; dof<ndof; ++dof)
          {
            globalDOFnums[n1+dof] = n2+dof;
          }
        }

        globalDOFnumsAll[ee]  = globalDOFnums;

        forAssyVecVeloAll[ee] = globalDOFnums;

        nodeNumsPres.resize(npElemPres);
        for(ii=0; ii<npElemPres; ii++)
          nodeNumsPres[ii] = nodeNums[ii];

        nodeNumsPresAll[ee]   = nodeNumsPres;
        forAssyVecPresAll[ee] = nodeNumsPres;
    }


    // pressure nodes and DOFs for elements with discontinuous pressure spaces
    if( (ndim == 2) && ( (npElemVelo == 7) || (npElemVelo == 10) || (npElemVelo == 16) ) 
        ||
        (ndim == 3) && ( (npElemVelo == 11) || (npElemVelo == 20) ) )
    {
        nNode_Pres = Mesh->nElem_global*npElemPres;

        for(ee=0; ee<Mesh->nElem_global; ++ee)
        {
            nodeNumsPres.resize(npElemPres);

            ind = ee*npElemPres;
            for(ii=0; ii<npElemPres; ii++)
              nodeNumsPres[ii] = ind+ii;

            nodeNumsPresAll[ee]   = nodeNumsPres;
            forAssyVecPresAll[ee] = nodeNumsPres;
        }
    }

    prepareImmersedSolids();


    ///////////////////////////////////////////////////////////////////
    //
    // find mid nodes and modify the nodal coordinates and Dirichlet BCs
    //
    ///////////////////////////////////////////////////////////////////

    // create the arrays for proce midnodes
    // index 0 --- 1 - midnode, 0 - not midnode
    // index 1 --- connecting node 1
    // index 2 --- connecting node 2

    midNodeData.resize(Mesh->nNode_global);
    for(ii=0; ii<Mesh->nNode_global; ++ii)
    {
      midNodeData[ii].resize(3);

      // set the default value to 0 ('not a mid-node')
      midNodeData[ii][0] = 0;  midNodeData[ii][1] = 0;  midNodeData[ii][2] = 0;
    }

    if( (ndim == 2) && (npElemVelo == 6) || (npElemVelo == 9) ||
        (ndim == 3) && (npElemVelo == 10) )
      processDataForBernesteinElements();


    printf("     femINSmixedBase::prepareInputData()  .... FINISHED ...\n\n");

    return 0;
}




int  femINSmixedBase::processDataForBernesteinElements()
{
    int ee, ii, jj;

    vector<int>  nodeNums;

    if( (npElemVelo == 6) || (npElemVelo == 7) )
    {
      for(ee=0; ee<Mesh->nElem_global; ++ee)
      {
        nodeNums = Mesh->elemConn[ee];

        ii = nodeNums[3];
        midNodeData[ii][0] = 1;
        midNodeData[ii][1] = nodeNums[0];
        midNodeData[ii][2] = nodeNums[1];

        ii = nodeNums[4];
        midNodeData[ii][0] = 1;
        midNodeData[ii][1] = nodeNums[1];
        midNodeData[ii][2] = nodeNums[2];

        ii = nodeNums[5];
        midNodeData[ii][0] = 1;
        midNodeData[ii][1] = nodeNums[2];
        midNodeData[ii][2] = nodeNums[0];
      }
    }
    else if(npElemVelo == 9)
    {
      for(ee=0; ee<Mesh->nElem_global; ++ee)
      {
        nodeNums = Mesh->elemConn[ee];

        ii = nodeNums[4];
        midNodeData[ii][0] = 1;
        midNodeData[ii][1] = nodeNums[0];
        midNodeData[ii][2] = nodeNums[1];

        ii = nodeNums[5];
        midNodeData[ii][0] = 1;
        midNodeData[ii][1] = nodeNums[1];
        midNodeData[ii][2] = nodeNums[2];

        ii = nodeNums[6];
        midNodeData[ii][0] = 1;
        midNodeData[ii][1] = nodeNums[2];
        midNodeData[ii][2] = nodeNums[3];

        ii = nodeNums[7];
        midNodeData[ii][0] = 1;
        midNodeData[ii][1] = nodeNums[3];
        midNodeData[ii][2] = nodeNums[0];
      }
    }
    else if(npElemVelo == 10)
    {
      for(ee=0; ee<Mesh->nElem_global; ++ee)
      {
        nodeNums = Mesh->elemConn[ee];

        ii = nodeNums[4];
        midNodeData[ii][0] = 1;
        midNodeData[ii][1] = nodeNums[0];
        midNodeData[ii][2] = nodeNums[1];

        ii = nodeNums[5];
        midNodeData[ii][0] = 1;
        midNodeData[ii][1] = nodeNums[1];
        midNodeData[ii][2] = nodeNums[2];

        ii = nodeNums[6];
        midNodeData[ii][0] = 1;
        midNodeData[ii][1] = nodeNums[0];
        midNodeData[ii][2] = nodeNums[2];

        ii = nodeNums[7];
        midNodeData[ii][0] = 1;
        midNodeData[ii][1] = nodeNums[3];
        midNodeData[ii][2] = nodeNums[0];

        ii = nodeNums[8];
        midNodeData[ii][0] = 1;
        midNodeData[ii][1] = nodeNums[1];
        midNodeData[ii][2] = nodeNums[3];

        ii = nodeNums[9];
        midNodeData[ii][0] = 1;
        midNodeData[ii][1] = nodeNums[2];
        midNodeData[ii][2] = nodeNums[3];
      }
    }

    ///////////////////////////////////////////////////////////////////
    //
    // Update mid-node coordinates for the Bernstein elements
    //
    ///////////////////////////////////////////////////////////////////

    /*
    if(BEZIER_ELEMENTS)
    {
      double  xx, yy, zz, fact;

      // loop over the nodes and adjust nodal coordinates
      //
      int  n1, n2;
      for(int nn=0; nn<Mesh->nNode_global; nn++)
      {
        if( midNodeData[nn][0] )
        {
          n1 = midNodeData[nn][1];
          n2 = midNodeData[nn][2];

          xx = 0.25*Mesh->NodePosOrig[n1][0] + 0.25*Mesh->NodePosOrig[n2][0];
          yy = 0.25*Mesh->NodePosOrig[n1][1] + 0.25*Mesh->NodePosOrig[n2][1];

          Mesh->NodePosOrig[nn][0] = 2.0*(Mesh->NodePosOrig[nn][0] - xx);
          Mesh->NodePosOrig[nn][1] = 2.0*(Mesh->NodePosOrig[nn][1] - yy);

          if(ndim == 3)
          {
            zz = 0.25*Mesh->NodePosOrig[n1][2] + 0.25*Mesh->NodePosOrig[n2][2];

            Mesh->NodePosOrig[nn][2] = 2.0*(Mesh->NodePosOrig[nn][2] - zz);
          }
        }
      }
    }
    */

    return 0;
}




int  femINSmixedBase::readImmersedSolids(string& fname)
{
    cout << " Reading Immersed elements \n\n " << endl;

    //ImmersedSolid  *imsolid = new ImmersedSolid;
    //imsolid->readInput(fname);
    //ImmersedBodyObjects.push_back(imsolid);

    ImmersedBodyObjects.push_back(make_unique<ImmersedSolid>());

    ImmersedBodyObjects[ImmersedBodyObjects.size()-1]->readInput(fname);

    cout << " no. of immersed Nodes              =  " << ImmersedBodyObjects[0]->getNumberOfNodes() << endl;
    cout << " no. of immersed Elements           =  " << ImmersedBodyObjects[0]->getNumberOfElements() << endl;

    return 0;
}




int  femINSmixedBase::prepareImmersedSolids()
{
    if(ImmersedBodyObjects.size() == 0)
      return 0;

    printf("\n     femINSmixedBase::prepareImmersedSolids()  .... STARTED ...\n");

    int iie, bb, gp, elnum, ind1, ind2;
    myPoint  geom;

    vector<int> nodeNums;

    for(bb=0;bb<ImmersedBodyObjects.size();bb++)
    {
      for(auto& lme : ImmersedBodyObjects[bb]->ImmIntgElems)
      {
        //cout << bb << '\t' << iie << '\t' << lme->isActive() << '\t' << lme->gausspoints.size() << endl;

        nodeNums = lme->nodeNums;

        //printVector(nodeNums);

        if( lme->isActive() )
        {
          for(int ii=0; ii<nodeNums.size(); ii++)
          {
            ind1 = ii*ndim;
            ind2 = nodeNums[ii]*ndim;

            for(int jj=0; jj<ndim; jj++)
              lme->forAssyVec[ind1+jj] = ind2+jj;
          }

          for(gp=0; gp<lme->gausspoints1.size(); gp++)
          {
            //cout << "gp = " << gp << endl;

            lme->computePointAtGP(gp, geom);
            //ImmersedBodyObjects[bb]->computePointAtGP(iie, lme->gausspoints[gp], geom);

            //cout << " finding Background element " << endl;

            elnum = findElementNumber(geom);

            //cout << " Background element number = " << elnum << endl;

            lme->elemNums[gp] = elnum;

            //printf("xx = %12.6f, yy = %12.6f, zz = %12.6f, dvol = %5d, \n", geom[0], geom[1], geom[2], elnum);

            //lme->elems[gp] = elems[elnum];
          }
        }
      }
    }


    printf("\n     femINSmixedBase::prepareImmersedSolids()  .... FINISHED ...\n");

    return 0;
}





int femINSmixedBase::printInfo()
{
/*
  printf("\n Background Fluid Grid information \n");
    printf("\n ----------------------------------------------------------------------------- \n");
    printf("\t   Problem   Dimension        =  %5d\n\n", DIM);
    printf("\t   Polynomial Degree          =  %5d\t%5d\t%5d\n\n", degree[0], degree[1], degree[2]);
    printf("\t   Number of Elements         =  %5d\t%5d\t%5d\n\n", nelem[0], nelem[1], nelem[2]);
    printf("\t   Origin of the grid         =  %12.6f\t%12.6f\t%12.6f\n\n", origin[0], origin[1], origin[2]);
    printf("\t   Grid Length                =  %12.6f\t%12.6f\t%12.6f\n\n", gridLEN[0], gridLEN[1], gridLEN[2]);
    printf("\t   MAXIMUM REFINEMENT LEVEL   =  %5d\n\n", MAX_LEVEL);
    printf("\t   DOF at each Control Point  =  %5d\n\n", ndof);
    printf("\t   Total number of DOF        =  %5d\n\n", totalDOF);
    printf("\n ----------------------------------------------------------------------------- \n");
*/
    return 0;
}







int femINSmixedBase::setSpecifiedDOFs_Velocity()
{
    if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femINSmixedBase::setSpecifiedDOFs_Velocity() ... STARTED \n");

    vector<int>  nodeNums;
    int ii, jj, nn, ind, dof;

    dofs_specified_velo.clear();
    dofs_specified_velo_bool.resize(veloDOF, false);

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
               (bc.dof_name == "p")
             )
          )
        {
          throw std::runtime_error("femINSmixedBase::setSpecifiedDOFs_Velocity() ... Invalid dof_name in the boundary condition for the patch : " + bc.patch_label);
        }

        const auto it = patchesByLabel.find(bc.patch_label);
        if (it == patchesByLabel.end())
            throw std::runtime_error("femINSmixedBase::setSpecifiedDOFs_Velocity() ... Boundary patch not found : " + bc.patch_label);

        const auto& nodeNums = it->second->nodeNums;

        if( (bc.dof_name == "ux") ||
            (bc.dof_name == "uy") ||
            (bc.dof_name == "uz")
          )
        {
            dof = DofLayout.at(bc.dof_name);

            if(dof < ndim)
            {
                for(ii=0; ii<nodeNums.size(); ++ii)
                {
                    nn = nodeNums[ii];
                    ind = nn*ndim+dof;

                    dofs_specified_velo.push_back(ind);
                    dofs_specified_velo_bool[ind] = true;
                }
            }
        }
        else if(bc.dof_name == "wall")
        {
            for(ii=0; ii<nodeNums.size(); ++ii)
            {
              ind = nodeNums[ii]*ndim;
              for(dof=0; dof<ndim; ++dof)
              {
                dofs_specified_velo.push_back(ind+dof);
                dofs_specified_velo_bool[ind+dof] = true;
              }
            }
        }
    }

    findUnique(dofs_specified_velo);
    //printVector(dofs_specified_velo);

    if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femINSmixedBase::setSpecifiedDOFs_Velocity() ... ENDED \n");

    return 0;
}








int femINSmixedBase::setSpecifiedDOFs_Pressure()
{
    if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femINSmixedBase::setSpecifiedDOFs_Pressure() ... STARTED \n");

    vector<int>  nodeNums;
    int ii, jj, nn, ind, dof;

    dofs_specified_pres.clear();
    dofs_specified_pres_bool.resize(nNode_Pres, false);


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
               (bc.dof_name == "p")
             )
          )
        {
          throw std::runtime_error("femINSmixedBase::setSpecifiedDOFs_Pressure() ... Invalid dof_name in the boundary condition for the patch " + bc.patch_label);
        }


        if( (bc.dof_name == "P") || (bc.dof_name == "p") )
        {
            const auto it = patchesByLabel.find(bc.patch_label);
            if (it == patchesByLabel.end())
              throw std::runtime_error("femINSmixedBase::setSpecifiedDOFs_Pressure() ... Boundary patch not found: " + bc.patch_label);

            const auto& nodeNums = it->second->nodeNums;

            for(ii=0; ii<nodeNums.size(); ++ii)
            {
                nn = nodeNums[ii];

                if( !midNodeData[nn][0] )
                {
                  dofs_specified_pres.push_back(nn);
                  dofs_specified_pres_bool[nn] = true;
                }
            }
        }
    }

    findUnique(dofs_specified_pres);
    printVector(dofs_specified_pres);

    if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femINSmixedBase::setSpecifiedDOFs_Pressure() ... ENDED \n");

    return 0;
}







int femINSmixedBase::preparePressureSpaces()
{
    if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femINSmixedBase::preparePressureSpaces() ... STARTED \n");

    if( (npElemVelo == 7) || (npElemVelo == 10) )
      nNode_Pres = 3*Mesh->nElem_global;
    else if( (npElemVelo == 16) )
      nNode_Pres = 4*Mesh->nElem_global;
    else if( (npElemVelo == 11) || (npElemVelo == 20) )
      nNode_Pres = 4*Mesh->nElem_global;
    else
      nNode_Pres = Mesh->nNode_global;

    // gather all the pressure nodes (dofs)
    //
    pressure_nodes.clear();

    int  ee, ii, jj, ind;
    vector<int>  nodeNumsPres, forAssyVecPres;

    for(ee=0; ee<Mesh->nElem_global; ee++)
    {
        nodeNumsPres = nodeNumsPresAll[ee];

        for(ii=0; ii<nodeNumsPres.size(); ii++)
          pressure_nodes.push_back(nodeNumsPres[ii]);
    }

    findUnique(pressure_nodes);
    //printVector(pressure_nodes);

    presDOF = pressure_nodes.size();

    cout << " nNode_Pres = " << nNode_Pres << endl;
    cout << " presDOF    = " << presDOF << endl;

    // array for assembling pressure solution into the full vector
    assyForSolnPres = pressure_nodes;


    vector<int>  ID_pres(nNode_Pres,-1);

    for(ii=0; ii<presDOF; ii++)
    {
      ID_pres[pressure_nodes[ii]] = ii;
    }

    printVector(dofs_specified_pres);
    vector<int>  dofs_specified_pres_temp = dofs_specified_pres;

    for(ii=0; ii<dofs_specified_pres_temp.size(); ii++)
    {
      // global node number to presDOF
      dofs_specified_pres[ii] = ID_pres[dofs_specified_pres_temp[ii]];

      ID_pres[dofs_specified_pres_temp[ii]] = -1;
    }

    //cout << "ID_pres" << endl;
    //printVector(ID_pres);


    // reassign the pressure nodes for assembling
    // pressure term contributions of stiffness matrix
    for(ee=0; ee<Mesh->nElem_global; ee++)
    {
        nodeNumsPres = nodeNumsPresAll[ee];
        //printVector(nodeNumsPres);

        ind = nodeNumsPres.size();

        for(ii=0; ii<ind; ii++)
        {
          forAssyVecPresAll[ee][ii] = ID_pres[nodeNumsPres[ii]];
        }
        //printVector(elems[ee]->forAssyVecPres);
    }

    if(debug)  PetscPrintf(PETSC_COMM_WORLD, "femINSmixedBase::preparePressureSpaces() ... ENDED \n");

    return 0;
}








int femINSmixedBase::setBoundaryConditions()
{
    if(debug) {PetscPrintf(MPI_COMM_WORLD, "\n\n femINSmixedBase::setBoundaryConditions() ... STARTED \n");}

    int  ii, nn, dof, index=-1, timeFuncNum, ind;
    double xc, yc, zc, value, loadFactor;
    vector<int> nodeNums;

    veloApplied.setZero();
    presApplied.setZero();

    // set boundary conditions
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

        //printVector(nodeNums);

        if( (bc.dof_name == "ux") ||
            (bc.dof_name == "uy") ||
            (bc.dof_name == "uz")
          )
        {
            if(bc.timeFunction == -1)
              loadFactor = 1.0;
            else
              loadFactor = config.timeFunctions[bc.timeFunction]->getValue();

            //PetscPrintf(MPI_COMM_WORLD, " bc->label = %10s ...  bc->timeFunctionNum = %d ... load Factor = %12.6f \n", bc->label.c_str(), bc->timeFunctionNum,  loadFactor);
            //printf(" bc->label = %10s ...  bc->timeFunctionNum = %d ... load Factor = %12.6f \n", bc->label.c_str(), bc->timeFunctionNum,  loadFactor);

            myMathFunction  mathfun;
            mathfun.initialise(bc.expression);

            dof = DofLayout.at(bc.dof_name);

            for(ii=0; ii<nodeNums.size(); ++ii)
            {
                //nn = node_map_get_old[nodeNums[i]];
                nn = nodeNums[ii];

                xc = Mesh->NodePosOrig[nn][0];
                yc = Mesh->NodePosOrig[nn][1];
                zc = Mesh->NodePosOrig[nn][2];

                value = mathfun.getValue(xc, yc, zc, myTime.cur) * loadFactor;

                //cout << xc << '\t' << yc << '\t' << zc << '\t' << loadFactor << '\t' << value << endl;

                if(dof == ndim)
                  presApplied[nn] = value;
                else
                  veloApplied[nn*ndof+dof] = value;

            }
        }
        else if(bc.dof_name == "wall")
        {
            for(ii=0; ii<nodeNums.size(); ++ii)
            {
              nn = nodeNums[ii];
              ind = nn*ndof;

              for(dof=0; dof<ndim; ++dof)
              {
                veloApplied[ind+dof] = 0.0;
              }
            }
        }
    }


    if(BEZIER_ELEMENTS)
    {
      double fact;
      for(auto&  bc : config.boundaryConditions)
      {
          const auto it = patchesByLabel.find(bc.patch_label);
          if (it == patchesByLabel.end())
            throw std::runtime_error("Boundary patch not found: " + bc.patch_label);

          const auto& nodeNums = it->second->nodeNums;

          if( (bc.dof_name == "ux") ||
              (bc.dof_name == "uy") ||
              (bc.dof_name == "uz")
            )
          {
            dof = DofLayout.at(bc.dof_name);
            if(dof < ndim)
            {
              for(ii=0; ii<nodeNums.size(); ++ii)
              {
                  nn = nodeNums[ii];
                  ind = nn*ndim+dof;

                  if( midNodeData[nn][0] )
                  {
                    fact = 0.25*veloApplied(midNodeData[nn][1]*ndim+dof) + 0.25*veloApplied(midNodeData[nn][2]*ndim+dof);

                    veloApplied[ind] = 2.0*(veloApplied(ind) - fact);
                  }
              }
            }
          }
      }
    }

    if(SCHEME_TYPE == SCHEME_TYPE_IMPLICIT)
    {
      veloApplied -= velo;
      presApplied -= pres;
    }
    //printVector(veloApplied);

    //if(debug) {PetscPrintf(MPI_COMM_WORLD, "\n\n femINSmixedBase::setBoundaryConditions() ... ENDED \n");}
    if(debug) {printf("\n\n femINSmixedBase::setBoundaryConditions() ... ENDED \n");}

    return 0;
}






int femINSmixedBase::addBoundaryConditions()
{
    //cout <<  " applying boundary conditions .... " << endl;

    // add specified Dirichlet boundary conditions if first iteration
        int ii, dof;
        for(ii=0; ii<dofs_specified_velo.size(); ii++)
        {
            dof = dofs_specified_velo[ii];
            velo[dof] += veloApplied[dof] ;
        }

        for(ii=0; ii<dofs_specified_pres.size(); ii++)
        {
            dof = dofs_specified_pres[ii];
            pres[dof] += presApplied[dof] ;
        }

    return 0;
}




int femINSmixedBase::setInitialConditions()
{
    //double  specVal;

    // adjust the velocity values for the midnoes
    //VectorXd  velTemp;

    /*
    for(nn=0; nn<nNode_global; nn++)
    {
      if( midNodeData[nn][0] ) // if midnode
      {
        for(dd=0; dd<ndof; dd++)
        {
          xx = 0.25*velTemp(midNodeData[nn][1]*ndof+dd) + 0.25*velTemp(midNodeData[nn][2]*ndof+dd);

          //SolnData.var1Dot[nn*ndof+dd] = 2.0*(velTemp(nn*ndof+dd) - xx);
        }
        //cout << velTemp(nn*ndof) << '\t' << SolnData.var1Dot(nn*ndof) << endl;
      }
    }
    */

    /*
    for(int ii=0; ii<nNode_Velo; ++ii)
    {
        xx = nodeCoords[ii][0];
        yy = nodeCoords[ii][1];
        zz = nodeCoords[ii][2];

        //veloPrev(ii*2) = 2.0*yy*(3.0-yy)/3.0;
        veloPrev(ii*ndim) = 1.0*yy;

        //veloPrev(ii*ndim) = 16.0*0.45*yy*zz*(0.41-yy)*(0.41-zz)/0.41/0.41/0.41/0.41;
    }
    velo = veloPrev;
    */
    if(debug)  PetscPrintf(MPI_COMM_WORLD, "femINSmixedBase::setInitialConditions() ... \n");

    double  xx=0.0, yy=0.0, zz=0.0;

    veloPrev.setZero();
    for(int ii=0; ii<Mesh->getNumNodeGlobal(); ++ii)
    {
        xx = Mesh->NodePosOrig[ii][0];
        yy = Mesh->NodePosOrig[ii][1];
        zz = Mesh->NodePosOrig[ii][2];

        for (auto& ic : config.initialConitions)
        {
            const int dof = DofLayout.at(ic.dof_name);

            veloPrev(ii*ndof + dof) = ic.function.getValue(xx, yy, zz, 0.0);
        }
    }

    // add boundary Conditions
    setBoundaryConditions();

    int ii, jj;
    for(ii=0; ii<dofs_specified_velo.size(); ++ii)
    {
        jj = dofs_specified_velo[ii];

        veloPrev[jj] = veloApplied[jj];
    }

    velo = veloPrev;

    if(debug)  PetscPrintf(MPI_COMM_WORLD, "femINSmixedBase::setInitialConditions() ... \n");

    return 0;
}






int femINSmixedBase::timeUpdate()
{
    if(debug) {PetscPrintf(MPI_COMM_WORLD, " femSolids::timeUpdate() ... STARTED \n");}

    myTime.update();
  
    // set parameters for the time integration scheme.
    // need to be done every time step to account for adaptive time stepping
    tisdata.setTimeParameters(myTime.dt);

    // update time functions
    for(auto& tmf : config.timeFunctions)
      tmf->update();

    forceCur   = tisdata.alpha_f*force   + (1.0-tisdata.alpha_f)*forcePrev; // force

    if(debug) {PetscPrintf(MPI_COMM_WORLD, " femSolids::timeUpdate() ... ENDED \n");}

    return 0;
}




int femINSmixedBase::writeNodalData()
{
  return 0;
}




int femINSmixedBase::writeOutputDataPatches()
{
    if(debug) printf("femINSmixedBase::writeOutputDataPatches() ... \n");
/*
    vector<int> nodeNums;
    int  i, nn, dof, ind, size;
    double  totalForce[3], totalMoment[3];

    for(auto& bpt : Mesh->BoundaryPatches)
    {
      if(bpt->getOutputFlag())
      {
          nodeNums = bpt->nodeNums;
          size = nodeNums.size();

          totalForce[0] = 0.0;
          totalForce[1] = 0.0;
          totalForce[2] = 0.0;

          totalMoment[0] = 0.0;
          totalMoment[1] = 0.0;
          totalMoment[2] = 0.0;

          if(ndim == 2)
          {
            for(i=0; i<size; ++i)
            {
              nn = nodeNums[i];
              totalForce[0] += reacVec[nn*ndof];
              totalForce[1] += reacVec[nn*ndof+1];
            }
          }
          else
          {
            for(i=0; i<size; ++i)
            {
              nn = nodeNums[i];
              totalForce[0] += reacVec[nn*ndof];
              totalForce[1] += reacVec[nn*ndof+1];
              totalForce[2] += reacVec[nn*ndof+2];
            }
          }

          bpt->forcedata << myTime.cur << '\t' << totalForce[0]  << '\t' << totalForce[1]  << '\t' << totalForce[2]
                                       << '\t' << totalMoment[0] << '\t' << totalMoment[1] << '\t' << totalMoment[2] << endl;
      }
    }

    if(debug) printf("femINSmixedBase::writeOutputDataPatches() ... \n");
*/
/*
    PetscPrintf(MPI_COMM_WORLD, "femINSmixedBase::writeOutputDataPatches() ... \n");

    PetscScalar *arrayTempReac;
    Vec            vecseqReac;
    VecScatter     ctxReac;

    VecScatterCreateToZero(solverPetsc->reacVec, &ctxReac, &vecseqReac);

    VecAssemblyBegin(solverPetsc->reacVec);
    VecAssemblyEnd(solverPetsc->reacVec);

    VecScatterBegin(ctxReac, solverPetsc->reacVec, vecseqReac, INSERT_VALUES, SCATTER_FORWARD);
    VecScatterEnd(ctxReac,   solverPetsc->reacVec, vecseqReac, INSERT_VALUES, SCATTER_FORWARD);

    VecGetArray(vecseqReac, &arrayTempReac);


    vector<int> nodeNums;
    int  i, nn, dof, ind, size;
    double  totalForce[3], totalMoment[3];

    if(this_mpi_proc == 0)
    {
    for(auto& bpt : mesh->BoundaryPatches)
    {
      if(bpt->getOutputFlag())
      {
          nodeNums = bpt->nodeNums;
          size = nodeNums.size();

          totalForce[0] = 0.0;
          totalForce[1] = 0.0;
          totalForce[2] = 0.0;

          totalMoment[0] = 0.0;
          totalMoment[1] = 0.0;
          totalMoment[2] = 0.0;

          if(mesh->getNDIM() == 2)
          {
            for(i=0; i<size; ++i)
            {
              nn = nodeNums[i];
              totalForce[0] += arrayTempReac[nn*ndof];
              totalForce[1] += arrayTempReac[nn*ndof+1];
            }
          }
          else
          {
            for(i=0; i<size; ++i)
            {
              nn = nodeNums[i];
              totalForce[0] += arrayTempReac[nn*ndof];
              totalForce[1] += arrayTempReac[nn*ndof+1];
              totalForce[2] += arrayTempReac[nn*ndof+2];
            }
          }

          bpt->forcedata << myTime.cur << '\t' << totalForce[0]  << '\t' << totalForce[1]  << '\t' << totalForce[2]
                                       << '\t' << totalMoment[0] << '\t' << totalMoment[1] << '\t' << totalMoment[2] << endl;
      }
    }
    }

    VecRestoreArray(vecseqReac, &arrayTempReac);

    VecScatterDestroy(&ctxReac);
    VecDestroy(&vecseqReac);
    PetscFree(arrayTempReac);
*/
    return 0;
}



int femINSmixedBase::calculateForces()
{
    if(debug) printf("femINSmixedBase::calculateForces() ... \n");

    double  Jac, dvol, b1, b2, b3, b4, presGP, param[3], xi, xi1, xi2;
    double  grad[3][3], stress[3][3], traction[3], normal[3], tangent1[3], tangent2[3], tarpoint[3], Np[npElemPres];
    double  xx, yy, fact, fact2, curvature;
    double  xNode[npElemVelo], yNode[npElemVelo], zNode[npElemVelo], xNodeEdge[10], yNodeEdge[10], zNodeEdge[10], Nedge[10];

    VectorXd  Nv(npElemVelo), dNvdx(npElemVelo), dNvdy(npElemVelo), dNvdz(npElemVelo);
    Nv.setZero();    dNvdx.setZero();    dNvdy.setZero();    dNvdz.setZero();

    int  gp, nGP=-1, ii, jj, TI, TIp1, TIp2, npElem, npElemEdge;
    int  nn, dof, ind, size, domain_elem_num, domain_elem_side;

    // material parameters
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
            npElemVelo = nodeNums.size();
            nodeNumsPres = nodeNumsPresAll[domain_elem_num];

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
              xNode[ii] = Mesh->NodePosOrig[nodeNums[ii]][0];
              yNode[ii] = Mesh->NodePosOrig[nodeNums[ii]][1];
            }

            for(ii=0; ii<npElemEdge; ii++)
            {
              xNodeEdge[ii] = xNode[nodeNumsEdgeLocal[ii]];
              yNodeEdge[ii] = yNode[nodeNumsEdgeLocal[ii]];
            }

            //cout << elnum << '\t' << elside << endl;
            //elems[elnum]->CalculateForces(bpt->nodeNumsEdgeLocal[count], elside, Mesh->NodePosOrig, fluidProperties, timeData, velo, pres, totalForce);

            for(gp=0; gp<nGP; gp++)
            {
                // compute the normal and the Jacobian
                param[0] = gausspoints1[gp];

                //BernsteinBasisFunsEdge2D(npElemEdge, param, xNodeEdge, yNodeEdge, Needge, &dNvdx[0], &dNvdy[0], normal, curvature, Jac);
                LagrangeBasisFunsEdge2D(npElemEdge, param, xNodeEdge, yNodeEdge, Nedge, &dNvdx[0], &dNvdy[0], normal, curvature, Jac);

                dvol = gaussweights[gp]*Jac;
                //cout << "normal = " << normal[0] << '\t' << normal[1] << '\t' << dvol << endl;

                tarpoint[0] = tarpoint[1] = 0.0;
                for(ii=0; ii<npElemEdge; ii++)
                {
                  tarpoint[0] += xNodeEdge[ii]*Nedge[ii];
                  tarpoint[1] += yNodeEdge[ii]*Nedge[ii];
                }

                //pointInverseTria6node(xNode, yNode, tarpoint, param);

                xi = param[0];
                getVolumeElementGaussPointsForBoundaryElements2D(elShape, domain_elem_side, xi, param);

                //cout << "nlbfU = " << nlbfU << endl;
                //compute the basis functions of calculating the stress
                computeBasisFunctions2D(false, elShape, npElemVelo, param, xNode, yNode, &Nv[0], &dNvdx[0], &dNvdy[0], Jac);

                //Np[0] = 1.0-param[0]-param[1];  Np[1] = param[0];  Np[2] = param[1];
                if( elShape == ELEM_SHAPE_TRIA )
                  LagrangeBasisFunsTria(npElemPres, param[0], param[1], Np);
                else if( elShape == ELEM_SHAPE_TRIA_BERNSTEIN )
                  BernsteinBasisFunsTria(npElemPres, param[0], param[1], Np);
                else if( elShape == ELEM_SHAPE_QUAD )
                  LagrangeBasisFunsQuad(npElemPres, param[0], param[1], Np);
                else if( elShape == ELEM_SHAPE_QUAD_BERNSTEIN )
                  BernsteinBasisFunsQuad(npElemPres, param[0], param[1], Np);


                // calculate the velocity gradient

                grad[0][0] = grad[0][1] = grad[1][0] = grad[1][1] = 0.0;
                for(ii=0; ii<npElemVelo; ii++)
                {
                    TI   = nodeNums[ii]*2;
                    TIp1 = TI+1;

                    b1 = velo[TI];
                    b2 = velo[TIp1];

                    grad[0][0] += b1*dNvdx[ii];
                    grad[0][1] += b1*dNvdy[ii];
                    grad[1][0] += b2*dNvdx[ii];
                    grad[1][1] += b2*dNvdy[ii];
                }

                presGP = 0.0;
                for(ii=0; ii<npElemPres; ii++)
                {
                  presGP += pres[nodeNumsPres[ii]]*Np[ii];
                }

                //fact = 2.0*mu*(grad[0][0]+grad[1][1])/3.0;
                //stress[0][0] = mu*(grad[0][0]+grad[0][0]) - fact - presGP;
                //stress[0][1] = mu*(grad[0][1]+grad[1][0]);
                //stress[1][0] = mu*(grad[1][0]+grad[0][1]);
                //stress[1][1] = mu*(grad[1][1]+grad[1][1]) - fact - presGP;

                stress[0][0] = mu*grad[0][0] - presGP;
                stress[0][1] = mu*grad[0][1] ;
                stress[1][0] = mu*grad[1][0] ;
                stress[1][1] = mu*grad[1][1] - presGP;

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
            npElem = nodeNums.size();
            nodeNumsPres = nodeNumsPresAll[domain_elem_num];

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
            
            for(ii=0; ii<npElem; ii++)
            {
              xNode[ii] = Mesh->NodePosOrig[nodeNums[ii]][0];
              yNode[ii] = Mesh->NodePosOrig[nodeNums[ii]][1];
              zNode[ii] = Mesh->NodePosOrig[nodeNums[ii]][2];
            }

            for(ii=0; ii<npElemEdge; ii++)
            {
              //xNodeEdge[ii] = xNode[face_node_map[side][ii]];
              //yNodeEdge[ii] = yNode[face_node_map[side][ii]];
              //zNodeEdge[ii] = zNode[face_node_map[side][ii]];
              xNodeEdge[ii] = xNode[nodeNumsEdgeLocal[ii]];
              yNodeEdge[ii] = yNode[nodeNumsEdgeLocal[ii]];
              zNodeEdge[ii] = zNode[nodeNumsEdgeLocal[ii]];
            }

            //cout << elnum << '\t' << elside << endl;
            //elems[elnum]->CalculateForces(bpt->nodeNumsEdgeLocal[count], elside, Mesh->NodePosOrig, fluidProperties, timeData, velo, pres, totalForce);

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

                //pointInverseTria6node(xNode, yNode, tarpoint, param);

                xi1 = param[0];
                xi2 = param[1];
                getVolumeElementGaussPointsForBoundaryElements3D(elShape, domain_elem_side, xi1, xi2, param);

                //compute the basis functions of calculating the stress
                computeBasisFunctions3D(false, elShape, npElemVelo, param, xNode, yNode, zNode, &Nv[0], &dNvdx[0], &dNvdy[0], &dNvdz[0], Jac);

                if( elShape == ELEM_SHAPE_TETRA )
                  LagrangeBasisFunsTetra(npElemPres, param[0], param[1], param[2], Np);
                else if( elShape == ELEM_SHAPE_TETRA_BERNSTEIN )
                  BernsteinBasisFunsTetra(npElemPres, param[0], param[1], param[2], Np);
                else if( elShape == ELEM_SHAPE_HEXA )
                  LagrangeBasisFunsHexa(npElemPres, param[0], param[1], param[2], Np);
                else if( elShape == ELEM_SHAPE_HEXA_BERNSTEIN )
                  BernsteinBasisFunsHexa(npElemPres, param[0], param[1], param[2], Np);


                // calculate the velocity gradient

                grad[0][0] = grad[0][1] = grad[0][2] = 0.0;
                grad[1][0] = grad[1][1] = grad[1][2] = 0.0;
                grad[2][0] = grad[2][1] = grad[2][2] = 0.0;
                for(ii=0; ii<npElemVelo; ii++)
                {
                    TI   = nodeNums[ii]*ndim;
                    TIp1 = TI+1;
                    TIp2 = TI+2;

                    b1 = velo[TI];
                    b2 = velo[TIp1];
                    b3 = velo[TIp2];

                    grad[0][0] += b1*dNvdx[ii];
                    grad[0][1] += b1*dNvdy[ii];
                    grad[0][2] += b1*dNvdz[ii];

                    grad[1][0] += b2*dNvdx[ii];
                    grad[1][1] += b2*dNvdy[ii];
                    grad[1][2] += b2*dNvdz[ii];

                    grad[2][0] += b3*dNvdx[ii];
                    grad[2][1] += b3*dNvdy[ii];
                    grad[2][2] += b3*dNvdz[ii];
                }

                presGP = 0.0;
                for(ii=0; ii<npElemPres; ii++)
                {
                  presGP += pres[nodeNumsPres[ii]]*Np[ii];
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


    if(debug) printf("femINSmixedBase::calculateForces() ... \n");

    return 0;
}





int  femINSmixedBase::addTractions()
{
    if(debug) printf("femINSmixedBase::addTractions() ... STARTED \n");

    double  Jac, dvol, b1, b2, b3, b4, param[3], xi, xi1, xi2;
    double  traction[3], normal[3], tangent1[3], tangent2[3], tarpoint[3];
    double  xx, yy, fact, fact2, curvature, loadFactor;
    double  xNodeEdge[10], yNodeEdge[10], zNodeEdge[10];

    VectorXd  N(10), dNdx(10), dNdy(10), dNdz(10);
    N.setZero();    dNdx.setZero();    dNdy.setZero();    dNdz.setZero();

    int  gp, nGP=-1, ii, jj, row_local, row_global, npElemEdge;

    vector<int> nodeNums;
    vector<double>  gausspoints1, gausspoints2, gaussweights;
    VectorXd  Flocal;

    ElementShape  elShape;
    if(ndim == 2)
    {
      cout << "tractionConditions = " << config.tractionConditions.size() << endl;
      for(const auto& tbc : config.tractionConditions)
      {
        int timeFunction = tbc.timeFunction;

        if(timeFunction == -1)
          loadFactor = 1.0;
        else
          loadFactor = config.timeFunctions[timeFunction]->getValue();

        assert(tbc.expressions.size() >= 2);

        myMathFunction  mathfun1, mathfun2;
        mathfun1.initialise(tbc.expressions[0]);
        mathfun2.initialise(tbc.expressions[1]);

        traction[0] = mathfun1.getValue()*loadFactor;
        traction[1] = mathfun2.getValue()*loadFactor;

        cout << "femINSmixedBase::addTractions() ... traction = " << traction[0] << '\t' << traction[1] << endl;

        const auto it = patchesByLabel.find(tbc.patch_label);
        if (it == patchesByLabel.end())
            throw std::runtime_error("Boundary patch not found: " + tbc.patch_label);

        auto  bpt = it->second;

        for(int ee=0; ee<bpt->getNumberOfElements(); ee++)
        {
            nodeNums = bpt->elemConn[ee];
            //printVector(nodeNums);

            npElemEdge = nodeNums.size();

            nGP = npElemEdge;
            getGaussPoints1D(nGP, gausspoints1, gaussweights);

            for(ii=0; ii<npElemEdge; ii++)
            {
              xNodeEdge[ii] = Mesh->NodePosOrig[nodeNums[ii]][0];
              yNodeEdge[ii] = Mesh->NodePosOrig[nodeNums[ii]][1];
            }

            if(Flocal.rows() != npElemEdge*ndim)  Flocal.resize(npElemEdge*ndim);
            Flocal.setZero();

            for(gp=0; gp<nGP; gp++)
            {
                // compute the normal and the Jacobian
                param[0] = gausspoints1[gp];

                //BernsteinBasisFunsEdge2D(npElemEdge, param, xNodeEdge, yNodeEdge, Needge, &dNvdx[0], &dNvdy[0], normal, curvature, Jac);
                LagrangeBasisFunsEdge2D(npElemEdge, param, xNodeEdge, yNodeEdge, N.data(), dNdx.data(), dNdy.data(), normal, curvature, Jac);

                dvol = gaussweights[gp]*Jac;
                //cout << "normal = " << normal[0] << '\t' << normal[1] << '\t' << dvol << endl;

                for(ii=0; ii<npElemEdge; ii++)
                {
                    b4 = N[ii]*dvol;

                    Flocal[ii*ndim + 0] += (b4*traction[0]);
                    Flocal[ii*ndim + 1] += (b4*traction[1]);
                }
            }//for(gp=0;...

            //printVector(Flocal);

            for(ii=0; ii<npElemEdge; ii++)
            {
                row_local = ii*ndim;
                row_global = nodeNums[ii]*ndim;
                VecSetValue(solverPetsc->rhsVec, row_global, Flocal[row_local], ADD_VALUES);
                row_local += 1;
                row_global += 1;
                VecSetValue(solverPetsc->rhsVec, row_global, Flocal[row_local], ADD_VALUES);
            }

        } //ee=0

      }
    }

    if(debug) printf("femINSmixedBase::addTractions() ... ENDED \n");

    return 0;
}




int femINSmixedBase::printComputerTimes()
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







