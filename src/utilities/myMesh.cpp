
#include <algorithm>
#include <chrono>
#include "myMesh.h"
#include "util.h"
#include <boost/algorithm/string.hpp>
#include <unordered_map>
#include "MyTime.h"
#include "TimeFunction.h"


extern  std::vector<unique_ptr<TimeFunction> > timeFunction;
extern  MyTime                 myTime;
extern  bool  debug;

using namespace std;

ElementTagsStruct ElementTags;


myMesh::myMesh()
{
    MPI_Comm_size(MPI_COMM_WORLD, &n_mpi_procs);
    MPI_Comm_rank(MPI_COMM_WORLD, &this_mpi_proc);

    nElem_global = 0; nNode_global = 0;
    MESH_PREPARED = false;

    BEZIER_ELEMENTS = false;

    //ALE_ALGO = ALE_ALGO_LINEARELASTIC;

    bodyForceTimeFunction = -1;
    bodyForce.setZero();
}


myMesh::~myMesh()
{
    //cout << " myMesh::~myMesh() " << this_mpi_proc << endl;

    //deallocatePetscObjects();

    //cout << " myMesh::~myMesh() " << this_mpi_proc << endl;
}





int  myMesh::readInputGMSH(string& fname)
{
    PetscPrintf(MPI_COMM_WORLD, " myMesh::readInputGMSH \n");

    ifstream  infile(fname);

    if(infile.fail())
    {
      throw std::runtime_error(" Could not open input mesh file: " + fname);
    }

    meshfilename = fname;

    string line;
    vector<string>  stringlist;

    int  numPhysicalNames, ii, jj, j, ee, ind, index, count, tag, npElem;
    vector<string>        PhysicalNames;
    vector<int>           vecIntTemp, nodeNums, PhysicalNamesDims, PhysicalNamesTags, PhysicalNamesTagsDomains, PhysicalNamesTagsBoundaries;
    vector<vector<int> >  elemConnTemp;

    myPoint  pt;

    //read Mesh format (3 lines)
    getline(infile,line);
    getline(infile,line);
    getline(infile,line);

    //read $PhysicalNames
    getline(infile,line);

    //read number (of physical names)
    getline(infile,line);    boost::trim(line);

    numPhysicalNames = stoi(line);
    PetscPrintf(MPI_COMM_WORLD, " numPhysicalNames         = %d \n", numPhysicalNames);

    PhysicalNames.resize(numPhysicalNames);
    PhysicalNamesDims.resize(numPhysicalNames);
    PhysicalNamesTags.resize(numPhysicalNames);

    for(ii=0; ii<numPhysicalNames; ++ii)
    {
        getline(infile,line);        boost::trim(line);

        boost::algorithm::split(stringlist, line, boost::is_any_of(" "), boost::token_compress_on);
        for(auto& str: stringlist)  boost::trim(str);

        PhysicalNamesDims[ii] = stoi(stringlist[0]);

        PhysicalNamesTags[ii] = stoi(stringlist[1]);

        // remove leading and trailing " from the name
        PhysicalNames[ii] = stringlist[2].substr(1, stringlist[2].length()-2);
    }

    //read $EndPhysicalNames
    getline(infile,line);

    ndim = *max_element(PhysicalNamesDims.begin(), PhysicalNamesDims.end());
    //if(ndim == 1) ndim=2;

    PetscPrintf(MPI_COMM_WORLD, " ndim         = %d \n", ndim);

    for(ii=0; ii<numPhysicalNames; ++ii)
    {
        if(PhysicalNamesDims[ii] == ndim)
          PhysicalNamesTagsDomains.push_back(PhysicalNamesTags[ii]);
        else
          PhysicalNamesTagsBoundaries.push_back(PhysicalNamesTags[ii]);
    }

    PetscPrintf(MPI_COMM_WORLD, " PhysicalNamesTagsDomains ... \n");
    if(this_mpi_proc == 0) printVector(PhysicalNamesTagsDomains);
    PetscPrintf(MPI_COMM_WORLD, "\n\n\n");

    PetscPrintf(MPI_COMM_WORLD, " PhysicalNamesTagsBoundaries ... \n");
    if(this_mpi_proc == 0) printVector(PhysicalNamesTagsBoundaries);
    PetscPrintf(MPI_COMM_WORLD, "\n\n\n");

    numDomains = std::count(PhysicalNamesDims.begin(), PhysicalNamesDims.end(), ndim);
    numBoundaryPatches = PhysicalNamesDims.size() - numDomains;

    // prepare boundary patches and domains
    numBoundaryPatches = 0;
    numDomains = 0;
    for(ii=0; ii<numPhysicalNames; ++ii)
    {
        if(PhysicalNamesDims[ii] < ndim)
        {
            BoundaryPatches.push_back(make_unique<BoundaryPatch>(PhysicalNames[ii], PhysicalNamesTags[ii], ndim));
            numBoundaryPatches++;
        }
        else
        {
            Domains.push_back(make_unique<Domain>(PhysicalNames[ii], PhysicalNamesTags[ii], ndim));
            numDomains++;
        }
    }

    PetscPrintf(MPI_COMM_WORLD, " numBoundaryPatches = %d \n", numBoundaryPatches);
    PetscPrintf(MPI_COMM_WORLD, " numDomains         = %d \n", numDomains);


    //read $Nodes
    getline(infile,line);

    // read number (of nodes)
    getline(infile,line);        boost::trim(line);

    nNode_global = stoi(line);
    PetscPrintf(MPI_COMM_WORLD, " nNode_global = %d \n", nNode_global);

    NodePosOrig.resize(nNode_global);
    NodePosNew.resize(nNode_global);
    NodePosCur.resize(nNode_global);

    for(ii=0; ii<nNode_global; ++ii)
    {
        getline(infile,line);        boost::trim(line);

        boost::algorithm::split(stringlist, line, boost::is_any_of("\t "), boost::token_compress_on);
        for(auto& str: stringlist)  boost::trim(str);

        pt[0] = stod(stringlist[1]);
        pt[1] = stod(stringlist[2]);
        pt[2] = stod(stringlist[3]);

        NodePosOrig[ii] = pt;
        NodePosNew[ii]  = pt;
        NodePosCur[ii]  = pt;
    }

    // read $EndNodes
    getline(infile,line);

    // read $Elements
    getline(infile,line);

    // read number (of elements)
    getline(infile,line);    boost::trim(line);

    count = stoi(line);

    elemConnTemp.resize(count);
    elemConn.resize(count);


    // elm-number elm-type number-of-tags < tag > … node-number-list
    //
    nElem_global = 0;
    for(ee=0; ee<count; ++ee)
    {
        getline(infile,line);
        //cout << line << endl;

        boost::algorithm::split(stringlist, line, boost::is_any_of("\t "), boost::token_compress_on);
        for(auto& str: stringlist)  boost::trim(str);

        if(stringlist.size() < 4)
            throw runtime_error("Invalid Gmsh element line: too few tokens");

        int numTags = stoi(stringlist[2]);
        int elemHeaderSize = 3 + numTags;
        if((int)stringlist.size() <= elemHeaderSize)
            throw runtime_error("Invalid Gmsh element line: missing node list");

        npElem = stringlist.size() - elemHeaderSize;

        nodeNums.resize(npElem);
        for(ii=0; ii<npElem; ii++)
          nodeNums[ii] = stoi(stringlist[elemHeaderSize + ii]) - 1;

        elemConnTemp[ee] = nodeNums;

        //elm-number elm-type number-of-tags < tag > … node-number-list
        if(numTags <= 0)
            throw runtime_error("Gmsh element line has no physical tags");

        tag = stoi(stringlist[3]);
        //cout << " tag = " << tag << '\t' << ee << endl;

        if( std::count(PhysicalNamesTagsDomains.begin(), PhysicalNamesTagsDomains.end(), tag) )
        {
            elemConn[nElem_global++] = nodeNums;

            domainElemTag.push_back(tag);
        }
        else
        {
            index = -1;
            for(j=0; j<numBoundaryPatches; ++j)
            {
                if( tag == BoundaryPatches[j]->getTag() )
                {
                    index = j;
                    break;
                }
            }
            if(index == -1)
            {
                throw runtime_error("Unknown boundary tag in myMesh::readInputGMSH: " + to_string(tag));
            }
            BoundaryPatches[index]->addElement(nodeNums);
        }
    }

    // read $EndElements
    getline(infile,line);
    //cout << line << endl;

    infile.close();

    while(elemConn.size() > nElem_global)
        elemConn.pop_back();
    //cout << " nElem_global = " << nElem_global << '\t' << elemConn.size() << endl;

    for(const auto&  patch : BoundaryPatches)
      patchesByLabel.emplace(patch->getLabel(), patch.get());

    prepareInputData();


    PetscPrintf(MPI_COMM_WORLD, " myMesh::readInputGMSH \n");

    return 0;
}






int myMesh::prepareInputData()
{
    PetscPrintf(MPI_COMM_WORLD, "\n\n  myMesh::prepareInputData()  .... STARTED ...\n\n");

    assert(ndim > 0 && ndim < 4);

    if(this_mpi_proc == 0)
    {
      cout << " myMesh statistics .....\n" << endl;
      cout << " nElem_global        = " << '\t' << nElem_global << endl;
      cout << " nNode_global        = " << '\t' << nNode_global  << endl;
      cout << " numBoundaryPatches  = " << '\t' << numBoundaryPatches  << endl;
    }

    node_map_get_old.resize(nNode_global, 0);
    node_map_get_new.resize(nNode_global, 0);

    elem_proc_id.resize(nElem_global, 0);
    node_proc_id.resize(nNode_global, 0);

    if(n_mpi_procs == 1)
    {
        elem_start  = 0;
        elem_end    = nElem_global-1;

        node_start  = 0;
        node_end    = nNode_global-1;

        nElem_local = nElem_global;
        nNode_local = nNode_global;
        nNode_owned = nNode_global;

        elemlist_local.resize(nElem_global, 0);
        std::iota(elemlist_local.begin(), elemlist_local.end(), 0);

        std::iota(node_map_get_old.begin(), node_map_get_old.end(), 0);
        std::iota(node_map_get_new.begin(), node_map_get_new.end(), 0);
    }
    else
    {
        PetscPrintf(MPI_COMM_WORLD, "\n\n Before partitionmyMesh ... \n\n");
        PetscPrintf(MPI_COMM_WORLD, "\n\n n_mpi_procs %d ... \n\n", n_mpi_procs);

        partitionMesh();

        PetscPrintf(MPI_COMM_WORLD, "\n\n After partitionmyMesh ... \n\n");
    }
    errpetsc = MPI_Barrier(MPI_COMM_WORLD);

    // Process boundary patches to find the volume element and the side id
    // This is done after mesh partitioning as node numbers change after renumbering
    //
    PetscPrintf(MPI_COMM_WORLD, "\n\n Processing boundary patches ... \n\n");
    for(auto& bpt : BoundaryPatches)
    {
        bpt->processData(elemlist_local, elemConn);
        //bpt->printData();
    }
    errpetsc = MPI_Barrier(MPI_COMM_WORLD);

    PetscPrintf(MPI_COMM_WORLD, "\n\n Preparing no-to-element connectivity ... \n\n");
    // prepare node-to-element connectivity for post-processing
    node_elem_conn.resize(nNode_global);

    vector<int>  vecTemp2;
    for(int ee=0;ee<nElem_global;ee++)
    {
      vecTemp2 = elemConn[ee];
      for(int nn : vecTemp2)
      {
        node_elem_conn[nn].push_back(ee);
      }
    }

    // find the unique values and sort the entries
    for(int nn=0; nn<nNode_global; nn++)
    {
      findUnique(node_elem_conn[nn]);
    }
    errpetsc = MPI_Barrier(MPI_COMM_WORLD);


    // create the arrays for processing midnodes
    // index 0 --- 1 - midnode, 0 - not midnode
    // index 1 --- connecting node 1
    // index 2 --- connecting node 2
    midnodeData.resize(nNode_global);
    for(int ii=0; ii<nNode_global; ii++)
    {
      midnodeData[ii].resize(3);
      // set the default value to 'not a mid-node'
      midnodeData[ii][0] = 0;
    }

    // adjust mid-nodes for quadratic Bezier elements
    if( BEZIER_ELEMENTS )
    {
      processForBernsteinElements();
    }
    errpetsc = MPI_Barrier(MPI_COMM_WORLD);

    MESH_PREPARED = true;

    PetscPrintf(MPI_COMM_WORLD, "\n\n  myMesh::prepareInputData()  .... FINISHED ...\n\n");

    return 0;
}








int  myMesh::readBoundariesData(ifstream& infile, string& line)
{
    vector<string>  stringlist;
    string label;

    // read {
    getline(infile,line);    boost::trim(line);

    while( infile && (line != "}") )
    {
        getline(infile,line);    boost::trim(line);

        if(line[0] == '}') break;


        if( isActiveLine(line) )
        {
            boost::algorithm::split(stringlist, line, boost::is_any_of(" "), boost::token_compress_on);
            for(auto& str: stringlist)  boost::trim(str);

            label = stringlist[0];
            
            int index=-1, ii;
            for(ii=0; ii<numBoundaryPatches; ++ii)
            {
                if( label == BoundaryPatches[ii]->getLabel() )
                {
                    index = ii;
                    break;
                }
            }

            if(index == -1)
            {
                throw runtime_error("Boundary label in myMesh::readBoundariesData");
            }

            BoundaryPatches[index]->readData(infile, line);
        }
    }

    return 0;
}





int myMesh::processForBernsteinElements()
{
    int idd, ii, jj, ee, n1, n2, nn, dof, npElem;
    double xx, yy, zz, disp[3];
    vector<int>  nodeNums;

    VectorXd  solnTemp;

    idd = 0;// SolnData.ElemProp[elemConn[0][0]]->id;

    //cout << " idd = " << idd << endl;

    // loop over all the elements to
    // a.) find the midnodes, and
    // b.) the corner nodes for each midnode

    // 2D elements
    if(ndim == 2)
    {
      int midnodemaptria6[6][2] = {{0,0}, {0,0}, {0,0},
                                   {0,1}, {1,2}, {2,0}};
      int midnodemapquad9[9][2] = {{0,0}, {0,0}, {0,0}, {0,0},
                                   {0,1}, {1,2}, {2,3}, {3,0}, {0,0}};


      // triangular elements
      for(ee=0; ee<nElem_global; ee++)
      {
        nodeNums = elemConn[ee];
        npElem = nodeNums.size();

        if(npElem == 6) // 6-noded triangular elements
        {
          for(ii=3; ii<=5; ii++)
          {
            nn = nodeNums[ii];

            midnodeData[nn][0] = 1;
            midnodeData[nn][1] = nodeNums[ midnodemaptria6[ii][0] ];
            midnodeData[nn][2] = nodeNums[ midnodemaptria6[ii][1] ];
          }
        }
        else if(npElem == 9) // 9-noded quadrilateral elements
        {
          for(ii=4; ii<=7; ii++)
          {
            nn = nodeNums[ii];

            midnodeData[nn][0] = 1;
            midnodeData[nn][1] = nodeNums[ midnodemapquad9[ii][0] ];
            midnodeData[nn][2] = nodeNums[ midnodemapquad9[ii][1] ];
          }
        }
      }

      //
      // quadrilateral elements
        /*
        // calculate the last node (center node) as the average of all the nodes
        for(ee=0; ee<nElem_global; ee++)
        {
          vecTemp = elems[ee]->nodeNums;

          xx  = (NodePosOrig[vecTemp[0]][0] + NodePosOrig[vecTemp[1]][0]);
          xx += (NodePosOrig[vecTemp[2]][0] + NodePosOrig[vecTemp[3]][0]);
          xx += (NodePosOrig[vecTemp[4]][0] + NodePosOrig[vecTemp[5]][0]);
          xx += (NodePosOrig[vecTemp[6]][0] + NodePosOrig[vecTemp[7]][0]);

          yy  = (NodePosOrig[vecTemp[0]][1] + NodePosOrig[vecTemp[1]][1]);
          yy += (NodePosOrig[vecTemp[2]][1] + NodePosOrig[vecTemp[3]][1]);
          yy += (NodePosOrig[vecTemp[4]][1] + NodePosOrig[vecTemp[5]][1]);
          yy += (NodePosOrig[vecTemp[6]][1] + NodePosOrig[vecTemp[7]][1]);

          NodePosOrig[vecTemp[8]][0] = xx/8.0;
          NodePosOrig[vecTemp[8]][1] = yy/8.0;
          //

          //
          // adjust the center node
          xx  = 0.0625*(NodePosOrig[vecTemp[0]][0] + NodePosOrig[vecTemp[1]][0] + NodePosOrig[vecTemp[2]][0] + NodePosOrig[vecTemp[3]][0]);
          xx += 0.125* (NodePosOrig[vecTemp[4]][0] + NodePosOrig[vecTemp[5]][0] + NodePosOrig[vecTemp[6]][0] + NodePosOrig[vecTemp[7]][0]);

          yy  = 0.0625*(NodePosOrig[vecTemp[0]][1] + NodePosOrig[vecTemp[1]][1] + NodePosOrig[vecTemp[2]][1] + NodePosOrig[vecTemp[3]][1]);
          yy += 0.125* (NodePosOrig[vecTemp[4]][1] + NodePosOrig[vecTemp[5]][1] + NodePosOrig[vecTemp[6]][1] + NodePosOrig[vecTemp[7]][1]);

          NodePosOrig[vecTemp[8]][0] = 4.0*(NodePosOrig[vecTemp[8]][0] - xx);
          NodePosOrig[vecTemp[8]][1] = 4.0*(NodePosOrig[vecTemp[8]][1] - yy);
          //
        }
        */
      //

      // loop over the nodes and adjust nodal coordinates
      for(nn=0; nn<nNode_global; nn++)
      {
        if( midnodeData[nn][0] )
        {
          n1 = midnodeData[nn][1];
          n2 = midnodeData[nn][2];

          xx = 0.25*NodePosOrig[n1][0] + 0.25*NodePosOrig[n2][0];
          yy = 0.25*NodePosOrig[n1][1] + 0.25*NodePosOrig[n2][1];

          NodePosOrig[nn][0] = 2.0*(NodePosOrig[nn][0] - xx);
          NodePosOrig[nn][1] = 2.0*(NodePosOrig[nn][1] - yy);
        }
      }
    }

    // 3D elements
    if(ndim == 3)
    {
      int midnodemaptet10[10][2] = {{0,0}, {0,0}, {0,0}, {0,0},
                                    {0,1}, {1,2}, {0,2}, {0,3}, {1,3}, {2,3}};
      int midnodemapwedge18[15][2] = {{0,0}, {0,0}, {0,0}, {0,0}, {0,0}, {0,0},
                                      {0,1}, {0,2}, {0,3}, {1,2}, {1,4}, {2,5}, {3,4}, {3,5}, {4,5}};
      int midnodemaphex27[20][2] = {{0,0}, {0,0}, {0,0}, {0,0}, {0,0}, {0,0}, {0,0}, {0,0},
                                    {0,1}, {0,3}, {0,4}, {1,2}, {1,5}, {2,3}, {2,6}, {3,7}, {4,5}, {4,7}, {5,6}, {6,7}};

      for(ee=0; ee<nElem_global; ee++)
      {
        nodeNums = elemConn[ee];
        npElem = nodeNums.size();
        if(npElem == 10) // 10-noded tetrahedron element
        {
          for(ii=4; ii <=9; ii++)
          {
            nn = nodeNums[ii];

            midnodeData[nn][0] = 1;
            midnodeData[nn][1] = nodeNums[ midnodemaptet10[ii][0] ];
            midnodeData[nn][2] = nodeNums[ midnodemaptet10[ii][1] ];
          }
        }
        else if(npElem == 18) // 18-noded wedge element
        {
          for(ii=6; ii<=14; ii++)
          {
            nn = nodeNums[ii];

            midnodeData[nn][0] = 1;
            midnodeData[nn][1] = nodeNums[ midnodemapwedge18[ii][0] ];
            midnodeData[nn][2] = nodeNums[ midnodemapwedge18[ii][1] ];
          }
        }
        else if(npElem == 27) // 27-noded hexahedron element
        {
          for(ii=8; ii<=19; ii++)
          {
            nn = nodeNums[ii];

            midnodeData[nn][0] = 1;
            midnodeData[nn][1] = nodeNums[ midnodemaphex27[ii][0] ];
            midnodeData[nn][2] = nodeNums[ midnodemaphex27[ii][1] ];
          }
        }
      }

      //
      // loop over the nodes and adjust nodal coordinates
      for(nn=0; nn<nNode_global; nn++)
      {
        //printVector(midnodeData[nn]);
        if( midnodeData[nn][0] )
        {
          n1 = midnodeData[nn][1];
          n2 = midnodeData[nn][2];

          xx = 0.25*NodePosOrig[n1][0] + 0.25*NodePosOrig[n2][0];
          yy = 0.25*NodePosOrig[n1][1] + 0.25*NodePosOrig[n2][1];
          zz = 0.25*NodePosOrig[n1][2] + 0.25*NodePosOrig[n2][2];

          NodePosOrig[nn][0] = 2.0*(NodePosOrig[nn][0] - xx);
          NodePosOrig[nn][1] = 2.0*(NodePosOrig[nn][1] - yy);
          NodePosOrig[nn][2] = 2.0*(NodePosOrig[nn][2] - zz);
        }
      }
    }

    return 0;
}




