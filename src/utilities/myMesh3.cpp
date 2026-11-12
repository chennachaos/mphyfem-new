#include "headersVTK.h"
#include "myMesh.h"
#include "util.h"
#include <chrono>
#include "metis.h"
#include "QuadratureUtil.h"
#include "BasisFunctionsLagrange.h"



int myMesh::partitionMesh()
{
    PetscPrintf(MPI_COMM_WORLD, "\n     myMesh::partitionmyMesh()  .... STARTED ...\n");

    int  ee, ii, jj, kk, n1, n2, npElem, count;
    int  nparts = n_mpi_procs, subdomain=0;

    if(this_mpi_proc == 0)
    {
        /////////////////////////////////////////////////////////////////////////////
        //
        // Partition the mesh. Here, METIS is used.
        // 
        /////////////////////////////////////////////////////////////////////////////

        count=0;
        for(const auto& nodeNums : elemConn)
          count += nodeNums.size();

        PetscInt  *eptr, *eind;

        errpetsc  = PetscMalloc1(nElem_global+1,  &eptr);CHKERRQ(errpetsc);
        errpetsc  = PetscMalloc1(count,  &eind);CHKERRQ(errpetsc);

        eptr[0] = 0;
        kk = 0;
        for(ee=0; ee<nElem_global; ee++)
        {
            const auto& nodeNums = elemConn[ee];

            npElem = nodeNums.size();

            eptr[ee+1] = eptr[ee] + npElem;

            for(ii=0; ii<npElem; ii++)
              eind[kk++] = nodeNums[ii] ;
        }

        npElem = elemConn[0].size();

        int  ncommon_nodes;
        if(ndim == 2)
        {
          if( (npElem == 3) || (npElem == 4) )       // 3-noded tria or 4-noded quad elements
            ncommon_nodes = 2;
          else
            ncommon_nodes = 3;  // 6-noded tria or 9-noded quad elements
        }
        else
        {
          if(npElem == 4)          // 4-noded tetra element
            ncommon_nodes = 3;
          else if(npElem == 10)    // 10-noded tetra element
            ncommon_nodes = 6;
          else if(npElem == 6)     // 6-noded Wedge/Prism element
            ncommon_nodes = 4;
          else if(npElem == 8)     // 8-noded hexa element
            ncommon_nodes = 4;
          else if(npElem == 18)    // 18-noded Wedge/Prism element
            ncommon_nodes = 9;
          else if(npElem == 27)    // 27-noded hexa element
            ncommon_nodes = 9;
          else
          {
            SETERRQ(PETSC_COMM_SELF, PETSC_ERR_SUP, "Unsupported element type for METIS dual graph");
          }
        }

        idx_t objval;
        idx_t options[METIS_NOPTIONS];

        METIS_SetDefaultOptions(options);

        // Specifies the partitioning method.
        //options[METIS_OPTION_PTYPE] = METIS_PTYPE_RB;          // Multilevel recursive bisectioning.
        options[METIS_OPTION_PTYPE] = METIS_PTYPE_KWAY;        // Multilevel k-way partitioning.

        //options[METIS_OPTION_NSEPS] = 10;

        //options[METIS_OPTION_OBJTYPE] = METIS_OBJTYPE_CUT;     // Edge-cut minimization
        options[METIS_OPTION_OBJTYPE] = METIS_OBJTYPE_VOL;     // Total communication volume minimization

        options[METIS_OPTION_NUMBERING] = 0;  // C-style numbering is assumed that starts from 0.

        cout << " Executing METIS subroutine " << endl;

        // METIS partition routine
        //int ret = METIS_PartMeshNodal(&nElem_global, &nNode_global, eptr, eind, NULL, NULL, &nparts, NULL, options, &objval, &elem_proc_id[0], &node_proc_id[0]);
        int ret = METIS_PartMeshDual(&nElem_global, &nNode_global, eptr, eind, NULL, NULL, &ncommon_nodes, &nparts, NULL, options, &objval, &elem_proc_id[0], &node_proc_id[0]);

        if(ret == METIS_OK)
          cout << " METIS partition routine successful "  << endl;
        else
          cout << " METIS partition routine FAILED "  << endl;

        errpetsc = PetscFree(eptr); CHKERRQ(errpetsc);
        errpetsc = PetscFree(eind); CHKERRQ(errpetsc);

        if( 1 < 0)
        {
          for(ee=0; ee<nNode_global; ee++)
            cout << ee << '\t' << node_proc_id[ee] << endl;
          cout << endl;  cout << endl;  cout << endl;

          for(ee=0; ee<nElem_global; ee++)
            cout << ee << '\t' << elem_proc_id[ee] << endl;
          cout << endl;  cout << endl;  cout << endl;
        }
    }
    MPI_Barrier(MPI_COMM_WORLD);

    errpetsc = MPI_Bcast(&elem_proc_id[0], nElem_global, MPI_INT, 0, MPI_COMM_WORLD); CHKERRQ(errpetsc);
    MPI_Barrier(MPI_COMM_WORLD);

    errpetsc = MPI_Bcast(&node_proc_id[0], nNode_global, MPI_INT, 0, MPI_COMM_WORLD); CHKERRQ(errpetsc);
    MPI_Barrier(MPI_COMM_WORLD);

    nElem_local = std::count(elem_proc_id.begin(), elem_proc_id.end(), this_mpi_proc);
    cout << " nElem_local =  " << nElem_local << '\t' << this_mpi_proc << '\t' << n_mpi_procs << endl;

    MPI_Barrier(MPI_COMM_WORLD);

    // find elements local to each processor
    elemlist_local.resize(nElem_local);

    kk=0;
    for(ii=0; ii<nElem_global; ii++)
    {
        if( elem_proc_id[ii] == this_mpi_proc )
        {
          elemlist_local[kk++] = ii;
        }
    }
    //cout << " Locally owned elements " << '\t' << this_mpi_proc << endl;
    //printVector(elemlist_local);

    MPI_Barrier(MPI_COMM_WORLD);

    nNode_owned = std::count(node_proc_id.begin(), node_proc_id.end(), this_mpi_proc);
    cout << " nNode_owned =  " << nNode_owned << '\t' << this_mpi_proc << '\t' << n_mpi_procs << endl;

    // generate the list of locally owned nodes
    nodelist_owned.resize(nNode_owned);

    kk=0;
    for(ii=0; ii<nNode_global; ii++)
    {
        if( node_proc_id[ii] == this_mpi_proc )
        {
          nodelist_owned[kk++] = ii;
        }
    }
    //cout << " Locally owned nodes " << '\t' << this_mpi_proc << endl;
    //printVector(nodelist_owned);

    MPI_Barrier(MPI_COMM_WORLD);

    // create the vector (of size n_mpi_procs)
    // consisting of nNode_owned from all the processors in the communication
    vector<int>  nNode_owned_vector(n_mpi_procs), nNode_owned_sum(n_mpi_procs);

    MPI_Allgather(&nNode_owned, 1, MPI_INT, &nNode_owned_vector[0], 1, MPI_INT, MPI_COMM_WORLD);
    printVector(nNode_owned_vector);

    // compute the numbers of first and last nodes in the local processor
    nNode_owned_sum = nNode_owned_vector;
    for(ii=1; ii<n_mpi_procs; ii++)
    {
      nNode_owned_sum[ii] += nNode_owned_sum[ii-1];
    }
    //printVector(nNode_owned_sum);
    node_start = 0;
    if(this_mpi_proc > 0)
      node_start = nNode_owned_sum[this_mpi_proc-1];
    node_end   = nNode_owned_sum[this_mpi_proc]-1;

    cout << " node_start =  " << node_start << '\t' << node_end << '\t' << this_mpi_proc << endl;

    MPI_Barrier(MPI_COMM_WORLD);

    std::vector<int>  displs(n_mpi_procs);

    displs[0] = 0;
    for(ii=0; ii<n_mpi_procs-1; ii++)
      displs[ii+1] = displs[ii] + nNode_owned_vector[ii];

    // create a global list of nodelist_owned
    // which will serve as a mapping from NEW node numbers to OLD node numbers
    errpetsc = MPI_Allgatherv(&nodelist_owned[0], nNode_owned, MPI_INT, &node_map_get_old[0], &nNode_owned_vector[0], &displs[0], MPI_INT, MPI_COMM_WORLD);

    //node_map_get_old : For the new node number n1, gives the old number n2. n2 = node_map_get_old[n1].
    //node_map_get_new : For the old node number n1, gives the new number n2. n2 = node_map_get_new[n1].

    // create an array for mapping from OLD node numbers to NEW node numbers
    // Also, generate NodeTypeNew array for computing the local and global DOF size
    // as well as creating the element-wise array for element matrix/vector assembly
    for(ii=0; ii<nNode_global; ii++)
    {
      n1 = node_map_get_old[ii];
      node_map_get_new[n1] = ii;
    }

    PetscPrintf(MPI_COMM_WORLD, "\n update elem<->node connectivity with new node numbers \n");
    MPI_Barrier(MPI_COMM_WORLD);

    //if(this_mpi_proc == 0)
      //printVector(node_map_get_old);
    //MPI_Barrier(MPI_COMM_WORLD);

    //if(this_mpi_proc == 0)
      //printVector(node_map_get_new);
    //MPI_Barrier(MPI_COMM_WORLD);

    cout << "node_map_get_new.size() = " << node_map_get_new.size() << '\t' << this_mpi_proc << endl;

    // update elem<->node connectivity with new node numbers and delete arrays in other processors
    //vector<int>  vecTemp;
    //
    for(ee=0; ee<nElem_global; ee++)
    {
        //if( (elem_proc_id[ee] == 0) || (elem_proc_id[ee] == this_mpi_proc) )
        //{
          npElem = elemConn[ee].size();
          //printVector(elemConn[ee]);
          for(ii=0; ii<npElem; ii++)
          {
            //vecTemp.push_back(elemConn[ee][ii]);
            elemConn[ee][ii] = node_map_get_new[elemConn[ee][ii]];
          }
        //}

        //if( !(elem_proc_id[ee] == 0) && !(elem_proc_id[ee] == this_mpi_proc) )
          //elemConn[ee].clear();
    }
    //
    MPI_Barrier(MPI_COMM_WORLD);


    PetscPrintf(MPI_COMM_WORLD, "\n update node numbers for boundary patches \n");
    MPI_Barrier(MPI_COMM_WORLD);
    // update node numbers for boundary patches
    // update Dirichlet BC information with new node numbers
    //
    for(auto& bpt : BoundaryPatches)
    {
      bpt->updateNodeNumbers(node_map_get_new);
    }
    MPI_Barrier(MPI_COMM_WORLD);

    // shuffle nodal coordinates as per the rearranged node numbers after partition
    updateNodesAfterPartition();
    MPI_Barrier(MPI_COMM_WORLD);

    PetscPrintf(MPI_COMM_WORLD, "\n     myMesh::partitionmyMesh()  .... FINISHED ...\n");

    return 0;
}






void myMesh::updateNodesAfterPartition()
{
    myPoint  pt;
    for(int ii=0;ii<nNode_global;ii++)
    {
        pt = NodePosCur[node_map_get_old[ii]];

        NodePosOrig[ii] = pt;
    }

    for(int ii=0;ii<nNode_global;ii++)
    {
        pt = NodePosOrig[ii];

        NodePosCur[ii]  = pt;
        NodePosNew[ii]  = pt;
    }

    return;
}





void  myMesh::updateNodePositions(int ndof, VectorXd& disp, VectorXd& dispCur)
{
    int  nn, dd, ind;
    // This is needed for planar beam elements as meshes are created using GMSH.
    int  ndm = (ndim == 1) ? 2 : ndim;
    for(nn=0; nn<nNode_global; nn++)
    {
      for(dd=0; dd<ndm; dd++)
      {
        // ndof is used here instead of ndim.
        // this is important for beam and shell elements
        ind = nn*ndof+dd;

        NodePosNew[nn][dd] = NodePosOrig[nn][dd] + disp[ind];
        NodePosCur[nn][dd] = NodePosOrig[nn][dd] + dispCur[ind];
      }
    }

    return;
}




int  myMesh::plotMesh()
{
    if(this_mpi_proc != 0)
      return 0;

    PetscPrintf(MPI_COMM_WORLD, " \n myMesh::plotMesh \n");


    vtkSmartPointer<vtkUnstructuredGrid>     uGridVTK      =  vtkSmartPointer<vtkUnstructuredGrid>::New();
    vtkSmartPointer<vtkPoints>               pointsVTK     =  vtkSmartPointer<vtkPoints>::New();
    vtkSmartPointer<vtkVertex>               vertexVTK     =  vtkSmartPointer<vtkVertex>::New();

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
    vtkSmartPointer<vtkLagrangeTriangle>    triaHigherVTK     =  vtkSmartPointer<vtkLagrangeTriangle>::New();
    vtkSmartPointer<vtkLagrangeTetra>    tetraHigherVTK     =  vtkSmartPointer<vtkLagrangeTetra>::New();

    vtkSmartPointer<vtkFloatArray>           procIdVTKnode =  vtkSmartPointer<vtkFloatArray>::New();
    vtkSmartPointer<vtkFloatArray>           procIdVTKcell =  vtkSmartPointer<vtkFloatArray>::New();

    vtkSmartPointer<vtkXMLUnstructuredGridWriter>  writerUGridVTK =  vtkSmartPointer<vtkXMLUnstructuredGridWriter>::New();

    //                       {0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
    int  tria10nodemap[10] = {0, 2, 1, 7, 8, 6, 5, 4, 3, 9};

    //                        {0,1,2,3,4,5,6,7,8,9, 10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26};
    int  hexa27nodemap[27] =  {0,1,2,3,4,5,6,7,8,11,16, 9,17,10,18,19,12,15,13,14,24,22,20,21,23,25,26};

    //                        {0,1,2,3,4,5,6,7, 8,9,10,11,12,13,14,15,16,17};
    int  wedge18nodemap[18] = {0,1,2,3,4,5,6,8,12,7,13,14, 9,11,10,15,17,16};

    //                        {0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
    int  tetra10nodemap[10] = {0, 1, 2, 3, 4, 5, 6, 7, 9, 8};

    //                        {0, 1, 2, 3, 4, 5, 6, 7, 8, 9,10,11,12,13,14,15,16,17,18,19};
    int  tetra20nodemap[20] = {0, 2, 3, 1, 9, 8, 14, 15,11,10, 5, 4,12,13,6,7,18,19,16,17};

    int  ee, ii, jj, kk, nn, n1, n2, npElem;
    vector<int> nodeNums;

    procIdVTKcell->SetName("procId");
    procIdVTKcell->SetNumberOfTuples(nElem_global);

    procIdVTKnode->SetName("procId");
    procIdVTKnode->SetNumberOfTuples(nNode_global);

    vtkIdType pt[10];

    // add points
    for(ii=0; ii<nNode_global; ii++)
    {
      pointsVTK->InsertNextPoint(NodePosOrig[ii][0], NodePosOrig[ii][1], NodePosOrig[ii][2]);
      procIdVTKnode->InsertTuple1(ii, node_proc_id[node_map_get_old[ii]]);
    }

    if(ndim == 2)
    {
      for(ee=0; ee<nElem_global; ee++)
      {
        procIdVTKcell->SetTuple1(ee, elem_proc_id[ee]);

        nodeNums = elemConn[ee];
        npElem   = nodeNums.size();

        if(npElem == 3)
        {
          for(ii=0; ii<npElem; ii++)
            triaVTK->GetPointIds()->SetId(ii, nodeNums[ii] );

          uGridVTK->InsertNextCell(triaVTK->GetCellType(), triaVTK->GetPointIds());
        }
        else if(npElem == 6)
        {
          for(ii=0; ii<npElem; ii++)
            tria6VTK->GetPointIds()->SetId(ii, nodeNums[ii] );

          uGridVTK->InsertNextCell(tria6VTK->GetCellType(), tria6VTK->GetPointIds());
        }
        else if(npElem == 4)
        {
          for(ii=0; ii<npElem; ii++)
            quadVTK->GetPointIds()->SetId(ii, nodeNums[ii] );

          uGridVTK->InsertNextCell(quadVTK->GetCellType(), quadVTK->GetPointIds());
        }
        else if(npElem == 9)
        {
          for(ii=0; ii<npElem; ii++)
            quad9VTK->GetPointIds()->SetId(ii, nodeNums[ii] );

          uGridVTK->InsertNextCell(quad9VTK->GetCellType(), quad9VTK->GetPointIds());
        }
        else if( npElem == 10 ) // tria, 10 node
        {
          triaHigherVTK->GetPointIds()->SetNumberOfIds(10);
          triaHigherVTK->GetPoints()->SetNumberOfPoints(10);
          triaHigherVTK->Initialize();

          for(ii=0; ii<10; ii++)
            triaHigherVTK->GetPointIds()->SetId(tria10nodemap[ii], nodeNums[ii]);

          uGridVTK->InsertNextCell(triaHigherVTK->GetCellType(), triaHigherVTK->GetPointIds());
        }
      }
    }
    else // (ndim == 3)
    {
      for(ee=0; ee<nElem_global; ee++)
      {
        procIdVTKcell->SetTuple1(ee, elem_proc_id[ee]);

        nodeNums = elemConn[ee];
        npElem   = nodeNums.size();

        if(npElem == 4)
        {
          for(ii=0; ii<npElem; ii++)
            tetraVTK->GetPointIds()->SetId(ii, nodeNums[ii] );

          uGridVTK->InsertNextCell(tetraVTK->GetCellType(), tetraVTK->GetPointIds());
        }
        else if(npElem == 6)
        {
          for(ii=0; ii<npElem; ii++)
            wedgeVTK->GetPointIds()->SetId(ii, nodeNums[ii] );

          uGridVTK->InsertNextCell(wedgeVTK->GetCellType(), wedgeVTK->GetPointIds());
        }
        else if(npElem == 8)
        {
          for(ii=0; ii<npElem; ii++)
            hexaVTK->GetPointIds()->SetId(ii, nodeNums[ii] );

          uGridVTK->InsertNextCell(hexaVTK->GetCellType(), hexaVTK->GetPointIds());
        }
        else if(npElem == 10)
        {
          for(ii=0; ii<npElem; ii++)
            tetra10VTK->GetPointIds()->SetId(tetra10nodemap[ii], nodeNums[ii] );
          uGridVTK->InsertNextCell(tetra10VTK->GetCellType(), tetra10VTK->GetPointIds());
        }
        else if(npElem == 18) // 18-node wedge
        {
          for(ii=0; ii<18; ii++)
            wedge18VTK->GetPointIds()->SetId(wedge18nodemap[ii], nodeNums[ii]);

          uGridVTK->InsertNextCell(wedge18VTK->GetCellType(), wedge18VTK->GetPointIds());
        }
        else if(npElem == 20) // 20-node tetrahedron
        {
          tetraHigherVTK->GetPointIds()->SetNumberOfIds(20);
          tetraHigherVTK->GetPoints()->SetNumberOfPoints(20);
          tetraHigherVTK->Initialize();

          for(ii=0; ii<20; ii++)
            tetraHigherVTK->GetPointIds()->SetId(tetra20nodemap[ii], nodeNums[ii]);

          uGridVTK->InsertNextCell(tetraHigherVTK->GetCellType(), tetraHigherVTK->GetPointIds());
        }
        else if(npElem == 27)
        {
          for(ii=0; ii<npElem; ii++)
            hexa27VTK->GetPointIds()->SetId(hexa27nodemap[ii], nodeNums[ii] );
          uGridVTK->InsertNextCell(hexa27VTK->GetCellType(), hexa27VTK->GetPointIds());
        }
      }
    }

    uGridVTK->SetPoints(pointsVTK);
    uGridVTK->GetPointData()->AddArray(procIdVTKnode);
    uGridVTK->GetCellData()->SetScalars(procIdVTKcell);

    //Write the file
    char VTKfilename[200];
    sprintf(VTKfilename, "%s%s%s", meshfilename.c_str(), "inputmesh", ".vtu");

    writerUGridVTK->SetFileName(VTKfilename);
    writerUGridVTK->SetInputData(uGridVTK);
    writerUGridVTK->Write();

    PetscPrintf(MPI_COMM_WORLD, " \n myMesh::plotMesh ENDED \n");

    return 0;
}






int  myMesh::checkBoundaryElementQuadraturePoints()
{
    cout << " myMesh::checkBoundaryElementQuadraturePoints " << endl;


    vtkSmartPointer<vtkUnstructuredGrid>     uGridVTK     =  vtkSmartPointer<vtkUnstructuredGrid>::New();
    vtkSmartPointer<vtkUnstructuredGrid>     uGridVTK2    =  vtkSmartPointer<vtkUnstructuredGrid>::New();
    vtkSmartPointer<vtkPoints>               pointsVTK    =  vtkSmartPointer<vtkPoints>::New();
    vtkSmartPointer<vtkPoints>               pointsVTK2   =  vtkSmartPointer<vtkPoints>::New();
    vtkSmartPointer<vtkVertex>               vertexVTK    =  vtkSmartPointer<vtkVertex>::New();

    vtkSmartPointer<vtkTriangle>             triaVTK      =  vtkSmartPointer<vtkTriangle>::New();
    vtkSmartPointer<vtkQuad>                 quadVTK      =  vtkSmartPointer<vtkQuad>::New();
    vtkSmartPointer<vtkTetra>                tetraVTK     =  vtkSmartPointer<vtkTetra>::New();
    vtkSmartPointer<vtkHexahedron>           hexaVTK      =  vtkSmartPointer<vtkHexahedron>::New();

    vtkSmartPointer<vtkQuadraticTriangle>    tria6VTK     =  vtkSmartPointer<vtkQuadraticTriangle>::New();
    vtkSmartPointer<vtkBiQuadraticQuad>      quad9VTK     =  vtkSmartPointer<vtkBiQuadraticQuad>::New();
    vtkSmartPointer<vtkQuadraticTetra>       tetra10VTK   =  vtkSmartPointer<vtkQuadraticTetra>::New();
    vtkSmartPointer<vtkTriQuadraticHexahedron>  hexa27VTK    =  vtkSmartPointer<vtkTriQuadraticHexahedron>::New();

    vtkSmartPointer<vtkFloatArray>           scaVTK       =  vtkSmartPointer<vtkFloatArray>::New();

    vtkSmartPointer<vtkXMLUnstructuredGridWriter>  writerUGridVTK  =  vtkSmartPointer<vtkXMLUnstructuredGridWriter>::New();
    vtkSmartPointer<vtkXMLUnstructuredGridWriter>  writerUGridVTK2 =  vtkSmartPointer<vtkXMLUnstructuredGridWriter>::New();

    //                       {0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
    int  tria10nodemap[10] = {0, 2, 1, 7, 8, 6, 5, 4, 3, 9};

    //                        {0,1,2,3,4,5,6,7,8,9, 10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26};
    int  hexa27nodemap[27] =  {0,1,2,3,4,5,6,7,8,11,16, 9,17,10,18,19,12,15,13,14,24,22,20,21,23,25,26};

    //                        {0,1,2,3,4,5,6,7, 8,9,10,11,12,13,14,15,16,17};
    int  wedge18nodemap[18] = {0,1,2,3,4,5,6,8,12,7,13,14, 9,11,10,15,17,16};

    //                        {0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
    int  tetra10nodemap[10] = {0, 1, 2, 3, 4, 5, 6, 7, 9, 8};

    //                        {0, 1, 2, 3, 4, 5, 6, 7, 8, 9,10,11,12,13,14,15,16,17,18,19};
    int  tetra20nodemap[20] = {0, 2, 3, 1, 9, 8, 14, 15,11,10, 5, 4,12,13,6,7,18,19,16,17};

    int  ee, ii, jj, kk, nn, n1, n2, npElem, volelnum, sideId;
    double  val, vec[3]={0.0,0.0,0.0};

    scaVTK->SetNumberOfTuples(nElem_global);
    scaVTK->SetName("side");

    vtkIdType pt[10];
    vector<int>  volElemNums, sideIdNums, nodeNums, nodeNumsPres;

    // add points
    for(ii=0; ii<nNode_global; ii++)
      pointsVTK->InsertNextPoint(NodePosOrig[ii][0], NodePosOrig[ii][1], NodePosOrig[ii][2]);

    for(auto& bpt : BoundaryPatches)
    {
      for(auto& boundelem_domainelem_map : bpt->boundelem_domainelem_map)
      {
        volelnum  = get<0>(boundelem_domainelem_map);
        sideId = get<1>(boundelem_domainelem_map);

        if(volelnum < 0)
          continue;

        volElemNums.push_back(volelnum);
        sideIdNums.push_back(sideId);
      }
    }
    // volume elements can be the same for different surface elements in 3D.
    // So, we remove the duplicate entries to avoid display errors in Paraview.
    findUnique(volElemNums);

    if(ndim == 2)
    {
        for(auto volelnum : volElemNums)
        {
            nodeNums = elemConn[volelnum];

            npElem = nodeNums.size();

            if(npElem == 3)
            {
              for(ii=0; ii<npElem; ii++)
                triaVTK->GetPointIds()->SetId(ii, nodeNums[ii] );
  
              uGridVTK->InsertNextCell(triaVTK->GetCellType(), triaVTK->GetPointIds());
            }
            else if(npElem == 4)
            {
              for(ii=0; ii<npElem; ii++)
                quadVTK->GetPointIds()->SetId(ii, nodeNums[ii] );
  
              uGridVTK->InsertNextCell(quadVTK->GetCellType(), quadVTK->GetPointIds());
            }
            else if(npElem == 6)
            {
              for(ii=0; ii<npElem; ii++)
                tria6VTK->GetPointIds()->SetId(ii, nodeNums[ii] );
  
              uGridVTK->InsertNextCell(tria6VTK->GetCellType(), tria6VTK->GetPointIds());
            }
            else if(npElem == 9)
            {
              for(ii=0; ii<npElem; ii++)
                quad9VTK->GetPointIds()->SetId(ii, nodeNums[ii] );
  
              uGridVTK->InsertNextCell(quad9VTK->GetCellType(), quad9VTK->GetPointIds());
            }
        }
    }
    else
    {
        for(auto volelnum : volElemNums)
        {
            nodeNums = elemConn[volelnum];

            npElem = nodeNums.size();

            if(npElem == 4)
            {
              for(ii=0; ii<npElem; ii++)
                tetraVTK->GetPointIds()->SetId(ii, nodeNums[ii] );
  
              uGridVTK->InsertNextCell(tetraVTK->GetCellType(), tetraVTK->GetPointIds());
            }
            else if(npElem == 8)
            {
              for(ii=0; ii<npElem; ii++)
                hexaVTK->GetPointIds()->SetId(ii, nodeNums[ii] );
  
              uGridVTK->InsertNextCell(hexaVTK->GetCellType(), hexaVTK->GetPointIds());
            }
            else if(npElem == 10)
            {
              for(ii=0; ii<npElem; ii++)
                tetra10VTK->GetPointIds()->SetId(tetra10nodemap[ii], nodeNums[ii] );
  
              uGridVTK->InsertNextCell(tetra10VTK->GetCellType(), tetra10VTK->GetPointIds());
            }
            else if(npElem == 27)
            {
              for(ii=0; ii<npElem; ii++)
                hexa27VTK->GetPointIds()->SetId(hexa27nodemap[ii], nodeNums[ii] );
  
              uGridVTK->InsertNextCell(hexa27VTK->GetCellType(), hexa27VTK->GetPointIds());
            }
        }
    }

    uGridVTK->SetPoints(pointsVTK);
    //uGridVTK->GetPointData()->SetScalars(scaVTK);

    char VTKfilename[200];
    snprintf(VTKfilename, sizeof(VTKfilename), "boundarymesh-with-volume-elements-%06d.vtu", this_mpi_proc);
    //sprintf(VTKfilename,"%s%06d%s", "boundarymesh-with-volume-elements-", this_mpi_proc,".vtu");


    writerUGridVTK->SetFileName(VTKfilename);

    writerUGridVTK->SetInputData(uGridVTK);
    writerUGridVTK->Write();

    // Plot Gauss points on the boundary elements
    int  npElemEdge, gp;
    vector<int>  nodeNumsEdgeLocal;

    int npElemVolume = 27, nGP = -1, domain_elem_num, domain_elem_side;
    double  xNode[npElemVolume], yNode[npElemVolume], zNode[npElemVolume], xNodeEdge[10], yNodeEdge[10], zNodeEdge[10], Nedge[10];
    double  param[3], normal[3], curvature, Jac, dvol, xi, xi1, xi2;
    double  geom1[3]={0.0,0.0,0.0}, geom2[3]={0.0,0.0,0.0}, tangent1[3], tangent2[3];

    VectorXd  Nv(npElemVolume), dNvdx(npElemVolume), dNvdy(npElemVolume), dNvdz(npElemVolume);
    Nv.setZero();    dNvdx.setZero();    dNvdy.setZero();    dNvdz.setZero();

    ElementShape  elShape;
    vector<double>  gausspoints1, gausspoints2, gaussweights;

    if(ndim == 2)
    {
      for(auto& bpt : BoundaryPatches)
      {
        for(int bound_elem_id=0; bound_elem_id<bpt->boundelem_domainelem_map.size(); bound_elem_id++)
        {
          const auto& boundelem_domainelem_map = bpt->boundelem_domainelem_map[bound_elem_id];
          domain_elem_num  = get<0>(boundelem_domainelem_map);
          domain_elem_side = get<1>(boundelem_domainelem_map);

          if(domain_elem_num >= 0)
          {
            nodeNums = elemConn[domain_elem_num];
            npElemVolume = nodeNums.size();

            nodeNumsEdgeLocal = bpt->nodeNumsEdgeLocal[bound_elem_id];
            npElemEdge = nodeNumsEdgeLocal.size();

            //printVector(nodeNums);
            //printVector(bpt->elemConn[ee]);
            //printVector(nodeNumsEdgeLocal);

            if( npElemVolume == 3 )
            {
              nGP = 2;
              elShape = ELEM_SHAPE_TRIA;
    
              //if(BEZIER_ELEMENTS)
                //elShape = ELEM_SHAPE_TRIA_BERNSTEIN;
            }
            else if( (npElemVolume == 6) || (npElemVolume == 7) )
            {
              nGP = 3;
              elShape = ELEM_SHAPE_TRIA;
    
              //if(BEZIER_ELEMENTS)
                //elShape = ELEM_SHAPE_TRIA_BERNSTEIN;
            }
            else if( npElemVolume == 10 )
            {
              nGP = 4;
              elShape = ELEM_SHAPE_TRIA;
            }
            else if( npElemVolume == 4 )
            {
              nGP = 2;
              elShape = ELEM_SHAPE_QUAD;
    
              //if(BEZIER_ELEMENTS)
                //elShape = ELEM_SHAPE_QUAD_BERNSTEIN;
            }
            else if( npElemVolume == 9 )
            {
              nGP = 3;
              elShape = ELEM_SHAPE_QUAD;
    
              //if(BEZIER_ELEMENTS)
                //elShape = ELEM_SHAPE_QUAD_BERNSTEIN;
            }
            else if( npElemVolume == 16 )
            {
              nGP = 4;
              elShape = ELEM_SHAPE_QUAD;

              //if(BEZIER_ELEMENTS)
                //elShape = ELEM_SHAPE_QUAD_BERNSTEIN;
            }

            //cout << "npElemVolume = " << npElemVolume << '\t' << nGP << endl;

            getGaussPoints1D(nGP, gausspoints1, gaussweights);

            for(ii=0; ii<npElemVolume; ii++)
            {
              xNode[ii] = NodePosOrig[nodeNums[ii]][0];
              yNode[ii] = NodePosOrig[nodeNums[ii]][1];
            }

            for(ii=0; ii<npElemEdge; ii++)
            {
              xNodeEdge[ii] = xNode[nodeNumsEdgeLocal[ii]];
              yNodeEdge[ii] = yNode[nodeNumsEdgeLocal[ii]];
            }

            //cout << elnum << '\t' << elside << endl;

            for(gp=0; gp<nGP; gp++)
            {
                // compute the normal and the Jacobian
                param[0] = gausspoints1[gp];

                LagrangeBasisFunsEdge2D(npElemEdge, param, xNodeEdge, yNodeEdge, Nedge, &dNvdx[0], &dNvdy[0], normal, curvature, Jac);

                dvol = gaussweights[gp]*Jac;
                //cout << "normal = " << normal[0] << '\t' << normal[1] << '\t' << dvol << endl;
                //cout << "Nedge = " << Nedge[0] << '\t' << Nedge[1] << endl;
                //cout << "xNodeEdge = " << xNodeEdge[0] << '\t' << xNodeEdge[1] << endl;

                geom1[0] = 0.0;  geom1[1] = 0.0;
                for(ii=0; ii<npElemEdge; ii++)
                {
                  geom1[0] += xNodeEdge[ii]*Nedge[ii];
                  geom1[1] += yNodeEdge[ii]*Nedge[ii];
                }

                xi = param[0];
                getVolumeElementGaussPointsForBoundaryElements2D(elShape, domain_elem_side, xi, param);

                //cout << "param = " << param[0] << '\t' << param[1] << '\t' << domain_elem_side << endl;
                //compute the basis functions of calculating the stress
                computeBasisFunctions2D(false, elShape, param, nodeNums, &Nv[0], &dNvdx[0], &dNvdy[0], Jac);

                //cout << "Nv = " << Nv[0] << '\t' << Nv[1] << '\t' << Nv[2] << '\t' << Nv[3] << endl;
                //cout << "xNode = " << xNode[0] << '\t' << xNode[1] << '\t' << xNode[2] << '\t' << xNode[3] << endl;

                geom2[0] = 0.0;  geom2[1] = 0.0;
                for(ii=0; ii<npElemVolume; ii++)
                {
                  geom2[0] += xNode[ii]*Nv[ii];
                  geom2[1] += yNode[ii]*Nv[ii];
                }
                //cout << "geom = " << geom1[0] << '\t' << geom2[0] << '\t' << geom1[1] << '\t' << geom2[1] << endl;

                pt[0] = pointsVTK2->InsertNextPoint(geom1[0], geom1[1], geom1[2]);

                vertexVTK->GetPointIds()->SetId(0, pt[0] );
  
                uGridVTK2->InsertNextCell(vertexVTK->GetCellType(), vertexVTK->GetPointIds());

            }//for(gp=0;...
          }
        }
      }
    }
    else
    {
      for(auto& bpt : BoundaryPatches)
      {
        for(int bound_elem_id=0; bound_elem_id<bpt->boundelem_domainelem_map.size(); bound_elem_id++)
        {
          const auto& boundelem_domainelem_map = bpt->boundelem_domainelem_map[bound_elem_id];
          domain_elem_num  = get<0>(boundelem_domainelem_map);
          domain_elem_side = get<1>(boundelem_domainelem_map);

          if(domain_elem_num >= 0)
          {
            nodeNums = elemConn[domain_elem_num];
            npElemVolume = nodeNums.size();

            nodeNumsEdgeLocal = bpt->nodeNumsEdgeLocal[bound_elem_id];
            npElemEdge = nodeNumsEdgeLocal.size();

            //printVector(nodeNums);
            //printVector(bpt->elemConn[ee]);
            //printVector(nodeNumsEdgeLocal);
    
            if( npElemVolume == 4 )
            {
              elShape = ELEM_SHAPE_TETRA;
              nGP = getGaussPoints2D(3, gausspoints1, gausspoints2, gaussweights);
            }
            else if( (npElemVolume == 10) || (npElemVolume == 11) )
            {
              elShape = ELEM_SHAPE_TETRA;
              nGP = getGaussPoints2D(6, gausspoints1, gausspoints2, gaussweights);
            }
            else if( npElemVolume == 20 )
            {
              elShape = ELEM_SHAPE_TETRA;
              nGP = getGaussPoints2D(10, gausspoints1, gausspoints2, gaussweights);
            }
            else if( npElemVolume == 8 )
            {
              elShape = ELEM_SHAPE_HEXA;
              nGP = getGaussPoints2D(4, gausspoints1, gausspoints2, gaussweights);
            }
            else if( npElemVolume == 27 )
            {
              elShape = ELEM_SHAPE_HEXA;
              nGP = getGaussPoints2D(9, gausspoints1, gausspoints2, gaussweights);
            }

            //cout << "npElemVolume = " << npElemVolume << '\t' << nGP << endl;

            for(ii=0; ii<npElemVolume; ii++)
            {
              xNode[ii] = NodePosOrig[nodeNums[ii]][0];
              yNode[ii] = NodePosOrig[nodeNums[ii]][1];
              zNode[ii] = NodePosOrig[nodeNums[ii]][2];
            }

            for(ii=0; ii<npElemEdge; ii++)
            {
              xNodeEdge[ii] = xNode[nodeNumsEdgeLocal[ii]];
              yNodeEdge[ii] = yNode[nodeNumsEdgeLocal[ii]];
              zNodeEdge[ii] = zNode[nodeNumsEdgeLocal[ii]];
            }

            //cout << elnum << '\t' << elside << endl;

            for(gp=0; gp<nGP; gp++)
            {
                // compute the normal and the Jacobian
                param[0] = gausspoints1[gp];
                param[1] = gausspoints2[gp];

                LagrangeBasisFunsFace(npElemEdge, param, xNodeEdge, yNodeEdge, zNodeEdge, Nedge, normal, tangent1, tangent2, Jac);

                dvol = gaussweights[gp]*Jac;
                //cout << "normal = " << normal[0] << '\t' << normal[1] << '\t' << dvol << endl;
                //cout << "Nedge = " << Nedge[0] << '\t' << Nedge[1] << '\t' << Nedge[2] << '\t' << Nedge[3] << endl;
                //cout << "xNodeEdge = " << xNodeEdge[0] << '\t' << xNodeEdge[1] << '\t' << xNodeEdge[2] << '\t' << xNodeEdge[3] << endl;

                geom1[0] = 0.0;  geom1[1] = 0.0;  geom1[2] = 0.0;
                for(ii=0; ii<npElemEdge; ii++)
                {
                  geom1[0] += xNodeEdge[ii]*Nedge[ii];
                  geom1[1] += yNodeEdge[ii]*Nedge[ii];
                  geom1[2] += zNodeEdge[ii]*Nedge[ii];
                }

                xi1 = param[0];
                xi2 = param[1];
                getVolumeElementGaussPointsForBoundaryElements3D(elShape, domain_elem_side, xi1, xi2, param);

                //compute the basis functions of calculating the stress
                computeBasisFunctions3D(false, elShape, param, nodeNums, &Nv[0], &dNvdx[0], &dNvdy[0], &dNvdz[0], Jac);

                //cout << "Nv = " << Nv[0] << '\t' << Nv[1] << '\t' << Nv[2] << '\t' << Nv[3] << '\t' << Nv[4] << '\t' << Nv[5] << '\t' << Nv[6] << '\t' << Nv[7] << endl;
                //cout << "xNode = " << xNode[0] << '\t' << xNode[1] << '\t' << xNode[2] << '\t' << xNode[3] << '\t' << xNode[4] << '\t' << xNode[5] << '\t' << xNode[6] << '\t' << xNode[7] << endl;

                geom2[0] = 0.0;  geom2[1] = 0.0;  geom2[2] = 0.0;
                for(ii=0; ii<npElemVolume; ii++)
                {
                  geom2[0] += xNode[ii]*Nv[ii];
                  geom2[1] += yNode[ii]*Nv[ii];
                  geom2[2] += zNode[ii]*Nv[ii];
                }
                //cout << "geom = " << geom1[0] << '\t' << geom2[0] << '\t' << geom1[1] << '\t' << geom2[1] << '\t' << geom1[2] << '\t' << geom2[2] << endl;

                pt[0] = pointsVTK2->InsertNextPoint(geom1[0], geom1[1], geom1[2]);

                vertexVTK->GetPointIds()->SetId(0, pt[0] );
  
                uGridVTK2->InsertNextCell(vertexVTK->GetCellType(), vertexVTK->GetPointIds());

            }//for(gp=0;...
          }
        }
      }
    }

    uGridVTK2->SetPoints(pointsVTK2);

    char VTKfilename2[200];
    sprintf(VTKfilename2, "boundarymesh-GPs-%d.vtu", this_mpi_proc);
    snprintf(VTKfilename2, sizeof(VTKfilename2), "boundarymesh-GPs-%d.vtu", this_mpi_proc);

    writerUGridVTK2->SetFileName(VTKfilename2);

    writerUGridVTK2->SetInputData(uGridVTK2);
    writerUGridVTK2->Write();

    cout << " myMesh::checkBoundaryElementQuadraturePoints " << endl;

    return 0;
}




int  myMesh::plotBoundaryElements()
{
    cout << " myMesh::plotBoundaryElements " << endl;


    vtkSmartPointer<vtkUnstructuredGrid>     uGridVTK     =  vtkSmartPointer<vtkUnstructuredGrid>::New();
    vtkSmartPointer<vtkUnstructuredGrid>     uGridVTK2    =  vtkSmartPointer<vtkUnstructuredGrid>::New();
    vtkSmartPointer<vtkPoints>               pointsVTK    =  vtkSmartPointer<vtkPoints>::New();
    vtkSmartPointer<vtkPoints>               pointsVTK2   =  vtkSmartPointer<vtkPoints>::New();
    vtkSmartPointer<vtkVertex>               vertexVTK    =  vtkSmartPointer<vtkVertex>::New();

    
    vtkSmartPointer<vtkLine>                 line2VTK     =  vtkSmartPointer<vtkLine>::New();
    vtkSmartPointer<vtkQuadraticEdge>        line3VTK     =  vtkSmartPointer<vtkQuadraticEdge>::New();
    vtkSmartPointer<vtkCubicLine>            line4VTK     =  vtkSmartPointer<vtkCubicLine>::New();

    vtkSmartPointer<vtkTriangle>             triaVTK      =  vtkSmartPointer<vtkTriangle>::New();
    vtkSmartPointer<vtkQuad>                 quadVTK      =  vtkSmartPointer<vtkQuad>::New();
    vtkSmartPointer<vtkTetra>                tetraVTK     =  vtkSmartPointer<vtkTetra>::New();
    vtkSmartPointer<vtkHexahedron>           hexaVTK      =  vtkSmartPointer<vtkHexahedron>::New();

    vtkSmartPointer<vtkQuadraticTriangle>    tria6VTK     =  vtkSmartPointer<vtkQuadraticTriangle>::New();
    vtkSmartPointer<vtkBiQuadraticQuad>      quad9VTK     =  vtkSmartPointer<vtkBiQuadraticQuad>::New();
    vtkSmartPointer<vtkLagrangeTriangle>    triaHigherVTK     =  vtkSmartPointer<vtkLagrangeTriangle>::New();
    vtkSmartPointer<vtkQuadraticTetra>       tetra10VTK   =  vtkSmartPointer<vtkQuadraticTetra>::New();
    vtkSmartPointer<vtkTriQuadraticHexahedron>  hexa27VTK    =  vtkSmartPointer<vtkTriQuadraticHexahedron>::New();

    vtkSmartPointer<vtkFloatArray>           scaVTK       =  vtkSmartPointer<vtkFloatArray>::New();

    vtkSmartPointer<vtkXMLUnstructuredGridWriter>  writerUGridVTK  =  vtkSmartPointer<vtkXMLUnstructuredGridWriter>::New();
    vtkSmartPointer<vtkXMLUnstructuredGridWriter>  writerUGridVTK2 =  vtkSmartPointer<vtkXMLUnstructuredGridWriter>::New();

    //                       {0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
    int  tria10nodemap[10] = {0, 2, 1, 7, 8, 6, 5, 4, 3, 9};

    //                        {0,1,2,3,4,5,6,7,8,9, 10,11,12,13,14,15,16,17,18,19,20,21,22,23,24,25,26};
    int  hexa27nodemap[27] =  {0,1,2,3,4,5,6,7,8,11,16, 9,17,10,18,19,12,15,13,14,24,22,20,21,23,25,26};

    //                        {0,1,2,3,4,5,6,7, 8,9,10,11,12,13,14,15,16,17};
    int  wedge18nodemap[18] = {0,1,2,3,4,5,6,8,12,7,13,14, 9,11,10,15,17,16};

    //                        {0, 1, 2, 3, 4, 5, 6, 7, 8, 9};
    int  tetra10nodemap[10] = {0, 1, 2, 3, 4, 5, 6, 7, 9, 8};

    //                        {0, 1, 2, 3, 4, 5, 6, 7, 8, 9,10,11,12,13,14,15,16,17,18,19};
    int  tetra20nodemap[20] = {0, 2, 3, 1, 9, 8, 14, 15,11,10, 5, 4,12,13,6,7,18,19,16,17};

    int  ee, ii, jj, kk, nn, n1, n2, npElem, volelnum, sideId;
    double  val, vec[3]={0.0,0.0,0.0};

    //scaVTK->SetNumberOfTuples(nElem_global);
    scaVTK->SetName("tagId");

    vtkIdType pt[10];
    vector<int>  volElemNums, sideIdNums, nodeNums, nodeNumsPres;

    // add points
    for(ii=0; ii<nNode_global; ii++)
      pointsVTK->InsertNextPoint(NodePosOrig[ii][0], NodePosOrig[ii][1], NodePosOrig[ii][2]);

    if(ndim == 2)
    {
      for(auto& bpt : BoundaryPatches)
      {
        for(ee=0; ee<bpt->getNumberOfElements(); ee++)
        {
            scaVTK->InsertNextTuple1(bpt->getTag());

            nodeNums = bpt->elemConn[ee];

            npElem = nodeNums.size();

            if(npElem == 2)
            {
              for(ii=0; ii<npElem; ii++)
                line2VTK->GetPointIds()->SetId(ii, nodeNums[ii] );
  
              uGridVTK->InsertNextCell(line2VTK->GetCellType(), line2VTK->GetPointIds());
            }
            else if(npElem == 3)
            {
              for(ii=0; ii<npElem; ii++)
                line3VTK->GetPointIds()->SetId(ii, nodeNums[ii] );
  
              uGridVTK->InsertNextCell(line3VTK->GetCellType(), line3VTK->GetPointIds());
            }
            else if(npElem == 4)
            {
              for(ii=0; ii<npElem; ii++)
                line4VTK->GetPointIds()->SetId(ii, nodeNums[ii] );
  
              uGridVTK->InsertNextCell(line4VTK->GetCellType(), line4VTK->GetPointIds());
            }
        }
      }
    }
    else
    {
      for(auto& bpt : BoundaryPatches)
      {
        for(ee=0; ee<bpt->nElem; ee++)
        {
            scaVTK->InsertNextTuple1(bpt->getTag());

            nodeNums = bpt->elemConn[ee];

            npElem = nodeNums.size();

            if(npElem == 3)
            {
              for(ii=0; ii<npElem; ii++)
                triaVTK->GetPointIds()->SetId(ii, nodeNums[ii] );
  
              uGridVTK->InsertNextCell(triaVTK->GetCellType(), triaVTK->GetPointIds());
            }
            else if(npElem == 6)
            {
              for(ii=0; ii<npElem; ii++)
                tria6VTK->GetPointIds()->SetId(ii, nodeNums[ii] );
  
              uGridVTK->InsertNextCell(tria6VTK->GetCellType(), tria6VTK->GetPointIds());
            }
            else if(npElem == 10)
            {
              triaHigherVTK->GetPointIds()->SetNumberOfIds(10);
              triaHigherVTK->GetPoints()->SetNumberOfPoints(10);
              triaHigherVTK->Initialize();

              for(ii=0; ii<10; ii++)
                triaHigherVTK->GetPointIds()->SetId(tria10nodemap[ii], nodeNums[ii]);

              uGridVTK->InsertNextCell(triaHigherVTK->GetCellType(), triaHigherVTK->GetPointIds());
            }
            else if(npElem == 4)
            {
              for(ii=0; ii<npElem; ii++)
                quadVTK->GetPointIds()->SetId(ii, nodeNums[ii] );
  
              uGridVTK->InsertNextCell(quadVTK->GetCellType(), quadVTK->GetPointIds());
            }
            else if(npElem == 9)
            {
              for(ii=0; ii<npElem; ii++)
                quad9VTK->GetPointIds()->SetId(ii, nodeNums[ii] );
  
              uGridVTK->InsertNextCell(quad9VTK->GetCellType(), quad9VTK->GetPointIds());
            }
        }
      }
    }
    

    uGridVTK->SetPoints(pointsVTK);
    uGridVTK->GetCellData()->SetScalars(scaVTK);

    char VTKfilename[200];
    sprintf(VTKfilename,"boundarymesh.vtu");

    writerUGridVTK->SetFileName(VTKfilename);

    writerUGridVTK->SetInputData(uGridVTK);
    writerUGridVTK->Write();

    cout << " myMesh::plotBoundaryElements " << endl;

    return 0;
}


