#include "femINSmixedBase.h"
#include "headersVTK.h"
#include "elementutilitiescfd.h"
#include "MyTime.h"


extern  MyTime  myTime;
extern  bool    debug;



int  femINSmixedBase::findElementNumber(myPoint& target_point)
{
    int elnum = -1;
    vector<int>  nodeNums;

    if(ndim == 2)
    {
        if( (npElemVelo == 6) || (npElemVelo == 7) || (npElemVelo == 10) ) // triangular elements
        {
          int nn;
          double  xNode[3], yNode[3];
          for(int ee=0; ee<Mesh->nElem_global; ee++)
          {
            nodeNums = Mesh->elemConn[ee];
            //printVector(nodeNums);
            // get nodal coordinates
            nn = nodeNums[0];
            xNode[0] = Mesh->NodePosOrig[nn][0];    yNode[0] = Mesh->NodePosOrig[nn][1];
            nn = nodeNums[1];
            xNode[1] = Mesh->NodePosOrig[nn][0];    yNode[1] = Mesh->NodePosOrig[nn][1];
            nn = nodeNums[2];
            xNode[2] = Mesh->NodePosOrig[nn][0];    yNode[2] = Mesh->NodePosOrig[nn][1];
    
            //cout << xNode[0] << '\t' << yNode[0] << endl;
            //cout << xNode[1] << '\t' << yNode[1] << endl;
            //cout << xNode[2] << '\t' << yNode[2] << endl;
    
            //cout << "pointInsideTria3Node    " << ee << endl;
            if( pointInsideTria3Node(xNode, yNode, &target_point[0]) )
            {
              //cout << "Element number = " <<  ee << endl;
              elnum = ee;
    
              break;
            }
          }
        }
        else //quadrilateral element
        {
          int nn;
          double  xNode[4], yNode[4];
          for(int ee=0; ee<Mesh->nElem_global; ee++)
          {
            nodeNums = Mesh->elemConn[ee];
            //printVector(nodeNums);
            // get nodal coordinates
            nn = nodeNums[0];
            xNode[0] = Mesh->NodePosOrig[nn][0];    yNode[0] = Mesh->NodePosOrig[nn][1];
            nn = nodeNums[1];
            xNode[1] = Mesh->NodePosOrig[nn][0];    yNode[1] = Mesh->NodePosOrig[nn][1];
            nn = nodeNums[2];
            xNode[2] = Mesh->NodePosOrig[nn][0];    yNode[2] = Mesh->NodePosOrig[nn][1];
            nn = nodeNums[3];
            xNode[3] = Mesh->NodePosOrig[nn][0];    yNode[3] = Mesh->NodePosOrig[nn][1];
    
            //cout << xNode[0] << '\t' << yNode[0] << endl;
            //cout << xNode[1] << '\t' << yNode[1] << endl;
            //cout << xNode[2] << '\t' << yNode[2] << endl;
    
            //cout << "pointInsideQuad4Node    " << ee << endl;
            if( pointInsideQuad4Node(xNode, yNode, &target_point[0]) )
            {
              //cout << "Element number = " <<  ee << endl;
              elnum = ee;
    
              break;
            }
          }
        }
    }
    else
    {
        if( (npElemVelo == 10) || (npElemVelo == 11) || (npElemVelo == 20) ) // tetrahedral elements
        {
          int nn;
          double  xNode[4], yNode[4], zNode[4];
          for(int ee=0; ee<Mesh->nElem_global; ee++)
          {
            nodeNums = Mesh->elemConn[ee];
            //printVector(nodeNums);
            // get nodal coordinates
            nn = nodeNums[0];
            xNode[0] = Mesh->NodePosOrig[nn][0];    yNode[0] = Mesh->NodePosOrig[nn][1];    zNode[0] = Mesh->NodePosOrig[nn][2];
            nn = nodeNums[1];
            xNode[1] = Mesh->NodePosOrig[nn][0];    yNode[1] = Mesh->NodePosOrig[nn][1];    zNode[1] = Mesh->NodePosOrig[nn][2];
            nn = nodeNums[2];
            xNode[2] = Mesh->NodePosOrig[nn][0];    yNode[2] = Mesh->NodePosOrig[nn][1];    zNode[2] = Mesh->NodePosOrig[nn][2];
            nn = nodeNums[3];
            xNode[3] = Mesh->NodePosOrig[nn][0];    yNode[3] = Mesh->NodePosOrig[nn][1];    zNode[3] = Mesh->NodePosOrig[nn][2];
    
            //cout << xNode[0] << '\t' << yNode[0] << '\t' << zNode[0] << endl;
            //cout << xNode[1] << '\t' << yNode[1] << '\t' << zNode[1] << endl;
            //cout << xNode[2] << '\t' << yNode[2] << '\t' << zNode[2] << endl;
            //cout << xNode[3] << '\t' << yNode[3] << '\t' << zNode[3] << endl;
    
            //cout << "pointInsideTetra4Node    " << ee << endl;
            if( pointInsideTetra4Node(xNode, yNode, zNode, &target_point[0]) )
            {
              //cout << "Element number = " <<  ee << endl;
              elnum = ee;
    
              break;
            }
          }
        }
    }

    return elnum;
}





int  femINSmixedBase::postProcess()
{
    if(debug) cout << " femINSmixedBase::postProcess " << endl;

    postProcessVelocity();
    if(debug) cout << " postProcessVelocity " << endl;

    postProcessPressure();
    
    if(IB_MOVED)
    {
      for(int bb=0; bb<ImmersedBodyObjects.size(); bb++)
        ImmersedBodyObjects[bb]->postProcess(dir_name, fileCount);
    }

    fileCount = fileCount+1;

    return 0;
}


int  femINSmixedBase::postProcessVelocity()
{
    if(debug) cout << " femINSmixedBase::postProcessVelocity " << endl;

    //
    // setup and write vtk data
    //
    //////////////////////////////////////////////

    vtkSmartPointer<vtkUnstructuredGrid>     uGridVTK     =  vtkSmartPointer<vtkUnstructuredGrid>::New();
    vtkSmartPointer<vtkPoints>               pointsVTK    =  vtkSmartPointer<vtkPoints>::New();
    vtkSmartPointer<vtkVertex>               vertexVTK    =  vtkSmartPointer<vtkVertex>::New();

    //vtkSmartPointer<vtkTriangle>             triaVTK      =  vtkSmartPointer<vtkTriangle>::New();
    //vtkSmartPointer<vtkQuad>                 quadVTK      =  vtkSmartPointer<vtkQuad>::New();
    vtkSmartPointer<vtkTetra>                tetraVTK     =  vtkSmartPointer<vtkTetra>::New();
    vtkSmartPointer<vtkHexahedron>           hexaVTK      =  vtkSmartPointer<vtkHexahedron>::New();

    vtkSmartPointer<vtkQuadraticTriangle>    tria6VTK     =  vtkSmartPointer<vtkQuadraticTriangle>::New();
    vtkSmartPointer<vtkBiQuadraticQuad>      quad9VTK     =  vtkSmartPointer<vtkBiQuadraticQuad>::New();
    vtkSmartPointer<vtkQuadraticTetra>       tetra10VTK   =  vtkSmartPointer<vtkQuadraticTetra>::New();
    vtkSmartPointer<vtkBiQuadraticQuadraticWedge>  wedge18VTK = vtkSmartPointer<vtkBiQuadraticQuadraticWedge>::New();
    vtkSmartPointer<vtkTriQuadraticHexahedron>  hexa27VTK    =  vtkSmartPointer<vtkTriQuadraticHexahedron>::New();

    vtkSmartPointer<vtkLagrangeTriangle>    triaHigherVTK     =  vtkSmartPointer<vtkLagrangeTriangle>::New();
    vtkSmartPointer<vtkLagrangeQuadrilateral>    quadHigherVTK     =  vtkSmartPointer<vtkLagrangeQuadrilateral>::New();
    vtkSmartPointer<vtkLagrangeTetra>    tetraHigherVTK     =  vtkSmartPointer<vtkLagrangeTetra>::New();

    vtkSmartPointer<vtkFloatArray>           vecVTK       =  vtkSmartPointer<vtkFloatArray>::New();
    vtkSmartPointer<vtkFloatArray>           scaVTK       =  vtkSmartPointer<vtkFloatArray>::New();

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


    int  ee, ii, jj, kk, nn, n1, n2;
    double  val, vec[3]={0.0,0.0,0.0};
    vector<int>  nodeNums;

    vecVTK->SetNumberOfTuples(nNode_Velo);
    vecVTK->SetNumberOfComponents(3);
    //scaVTK->SetNumberOfTuples(nNode);

    vecVTK->SetName("velocity");
    //scaVTK->SetName("pressure");

    vtkIdType pt[10];

    if(ndim == 2)
    {
      for(ii=0; ii<Mesh->nNode_global; ii++)
      {
          //cout << ii << '\t' << kk << endl;
          //cout << Mesh->NodePosOrig[ii][0] << '\t' << Mesh->NodePosOrig[ii][1] << endl;
          pt[0] = pointsVTK->InsertNextPoint(Mesh->NodePosOrig[ii][0], Mesh->NodePosOrig[ii][1], 0.0);

        /*
        if( midNodeData[ii][0] )
        {
          kk = ii*ndim;
          n1 = midNodeData[ii][1]*ndim;
          n2 = midNodeData[ii][2]*ndim;

          //vec[0] = 0.5*velo(kk)   + 0.25*velo(n1)   + 0.25*velo(n2);
          //vec[1] = 0.5*velo(kk+1) + 0.25*velo(n1+1) + 0.25*velo(n2+1);

          vec[0] = veloMid[kk];
          vec[1] = veloMid[kk+1];

          // pressure at the mid-nodes is computed as the average
          // only for the purpose of plotting
          //val = 0.5*pres(midNodeData[ii][1]) + 0.5*pres(midNodeData[ii][2]) ;

          vecVTK->InsertTuple(ii, vec);
          //scaVTK->SetTuple1(ii, val);
        }
        else
        {
        */
          kk = ii*ndim;
          //cout << ii << '\t' << kk << endl;

          vec[0] = velo[kk];
          vec[1] = velo[kk+1];
          //val    = pres[ii];

          vecVTK->InsertTuple(ii, vec);
          //scaVTK->SetTuple1(ii, val);
        //}
      }

      cout << " adding elements " << endl;

      for(ee=0; ee<Mesh->nElem_global; ee++)
      {
        nodeNums = Mesh->elemConn[ee];
        npElemVelo = nodeNums.size();

        if( (npElemVelo == 6) || (npElemVelo == 7) )
        {
          for(ii=0; ii<6; ii++)
            tria6VTK->GetPointIds()->SetId(ii, nodeNums[ii] );

          uGridVTK->InsertNextCell(tria6VTK->GetCellType(), tria6VTK->GetPointIds());
        }
        else if( npElemVelo == 10 )
        {
          triaHigherVTK->GetPointIds()->SetNumberOfIds(10);
          triaHigherVTK->GetPoints()->SetNumberOfPoints(10);
          triaHigherVTK->Initialize();

          for(ii=0; ii<10; ii++)
            triaHigherVTK->GetPointIds()->SetId(tria10nodemap[ii], nodeNums[ii]);

          uGridVTK->InsertNextCell(triaHigherVTK->GetCellType(), triaHigherVTK->GetPointIds());
        }
        else if(npElemVelo == 9)
        {
          //vec[0]  = 0.25*velo(nodeNums[8]*ndim);
          //vec[0] += 0.0625*(velo(nodeNums[0]*ndim)+velo(nodeNums[1]*ndim)+velo(nodeNums[2]*ndim)+velo(nodeNums[3]*ndim));
          //vec[0] += 0.1250*(velo(nodeNums[4]*ndim)+velo(nodeNums[5]*ndim)+velo(nodeNums[6]*ndim)+velo(nodeNums[7]*ndim));

          //vec[1]  = 0.25*velo(nodeNums[8]*ndim+1);
          //vec[1] += 0.0625*(velo(nodeNums[0]*ndim+1)+velo(nodeNums[1]*ndim+1)+velo(nodeNums[2]*ndim+1)+velo(nodeNums[3]*ndim+1));
          //vec[1] += 0.1250*(velo(nodeNums[4]*ndim+1)+velo(nodeNums[5]*ndim+1)+velo(nodeNums[6]*ndim+1)+velo(nodeNums[7]*ndim+1));

          //vecVTK->InsertTuple(nodeNums[8], vec);

          //val = 0.25*(pres(nodeNums[0])+pres(nodeNums[1])+pres(nodeNums[2])+pres(nodeNums[3]));

          //scaVTK->SetTuple1(nodeNums[8], val);

          for(ii=0; ii<npElemVelo; ii++)
            quad9VTK->GetPointIds()->SetId(ii, nodeNums[ii] );

          uGridVTK->InsertNextCell(quad9VTK->GetCellType(), quad9VTK->GetPointIds());
        }
        else if( npElemVelo == 16 )
        {
          quadHigherVTK->GetPointIds()->SetNumberOfIds(16);
          quadHigherVTK->GetPoints()->SetNumberOfPoints(16);
          quadHigherVTK->Initialize();

          for(ii=0; ii<16; ii++)
            quadHigherVTK->GetPointIds()->SetId(quad16nodemap[ii], nodeNums[ii]);

          uGridVTK->InsertNextCell(quadHigherVTK->GetCellType(), quadHigherVTK->GetPointIds());
        }
      }
      //cout << " postProcess ... added elements " << endl;
    }
    else // (ndim == 3)
    {
      for(ii=0; ii<Mesh->nNode_global; ii++)
      {
        pt[0] = pointsVTK->InsertNextPoint(Mesh->NodePosOrig[ii][0], Mesh->NodePosOrig[ii][1], Mesh->NodePosOrig[ii][2]);

        /*
        if( midNodeData[ii][0] )
        {
          jj = ii*ndim;
          n1 = midNodeData[ii][1]*ndim;
          n2 = midNodeData[ii][2]*ndim;

          //vec[0] = 0.5*velo(jj)   + 0.25*velo(n1)   + 0.25*velo(n2);
          //vec[1] = 0.5*velo(jj+1) + 0.25*velo(n1+1) + 0.25*velo(n2+1);
          //vec[2] = 0.5*velo(jj+2) + 0.25*velo(n1+2) + 0.25*velo(n2+2);

          // pressure at the mid-nodes is computed as the average
          // only for the purpose of plotting
          val   = 0.5*pres(midNodeData[ii][1]) + 0.5*pres(midNodeData[ii][1]) ;

          vecVTK->InsertTuple(ii, vec);
          scaVTK->SetTuple1(ii, val);
        }
        else
        {
        */
          kk = ii*ndim;

          vec[0] = velo[kk];
          vec[1] = velo[kk+1];
          vec[2] = velo[kk+2];
          //val    = pres[ii];

          vecVTK->InsertTuple(ii, vec);
          //scaVTK->SetTuple1(ii, val);
        //}
      }

      for(ee=0; ee<Mesh->nElem_global; ee++)
      {
        nodeNums = Mesh->elemConn[ee];
        npElemVelo = nodeNums.size();

        if(npElemVelo == 4) // tet, 4-noded
        {
          for(ii=0; ii<4; ii++)
            tetraVTK->GetPointIds()->SetId(ii, nodeNums[ii]);

          uGridVTK->InsertNextCell(tetraVTK->GetCellType(), tetraVTK->GetPointIds());
        }
        else if(npElemVelo == 8) // hexa, 8-noded
        {
          for(ii=0; ii<8; ii++)
            hexaVTK->GetPointIds()->SetId(ii, nodeNums[ii]);

          uGridVTK->InsertNextCell(hexaVTK->GetCellType(), hexaVTK->GetPointIds());
        }
        else if(npElemVelo == 10) // 10-node tetrahedron
        {
          for(ii=0; ii<10; ii++)
            tetra10VTK->GetPointIds()->SetId(tetra10nodemap[ii], nodeNums[ii]);

          uGridVTK->InsertNextCell(tetra10VTK->GetCellType(), tetra10VTK->GetPointIds());
        }
        else if(npElemVelo == 11) // 11-node tetrahedron
        {
          for(ii=0; ii<10; ii++)
            tetra10VTK->GetPointIds()->SetId(tetra10nodemap[ii], nodeNums[ii]);

          uGridVTK->InsertNextCell(tetra10VTK->GetCellType(), tetra10VTK->GetPointIds());
        }
        else if(npElemVelo == 18) // 18-node wedge
        {
          for(ii=0; ii<18; ii++)
            wedge18VTK->GetPointIds()->SetId(wedge18nodemap[ii], nodeNums[ii]);

          uGridVTK->InsertNextCell(wedge18VTK->GetCellType(), wedge18VTK->GetPointIds());
        }
        else if(npElemVelo == 20) // 20-node tetrahedron
        {
          tetraHigherVTK->GetPointIds()->SetNumberOfIds(20);
          tetraHigherVTK->GetPoints()->SetNumberOfPoints(20);
          tetraHigherVTK->Initialize();

          for(ii=0; ii<20; ii++)
            tetraHigherVTK->GetPointIds()->SetId(tetra20nodemap[ii], nodeNums[ii]);

          uGridVTK->InsertNextCell(tetraHigherVTK->GetCellType(), tetraHigherVTK->GetPointIds());
        }
        else if(npElemVelo == 27) // 27-node hexahedron
        {
          for(ii=0; ii<27; ii++)
            hexa27VTK->GetPointIds()->SetId(hexa27nodemap[ii], nodeNums[ii]);

          uGridVTK->InsertNextCell(hexa27VTK->GetCellType(), hexa27VTK->GetPointIds());
        }
        else
        {
          cout << "Wrong 3D element type for plotGeom "  << endl;
          exit(1);
        }
      }
    }

    uGridVTK->SetPoints(pointsVTK);
    //uGridVTK->GetPointData()->SetScalars(scaVTK);
    uGridVTK->GetPointData()->SetVectors(vecVTK);

    //Write the file.

    char VTKfilename[400];

    //sprintf(VTKfilename,"%s%s%06d%s", infilename.c_str(), "-",fileCount,".vtu");
    sprintf(VTKfilename,"%s%s%06d%s", dir_name.c_str(), "-fluid-velocity-", fileCount,".vtu");

    writerUGridVTK->SetFileName(VTKfilename);

    writerUGridVTK->SetInputData(uGridVTK);
    writerUGridVTK->Write();

    return 0;
}






int  femINSmixedBase::postProcessPressure()
{
    if(debug) cout << " femINSmixedBase::postProcessPressure " << endl;

    //
    // setup and write vtk data
    //
    //////////////////////////////////////////////


    vtkSmartPointer<vtkUnstructuredGrid>     uGridVTK     =  vtkSmartPointer<vtkUnstructuredGrid>::New();
    vtkSmartPointer<vtkPoints>               pointsVTK    =  vtkSmartPointer<vtkPoints>::New();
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

    int  ee, ii, jj, kk, nn, n1, n2;
    double  val, vec[3]={0.0,0.0,0.0};

    if( (npElemVelo == 7) || (npElemVelo == 10) || (npElemVelo == 16) )
      scaVTK->SetNumberOfTuples(nNode_Pres);
    else
      scaVTK->SetNumberOfTuples(nNode_Velo);

    scaVTK->SetNumberOfTuples(nNode_Pres);

    scaVTK->SetName("pressure");

    vtkIdType pt[10];
    vector<int>  nodeNums, nodeNumsPres;

    if(ndim == 2)
    {
      if( (npElemVelo == 7) || (npElemVelo == 10) )
      {
        for(ee=0; ee<Mesh->nElem_global; ee++)
        {
          nodeNums = Mesh->elemConn[ee];
          nodeNumsPres = nodeNumsPresAll[ee];

          for(ii=0; ii<npElemPres; ii++)
          {
            nn = nodeNums[ii];

            pt[0] = pointsVTK->InsertNextPoint(Mesh->NodePosOrig[nn][0], Mesh->NodePosOrig[nn][1], 0.0);

            triaVTK->GetPointIds()->SetId(ii, pt[0] );

            val    = pres[nodeNumsPres[ii]];

            scaVTK->SetTuple1(pt[0], val);
          }

          uGridVTK->InsertNextCell(triaVTK->GetCellType(), triaVTK->GetPointIds());
        }
      }
      else if( npElemVelo == 9 )
      {
        for(ee=0; ee<Mesh->nElem_global; ee++)
        {
          nodeNums = Mesh->elemConn[ee];
          //printVector(nodeNums);
          nodeNumsPres = nodeNumsPresAll[ee];
          //printVector(nodeNumsPres);

          for(ii=0; ii<npElemPres; ii++)
          {
            nn = nodeNums[ii];

            pt[0] = pointsVTK->InsertNextPoint(Mesh->NodePosOrig[nn][0], Mesh->NodePosOrig[nn][1], 0.0);

            quadVTK->GetPointIds()->SetId(ii, pt[0] );

            val    = pres[nodeNums[ii]];

            scaVTK->SetTuple1(pt[0], val);
          }

          uGridVTK->InsertNextCell(quadVTK->GetCellType(), quadVTK->GetPointIds());
        }
      }
      else if( npElemVelo == 16 )
      {
        for(ee=0; ee<Mesh->nElem_global; ee++)
        {
          nodeNums = Mesh->elemConn[ee];
          //printVector(nodeNums);
          nodeNumsPres = nodeNumsPresAll[ee];
          //printVector(nodeNumsPres);

          for(ii=0; ii<npElemPres; ii++)
          {
            nn = nodeNums[ii];

            pt[0] = pointsVTK->InsertNextPoint(Mesh->NodePosOrig[nn][0], Mesh->NodePosOrig[nn][1], 0.0);

            quadVTK->GetPointIds()->SetId(ii, pt[0] );

            val    = pres[nodeNumsPres[ii]];

            scaVTK->SetTuple1(pt[0], val);
          }

          uGridVTK->InsertNextCell(quadVTK->GetCellType(), quadVTK->GetPointIds());
        }
      }
      else
      {
        for(ii=0; ii<Mesh->nNode_global; ii++)
        {
          pt[0] = pointsVTK->InsertNextPoint(Mesh->NodePosOrig[ii][0], Mesh->NodePosOrig[ii][1], 0.0);

          if( midNodeData[ii][0] )
          {
            // pressure at the mid-nodes is computed as the average
            // only for the purpose of plotting
            val = 0.5*pres(midNodeData[ii][1]) + 0.5*pres(midNodeData[ii][2]) ;

            scaVTK->SetTuple1(ii, val);
          }
          else
          {
            val    = pres[ii];

            scaVTK->SetTuple1(ii, val);
          }
        }

        for(ee=0; ee<Mesh->nElem_global; ee++)
        {
          nodeNums = Mesh->elemConn[ee];
          npElemVelo = nodeNums.size();

          if(npElemVelo == 6)
          {
            for(ii=0; ii<npElemVelo; ii++)
              tria6VTK->GetPointIds()->SetId(ii, nodeNums[ii] );

            uGridVTK->InsertNextCell(tria6VTK->GetCellType(), tria6VTK->GetPointIds());
          }
        }
      }
    }
    else //ndim == 3
    {
      if( (npElemVelo == 11) || (npElemVelo == 20) )
      {
        for(ee=0; ee<Mesh->nElem_global; ee++)
        {
          nodeNums = Mesh->elemConn[ee];
          nodeNumsPres = nodeNumsPresAll[ee];

          for(ii=0; ii<npElemPres; ii++)
          {
            nn = nodeNums[ii];

            pt[0] = pointsVTK->InsertNextPoint(Mesh->NodePosOrig[nn][0], Mesh->NodePosOrig[nn][1], Mesh->NodePosOrig[nn][2]);

            tetraVTK->GetPointIds()->SetId(ii, pt[0] );

            val    = pres[nodeNumsPres[ii]];

            scaVTK->SetTuple1(pt[0], val);
          }

          uGridVTK->InsertNextCell(tetraVTK->GetCellType(), tetraVTK->GetPointIds());
        }
      }
      else
      {
        for(ii=0; ii<Mesh->nNode_global; ii++)
        {
          pt[0] = pointsVTK->InsertNextPoint(Mesh->NodePosOrig[ii][0], Mesh->NodePosOrig[ii][1], Mesh->NodePosOrig[ii][2]);

          if( midNodeData[ii][0] )
          {
            // pressure at the mid-nodes is computed as the average
            // only for the purpose of plotting
            val = 0.5*pres(midNodeData[ii][1]) + 0.5*pres(midNodeData[ii][2]) ;

            scaVTK->SetTuple1(ii, val);
          }
          else
          {
            val    = pres[ii];

            scaVTK->SetTuple1(ii, val);
          }
        }

        for(ee=0; ee<Mesh->nElem_global; ee++)
        {
          nodeNums = Mesh->elemConn[ee];
          npElemVelo = nodeNums.size();

          if(npElemVelo == 10)
          {
            for(ii=0; ii<npElemVelo; ii++)
              tetra10VTK->GetPointIds()->SetId(tetra10nodemap[ii], nodeNums[ii] );

            uGridVTK->InsertNextCell(tetra10VTK->GetCellType(), tetra10VTK->GetPointIds());
          }
          else if(npElemVelo == 27)
          {
            for(ii=0; ii<npElemPres; ii++)
              hexaVTK->GetPointIds()->SetId(ii, nodeNums[ii] );

            uGridVTK->InsertNextCell(hexaVTK->GetCellType(), hexaVTK->GetPointIds());
          }
        }
      }
    }

    uGridVTK->SetPoints(pointsVTK);
    uGridVTK->GetPointData()->SetScalars(scaVTK);

    //Write the file.

    char VTKfilename[200];

    sprintf(VTKfilename,"%s%s%06d%s", dir_name.c_str(), "-pressure-",fileCount,".vtu");

    writerUGridVTK->SetFileName(VTKfilename);

    writerUGridVTK->SetInputData(uGridVTK);
    writerUGridVTK->Write();

    if(debug) cout << " femINSmixedBase::postProcessPressure " << endl;

    if(lambdaDOF>0)
    {
      for(int bb=0;bb<ImmersedBodyObjects.size();bb++)
        ImmersedBodyObjects[bb]->postProcess(dir_name, fileCount);
    }

    return 0;
}







