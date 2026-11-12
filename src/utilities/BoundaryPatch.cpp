#include "BoundaryPatch.h"
#include "util.h"
#include "MyTime.h"
#include "TimeFunction.h"
#include <unordered_map>
#include <boost/algorithm/string.hpp>
#include "mpi.h"

extern   std::vector<unique_ptr<TimeFunction> > timeFunction;
extern MyTime               myTime;


BoundaryPatch::BoundaryPatch(string& label_, int tag_, int ndim_)
{
    label = label_;
    // Note that this tag numbering starts from 1 and stored as is from GMSH
    tag   = tag_;
    ndim  = ndim_;
}



BoundaryPatch::~BoundaryPatch()
{
  if(forcedata.is_open())
  {
    forcedata.close();
  }
}




void BoundaryPatch::addElement(vector<int> & elnodeNums)
{
    elemConn.push_back(elnodeNums);

    for(int i=0; i<elnodeNums.size(); ++i)
      nodeNums.push_back(elnodeNums[i]);

    return;
}





void BoundaryPatch::updateNodeNumbers(vector<int>& node_map_get_new)
{
    nElem = elemConn.size();

    findUnique(nodeNums);
    nNode = nodeNums.size();

    int ii, nn;

    for(ii=0; ii<nodeNums.size(); ++ii)
    {
        nn = nodeNums[ii];
        nodeNums[ii] = node_map_get_new[nn];
    }

    for(int ee=0; ee<elemConn.size(); ++ee)
    {
        for(ii=0; ii<elemConn[ee].size(); ++ii)
        {
            nn = elemConn[ee][ii];

            elemConn[ee][ii] = node_map_get_new[nn];
        }
    }

    return;
}





//void BoundaryPatch::processData(vector<vector<int> >& elemConnDomain)
void BoundaryPatch::processData(const vector<int>& elemlist_local, const vector<vector<int> >& elemConnDomain)
{
    // First, finds the volume element connected to the boundary elements
    // Later, finds the side id of the boundary element on the volume element

    nElem = elemConn.size();

    findUnique(nodeNums);
    nNode = nodeNums.size();

    boundelem_domainelem_map.resize(nElem);
    nodeNumsEdgeLocal.resize(nElem);

    int  ind, npElem, count, side, numNodesVolumeElement, numNodesBoundary, target;
    int  domainElemNum=-1;
    bool foundFlag;
    vector<int>  nodePos;

    for(int bel=0; bel<nElem; bel++)
    {
        nodePos.resize(elemConn[bel].size());
        const auto& nodeNumsEdge = elemConn[bel];
        numNodesBoundary = nodeNumsEdge.size();

        //printVector(nodeNumsEdge);
        //cout << "element loop" << endl;

        target = nodeNumsEdge[0];

        foundFlag = false;

        // Loop over all the domain elements and 
        // find the volume element containing the boundary element
        // nodePos contains the position index of nodes of 
        // the boundary element in the volume element node order
        for(int el=0; el<elemlist_local.size(); el++)
        {
          domainElemNum = elemlist_local[el];

          const auto&  nodeNumsVolumeElement = elemConnDomain[domainElemNum];
          //printVector(nodeNumsVolumeElement);

          //auto it = std::find(nodeNumsVolumeElement.begin(), nodeNumsVolumeElement.end(), nodeNumsEdge[0]);
          bool contains = std::any_of(nodeNumsVolumeElement.begin(), nodeNumsVolumeElement.end(), [target](int n) { return n == target; });

          //if (it != nodeNumsVolumeElement.end())
          if(contains)
          {
            count=0;
            /*
            for(int ii=0; ii<nodeNumsEdge.size(); ii++)
            {
              ind = nodeNumsEdge[ii];
              auto it = find(nodeNumsVolumeElement.begin(), nodeNumsVolumeElement.end(), ind);
  
              if (it != nodeNumsVolumeElement.end())
              {
                nodePos[ii] = it - nodeNumsVolumeElement.begin();
                count++;
              }
            }
            */
            //
            for(int val : nodeNumsEdge)
            {
              for(int j=0; j<nodeNumsVolumeElement.size(); j++)
              {
                if(nodeNumsVolumeElement[j] == val)
                {
                  if(count >= nodePos.size())
                  {
                    throw std::runtime_error("Array bounds exceeded in processData: count >= nodePos.size()");
                  }
                  nodePos[count++] = j;
                  break;
                }
              }
            }
            //

            if(count == nodeNumsEdge.size())
            {
              foundFlag = true;
              break;
            }
          }
        } //el

        //if(!foundFlag)
        //{
          //throw std::runtime_error("Boundary element " + std::to_string(bel) + " not found in any domain element");
        //}

        if(foundFlag)
        {
          //printVector(nodePos);
          nodeNumsEdgeLocal[bel] = nodePos;

          numNodesVolumeElement = elemConnDomain[domainElemNum].size();

          vector<int>  nodePosSorted = nodePos;
          std::sort(nodePosSorted.begin(), nodePosSorted.end());

          side = -1;  // Initialize to invalid value

          // Line elements
          // corner nodes are stored first, followed by edge-midpoint nodes
          if( (numNodesVolumeElement == 2) || (numNodesVolumeElement == 3) || (numNodesVolumeElement == 4) )
          {
            if( nodePosSorted[0] == 0 )
            {
              side = 0;
            }
            else 
            {
              side = 1;
            }
          }
          // Triangular elements
          // corner nodes are stored first, followed by edge-midpoint nodes, then face-midpoint nodes, and then volume-midpoint nodes
          else if( (numNodesVolumeElement == 3) || (numNodesVolumeElement == 6) || (numNodesVolumeElement == 10) )
          {
            /*
             xi2
             ^
             |
             2                       2                    2
             |`\                     |`\                  | \
             |  `\                   |  `\                7   6
             |    `\                 5    `4              |     \
             |      `\               |      `\            8  (9)  5
             |        `\             |        `\          |         \
             0----------1--> xi1     0-----3----1         0---3---4---1

              side 0: xi2 = 0, xi1 = [0,1]
              side 2: xi1 = 0, xi2 = [0,1]

              side 0: xi1 = [0,1], xi2 = [0,1]

              NOTE: need to map Gauss point coordinates from [-1,1] in 1D to [0,1] for the triangular domain
            */

            // We keep only the vertices (corner nodes)
            nodePosSorted.resize(2);

            if( nodePosSorted == vector<int>{0, 1} )
            {
              side = 0;
            }
            else if( nodePosSorted == vector<int>{1, 2} )
            {
              side = 1;
            }
            else if( nodePosSorted == vector<int>{0, 2} )
            {
              side = 2;
            }

          }
          // Quadrilateral elements
          else if( (numNodesVolumeElement == 4) || (numNodesVolumeElement == 9) || (numNodesVolumeElement == 16) )
          {
            /*
                   xi2
                    ^
                    |
              3 - - - - - 2            3 - - 6 - - 2        3---9---8---2
              |     |     |            |     |     |        |   |   |   |
              |     |     |            |     |     |       10--15--14---7
              |     +---- | --> xi1    7 - - 8 - - 5        |   |   |   |
              |           |            |     |     |       11--12--13---6
              |           |            |     |     |        |   |   |   |
              0 - - - - - 1            0 - - 4 - - 1        0---4---5---1

              side 0: xi2 = -1, xi1 = [-1,1]
              side 1: xi2 = +1, xi1 = [-1,1]

              side 2: xi1 = +1, xi2 = [-1,1]
              side 3: xi1 = -1, xi2 = [-1,1]
            */
            if( nodePosSorted == vector<int>{0, 1} )
            {
              side = 0;
            }
            else if( nodePosSorted == vector<int>{2, 3} )
            {
              side = 1;
            }
            else if( nodePosSorted == vector<int>{1, 2} )
            {
              side = 2;
            }
            else if( nodePosSorted == vector<int>{0, 3} )
            {
              side = 3;
            }
          }
          // Tetrahedron elements
          else if( (numNodesVolumeElement == 4) || (numNodesVolumeElement == 10) || (numNodesVolumeElement == 20) )
          {
            if(numNodesBoundary < 4)
            {
              throw std::runtime_error("Tetrahedron boundary element has " + std::to_string(numNodesBoundary) + " nodes, expected >= 4");
            }
            /*
                               xi2
                             ,/
                            /
                         2                                     2
                       ,/|`\                                 ,/|`\
                     ,/  |  `\                             ,/  |  `\
                   ,/    '.   `\                         ,6    '.   `5
                 ,/       |     `\                     ,/       8     `\
               ,/         |       `\                 ,/         |       `\
              0-----------'.--------1 --> xi1        0--------4--'.--------1
               `\.         |      ,/                 `\.         |      ,/
                  `\.      |    ,/                      `\.      |    ,9
                     `\.   '. ,/                           `7.   '. ,/
                        `\. |/                                `\. |/
                           `3                                    `3
                              `\.
                                xi3

              side 0: 0-1-2:  xi1 = [0,1], xi2 = [0,1], xi3 = 0
              side 1: 0-3-2:  xi1 = 0,     xi2 = [0,1], xi3 = [0,1]
              side 2: 0-1-3:  xi1 = [0,1], xi2 = 0      xi3 = [0,1]
              side 3: 1-3-2:  xi1 = [0,1], xi2 = [0,1], xi3 = 1.0-xi1-xi2

              NOTE: no need to map Gauss point coordinates from [-1,1] to [0,1] because they are already for the triangular domain for the boundary
            */

            // We keep only the vertices (corner nodes)
            nodePosSorted.resize(3);

            if( nodePosSorted == vector<int>{0, 1, 2} )
            {
              side = 0;
            }
            else if( nodePosSorted == vector<int>{0, 2, 3} )
            {
              side = 1;
            }
            else if( nodePosSorted == vector<int>{0, 1, 3} )
            {
              side = 2;
            }
            else if( nodePosSorted == vector<int>{1, 2, 3} )
            {
              side = 3;
            }
          }
          // Hexahedron elements
          else if( (numNodesVolumeElement == 8) || (numNodesVolumeElement == 27) )
          {
            /*
                    xi2
              3----------2              3----13----2           3----13----2
              |\     ^   |\             |\         |\          |\         |\
              | \    |   | \            | 15       | 14        |15    24  | 14
              |  \   |   |  \           9  \       11 \        9  \ 20    11 \
              |   7------+---6          |   7----19+---6       |   7----19+---6
              |   |  +-- |-- | -> xi1   |   |      |   |       |22 |  26  | 23|
              0---+---\--1   |          0---+-8----1   |       0---+-8----1   |
               \  |    \  \  |           \  17      \  18       \ 17    25 \  18
                \ |     \  \ |           10 |        12|        10 |  21    12|
                 \|     xi3 \|             \|         \|          \|         \|
                  4----------5              4----16----5           4----16----5

              side 0: 0-1-2-3:  xi1 = [-1,1], xi2 = [-1,1], xi3 = -1.0
              side 1: 4-5-6-7:  xi1 = [-1,1], xi2 = [-1,1], xi3 =  1.0

              side 2: 0-1-5-4:  xi1 = [-1,1], xi2 = -1.0,   xi3 = [-1,1]
              side 3: 3-2-6-7:  xi1 = [-1,1], xi2 =  1.0,   xi3 = [-1,1]

              side 4: 1-5-6-2:  xi1 = -1.0,   xi2 = [-1,1], xi3 = [-1,1]
              side 5: 0-4-7-3:  xi1 =  1.0,   xi2 = [-1,1], xi3 = [-1,1]
            */

            if( nodePosSorted == vector<int>{0, 1, 2, 3} )
            {
              side = 0;
            }
            else if( nodePosSorted == vector<int>{4, 5, 6, 7} )
            {
              side = 1;
            }
            else if( nodePosSorted == vector<int>{0, 1, 4, 5} )
            {
              side = 2;
            }
            else if( nodePosSorted == vector<int>{2, 3, 6, 7} )
            {
              side = 3;
            }
            else if( nodePosSorted == vector<int>{1, 2, 5, 6} )
            {
              side = 4;
            }
            else if( nodePosSorted == vector<int>{0, 3, 4, 7} )
            {
              side = 5;
            }
          }

          if(side == -1)
          {
            throw std::runtime_error("Unable to determine boundary element side for volume element type " + std::to_string(numNodesVolumeElement) + " with " + std::to_string(numNodesBoundary) + " boundary nodes");
          }

          boundelem_domainelem_map[bel] = make_tuple(domainElemNum, side);
        } //foundFlag
        else
        {
          boundelem_domainelem_map[bel] = make_tuple(-1, -1);
        }
    } //bel

    return;
}






void  BoundaryPatch::openOutputFile()
{
    int this_mpi_proc;
    MPI_Comm_rank(MPI_COMM_WORLD, &this_mpi_proc);

    if(this_mpi_proc == 0)
    {
      forcedata.open(string("forces-"+label+".dat"), ios::out | ios::trunc );
  
      if(forcedata.fail())
      {
          cout << " Could not open the output file for writing forces " << endl;
          exit(1);
      }
  
      forcedata.setf(ios::fixed);
      forcedata.setf(ios::showpoint);
      forcedata.precision(14);
    }

    return;
}





int  BoundaryPatch::readData(ifstream& infile, string& line)
{
/*
    vector<string>  stringlist;

    // read {
    getline(infile,line);    boost::trim(line);

    while( infile && (line != "}") )
    {
        getline(infile,line);    boost::trim(line);

        cout << line << endl;

        if(line[0] == '}')
        {
            getline(infile,line);
            break;
        }


        if( (line.size() > 1) && !( (line[0] == '!') || (line[0] == '#') || (line[0] == '%') ) )
        {
            boost::algorithm::split(stringlist, line, boost::is_any_of(" "), boost::token_compress_on);
            for(auto& str: stringlist)  boost::trim(str);

            if(stringlist[0] == "type")
            {
                BCType.push_back(stringlist[1]);
            }
            else if(stringlist[0] == "dof")
            {
                cout << stringlist[0] << "\t" << stringlist[1] << endl;

                dof_specified.push_back(getDOFfromString(stringlist[1]));

                //set the default time function
                timeFunctionNums.push_back(-1);
            }
            else if(stringlist[0] == "value")
            {
                //myMathFunction  mathfun;
                //mathfun.initialise(stringlist[1]);

                expressions.push_back(stringlist[1]);
                //valueexpressions.push_back(myMathFunction(stringlist[1]));
            }
            else if(stringlist[0] == "timefunction")
            {
                //timeFunctionNums.push_back(stoi(stringlist[1]));
                // update the time function
                timeFunctionNums[timeFunctionNums.size()-1] = stoi(stringlist[1])-1;
            }
            else if(stringlist[0] == "output")
            {
                outputflag = (stringlist[1] == "on" || stringlist[1] == "yes");
            }
            else
            {
                throw runtime_error("Option not available in BoundaryPatch::readData");
            }
        }
    }
*/

    return 0;
}





/*
void BoundaryPatch::setBoundaryConditions(int ndof, vector<int>& node_map_get_old, vector<myPoint>& node_coords, VectorXd& solnApplied)
{
    int size = BCType.size(), el, i, nn, dof;
    double xc, yc, zc, value, timeFactor;

    //cout << " BCType ... size = " << size  << endl;
    //cout << " nNode           = " << nNode << endl;
    //cout << " ndim            = " << ndim  << endl;
    //cout << " ndof            = " << ndof  << endl;

    for(el=0; el<size; ++el)
    {
        //cout << " BCType[el]    ... = " << BCType[el] << endl;

        if(BCType[el] == "specified")
        {
            myMathFunction  mathfun;
            mathfun.initialise(expressions[el]);

            timeFactor = timeFunction[timeFunctionNums[el]]->getFactor();

            //cout << el << '\t' << timeFunctionNums[el] << '\t' << timeFactor << endl;

            dof = dof_specified[el];
            
            // nodeNums contains new node numbers which are used for the solution
            // node_coords contains coordinates of nodes with numbers before domain decompositions

            for(i=0; i<nNode; ++i)
            {
                nn = node_map_get_old[nodeNums[i]];

                xc = node_coords[nn][0];
                yc = node_coords[nn][1];
                zc = node_coords[nn][2];

                value = mathfun.getValue(xc, yc, zc) * timeFactor;

                //cout << xc << '\t' << yc << '\t' << zc << '\t' << timeFactor << '\t' << value << endl;

                //DirichletBCs.push_back(make_tuple(nn, dof, value));
                solnApplied[nodeNums[i]*ndof+dof] = value;
            }
        }
        else if(BCType[el] == "wall")
        {
            for(i=0; i<nNode; ++i)
            {
              for(dof=0; dof<ndim; ++dof)
              {
                //DirichletBCs.push_back(make_tuple(nodeNums[i], dof, 0.0));
                solnApplied[nodeNums[i]*ndof+dof] = 0.0;
              }
            }
        }
        else if(BCType[el] == "traction")
        {
        }
        else
        {
            throw runtime_error("Patch type not available in BoundaryPatch::processBoundaryConditions");
        }
    }

    return;
}




void BoundaryPatch::setSpecifiedDOFs(int ndof, vector<int>& node_map_get_new, vector<vector<bool> >& NodeType, vector<int>& dofs_specified)
{
    int size = BCType.size(), el, i, nn, dof;

    for(el=0; el<size; ++el)
    {
        //cout << " BCType[el]    ... = " << BCType[el] << endl;
        if(BCType[el] == "specified")
        {
            dof = dof_specified[el];

            for(i=0; i<nNode; ++i)
            {
                //nn = node_map_get_new[nodeNums[i]];
                nn = nodeNums[i];

                NodeType[nn][dof] = true;
                dofs_specified.push_back(nn*ndof+dof);
            }
        }
        else if(BCType[el] == "wall")
        {
            for(i=0; i<nNode; ++i)
            {
              for(dof=0; dof<ndim; ++dof)
              {
                //nn = node_map_get_new[nodeNums[i]];
                nn = nodeNums[i];

                NodeType[nn][dof] = true;
                dofs_specified.push_back(nn*ndof+dof);
              }
            }
        }
        else if(BCType[el] == "traction")
        {
        }
        else
        {
            throw runtime_error("Patch type not available in BoundaryPatch::processBoundaryConditions");
        }
    }

    return;
}
*/



/*
void BoundaryPatch::processBoundaryConditions(vector<myPoint>& node_coords)
{
    int size = BCType.size(), el, i, nn, dof;
    
    cout << " BCType ... size = " << size  << endl;
    cout << " nNode           = " << nNode << endl;
    cout << " ndof            = " << ndof  << endl;

    for(el=0; el<size; ++el)
    {
        if(BCType[el] == "specified")
        {
            cout << " BCType[el]    ... = " << BCType[el] << endl;
            cout << " valuetype[el] ... = " << valuetype[el] << endl;

            dof = dof_specified[el];

            if(valuetype[el] == "constant")
            {

              for(i=0; i<nNode; ++i)
              {
                DirichletBCs.push_back(make_tuple(nodeNums[i], dof, fielddata[el][0]));
              }

            }
            else if(valuetype[el] == "parabolicX")
            {

              double Umagn = fielddata[el][0], x0 = fielddata[el][1], x1 = fielddata[el][2];
              double factor = Umagn * (6.0)/(x1-x0)/(x1-x0), value;

              for(i=0; i<nNode; ++i)
              {
                nn = nodeNums[i];

                value = factor * (node_coords[nn][0]-x0) * (x1-node_coords[nn][0]);
                DirichletBCs.push_back(make_tuple(nn, dof, value));
              }

            }
            else if(valuetype[el] == "parabolicY")
            {

              double Umagn = fielddata[el][0], y0 = fielddata[el][1], y1 = fielddata[el][2], y;
              double factor = Umagn * (6.0)/(y1-y0)/(y1-y0), value;

              cout << " valuetype[el] ... = " << Umagn << '\t' << y0 << '\t' << y1 << '\t' << factor << endl;

              for(i=0; i<nNode; ++i)
              {
                nn = nodeNums[i];
                y = node_coords[nn][1];
                value = factor * (y-y0) * (y1-y);

                //cout << " value ... = " << y << '\t' << value << endl;

                DirichletBCs.push_back(make_tuple(nn, dof, value));
              }

            }
            else if(valuetype[el] == "parabolicZ")
            {

              double Umagn = fielddata[el][0], z0 = fielddata[el][1], z1 = fielddata[el][2];
              double factor = Umagn * (6.0)/(z1-z0)/(z1-z0), value;

              for(i=0; i<nNode; ++i)
              {
                nn = nodeNums[i];

                value = factor * (node_coords[nn][2]-z0) * (z1-node_coords[nn][2]);
                DirichletBCs.push_back(make_tuple(nn, dof, value));
              }
           }
        }
        else if(BCType[el] == "wall")
        {
            for(i=0; i<nNode; ++i)
            {
              for(dof=0; dof<ndof; ++dof)
              {
                DirichletBCs.push_back(make_tuple(nodeNums[i], dof, 0.0));
              }
            }
        }
        else
        {
            throw runtime_error("Patch type not available in BoundaryPatch::processBoundaryConditions");
        }
    }

    return;
}
*/




void BoundaryPatch::printData()
{
    cout << "-----------------------------------" << endl;
    cout << "Patch tag   ... = " << tag  << endl;
    cout << "Patch label ... = " << label << endl;
    cout << "nNode           = " << nNode << endl;
    cout << "nElem           = " << nElem << endl;
    cout << endl;

    cout << " nElem = " << nElem << endl;
    cout << "Elements ..."  << endl;
    for(int ii=0; ii<nElem; ++ii)
      printVector(elemConn[ii]);

    cout << endl;
    cout << endl;

    cout << "Number of nodes = " << nNode << endl;
    cout << "Node numbers "  << endl;
      printVector(nodeNums);


    cout << "Boundary conditions" << endl;
    cout << endl;

    for(int el=0; el<BCType.size(); ++el)
    {
        cout << " BCType[el]        ... = " << BCType[el] << endl;
        cout << " dof_specified[el] ... = " << dof_specified[el] << endl;
        cout << " expressions[el]   ... = " << expressions[el] << endl;
    }

    cout << "-----------------------------------" << endl;
    cout << endl;
    cout << endl;

    return;
}



