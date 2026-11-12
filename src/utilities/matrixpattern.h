
#ifndef incl_mymapkeys_h
#define incl_mymapkeys_h

#include "myMesh.h"
#include "SolverPetsc.h"
#include "petscksp.h"
#include "petscmat.h"
#include <vector>

using namespace std;


int  prepareMatrixPatternGeneral(string tag, shared_ptr<myMesh>& Mesh, int ndof,
                          vector<bool>& dofs_specified_bool, vector<vector<int> >& globalDOFnumsAll, vector<vector<int> >& forAssyVecAll,
                          int& row_start, int& row_end, int& ntotdofs_local,
                          unique_ptr<SolverPetsc>& solverPetsc);











#endif
