
#ifndef incl_SolverPetsc_h
#define incl_SolverPetsc_h

#include "SolverEigen.h"
#include "petscksp.h"
#include "petscmat.h"
#include <Eigen/Dense>
#include <vector>

using namespace std;
using namespace Eigen;



class SolverPetsc
{
  public:

    Vec  rhsVec, solnVec, reacVec;
    Mat  mtx; // linear system matrix
    KSP  ksp; // linear solver context
    PC   pc; // preconditioner context
    vector<int>  assyForSoln, assyForSolnPres;


    PetscInt nRow, nCol, nnz, dispDOF, presDOF;

    MatInfo info;

    int currentStatus;

    bool  checkIO, FREED;

    PetscReal norm; // norm of solution error

    PetscErrorCode ierr, errpetsc;

    PetscMPIInt size;

    //PetscViewer    viewer_matx, viewer_vect;

    ////////////////////////////
    //
    // member functions
    //
    ///////////////////////////


    SolverPetsc();

    virtual ~SolverPetsc();

    virtual int initialise(int size_local, int size_global, int* diag_nnz, int* offdiag_nnz);

    int setSolverAndParameters();

    virtual bool isChildOfSolverSparse(void) { return false; }

    virtual int zeroMtx();

    virtual int free();

    virtual int printInfo();

    virtual int printMatrix(int dig=8, int dig2=4, bool gfrmt=true, int indent = 0, bool interactive = false);

    virtual double giveMatrixCoefficient(int,int);

    virtual int assembleMatrixAndVector(vector<int>& row, vector<int>& col, MatrixXdRM& Klocal, VectorXd& Flocal);

    virtual int assembleMatrixAndVector(int r1, int c1, vector<int>& row, vector<int>& col, MatrixXdRM& Klocal, VectorXd& Flocal);

    virtual int assembleMatrixAndVector(int r1, int c1, vector<bool>& row, vector<int>& col, MatrixXdRM& Klocal, VectorXd& Flocal);

    virtual int assembleVector(int r1, int c1, vector<int>& row, VectorXd& Flocal);

    virtual int assembleMatrixAndVectorSerial(const vector<int>& forAssyElem, const MatrixXdRM& Klocal, const VectorXd& Flocal);

    virtual int assembleMatrixAndVectorParallel(vector<int>& forAssyElem, vector<int>& dof_map, MatrixXdRM& Klocal, VectorXd& Flocal);

    virtual int assembleMatrixAndVectorMixedFormulation(int r1, int c1, vector<int>& vec1, vector<int>& vec2, MatrixXdRM& Klocal, VectorXd& Flocal);

    virtual int assembleMatrixAndVector2field(int var2_offset, MatrixXdRM& K11, MatrixXdRM& K12, MatrixXdRM& K21, MatrixXdRM& K22, VectorXd& Flocal1, VectorXd& Flocal2, vector<int>& forAssyVar1, vector<int>& forAssyVar2);

    virtual int assembleMatrixAndVector3field(int var2_offset, int var3_offset, MatrixXdRM& K11, MatrixXdRM& K12, MatrixXdRM& K21, MatrixXdRM& K22, MatrixXdRM& K13, MatrixXdRM& K31, MatrixXdRM& K33, VectorXd& Flocal1, VectorXd& Flocal2, VectorXd& Flocal3, vector<int>& forAssyVar1, vector<int>& forAssyVar2, vector<int>& forAssyVar3);

    virtual int assembleMatrixAndVectorCutFEM(int r1, int c1, vector<int>& tempVec, vector<int>& forAssy, MatrixXd& Klocal, VectorXd& Flocal);

    virtual int assembleMatrixAndVectorCutFEM2(int r1, int c1, vector<int>& tempVec, 
                vector<int>& forAssy1, vector<int>& forAssy2, MatrixXd& Klocal, VectorXd& Flocal1, VectorXd& Flocal2);

    virtual int factorise();

    virtual int solve();

    virtual int factoriseAndSolve();

    virtual int solveArclengthSystem(int loadStep, VectorXd& Fext, VectorXd&  Du, double& Dl, double&  Ds, double& dl);

};



#endif
