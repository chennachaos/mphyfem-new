
#include "matrixpattern.h"
#include "util.h"
#include <chrono>
#include "metis.h"
#include <stdexcept>


using namespace std;


int  prepareMatrixPatternGeneral(string tag, shared_ptr<myMesh>& Mesh, int ndof,
                          vector<bool>& dofs_specified_bool, vector<vector<int> >& globalDOFnumsAll, vector<vector<int> >& forAssyVecAll,
                          int& row_start, int& row_end, int& ntotdofs_local,
                          unique_ptr<SolverPetsc>& solverPetsc)
{
    PetscPrintf(MPI_COMM_WORLD, "\n\n     prepareMatrixPattern()  .... STARTED for %s \n\n", tag.c_str());

    PetscInt  n_mpi_procs, this_mpi_proc;

    MPI_Comm_size(MPI_COMM_WORLD, &n_mpi_procs);
    MPI_Comm_rank(MPI_COMM_WORLD, &this_mpi_proc);

    int  size1, size2, row, col, npElem, ind;
    int  r, c, r1, c1, count=0, count1=0, count2=0, ii, jj, ee, dd, ind1, ind2, nsize;
    int  val1, val2, nnz, nnz_max_row, n1, n2, kk, e1, e2, ll, aa, bb, nn, dof;
    int  side, start1, start2, nr1, nr2, count_diag, count_offdiag, tempInt;


    PetscErrorCode  errpetsc;
    PetscInt  *colTemp;
    PetscScalar  *arrayTemp;
    double  tstart, tend;

    int  ntotdofs_global = ndof*Mesh->nNode_global;


    ntotdofs_local = ntotdofs_global;
    row_start      =  0;
    row_end        = ntotdofs_global-1;

    if(n_mpi_procs > 1)
    {
      // compute first and last row indices of the rows owned by the local processor

      // if node_start = 9 and node_end = 21, with ndof = 3
      // row_start = 3*9 = 27
      // row_end   = 3*(21+1) - 1 = 65

      row_start = ndof*Mesh->node_start;
      row_end   = ndof*(Mesh->node_end+1) - 1;

      ntotdofs_local = row_end - row_start + 1;

      cout << "ntotdofs_local = " << ntotdofs_local << '\t' << ntotdofs_global << '\t' << this_mpi_proc << endl;

      cout << "row_start  = " << row_start  << '\t' << row_end     << '\t' << this_mpi_proc << endl;

      // check if the sum of local problem sizes is equal to that of global problem size
      ind=0;
      errpetsc = MPI_Allreduce(&ntotdofs_local, &ind, 1, MPI_INT, MPI_SUM, MPI_COMM_WORLD);

      if(ind != ntotdofs_global)
      {
        cerr << "Sum of local problem sizes is not equal to global size" << endl;
        cout << this_mpi_proc << '\t' << "ind = " << ind << '\t' << ntotdofs_global << endl;
      }
    }

    PetscPrintf(MPI_COMM_WORLD, "\n\n Element DOF values initialised \n\n");
    errpetsc = MPI_Barrier(MPI_COMM_WORLD);



    vector<int> nodeNums, globalDOFnums, vecTemp, forAssyVec;

    globalDOFnumsAll.resize(Mesh->nElem_local);
    forAssyVecAll.resize(Mesh->nElem_local);


    for(int le=0; le<Mesh->getNumElemLocal(); ++le)
    {
        ee = Mesh->elemlist_local[le];

        nodeNums = Mesh->elemConn[ee];
        npElem = nodeNums.size();

        //printVector(nodeNums);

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

        globalDOFnumsAll[le] = globalDOFnums;

        for(ii=0; ii<globalDOFnums.size(); ii++)
        {
          r = globalDOFnums[ii];

          if( dofs_specified_bool[r] )
            r = -1;

          forAssyVec[ii] = r;
        }
        forAssyVecAll[le] = forAssyVec;
    }
    errpetsc = MPI_Barrier(MPI_COMM_WORLD);
    PetscPrintf(MPI_COMM_WORLD, "\n\n Prepared forAssyVec arrays \n\n");

    PetscPrintf(MPI_COMM_WORLD, "\n Preparing matrix pattern now \n\n");


    vector<vector<int> > forAssyMat;
    vector<int>::iterator it;

    forAssyMat.resize(ntotdofs_global);
    for(ii=row_start; ii<=row_end; ii++)
      forAssyMat[ii].reserve(500);

    for(int le=0; le<Mesh->nElem_local; ++le)
    {
        int ee = Mesh->elemlist_local[le];

        forAssyVec = forAssyVecAll[le];
        nsize = forAssyVec.size();

        for(ii=0;ii<nsize;ii++)
        {
            r = forAssyVec[ii];

            if(r != -1)
            {
              if(r >= row_start && r <= row_end)
              {
                for(jj=0;jj<nsize;jj++)
                {
                  if(forAssyVec[jj] != -1)
                  {
                    forAssyMat[r].push_back(forAssyVec[jj]);
                  }
                }
              }
            }
        }
    }

    for(ii=0; ii<ntotdofs_global; ii++)
    {
      if(ii >= row_start && ii <= row_end)
      {
        forAssyMat[ii].push_back(ii);
      }
    }

    PetscPrintf(MPI_COMM_WORLD, "\n\n Preparing matrix pattern DONE \n\n");
    errpetsc = MPI_Barrier(MPI_COMM_WORLD);


    PetscInt  *diag_nnz, *offdiag_nnz;

    errpetsc  = PetscMalloc1(ntotdofs_local,  &diag_nnz);CHKERRQ(errpetsc);
    errpetsc  = PetscMalloc1(ntotdofs_local,  &offdiag_nnz);CHKERRQ(errpetsc);


    kk = 0;
    nnz_max_row = 0;
    for(ii=row_start; ii<=row_end; ii++)
    {
      findUnique(forAssyMat[ii]);
      size1 = forAssyMat[ii].size();

      nnz_max_row = max(nnz_max_row, size1);

      count_diag=0, count_offdiag=0;
      for(it=forAssyMat[ii].begin(); it!=forAssyMat[ii].end(); ++it)
      {
        tempInt = *it;

        if(tempInt >= row_start && tempInt <= row_end)
          count_diag++;
        else
          count_offdiag++;
      }

      //cout << " count_diag ..." << ii << '\t' << count_diag << '\t' << count_offdiag << endl;

      diag_nnz[kk]    = count_diag;
      offdiag_nnz[kk] = count_offdiag;
      kk++;
    }

    errpetsc = MPI_Barrier(MPI_COMM_WORLD);
    PetscPrintf(MPI_COMM_WORLD, "\n\n Initialising petsc solver \n\n");

    // Initialize the petsc solver
    solverPetsc->initialise(ntotdofs_local, ntotdofs_global, diag_nnz, offdiag_nnz);
    errpetsc = MPI_Barrier(MPI_COMM_WORLD);

    //Create parallel matrix, specifying only its global dimensions.
    //When using MatCreate(), the matrix format can be specified at
    //runtime. Also, the parallel partitioning of the matrix is
    //determined by Petsc at runtime.
    //Performance tuning note: For problems of substantial size,
    //preallocation of matrix memory is crucial for attaining good
    //performance. See the matrix chapter of the users manual for details.

    PetscPrintf(MPI_COMM_WORLD, " Initialise the Matrix pattern \n", errpetsc);


    PetscScalar  Klocal[nnz_max_row];
    PetscInt  rows[1];
    size1 = 1;
    for(ii=row_start; ii<=row_end; ii++)
    {
      rows[0] = ii;

      vecTemp = forAssyMat[ii];
      size2 = vecTemp.size();

      errpetsc = MatSetValues(solverPetsc->mtx, size1, rows, size2, &vecTemp[0], Klocal, INSERT_VALUES);
    }

    errpetsc = MPI_Barrier(MPI_COMM_WORLD);


    solverPetsc->currentStatus = PATTERN_OK;

    errpetsc  = PetscFree(diag_nnz);   CHKERRQ(errpetsc);
    errpetsc  = PetscFree(offdiag_nnz);   CHKERRQ(errpetsc);

    PetscPrintf(MPI_COMM_WORLD, " prepareMatrixPattern()  .... FINISHED for %s. Took %f  milliseconds \n", tag.c_str(), (tend-tstart)*1000);

    return 0;
}







