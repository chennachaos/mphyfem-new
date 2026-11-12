#include "element_routines.h"
#include <string>
#include <vector>
#include "util.h"
#include "BasisFunctionsLagrange.h"
#include "QuadratureUtil.h"


using namespace std;



int calculate_stiffness_residual_beam_2D_2noded(const vector<double>& elem_props,
                                                const vector<int>& nodeNums,
                                                const vector<myPoint>& node_coords,
                                                const TimeIntegrationSchemeData& tisdata,
                                                const VectorXd& disp,
                                                const VectorXd& dispCur,
                                                const VectorXd& velo,
                                                const VectorXd& veloCur,
                                                const VectorXd& acce,
                                                const VectorXd& acceCur,
                                                MatrixXdRM& Klocal,
                                                VectorXd& Flocal)
{
    int  ii, jj, gp, kk, ll, TI, TIp1, TIp2, count, TJ, TJp1, TJp2, ind1, ind2;

    double  sth0, cth0, uxn[2], uzn[2], btn[2], b[2], x0[2], y0[2], x1[2], y1[2], xx[2];

    double  ux, uz, bt, sbt, cbt, dux, duz, dbt, detJ, aa, h;
    double  K, SF, NF, BM, dvol;
    double  fact, fact1, fact2, fact3, fact4, EAdv, GAdv, EIdv;
    double  u1, u2, w1, w2, ddu[2], ddw[2], dx, dy, Nf[2];

    int  npElem = nodeNums.size();
    int  ndof = 3;
    int  nsize = npElem * ndof;

    vector<double>  N(npElem), dN_dx(npElem);

    VectorXd  res(3), accC(6), velC(6), dispC(6);
    MatrixXd  Mlocal(6,6), Bi(3,6), Bj(3,3), D(3,3), RotMat(6,6), RotMatTrans(6,6);
    D.setZero();
    Bi.setZero();
    Bj.setZero();

    double rho = elem_props[0];    // density
    double   E = elem_props[1];    // Young's modulus
    double  nu = elem_props[2];    // Poisson's ratio
    double  width = elem_props[3]; // Width (in Z direction)
    double  thickness = elem_props[4];

    double  A = width * thickness;      // Area
    double  I = width*thickness*thickness*thickness/12.0; // area moment of inertia

    double  G = E/2.0/(1.0+nu); // Shear modulus
    double  kappa  = 5.0/6.0;   // shear correction factor

    double  EA = E*A;
    double  GA = G*A*kappa;
    double  EI = E*I;


    double am   = tisdata.alpha_m;
    double af   = tisdata.alpha_f;
    double acceFact1 = tisdata.acceFact;
    double acceFact2 = acceFact1;

    vector<double>  gausspoints, gaussweights;

    int  nGP = 1;
    getGaussPoints1D(nGP, gausspoints, gaussweights);


    //  rotate nodal displacements and compute nodal positions on element axis

    x0[0] = node_coords[nodeNums[0]][0];
    y0[0] = node_coords[nodeNums[0]][1];
    x0[1] = node_coords[nodeNums[1]][0];
    y0[1] = node_coords[nodeNums[1]][1];

    for(ii=0;ii<npElem;ii++)
    {
      ind1 = ndof*ii;
      ind2 = nodeNums[ii]*ndof;

      for(kk=0;kk<ndof;kk++)
      {
        dispC(ind1+kk)  =  dispCur[ind2+kk];
        velC(ind1+kk)   =  veloCur[ind2+kk];
        accC(ind1+kk)   =  acceCur[ind2+kk];
      }
    }

    x1[0] = x0[0];
    y1[0] = y0[0];
    x1[1] = x0[1];
    y1[1] = y0[1];

    // compute the orientation of the element

    dx = x1[1] - x1[0];
    dy = y1[1] - y1[0];

    h  = sqrt(dx*dx+dy*dy);
    sth0  = dy/h;
    cth0  = dx/h;
    xx[0] = 0.0;
    xx[1] = h;
    
    RotMat.setZero();
    RotMat(0,0) = cth0; RotMat(0,1) = -sth0;
    RotMat(1,0) = sth0; RotMat(1,1) =  cth0;
    RotMat(2,2) = 1.0;

    RotMat(3,3) = cth0; RotMat(3,4) = -sth0;
    RotMat(4,3) = sth0; RotMat(4,4) =  cth0;
    RotMat(5,5) = 1.0;
    
    RotMatTrans = RotMat.transpose();
    
    dispC = RotMatTrans*dispC;
    accC  = RotMatTrans*accC;
    velC  = RotMatTrans*velC;

    uxn[0] = dispC(0);
    uzn[0] = dispC(1);
    btn[0] = dispC(2);
    uxn[1] = dispC(3);
    uzn[1] = dispC(4);
    btn[1] = dispC(5);


    if( (Klocal.rows() != nsize) || (Klocal.cols() != nsize) )
    {
      Klocal.resize(nsize, nsize);
      Flocal.resize(nsize);
    }
    Klocal.setZero();
    Flocal.setZero();

    //loop over Gauss points (length)
    for(gp=0; gp<nGP; gp++)
    {
      //compute shape functions

      LagrangeBasisFunsLine1D(npElem, gausspoints[gp], xx, &N[0], &dN_dx[0], detJ);

      //compute ux, uz, beta in current Gauss point

      ux = uz = bt = dux = duz = dbt = 0.0;
      for(ii=0;ii<npElem;ii++)
      {
        ux  += uxn[ii] * N[ii];
        uz  += uzn[ii] * N[ii];
        bt  += btn[ii] * N[ii];
        dux += uxn[ii] * dN_dx[ii];
        duz += uzn[ii] * dN_dx[ii];
        dbt += btn[ii] * dN_dx[ii];
      }

      sbt = sin(bt);
      cbt = cos(bt);

      //compute average normal strain, shear strain and curvature

      fact = (1.0+dux)*cbt - duz*sbt;

      E = dux + 0.5*(dux*dux + duz*duz);
      G = (1.0+dux)*sbt + duz*cbt;
      K = dbt * fact;

      //compute material response (elastic)

        NF = EA * E;// normal force
        SF = GA * G;// shear force
        BM = EI * K;// bending moment

        //multiply with volume element

        dvol  = gaussweights[gp] * detJ;
        fact1 = dvol * af;
        NF    = NF * dvol;
        SF    = SF * dvol;
        BM    = BM * dvol;
        EAdv  = EA * fact1;
        GAdv  = GA * fact1;
        EIdv  = EI * fact1;

        fact1 = (+ SF * cbt - BM * dbt * sbt) * af;
        fact2 = (- SF * sbt - BM * dbt * cbt) * af;
        
        D(0,0) = EAdv;
        D(1,1) = GAdv;
        D(2,2) = EIdv;

        for(ii=0;ii<npElem;ii++)
        {
          TI   =  3*ii;
          TIp1 =  TI+1;
          TIp2 =  TI+2;

          Bi(0,TI)   = (1.0+dux) * dN_dx[ii];
          Bi(0,TIp1) = duz * dN_dx[ii];
          Bi(0,TIp2) = 0.0;

          Bi(1,TI)   = sbt * dN_dx[ii];
          Bi(1,TIp1) = cbt * dN_dx[ii];
          Bi(1,TIp2) = fact * N[ii];

          Bi(2,TI)   = dbt*cbt * dN_dx[ii];
          Bi(2,TIp1) = - dbt*sbt * dN_dx[ii];
          Bi(2,TIp2) = fact * dN_dx[ii] - G*dbt * N[ii];
        }

        //printMatrix(Bi);	printf("\n\n\n");
        //printMatrix(D);	printf("\n\n\n");

        res(0) = NF;
        res(1) = SF;
        res(2) = BM;

        Klocal += (Bi.transpose()*(D*Bi));
        Flocal -= (Bi.transpose()*res);

        //printMatrix(Klocal);	printf("\n\n\n");

        //compute geometrical part of stiffness matrix

        for(ii=0;ii<npElem;ii++)
        {
          TI   =  3*ii;
          TIp1 =  TI+1;
          TIp2 =  TI+2;

          for(jj=0;jj<npElem;jj++)
          {
            TJ   = 3*jj;
            TJp1 = TJ+1;
            TJp2 = TJ+2;

            Klocal(TI,TJ)     += ( dN_dx[ii]*NF*dN_dx[jj] * af);
            Klocal(TIp1,TJp1) += ( dN_dx[ii]*NF*dN_dx[jj] * af);

            fact3 =  dN_dx[ii]*BM*cbt*dN_dx[jj] * af;
            fact4 = -dN_dx[ii]*BM*sbt*dN_dx[jj] * af;

            Klocal(TI,TJp2)   += (fact3 + dN_dx[ii]*fact1*N[jj] );
            Klocal(TIp1,TJp2) += (fact4 + dN_dx[ii]*fact2*N[jj] );
            Klocal(TIp2,TJ)   += (fact3 + N[ii]*fact1*dN_dx[jj] );
            Klocal(TIp2,TJp1) += (fact4 + N[ii]*fact2*dN_dx[jj] );

            Klocal(TIp2,TJp2) += (N[ii]*(-SF*G-BM*dbt*fact)*N[jj] - dN_dx[ii]*BM*G*N[jj] - N[ii]*BM*G*dN_dx[jj]) * af;
          }//for(jj
        }//for(ii
    }//for(gp

    //printMatrix(Klocal); printf("\n\n");
    //printVector(Flocal); printf("\n\n");

    //body forces
    // TODO

    //inertia
    fact1 = rho*A*h/6.0;
    fact2 = rho*I*h/6.0;

    fact3 = 2.0*fact1;
    fact4 = 2.0*fact2;
    
    Mlocal.setZero();
    Mlocal(0,0) = fact3;    Mlocal(0,3) = fact1;
    Mlocal(1,1) = fact3;    Mlocal(1,4) = fact1;
    Mlocal(2,2) = fact4;    Mlocal(2,5) = fact2;
    Mlocal(3,0) = fact1;    Mlocal(3,3) = fact3;
    Mlocal(4,1) = fact1;    Mlocal(4,4) = fact3;
    Mlocal(5,2) = fact2;    Mlocal(5,5) = fact4;

    Klocal += (acceFact1*Mlocal);
    Flocal -= (Mlocal*accC);

    Klocal = (RotMat*Klocal)*RotMatTrans;
    Flocal = RotMat*Flocal;

    //printMatrix(Klocal); printf("\n\n");
    //printVector(Flocal); printf("\n\n");

    return 0;
}



int calculate_residual_beam_2D_2noded(const vector<double>& elem_props,
                                      const vector<int>& nodeNums,
                                      const vector<myPoint>& node_coords,
                                      const TimeIntegrationSchemeData& tisdata,
                                      const VectorXd& dispPrev,
                                      const VectorXd& veloPrev,
                                      const VectorXd& accePrev,
                                      VectorXd& Flocal)
{
    int  ii, jj, gp, kk, ll, TI, TIp1, TIp2, count, TJ, TJp1, TJp2, ind1, ind2;

    double  sth0, cth0, uxn[2], uzn[2], btn[2], b[2], x0[2], y0[2], x1[2], y1[2], xx[2];

    double  ux, uz, bt, sbt, cbt, dux, duz, dbt, detJ, aa, h;
    double  K, SF, NF, BM, dvol;
    double  fact, fact1, EAdv, GAdv, EIdv;
    double  u1, u2, w1, w2, ddu[2], ddw[2], dx, dy, Nf[2];

    int  npElem = nodeNums.size();
    int  ndof = 3;
    int  nsize = npElem * ndof;

    vector<double>  N(npElem), dN_dx(npElem);

    VectorXd  res(3), acceP(6), veloP(6), dispP(6);
    MatrixXd  Bi(3,6), RotMat(6,6), RotMatTrans(6,6);
    Bi.setZero();

    double rho = elem_props[0];    // density
    double   E = elem_props[1];    // Young's modulus
    double  nu = elem_props[2];    // Poisson's ratio
    double  width = elem_props[3]; // Width (in Z direction)
    double  thickness = elem_props[4];

    double  A = width * thickness;      // Area
    double  I = width*thickness*thickness*thickness/12.0; // area moment of inertia

    double  G = E/2.0/(1.0+nu); // Shear modulus
    double  kappa  = 5.0/6.0;   // shear correction factor

    double  EA = E*A;
    double  GA = G*A*kappa;
    double  EI = E*I;


    vector<double>  gausspoints, gaussweights;

    int  nGP = 1;
    getGaussPoints1D(nGP, gausspoints, gaussweights);


    //  rotate nodal displacements and compute nodal positions on element axis
    x0[0] = node_coords[nodeNums[0]][0];
    y0[0] = node_coords[nodeNums[0]][1];
    x0[1] = node_coords[nodeNums[1]][0];
    y0[1] = node_coords[nodeNums[1]][1];

    for(ii=0;ii<npElem;ii++)
    {
      ind1 = ndof*ii;
      ind2 = nodeNums[ii]*ndof;

      for(kk=0;kk<ndof;kk++)
      {
        dispP(ind1+kk)  =  dispPrev[ind2+kk];
        veloP(ind1+kk)  =  veloPrev[ind2+kk];
        acceP(ind1+kk)  =  accePrev[ind2+kk];
      }
    }

    x1[0] = x0[0];
    y1[0] = y0[0];
    x1[1] = x0[1];
    y1[1] = y0[1];

    // compute the orientation of the element

    dx = x1[1] - x1[0];
    dy = y1[1] - y1[0];

    h  = sqrt(dx*dx+dy*dy);
    sth0  = dy/h;
    cth0  = dx/h;
    xx[0] = 0.0;
    xx[1] = h;
    
    RotMat.setZero();
    RotMat(0,0) = cth0; RotMat(0,1) = -sth0;
    RotMat(1,0) = sth0; RotMat(1,1) =  cth0;
    RotMat(2,2) = 1.0;

    RotMat(3,3) = cth0; RotMat(3,4) = -sth0;
    RotMat(4,3) = sth0; RotMat(4,4) =  cth0;
    RotMat(5,5) = 1.0;
    
    RotMatTrans = RotMat.transpose();
    
    dispP = RotMatTrans*dispP;
    acceP = RotMatTrans*acceP;
    veloP = RotMatTrans*veloP;

    uxn[0] = dispP(0);
    uzn[0] = dispP(1);
    btn[0] = dispP(2);
    uxn[1] = dispP(3);
    uzn[1] = dispP(4);
    btn[1] = dispP(5);


    if( Flocal.rows() != nsize )      Flocal.resize(nsize);
    Flocal.setZero();

    //loop over Gauss points (length)
    for(gp=0; gp<nGP; gp++)
    {
      //compute shape functions
      LagrangeBasisFunsLine1D(npElem, gausspoints[gp], xx, &N[0], &dN_dx[0], detJ);

      //compute ux, uz, beta in current Gauss point
      ux = uz = bt = dux = duz = dbt = 0.0;
      for(ii=0;ii<npElem;ii++)
      {
        ux  += uxn[ii] * N[ii];
        uz  += uzn[ii] * N[ii];
        bt  += btn[ii] * N[ii];
        dux += uxn[ii] * dN_dx[ii];
        duz += uzn[ii] * dN_dx[ii];
        dbt += btn[ii] * dN_dx[ii];
      }

      sbt = sin(bt);
      cbt = cos(bt);

      //compute average normal strain, shear strain and curvature
      fact = (1.0+dux)*cbt - duz*sbt;

      E = dux + 0.5*(dux*dux + duz*duz);
      G = (1.0+dux)*sbt + duz*cbt;
      K = dbt * fact;

      //compute material response (elastic)

        NF = EA * E;// normal force
        SF = GA * G;// shear force
        BM = EI * K;// bending moment

        //multiply with volume element

        dvol  = gaussweights[gp] * detJ;
        fact1 = dvol;
        NF    = NF * dvol;
        SF    = SF * dvol;
        BM    = BM * dvol;
        EAdv  = EA * fact1;
        GAdv  = GA * fact1;
        EIdv  = EI * fact1;

        for(ii=0;ii<npElem;ii++)
        {
          TI   =  3*ii;
          TIp1 =  TI+1;
          TIp2 =  TI+2;

          Bi(0,TI)   = (1.0+dux) * dN_dx[ii];
          Bi(0,TIp1) = duz * dN_dx[ii];
          Bi(0,TIp2) = 0.0;

          Bi(1,TI)   = sbt * dN_dx[ii];
          Bi(1,TIp1) = cbt * dN_dx[ii];
          Bi(1,TIp2) = fact * N[ii];

          Bi(2,TI)   = dbt*cbt * dN_dx[ii];
          Bi(2,TIp1) = - dbt*sbt * dN_dx[ii];
          Bi(2,TIp2) = fact * dN_dx[ii] - G*dbt * N[ii];
        }

        //printMatrix(Bi);	printf("\n\n\n");
        //printMatrix(D);	printf("\n\n\n");

        res(0) = NF;
        res(1) = SF;
        res(2) = BM;

        Flocal -= (Bi.transpose()*res);
    }//for(gp

    //printVector(Flocal); printf("\n\n");

    //body forces
    // TODO

    Flocal = RotMat*Flocal;

    //printVector(Flocal); printf("\n\n");

    return 0;
}





int calculate_massmatrix_beam_2D_2noded(const vector<double>& elem_props,
                                        const vector<int>& nodeNums,
                                        const vector<myPoint>& node_coords,
                                        const bool lumped_flag,
                                        MatrixXdRM& Mlocal)
{
    int  ii, jj, gp, kk, ll, TI, TIp1, TIp2, count, TJ, TJp1, TJp2, ind1, ind2;

    double  sth0, cth0, uxn[2], uzn[2], btn[2], b[2], x0[2], y0[2], x1[2], y1[2], xx[2];

    double  ux, uz, bt, sbt, cbt, dux, duz, dbt, detJ, aa, h;
    double  K, SF, NF, BM, dvol;
    double  fact, fact1, fact2, fact3, fact4, EAdv, GAdv, EIdv;
    double  u1, u2, w1, w2, ddu[2], ddw[2], dx, dy, Nf[2];

    int  npElem = nodeNums.size();
    int  ndof = 3;
    int  nsize = npElem * ndof;

    vector<double>  N(npElem), dN_dx(npElem);

    VectorXd  res(3), accC(6), velC(6), dispC(6);
    MatrixXd  RotMat(6,6), RotMatTrans(6,6);

    double rho = elem_props[0];
    double   E = elem_props[1];
    double  nu = elem_props[2];
    double  width = elem_props[3];      // Width (in Z direction)
    double  thickness = elem_props[4];  // Thickness

    double  A = width * thickness;      // Area
    double  I = width*thickness*thickness*thickness/12.0; // area moment of inertia

    double  G = E/2.0/(1.0+nu); // Shear modulus
    double  kappa  = 5.0/6.0;   // shear correction factor

    double  EA = E*A;
    double  GA = G*A*kappa;
    double  EI = E*I;

    //  rotate nodal displacements and compute nodal positions on element axis
    x0[0] = node_coords[nodeNums[0]][0];
    y0[0] = node_coords[nodeNums[0]][1];
    x0[1] = node_coords[nodeNums[1]][0];
    y0[1] = node_coords[nodeNums[1]][1];

    x1[0] = x0[0];
    y1[0] = y0[0];
    x1[1] = x0[1];
    y1[1] = y0[1];

    // compute the orientation of the element

    dx = x1[1] - x1[0];
    dy = y1[1] - y1[0];

    h  = sqrt(dx*dx+dy*dy);
    sth0  = dy/h;
    cth0  = dx/h;
    xx[0] = 0.0;
    xx[1] = h;
    
    RotMat.setZero();
    RotMat(0,0) = cth0; RotMat(0,1) = -sth0;
    RotMat(1,0) = sth0; RotMat(1,1) =  cth0;
    RotMat(2,2) = 1.0;

    RotMat(3,3) = cth0; RotMat(3,4) = -sth0;
    RotMat(4,3) = sth0; RotMat(4,4) =  cth0;
    RotMat(5,5) = 1.0;
    
    RotMatTrans = RotMat.transpose();

    if( (Mlocal.rows() != nsize) || (Mlocal.cols() != nsize) )
    {
      Mlocal.resize(nsize, nsize);
    }
    Mlocal.setZero();

    //printMatrix(Mlocal); printf("\n\n");

    //inertia
    fact1 = rho*A*h/6.0;
    fact2 = rho*I*h/6.0;

    fact3 = 2.0*fact1;
    fact4 = 2.0*fact2;
    
    Mlocal.setZero();
    if(lumped_flag)
    {
      Mlocal(0,0) = fact1 + fact3;
      Mlocal(1,1) = fact1 + fact3;
      Mlocal(2,2) = fact2 + fact4;
      Mlocal(3,3) = fact1 + fact3;
      Mlocal(4,4) = fact1 + fact3;
      Mlocal(5,5) = fact2 + fact4;
    }
    else
    {
      Mlocal(0,0) = fact3;    Mlocal(0,3) = fact1;
      Mlocal(1,1) = fact3;    Mlocal(1,4) = fact1;
      Mlocal(2,2) = fact4;    Mlocal(2,5) = fact2;
      Mlocal(3,0) = fact1;    Mlocal(3,3) = fact3;
      Mlocal(4,1) = fact1;    Mlocal(4,4) = fact3;
      Mlocal(5,2) = fact2;    Mlocal(5,5) = fact4;
    }

    Mlocal = (RotMat*Mlocal)*RotMatTrans;

    //printMatrix(Mlocal); printf("\n\n");

    return 0;
}



