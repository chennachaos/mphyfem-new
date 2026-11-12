
#include "headersBasic.h"
#include "util.h"
#include "myConstants.h"

using namespace std;
using namespace Eigen;




bool doubleGreater(double left, double right, bool orequal)
{
  if (fabs(left - right) < DBL_EPSILON) 
    return (orequal);

  return (left > right);
}


bool doubleLess(double left, double right, bool orequal)
{
  if (fabs(left - right) < DBL_EPSILON)
    return (orequal);

  return (left < right);
}



void GenerateCoeffMatrices(int deg, MatrixXd& SL, MatrixXd& SR)
{
    int ii, jj, ind, size = deg+1;
    
    VectorXd  xx(3*deg+2);
    xx.setZero();
        
    double  denom = pow(2.0, deg);

    for(ii=0;ii<=size;ii++)
      xx(deg+ii) = Bin(size,ii)/denom;
        
    ind = xx.rows() - deg - 2;
    
    for(ii=0;ii<size;ii++)
    {
       for(jj=0;jj<size;jj++)
       {
          SL(ii,jj)  =  xx(ind+jj);
          SR(ii,jj)  =  xx(ind+jj+1);
       }
       ind -= 2;
    }
    
    return;
}



void TensorProduct(MatrixXd& A, MatrixXd& B, MatrixXd& C)
{
    int ii, jj, r1, r2, c1, c2;

    r1 = A.rows();
    c1 = A.cols();

    r2 = B.rows();
    c2 = B.cols();

    C.resize(r1*r2, c1*c2);
    for(ii=0;ii<r1;ii++)
    {
      for(jj=0;jj<c1;jj++)
      {
        C.block(r2*ii,c2*jj,r2,c2) = A(ii,jj)*B;
      }
    }

    return;
}



void printMatrix(MatrixXd& AA)
{
    int ii, jj;
    printf("\n\n");
    for(ii=0;ii<AA.rows();ii++)
    {
        for(jj=0;jj<AA.cols();jj++)
           printf("\t%14.8f", AA(ii,jj));
        printf("\n");
    }
    printf("\n\n");

    return;
}



void printMatrix(MatrixXdRM& AA)
{
    int ii, jj;
    printf("\n\n");
    for(ii=0;ii<AA.rows();ii++)
    {
        for(jj=0;jj<AA.cols();jj++)
           printf("\t%14.8f", AA(ii,jj));
        printf("\n");
    }
    printf("\n\n");

    return;
}



void printSparseMatrixToFile(SparseMatrixXd& mat, char* filename)
{
    FILE * pFile;
    pFile = fopen(filename,"w");

    for(int k=0; k<mat.outerSize(); ++k)
    {
      for(SparseMatrixXd::InnerIterator it(mat,k); it; ++it)
      {
        fprintf(pFile, "%9d \t %9d \t %20.16f \n", it.row(), it.col(), it.value());
      }
    }
    fclose(pFile);

    return;
}


void printVector(VectorXd& AA)
{
    printf("\n\n");
    for(int ii=0;ii<AA.rows();ii++)
        printf("\t%6d\t%12.8f\n", ii, AA(ii));
    printf("\n\n");

   return;
}



void printVector(vector<string>&  vec)
{
    printf("\n\n");
    for(int ii=0;ii<vec.size();ii++)
        printf("\t%s ", vec[ii].c_str());
    printf("\n\n");

   return;
}


void printVector(vector<int>&  vec)
{
    printf("\n\n");
    for(int ii=0;ii<vec.size();ii++)
        printf("\t%6d ", vec[ii]);
    printf("\n\n");

   return;
}


void printVector(const  vector<int>&  vec)
{
    printf("\n\n");
    for(int ii=0;ii<vec.size();ii++)
        printf("\t%6d ", vec[ii]);
    printf("\n\n");

   return;
}


void printVector(vector<double>&  vec)
{
    printf("\n\n");
    for(int ii=0;ii<vec.size();ii++)
        printf("\t%12.6f ", vec[ii]);
    printf("\n\n");

   return;
}



void printVector(vector<bool>&  vec)
{
    printf("\n\n");
    for(int ii=0;ii<vec.size();ii++)
        printf("\t%d ", static_cast<int>(vec[ii]));
    printf("\n\n");

   return;
}



void printVector(double* data, int nn)
{
    printf("\n\n");
    for(int ii=0;ii<nn;ii++)
      printf("\t%6d\t%12.8f\n", ii, data[ii]);
    printf("\n\n");

   return;
}



double  HeavisideFunction(double uu, double ee)
{
   double  val=0.0;
   if(uu < -ee)
     return 0.0;
   else if(abs(uu) <= ee)
     return  (0.5 + 0.5*tanh(uu/ee/ee));
     //return  (0.5 + 0.5*uu/ee - sin(PI*uu/ee)/PI);
   else
     return  1.0;
}




void create_vector(double start, double end, double incr, vector<double>& uuu)
{
  int steps = int (((end-start)/incr) + 1);
  uuu.resize(steps);

  uuu[0] = start;
  for(int ii=1;ii<steps;ii++)
    uuu[ii] = uuu[ii-1] + incr;

  return;
}



void map2DPointTo3DPoint(int side, myPoint& ptTemp, double val3)
{
    switch(side)
    {
        case 0:
        case 1:
                ptTemp[2] = ptTemp[1] ;
                ptTemp[1] = ptTemp[0] ;
                ptTemp[0] = val3 ;

        break;

        case 2:
        case 3:

                ptTemp[0] = ptTemp[0] ;
                ptTemp[2] = ptTemp[1] ;
                ptTemp[1] = val3 ;

        break;

        case 4:
        case 5:

                ptTemp[0] = ptTemp[0] ;
                ptTemp[1] = ptTemp[1] ;
                ptTemp[2] = val3 ;

        break;

        default :

            cout << " Invalid 'side' in map2DPointTo3DPoint in myMappings.h " << endl;
        break;
    } //switch(side)
  return;
}





double factorial(unsigned int nn)
{
  if(nn == 0 || nn == 1)
    return 1.0;
  else
  {
    double result=1.0;
    for(unsigned int ii=1;ii<=nn;ii++)
      result *= ii;

    return result;
  }
}


double Bin(unsigned int m, unsigned int n)
{
  if((m == n) || (n == 0))
    return 1;
  else if(n > m)
    return 0;
  else
  {
    double num=1.0;
    int decr = m;
    do
    {
      num = num * decr;
      decr--;
    }while(decr > (m-n));

    return num/factorial(n);
  }
}



double dotProductVecs(double* vec1, double* vec2, int N)
{
   double  val=0.0;
   
   for(int ii=0;ii<N;ii++)
     val += (vec1[ii] * vec2[ii]);

   return val;
}



void  split_by_whitespace(const string& input_string, vector<string>& output_string)
{
  string result;

  size_t  len_s = input_string.length();
  //cout << input_string << endl;
  //cout << "length = " << input_string.length() << endl;
  output_string.clear();
  for(size_t count=0; count<=len_s; ++count)
  {
    //cout << count << '\t' << input_string[count] << endl;
    if( (input_string[count] == ' ') || (count == len_s) )
    {
      output_string.push_back(result);
      result.clear();
    }
    else
    {
      result += input_string[count];
    }
  }
  //cout << " done stripping " << endl;

  return;
}






int  compute_transformations_flat_shell(vector<myPoint>& coordsGlobal, MatrixXd& RotMat)
{
  //
  // ylocal
  // ^
  // |
  // 4------3
  // |      |
  // |      |
  // 1------2--->xlocal
  //
  //

  // base vectors in global coordinate system
  myPoint EX, EY, EZ;
  EX << 1.0, 0.0, 0.0;
  EY << 0.0, 1.0, 0.0;
  EZ << 0.0, 0.0, 1.0;

  // vectors in local coordinate system
  // line 1-2
  myPoint  v21 = coordsGlobal[1] - coordsGlobal[0];
  // line 1-4
  myPoint  v41 = coordsGlobal[3] - coordsGlobal[0];

  // normalise
  v21 = v21/v21.norm();
  v41 = v41/v41.norm();

  myPoint exl = v21;
  myPoint ezl = exl.cross(v41);
  myPoint eyl = ezl.cross(exl);

  // transformation matrix from global to local
  RotMat.resize(3,3);
  RotMat.setZero();
  RotMat(0,0) = exl.dot(EX);    RotMat(0,1) = exl.dot(EY);    RotMat(0,2) = exl.dot(EZ);
  RotMat(1,0) = eyl.dot(EX);    RotMat(1,1) = eyl.dot(EY);    RotMat(1,2) = eyl.dot(EZ);
  RotMat(2,0) = ezl.dot(EX);    RotMat(2,1) = ezl.dot(EY);    RotMat(2,2) = ezl.dot(EZ);

  return 0;
}





