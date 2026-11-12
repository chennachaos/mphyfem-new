#ifndef incl_DistanceFunction_h
#define incl_DistanceFunction_h


//#include "headersBasic.h"
//#include "util.h"

#include "myConstants.h"
#include <iostream>


using std::cout;
using std::endl;



inline double  HeavisideFunction(double uu, double ee)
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




class DistanceFunction
{
  private:
    double dist;
  
  public:
    DistanceFunction() {}
    
    virtual ~DistanceFunction() {}

    virtual void computePoint(double param, double* coord)
    { cout << "   'computePoint(double param, double* coord)' is not defined for this distance function !\n\n"; return ; }

    virtual void computeNormal(double param, double* normal)
    { cout << "   'computeNormal(double param, double* normal)' is not defined for this distance function !\n\n"; return ; }

    virtual double ComputeDistance(double xx=0.0, double yy=0.0, double zz=0.0)
    { cout << "   'ComputeDistance(double xx=0.0, double yy=0.0, double zz=0.0)' is not defined for this distance function !\n\n"; return -9999.0; }

    virtual double ComputeDistance(myPoint& pt)
    { cout << "   'ComputeDistance(myPoint& pt)' is not defined for this distance function !\n\n"; return -9999.0; }

     virtual  bool checkPointLocation(double xx=0.0, double yy=0.0, double zz=0.0)
    { cout << "   'checkPointLocation(double xx, double yy)' is not defined for this distance function !\n\n"; return -9999.0; }

     virtual  bool checkPointLocation(myPoint& pt)
    { cout << "   'checkPointLocation(myPoint& pt)' is not defined for this distance function !\n\n"; return -9999.0; }
};





class  dEllipse: public DistanceFunction
{
   private:     
     myPoint  center;
     double   radiusX, radiusY;
   
   public:

     dEllipse()
     {
       center(0) = 0.0;
       center(1) = 0.0;
       center(2) = 0.0;
       radiusX   = 1.0;
       radiusY   = 2.0;
     }

     dEllipse(double x1, double y1, double r1, double r2)
     {
       center(0) = x1;
       center(1) = y1;
       center(2) = 0.0;
       radiusX   = r1;
       radiusY   = r2;
     }

     virtual ~dEllipse(){}

     virtual void computePoint(double param, double* coord)
     {
        // param is the sector angle starting from +ve x-axis
        //coord[0] = center(0) + radiusX * cos(2.0*PI*param);
        //coord[1] = center(1) + radiusY * sin(2.0*PI*param);
     }

     void computeNormal(double param, double* normal)
     {
        // param is the sector angle starting from +ve x-axis
        //normal[0] = cos(2.0*PI*param);
        //normal[1] = sin(2.0*PI*param);
     }

     virtual double ComputeDistance(myPoint& pt)
     {
        myPoint  pp = pt - center;

        pp(0) /= radiusX;
        pp(1) /= radiusY;
        
        return  (pp.norm() - 1.0);
     }

     virtual double ComputeDistance(double xx, double yy, double zz=0.0)
     {
        double temp1 = (xx-center(0))/radiusX;
        double temp2 = (yy-center(1))/radiusY;

        return (sqrt(temp1 * temp1 + temp2 * temp2) - 1.0);
     }

     virtual  bool checkPointLocation(double xx, double yy, double zz=0.0)
     {
        return (ComputeDistance(xx, yy) < 0.0);
     }

     virtual  bool checkPointLocation(myPoint& pt)
     {
        myPoint  pp = pt - center;

        pp(0) /= radiusX;
        pp(1) /= radiusY;
        
        return  (pp.norm() < 1.0);
     }

};





class  dStar2D: public DistanceFunction
{
   private:
     myPoint  center;
     double   radius;
     int  narms;

   public:

     dStar2D()
     {
       center(0) = 0.0;
       center(1) = 0.0;
       radius    = 1.0;
       narms     = 6;
     }

     dStar2D(double x1, double y1, double r, int n1)
     {
       center(0) = x1;
       center(1) = y1;
       radius    = r;
       narms     = n1;

       cout << center(0) << '\t' << center(1) << '\t' << radius << '\t' << narms << endl;
     }

     virtual ~dStar2D(){}

     virtual void computePoint(double param, double* coord)
     {
        // param is the sector angle starting from +ve x-axis
        //coord[0] = center(0) + radiusX * cos(2.0*PI*param);
        //coord[1] = center(1) + radiusY * sin(2.0*PI*param);
     }

     void computeNormal(double param, double* normal)
     {
        // param is the sector angle starting from +ve x-axis
        //normal[0] = cos(2.0*PI*param);
        //normal[1] = sin(2.0*PI*param);
     }

     virtual  bool checkPointLocation(double xx, double yy, double zz=0.0)
     {
        return  (ComputeDistance(xx, yy, zz) < 0.0);
     }

     virtual  bool checkPointLocation(myPoint& pt)
     {
        return  (ComputeDistance(pt[0], pt[1], pt[2]) < 0.0);
     }

     virtual double ComputeDistance(myPoint& pt)
     {
        return  ComputeDistance(pt[0], pt[1], pt[2]);
     }

     virtual double ComputeDistance(double xx, double yy, double zz=0.0)
     {
        double temp1 = xx-center(0);
        double temp2 = yy-center(1);

        return  0.5*(sqrt(temp1*temp1+temp2*temp2) - 0.1*cos(narms*atan(temp2/temp1)+2.0) - 0.5);
     }

};







class  dRectangle: public DistanceFunction
{
   private:
     myPoint  pt1, pt2;
   
   public:

     dRectangle()
     {
       pt1(0) = 0.0;
       pt1(1) = 0.0;
       pt2(0) = 1.0;
       pt2(1) = 1.0;
     }

     dRectangle(double x1, double y1, double x2, double y2)
     {
       pt1(0) = x1;
       pt1(1) = y1;
       pt2(0) = x2;
       pt2(1) = y2;
     }

     dRectangle(myPoint& p1, myPoint& p2)
     {
       pt1 = p1;
       pt2 = p2;
     }
     
    virtual ~dRectangle(){}

     bool checkPointLocation(myPoint& pt)
     {
        return ( min(min(pt(0)-pt1(0), pt2(0)-pt(0)), min(pt(1)-pt1(1), pt2(1)-pt(1))) < 0.0);
     }

     virtual double ComputeDistance(myPoint& pt)
     {
       return min(min(pt(0)-pt1(0), pt2(0)-pt(0)), min(pt(1)-pt1(1), pt2(1)-pt(1)));
     }

     bool checkPointLocation(double xx, double yy)
     {
        return ( ComputeDistance(xx, yy) > 0.0 );
     }

     double ComputeDistance(double xx, double yy)
     {
       return min(min(xx-pt1(0), pt2(0)-xx), min(yy-pt1(1), pt2(1)-yy));
     }
};





inline double DistantToLine(point2d& pt1, point2d& pt2, point2d& pt)
{
  point2d p1 = pt1 - pt2;

  p1.normalize();

  return (p1(0)*(pt1(1)-pt(1)) - p1(1)*(pt1(0)-pt(0)));
}





class  dPolygon: public DistanceFunction
{
   private:

     vector<point2d>  pts;

   public:

     dPolygon(){}

     dPolygon(vector<point2d>&   pts1)
     {    pts = pts1;     }

     ~dPolygon(){}

     bool checkPointLocation(point2d& pt)
     {
        return (ComputeDistance(pt) < 0.0);
     }

     virtual double ComputeDistance(point2d& pt)
     {
       //vector<double>  dist(pts.size());

       VectorXd   dist(pts.size());
       int ii, nn=pts.size();

       for(int ii=0;ii<nn-1;ii++)
         dist[ii] = DistantToLine(pts[ii], pts[ii+1], pt);

       dist[nn-1] = DistantToLine(pts[nn-1], pts[0], pt);

       return dist.minCoeff();
     }
};





class  dSchwarz2D: public DistanceFunction
{
   private:
     double  k=1.0, xL=-1000000.0, xR=1000000.0, yL=-1000000, yR=1000000;

   public:

     dSchwarz2D()
     {
       k  = 1.0;
     }

     dSchwarz2D(double k_, double xL_, double xR_, double yL_, double yR_)
     {
       k = k_;
       xL = xL_;
       xR = xR_;
       yL = yL_;
       yR = yR_;
     }

     ~dSchwarz2D(){}

     bool checkPointLocation(double xx, double yy)
     {
        //double temp1 = xx - center(0);
        //double temp2 = yy - center(1);
        
        return false;
     }

     bool checkPointLocation(point3d& pt)
     {
        return false;
     }

     double ComputeDistance(double xx, double yy)
     {
        if( (xx >= xL && xx <= xR) && ( yy >= yL && yy <= yR )  )
          return (cos(k*xx)*sin(k*xx)+sin(k*xx)+cos(k*yy));
        else
          return 1.0;
     }

     double ComputeDistance(point3d& pt)
     {
        return ComputeDistance(pt[0], pt[1]);
     }
};






#endif

