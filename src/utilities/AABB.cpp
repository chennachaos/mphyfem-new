

#include "AABB.h"


namespace myGeom
{

bool AABB::doIntersect(AABB&  bb)
{

#ifdef _DOMAIN2D
  if( (bb.minBB[0] > maxBB[0] ) || ( bb.maxBB[0] < minBB[0] ) ||
      (bb.minBB[1] > maxBB[1] ) || ( bb.maxBB[1] < minBB[1] ) )
  {
    return  false;
  }
  //
#else
  if( ( bb.minBB[0] > maxBB[0] ) || ( bb.maxBB[0] < minBB[0] ) ||
      ( bb.minBB[1] > maxBB[1] ) || ( bb.maxBB[1] < minBB[1] ) ||
      ( bb.minBB[2] > maxBB[2] ) || ( bb.maxBB[2] < minBB[2] )  )
  {
    return  false;
  }
#endif

  return  true;
}


bool AABB::within(myPoint&  pt)
{
#ifdef _DOMAIN2D
  if(pt[0] < minBB[0] || pt[0] > maxBB[0] ||
     pt[1] < minBB[1] || pt[1] > maxBB[1] )
  {
    return false;
  }
#else
  if(pt[0] < minBB[0] || pt[0] > maxBB[0] ||
     pt[1] < minBB[1] || pt[1] > maxBB[1] ||
     pt[2] < minBB[2] || pt[2] > maxBB[2])
  {
    return false;
  }
#endif

  return true;
}


void AABB::getCornerPoints(vector<myPoint>&  pts)
{
#ifdef _DOMAIN2D
  if(pts.size() < 4)  pts.resize(4);

  pts[0][0] = minBB[0];    pts[0][1] = minBB[1];
  pts[1][0] = maxBB[0];    pts[1][1] = minBB[1];
  pts[2][0] = maxBB[0];    pts[2][1] = maxBB[1];
  pts[3][0] = minBB[0];    pts[3][1] = maxBB[1];
#else
  if(pts.size() < 8)  pts.resize(8);

  pts[0][0] = minBB[0];    pts[0][1] = minBB[1];    pts[0][2] = minBB[2];
  pts[1][0] = maxBB[0];    pts[1][1] = minBB[1];    pts[1][2] = minBB[2];
  pts[2][0] = maxBB[0];    pts[2][1] = maxBB[1];    pts[2][2] = minBB[2];
  pts[3][0] = minBB[0];    pts[3][1] = maxBB[1];    pts[3][2] = minBB[2];
  pts[4][0] = minBB[0];    pts[4][1] = minBB[1];    pts[4][2] = maxBB[2];
  pts[5][0] = maxBB[0];    pts[5][1] = minBB[1];    pts[5][2] = maxBB[2];
  pts[6][0] = maxBB[0];    pts[6][1] = maxBB[1];    pts[6][2] = maxBB[2];
  pts[7][0] = minBB[0];    pts[7][1] = maxBB[1];    pts[7][2] = maxBB[2];
#endif

  return;
}


}

