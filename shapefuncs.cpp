#include "shapefuncs.h"
///////////////////////////LAGRAINGIAN SHAPE FUNCTION USED FOR DISCRETIZATION///////////////////////////////////////////
shapes shapeFunction(int elemType, int elemOrder, Eigen::MatrixXd gaussPoints)
{  //% elemType: 0=quad, 1=tri, 2=line
   // elemOrder - Linear= 1, Quadratic = 2
   //% [N,Nxi,Neta] = shapeFunctions(elemType, elemOrder, gaussPoints)
   //%

   shapes result;
   VectorXd xi(gaussPoints.col(0).size());
   xi = gaussPoints.col(0);

   VectorXd eta(gaussPoints.col(1).size());
   eta = gaussPoints.col(1);

   if (elemType == 2 && elemOrder == 0)
   {
      MatrixXd N(xi.size(), xi.size());
      N.setOnes(xi.size(), xi.size());
      MatrixXd Nxi(xi.size(), xi.size());
      Nxi.setZero(xi.size(), xi.size());
      MatrixXd Neta;
      shapes result = {N, Nxi, Neta};
      return result;
   }
   else if (elemType == 2 && elemOrder == 1)
   {

      MatrixXd N(xi.size(), 2);

      N.col(0) = (VectorXd::Ones(xi.size()) - xi) / 2;
      N.col(1) = (VectorXd::Ones(xi.size()) + xi) / 2;
      RowVectorXd vect(2);
      vect << 0.5, 0.5;
      MatrixXd Nxi(xi.size(), 2);
      Nxi = vect.replicate(xi.size(), 1);
      MatrixXd Neta;
      shapes result = {N, Nxi, Neta};
      return result;
   }
   else if (elemType == 2 && elemOrder == 2)
   {
      //     %
      //   %  1---2---3
      // %
      MatrixXd N(xi.size(), 3);
      N.col(0) = xi.array() * (xi.array() - (VectorXd::Ones(xi.size())).array()) / 2;
      N.col(1) = (1 - xi.array() * xi.array());
      N.col(2) = xi.array() * (xi.array() + VectorXd::Ones(xi.size()).array()) / 2;
      MatrixXd Nxi(xi.size(), 3);
      Nxi.col(0) = xi - 0.5 * VectorXd::Ones(xi.size());
      Nxi.col(1) = -2 * xi;
      Nxi.col(2) = xi + 0.5 * VectorXd::Ones(xi.size());
      MatrixXd Neta;
      shapes result = {N, Nxi, Neta};
      return result;
   }
   else if (elemType == 0 && elemOrder == 1)
   {
      //  %
      //% 4---3
      // % |   |
      //  % 1---2
      //  %
      MatrixXd N(xi.size(), 4);
      N.col(0) = ((VectorXd::Ones(xi.size())).array() - xi.array()) * (1 - eta.array()) / 4;
      N.col(1) = (VectorXd::Ones(xi.size()).array() + xi.array()) * (VectorXd::Ones(eta.size()).array() - eta.array()) / 4;
      N.col(2) = (VectorXd::Ones(xi.size()).array() + xi.array()) * (VectorXd::Ones(eta.size()).array() + eta.array()) / 4;
      N.col(3) = (VectorXd::Ones(xi.size()).array() - xi.array()) * (VectorXd::Ones(eta.size()).array() + eta.array()) / 4;
      MatrixXd Nxi(xi.size(), 4);
      Nxi.col(0) = (eta - VectorXd::Ones(eta.size())) / 4;
      Nxi.col(1) = (VectorXd::Ones(eta.size()) - eta) / 4;
      Nxi.col(2) = (VectorXd::Ones(eta.size()) + eta) / 4;
      Nxi.col(3) = -(VectorXd::Ones(eta.size()) + eta) / 4;
      MatrixXd Neta(xi.size(), 4);
      Neta.col(0) = (xi - VectorXd::Ones(xi.size())) / 4;
      Neta.col(1) = -(VectorXd::Ones(xi.size()) + xi) / 4;
      Neta.col(2) = (VectorXd::Ones(xi.size()) + xi) / 4;
      Neta.col(3) = (VectorXd::Ones(xi.size()) - xi) / 4;
      shapes result = {N, Nxi, Neta};
      return result;
   }
   else if (elemType == 0 && elemOrder == 2)
   {

      // % 4---7---3
      // % |       |
      //  % 8   9   6
      // % |       |
      //% 1---5---2
      // %

      MatrixXd N(xi.size(), 8);
         N.col(0) = -0.25*(VectorXd::Ones(xi.size()).array()-xi.array())*(VectorXd::Ones(xi.size()).array()-eta.array())*(VectorXd::Ones(xi.size()).array()+xi.array()+eta.array());
         N.col(1) = 0.5*(VectorXd::Ones(xi.size()).array()-xi.array())*(VectorXd::Ones(xi.size()).array()+xi.array())*(VectorXd::Ones(xi.size()).array()-eta.array());
         N.col(2)= -0.25*(VectorXd::Ones(xi.size()).array()+xi.array())*(VectorXd::Ones(xi.size()).array()-eta.array())*(VectorXd::Ones(xi.size()).array()-xi.array()+eta.array());
         N.col(3)= 0.5*(VectorXd::Ones(xi.size()).array()+xi.array())*(VectorXd::Ones(xi.size()).array()+eta.array())*(VectorXd::Ones(xi.size()).array()-eta.array());
         N.col(4)= -0.25*(VectorXd::Ones(xi.size()).array()+xi.array())*(VectorXd::Ones(xi.size()).array()+eta.array())*(VectorXd::Ones(xi.size()).array()-xi.array()-eta.array());
         N.col(5)= 0.5*(VectorXd::Ones(xi.size()).array()-xi.array())*(VectorXd::Ones(xi.size()).array()+xi.array())*(VectorXd::Ones(xi.size()).array()+eta.array());
         N.col(6)=-0.25*(VectorXd::Ones(xi.size()).array()-xi.array())*(VectorXd::Ones(xi.size()).array()+eta.array())*(VectorXd::Ones(xi.size()).array()+xi.array()-eta.array());
         N.col(7)= 0.5*(VectorXd::Ones(xi.size()).array()-xi.array())*(VectorXd::Ones(xi.size()).array()+eta.array())*(VectorXd::Ones(xi.size()).array()-eta.array());

      MatrixXd Nxi(xi.size(), 8);
      Nxi.col(0) = -0.25*((-VectorXd::Ones(xi.size()).array()+eta.array()*(VectorXd::Ones(xi.size()).array()+xi.array()+eta.array())+(VectorXd::Ones(xi.size()).array()-eta.array()-xi.array()+xi.array()*eta.array())));
      Nxi.col(1) =0.5*(-2*xi.array())*(VectorXd::Ones(xi.size()).array()-eta.array()); 
      Nxi.col(2) = -0.25*(VectorXd::Ones(xi.size()).array()-eta.array())*(VectorXd::Ones(xi.size()).array()-xi.array()+eta.array())-(VectorXd::Ones(xi.size()).array()-eta.array()+xi.array()-xi.array()*eta.array());
      Nxi.col(3) = 0.5*(VectorXd::Ones(xi.size()).array()-eta.array()*eta.array());
      Nxi.col(4) = -0.25*((VectorXd::Ones(xi.size()).array()+eta.array())*(VectorXd::Ones(xi.size()).array()-xi.array()-eta.array())-(VectorXd::Ones(xi.size()).array()+eta.array()+xi.array()+xi.array()*eta.array()));
      Nxi.col(5) = 0.5*(-2*xi.array())*(VectorXd::Ones(xi.size()).array()+eta.array());
      Nxi.col(6) =-0.25*((-VectorXd::Ones(xi.size()).array()-eta.array())*(VectorXd::Ones(xi.size()).array()+xi.array()-eta.array())+(VectorXd::Ones(xi.size()).array()+eta.array()-xi.array()-xi.array()*eta.array()));
      Nxi.col(7) =0.5*(-VectorXd::Ones(xi.size()).array()+eta.array()*eta.array());
      
      MatrixXd Neta(xi.size(), 8);
      Neta.col(0) =-0.25*((-VectorXd::Ones(xi.size()).array()+xi.array()*(VectorXd::Ones(xi.size()).array()+xi.array()+eta.array())+(VectorXd::Ones(xi.size()).array()-eta.array()-xi.array()+xi.array()*eta.array())));
      Neta.col(1) = 0.5*(-VectorXd::Ones(xi.size()).array()-eta.array()*eta.array());
      Neta.col(2) =  -0.25*(-VectorXd::Ones(xi.size()).array()-xi.array())*(VectorXd::Ones(xi.size()).array()-xi.array()+eta.array())+(VectorXd::Ones(xi.size()).array()-eta.array()+xi.array()-xi.array()*eta.array());
      Neta.col(3) =0.5*(-2*eta.array()*(VectorXd::Ones(xi.size()).array()+xi.array()));
      Neta.col(4) = -0.25*((VectorXd::Ones(xi.size()).array()+xi.array())*(VectorXd::Ones(xi.size()).array()-xi.array()-eta.array())-(VectorXd::Ones(xi.size()).array()+eta.array()+xi.array()+xi.array()*eta.array()));
      Neta.col(5) =  0.5*(VectorXd::Ones(xi.size()).array()-xi.array()*xi.array());
     
      Neta.col(6) =-0.25*((-VectorXd::Ones(xi.size()).array()-xi.array())*(VectorXd::Ones(xi.size()).array()+xi.array()-eta.array())-(VectorXd::Ones(xi.size()).array()+eta.array()-xi.array()-xi.array()*eta.array()));
    
      Neta.col(7) =0.5*(-2*eta.array())*(VectorXd::Ones(xi.size()).array()-xi.array());
      
      shapes result = {N, Nxi, Neta};
      return result;
   }
   else if (elemType == 1 && elemOrder == 1)
   {
      // %
      //% 2
      // % |
      // % |
      // % 3--1
      // %
      MatrixXd N(xi.size(), 3);
      N.col(0) = xi;
      N.col(1) = eta;
      N.col(2) = VectorXd::Ones(xi.size()) - (xi + eta);
      MatrixXd Nxi(xi.size(), 3);
      Nxi.col(0) = VectorXd::Ones(xi.size());
      Nxi.col(1) = VectorXd::Zero(xi.size());
      Nxi.col(2) = -VectorXd::Ones(xi.size());
      MatrixXd Neta(xi.size(), 3);
      Neta.col(0) = VectorXd::Zero(xi.size());
      Neta.col(1) = VectorXd::Ones(xi.size());
      Neta.col(2) = -VectorXd::Ones(xi.size());
      shapes result = {N, Nxi, Neta};
      return result;
   }
   else if (elemType == 1 && elemOrder == 2)
   {

      MatrixXd N(xi.size(), 6);
      N.col(0) = xi.array() * (2 * xi.array() - VectorXd::Ones(xi.size()).array());
      N.col(1) = eta.array() * (2 * eta.array() - VectorXd::Ones(xi.size()).array());
      N.col(2) = (VectorXd::Ones(xi.size()).array() - 2 * (xi.array() + eta.array())) * (VectorXd::Ones(xi.size()).array() - (xi.array() + eta.array()));
      N.col(3) = 4 * xi.array() * eta.array();
      N.col(4) = 4 * eta.array() * (VectorXd::Ones(xi.size()).array() - (xi.array() + eta.array()));
      N.col(5) = 4 * xi.array() * (VectorXd::Ones(xi.size()).array() - (xi.array() + eta.array()));

      MatrixXd Nxi(xi.size(), 6);
      Nxi.col(0) = 4 * xi.array() - VectorXd::Ones(xi.size()).array();
      Nxi.col(1) = VectorXd::Zero(xi.size()).array();
      Nxi.col(2) = -3 * VectorXd::Ones(xi.size()).array() + 4 * (xi.array() + eta.array());
      Nxi.col(3) = 4 * eta.array();
      Nxi.col(4) = -4 * eta.array();
      Nxi.col(5) = 4 * (VectorXd::Ones(xi.size()).array() - 2 * xi.array() - eta.array());

      MatrixXd Neta(xi.size(), 6);

      Neta.col(0) = VectorXd::Zero(xi.size()).array();
      Neta.col(1) = 4 * eta.array() - VectorXd::Ones(xi.size()).array();
      Neta.col(2) = -3 * VectorXd::Ones(xi.size()).array() + 4 * (xi.array() + eta.array());
      Neta.col(3) = 4 * xi.array();
      Neta.col(4) = 4 * (VectorXd::Ones(xi.size()).array() - xi.array() - 2 * eta.array());
      Neta.col(5) = -4 * xi.array();
      shapes result = {N, Nxi, Neta};
      return result;
   }

   return result;
}