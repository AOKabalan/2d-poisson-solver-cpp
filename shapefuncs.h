#ifndef SHAPEFUNCS_H
#define SHAPEFUNCS_H

#include <Eigen/Dense>
#include <iostream>

using Eigen::MatrixXd;
using Eigen::RowVectorXd;
using Eigen::VectorXd;

struct shapes
{
   MatrixXd N_s;
   MatrixXd Nxi_s;
   MatrixXd Neta_s;
};

shapes shapeFunction(int elemType, int elemOrder, Eigen::MatrixXd gaussPoints);

#endif