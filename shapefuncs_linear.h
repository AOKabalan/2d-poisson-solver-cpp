#ifndef SHAPEFUNCS_LINEAR_H
#define SHAPEFUNCS_LINEAR_H

#include <Eigen/Dense>
#include <iostream>

using Eigen::MatrixXd;
using Eigen::RowVectorXd;
using Eigen::VectorXd;
using std::cout;

struct shapes_linear
{
   MatrixXd N_linear_s;
   MatrixXd Nxi_linear_s;
};

shapes_linear shapeFunction_linear(int elemOrder, Eigen::VectorXd gaussPoints);

#endif