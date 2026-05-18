#ifndef NEUMANNCONDITION_H
#define NEUMANNCONDITION_H

#include "quadrature_linear.h"
#include "shapefuncs_linear.h"
#include <Eigen/Dense>
#include <iostream>
#include <cmath>

using Eigen::MatrixXd;
using Eigen::RowVectorXd;
using Eigen::VectorXd;


VectorXd LocalNeumann(MatrixXd Xb, quads_linear gauss, shapes_linear elem, int g);

#endif