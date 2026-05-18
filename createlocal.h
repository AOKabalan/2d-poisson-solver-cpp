#ifndef CREATELOCAL_H
#define CREATELOCAL_H

#include "quadrature.h"
#include "shapefuncs.h"
#include <Eigen/Dense>
#include <iostream>

using Eigen::MatrixXd;
using Eigen::VectorXd;

struct locals
{
    MatrixXd LocalStiffness_s;
    VectorXd LocalForce_s;
};

locals CreateLocalMatrices(MatrixXd Xe, int nen, quads gauss, shapes shape);

#endif