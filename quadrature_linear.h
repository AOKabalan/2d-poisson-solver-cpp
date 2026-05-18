#ifndef QUADRATURE_LINEAR_H
#define QUADRATURE_LINEAR_H

#include <Eigen/Dense>
#include <iostream>

using Eigen::VectorXd;
using Eigen::RowVectorXd;


struct quads_linear
{
    VectorXd gausspoints_linear_s;
    RowVectorXd gaussweights_linear_s;
};


quads_linear quadrature_linear(int quadratureOrder);

#endif