#ifndef QUADRATURE_H
#define QUADRATURE_H

#include <Eigen/Dense>
#include <iostream>

using Eigen::MatrixXd;
using Eigen::VectorXd;
using Eigen::RowVectorXd;


struct quads
{
    MatrixXd gausspoints_s;
    RowVectorXd gaussweights_s;
};


quads quadrature(int quadratureOrder, int elemType);

#endif