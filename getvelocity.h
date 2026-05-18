#ifndef GETVELOCITY_H
#define GETVELOCITY_H

#include "quadrature.h"
#include "shapefuncs.h"

#include <Eigen/Dense>
#include <iostream>
using Eigen::MatrixXd;
using Eigen::VectorXd;
using Eigen::RowVectorXd;

struct velo
{
    MatrixXd gausspoint;
    MatrixXd gauss_coords;
};

velo GetVelocityField(quads gauss, shapes shape, MatrixXd element_mat, MatrixXd nodes_mat, VectorXd solution);
#endif