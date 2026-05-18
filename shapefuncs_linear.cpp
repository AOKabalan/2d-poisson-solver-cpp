#include "shapefuncs_linear.h"
//////////////////////////////////////1D LINEAR SHAPE FUNCTIONS TO APPLY NEUMANN ON 1D ELEMENTS/////////////////////////////////////
shapes_linear shapeFunction_linear(int elemOrder, Eigen::VectorXd gaussPoints)
{    // elemOrder 1-linear, 2-quadratic

    shapes_linear result_linear;
    VectorXd xi(gaussPoints.col(0).size());
    xi = gaussPoints.col(0);
    
    if (elemOrder == 0)
    {
        MatrixXd N(xi.size(), xi.size());
        N.setOnes(xi.size(), xi.size());
        MatrixXd Nxi(xi.size(), xi.size());
        Nxi.setZero(xi.size(), xi.size());
        shapes_linear result_linear = {N, Nxi};
        return result_linear;
    }
    else if (elemOrder == 1)
    {
        MatrixXd N(xi.size(), 2);

        N.col(0) = (VectorXd::Ones(xi.size()) - xi) / 2;
        N.col(1) = (VectorXd::Ones(xi.size()) + xi) / 2;
        RowVectorXd vect(2);
        vect << -0.5, 0.5;
        MatrixXd Nxi(xi.size(), 2);
        Nxi = vect.replicate(xi.size(), 1);
        shapes_linear result_linear = {N, Nxi};
        return result_linear;
    }
    else if (elemOrder == 2)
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
        shapes_linear result_linear = {N, Nxi};

        return result_linear;
    }
    return result_linear;
}