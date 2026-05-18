#include "createlocal.h"
#include "quadrature.h"
#include "shapefuncs.h"



////////////////////////////GET LOCAL MATRICES BY APPLYING GAUSS QUADRATURE////////////////////////////////////////////////////////////
locals CreateLocalMatrices(MatrixXd Xe, int nen, quads gauss, shapes shape)
{


    locals result;
    MatrixXd LocalStiffness(nen, nen);
    LocalStiffness.setZero(nen, nen);

    VectorXd LocalForce(nen);
    LocalForce.setZero(nen);

    int ngauss = gauss.gausspoints_s.rows();

    for (int i = 0; i < ngauss; i++)
    {
        MatrixXd N_ig(1, nen);

        N_ig = shape.N_s.row(i);
        MatrixXd Nxi_ig(1, nen);
        Nxi_ig = shape.Nxi_s.row(i);
        MatrixXd Neta_ig(1, nen);
        Neta_ig = shape.Neta_s.row(i);

        MatrixXd Jacob(2, 2);
        Jacob << Nxi_ig * Xe.col(0), Nxi_ig * Xe.col(1), Neta_ig * Xe.col(0), Neta_ig * Xe.col(1);

        MatrixXd inv_grad_x_y(2, nen);

        MatrixXd calc(2, nen);
        calc << Nxi_ig, Neta_ig;
        inv_grad_x_y = Jacob.inverse() * calc;
        LocalStiffness = LocalStiffness + (inv_grad_x_y.adjoint() * inv_grad_x_y) * gauss.gaussweights_s(i) * Jacob.determinant();
    }
    result = {LocalStiffness, LocalForce};
    
    return result;
}