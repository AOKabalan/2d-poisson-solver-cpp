#include "NeumannCondition.h"
#include "quadrature_linear.h"
#include "shapefuncs_linear.h"
//////////////////////////////GET 1D ELEMENT AND APPLY NEUMANN CONDITION/////////////////////////////////////////////
VectorXd LocalNeumann(MatrixXd Xb, quads_linear gauss, shapes_linear elem, int g)
{
    VectorXd LocalNeumann_mat(Xb.rows());
    LocalNeumann_mat.setZero(Xb.rows());
    int ngauss;
    ngauss = gauss.gausspoints_linear_s.rows();

    for (int i = 0; i < ngauss; i++)
    {
        RowVectorXd N_ig(Xb.rows());
        N_ig << elem.N_linear_s.row(i);

        RowVectorXd Nxi_ig(Xb.rows());
        Nxi_ig << elem.Nxi_linear_s.row(i);

        //double he = sqrt(pow((Xb(0, 0) - Xb(1, 0)), 2) + pow((Xb(0, 1) - Xb(1, 1)), 2));
        
        double Jacob = Nxi_ig * Xb.col(1);

        LocalNeumann_mat = LocalNeumann_mat + gauss.gaussweights_linear_s(i) * N_ig.adjoint() * g * abs(Jacob);
    }
    return LocalNeumann_mat;
}