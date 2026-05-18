#include "getvelocity.h"


////////////////////////////////////////GET VELOCITY FIELD (NOT WORKING HAVE BUGS//////////////////////////////////
velo GetVelocityField(quads gauss, shapes shape, MatrixXd element_mat, MatrixXd nodes_mat, VectorXd solution)
{
    velo result;

    int ngauss = gauss.gausspoints_s.cols();
    int nPt = nodes_mat.rows();
    int nElem = element_mat.rows();
    int nen = element_mat.cols();

    VectorXd Te(element_mat.cols());
    MatrixXd Xe(element_mat.cols(), 2);
    VectorXd Ue(element_mat.cols());
    MatrixXd velo_global(gauss.gausspoints_s.cols() * nElem, 2);
    MatrixXd velo_coord_global(gauss.gausspoints_s.cols() * nElem, 2);

    for (int iElem = 0; iElem < nElem; iElem++)
    {
        Te = element_mat.row(iElem);

        for (int l = 0; l < element_mat.cols(); l++)
        {
            Xe.row(l) = nodes_mat.row(Te(l));
            Ue.row(l) = solution.row(Te(l));
        }

        double Uxi = 0.0;
        double Ueta = 0.0;

        MatrixXd GradU_xy(ngauss, 2);
        GradU_xy.setZero(ngauss, 2);
        MatrixXd velo_coord(ngauss, 2);
        velo_coord.setZero(ngauss, 2);

        for (int ig = 0; ig < ngauss; ig++)
        {
            RowVectorXd N_ig = shape.N_s.row(ig);
            RowVectorXd Nxi_ig = shape.Nxi_s.row(ig);
            RowVectorXd Neta_ig = shape.Neta_s.row(ig);
            Uxi = Nxi_ig * Ue;
            Ueta = Neta_ig * Ue;
            MatrixXd Jacob(2, 2);
            Jacob << Nxi_ig * Xe.col(0), Nxi_ig * Xe.col(1), Neta_ig * Xe.col(0), Neta_ig * Xe.col(1);
            std::cout << Jacob << "stop0.75\n";
            MatrixXd calc(2, 1);
            calc << Uxi, Ueta;
            std::cout << calc << "calc\n";
            GradU_xy.row(ig) = (Jacob.inverse() * calc).adjoint();

            std::cout << GradU_xy << "GradU_xy\n";
            velo_coord.row(ig) = (N_ig * Xe.col(0), N_ig * Xe.col(1));
            std::cout << "stop1\n";
        }
        for (int j = 0; j < ngauss; j++)
        {
            std::cout << "stop2\n";
            velo_global.row(iElem * ngauss + j) = GradU_xy.row(j);
            velo_coord_global.row(iElem * ngauss + j) = velo_coord.row(j);
        }
    }

    result = {velo_global, velo_coord_global};

    return result;
}
