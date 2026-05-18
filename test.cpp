#include <Eigen/Dense>
#include <iostream>
#include "shapefuncs.h"
#include "createlocal.h"

using namespace std;
using Eigen::MatrixXd;
using Eigen::VectorXd;
using std::cout;

int main()
{
    shapes result_shapes;
    locals result_create;
    MatrixXd z(9, 2);
    z << 0.774596669241483, 0.774596669241483, 0, 0.774596669241483, -0.774596669241483, 0.774596669241483,
        0.774596669241483, 0, 0, 0, -0.774596669241483, 0, 0.774596669241483, -0.774596669241483, 0, -0.774596669241483,
        -0.774596669241483, -0.774596669241483;

    RowVectorXd w(9);
            w << 0.308641975308641, 0.493827160493826, 0.308641975308641, 0.493827160493826, 0.790123456790123, 0.493827160493826, 0.308641975308641, 0.4938270160493826, 0.308641975308641;
    quads gaus_values = {z, w};

    MatrixXd Xe(4, 2);
    Xe <<0.6372153911809, 0.7900520782360, 0.6897967679461, 0.6897967679461, 0.7139938405989, 0.7139938405990, 0.6000000000000, 1.0000000000000;

    //result = shapeFunction_linear(1, z_L);
    result_shapes = shapeFunction(0, 1, z);
    result_create = CreateLocalMatrices(Xe, 4, gaus_values, result_shapes);

    

    
    //std::cout<<result.N_linear_s << "\n\n\n";
    //std::cout<<result.Nxi_linear_s;
    return 0;

}