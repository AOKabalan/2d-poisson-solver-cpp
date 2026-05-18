#include "quadrature_linear.h"
/////////////////////////////////////QUADRATURE FOR LINEAR ELEMENTS USED IN NEUMANN BOUNDARY CONDTION///////////////////////////////////
quads_linear quadrature_linear(int quadratureOrder_linear)
{
    quads_linear result;
    VectorXd z;
    RowVectorXd w;

    switch (quadratureOrder_linear)
    {
    case 3:
    {
        VectorXd z(2);
        z << 0.5774, -0.5774;
        RowVectorXd w(2);
        w << 1, 1;
        quads_linear result = {z, w};
        return result;
    }
    case 5:
    {
        VectorXd z(3);
        z << 0.7746, 0.0000, -0.7746;
        RowVectorXd w(3);
        w << 0.5556, 0.8889, 0.5556;
        quads_linear result = {z, w};
        return result;
    }
    }

    return result;
}