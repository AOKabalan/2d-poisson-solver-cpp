#include <fstream>
#include <iostream>
#include <string>
#include <sstream>
#include <vector>
#include "quadrature.h"
#include "quadrature_linear.h"
#include "shapefuncs.h"
#include "shapefuncs_linear.h"
#include "createlocal.h"
#include "NeumannCondition.h"
//#include "getvelocity.h"
#include "write_output.h"
#include <Eigen/LU>
#include <stdlib.h>

using namespace std;
using Eigen::Matrix2d;
using Eigen::Vector2i;
using std::cout;

// FIrst We set up the method to write The results Vector
void saveData(string fileName, VectorXd matrix)
{
    const static IOFormat CSVFormat(FullPrecision, DontAlignCols, ", ", "\n");

    ofstream file(fileName);
    if (file.is_open())
    {
        file << matrix.format(CSVFormat);
        file.close();
    }
}
///////////////////////////////////////////////////EDITED BY THE USER///////////////////////////////////////////////////////////////////////////
// g++ quadrature.o quadrature_linear.o shapefuncs.o shapefuncs_linear.o createlocal.o NeumannCondition.o main.o -o prog
int main()
{
    // Input data //////////////////////////////////////////////////////////////////////////////////
    int quadratureOrder = 5;
    int quadratureOrder_linear = 5; // Options 3 or 5 for lines
    int elemOrder = 2;              // Make this based off element type file (linear - 1 or quadratic - 2)
    Vector3i zero_index;            // Change to 3i if using quadratic order
    Vector3i ones_index;            // Change to 3i if using quadratic order

    //////////////////////////////////////////////////////////MAIN CODE RUNNING//////////////////////////////////////
    // Loading mesh files
    // Reading elements...
    std::vector<std::vector<double>> Elements;

    std::string line_count;
    int nodes_per_elem;
    int spaces = 0;
    double e1, e2, e3, e4, e5, e6, e7, e8;
    ifstream finelem;

    finelem.open("Element_2D_quad_quad.dat");
    if (finelem.fail())
    {
        std::cout << "File not found. Please try again \n"
                  << endl;
    }

    if (finelem.good())
    {
        string sLine;
        getline(finelem, sLine);
        // cout << sLine << endl;

        int length = sLine.length();
        for (int i = 0; i < length; i++)
        {
            int c = sLine[i];
            if (isspace(c))
                spaces++;
        }
        // cout << spaces;
    }
    finelem.seekg(0);

    while (!finelem.eof())
    {
        switch (spaces)
        {
        case 2:
        {
            if (finelem >> e1 >> e2 >> e3)
            {
                // subtract 1 to support c++ indexing of matrix
                std::vector<double> row;
                row.push_back(e1 - 1);
                row.push_back(e2 - 1);
                row.push_back(e3 - 1);
                Elements.push_back(row);
            }
            break;
        }
        case 3:
        {
            if (finelem >> e1 >> e2 >> e3 >> e4)
            {
                std::vector<double> row;
                row.push_back(e1 - 1);
                row.push_back(e2 - 1);
                row.push_back(e3 - 1);
                row.push_back(e4 - 1);
                Elements.push_back(row);
            }
            break;
        }
        case 5:
        {
            if (finelem >> e1 >> e2 >> e3 >> e4 >> e5 >> e6)
            {
                std::vector<double> row;
                row.push_back(e1 - 1);
                row.push_back(e2 - 1);
                row.push_back(e3 - 1);
                row.push_back(e4 - 1);
                row.push_back(e5 - 1);
                row.push_back(e6 - 1);
                Elements.push_back(row);
            }
            break;
        }
        case 7:
        {
            if (finelem >> e1 >> e2 >> e3 >> e4 >> e5 >> e6 >> e7 >> e8)
            {
                std::vector<double> row;
                row.push_back(e1 - 1);
                row.push_back(e2 - 1);
                row.push_back(e3 - 1);
                row.push_back(e4 - 1);
                row.push_back(e5 - 1);
                row.push_back(e6 - 1);
                row.push_back(e7 - 1);
                row.push_back(e8 - 1);
                Elements.push_back(row);
            }
            break;
        }
        }
    }
    finelem.close();

    MatrixXd element_mat(Elements.size(), (spaces + 1));
    for (int i = 0; i < Elements.size(); i++)
    {
        for (int j = 0; j < (spaces + 1); j++)
        {
            element_mat(i, j) = Elements[i][j];
        }
    }

    // Reading nodes...
    std::vector<std::vector<double>> nodes;
    std::string text_line;

    int a;
    double n1, n2;
    ifstream finnode;

    finnode.open("Node_2D_quad_quad.dat");
    if (finnode.fail())
    {
        std::cout << "File not found. Please try again \n"
                  << endl;
    }

    std::ifstream myfile("Node_2D_quad_quad.dat");

    while (!finnode.eof())
    {
        if (finnode >> a >> n1 >> n2)
        {
            std::vector<double> row;
            row.push_back(n1);
            row.push_back(n2);
            nodes.push_back(row);
        }
    }

    finnode.close();

    MatrixXd nodes_mat(nodes.size(), 2);
    for (int i = 0; i < nodes.size(); i++)
    {
        for (int j = 0; j < 2; j++)
        {
            nodes_mat(i, j) = nodes[i][j];
        }
    }

    int elemtype;
    if (spaces == 2)
    {
        elemtype = 1; // 0 - Quads,  1 - Tris
    }
    else
    {
        elemtype = 0;
    }

    // Load Gauss Points and Weights
    quads gauss_data;
    gauss_data = quadrature(quadratureOrder, elemtype);

    // Load Gauss Points and Weights Linear
    quads_linear gauss_linear_data;
    gauss_linear_data = quadrature_linear(quadratureOrder_linear);

    // Load Shape Functions
    shapes shapefunc_data;
    shapefunc_data = shapeFunction(elemtype, elemOrder, gauss_data.gausspoints_s);

    // Shape Functions for Lines
    shapes_linear shapefunc_linear_data;
    shapefunc_linear_data = shapeFunction_linear(elemOrder, gauss_linear_data.gausspoints_linear_s);
    
    
    //////////////////////////// INITIALIZING OF MATRICES NEEDED//////////////////////////////////////////
    locals localelement;
    int nElem = element_mat.rows();
    RowVectorXd Te(element_mat.cols());
    MatrixXd Xe(element_mat.cols(), 2);

    MatrixXd k_global(nodes_mat.rows(), nodes_mat.rows());
    k_global.setZero(nodes_mat.rows(), nodes_mat.rows());
    VectorXd f_global(nodes_mat.rows());
    int dirchlet_node = 0;
    

    /////////////////////////////////LOOP ON ALL ELEMENTS//////////////////////////////////////////////////////////////
    for (int iElem = 0; iElem < nElem; iElem++)
    {
        Te = element_mat.row(iElem); //ELEMENT CONNECTIVITY 
        for (int l = 0; l < element_mat.cols(); l++)
        {
            Xe.row(l) = nodes_mat.row(Te(l));//COORDINATES OF NODES OF ELEMENTS
        }

        // Compute local matrices BUILDS LOCAL STIFFNESS AND FORCE MATRICES
        localelement = CreateLocalMatrices(Xe, element_mat.cols(), gauss_data, shapefunc_data);

        // Apply Neumann Conditions (GENERIC FOR LINEAR AND QUADRATIC )
       
        //FIRST WE NEED tO FIND THE BOUNNDARY NODES cONSIDERING LINEAR AND QUADRATIC CASE
        int zeros = 0;
        int ones = 0;

        VectorXd findneumann;

        findneumann = Xe.col(0); //X COORDINATES: NEUMANN IS AT X=0(INFLOW) AND X=1(OUTFLOW)

        int boundary;

        if (Te.size() == 3 || Te.size() == 4) // linear elements
        {
            boundary = 2;
        }
        else if (Te.size() == 6 || Te.size() == 8) // quadratic elements
        {
            boundary = 3;
        }

        MatrixXd Xb(boundary, 2);// EXTRACTING BOUNDARY ELEMENT TO APPLY NEUMANN CONDITION
        for (int z = 0; z < findneumann.size(); z++)
        {
            if (findneumann(z) == 0)
            {
                zeros = zeros + 1;
                zero_index(zeros - 1) = z;

                // Check for (0,0) node (Dirichlet Condition)
                if (Xe.col(1)(z) == 0)
                {
                    dirchlet_node = Te(z);
                }
            }
            else if (findneumann(z) == 1)
            {
                ones = ones + 1;
                ones_index(ones - 1) = z;
            }

            switch (boundary)
            {
            case 2: //CASE OF LINEAR NODES
            {

                if (zeros == boundary)
                {

                    Xb.row(0) = Xe.row(zero_index(0));
                    Xb.row(1) = Xe.row(zero_index(1));

                    int g = -1; //INFLOW

                    localelement.LocalForce_s = LocalNeumann(Xb, gauss_linear_data, shapefunc_linear_data, g);

                    int f_1 = Te(zero_index(0));
                    int f_2 = Te(zero_index(1));
                    f_global(f_1) += localelement.LocalForce_s(0);
                    f_global(f_2) += localelement.LocalForce_s(1);
                }

                else if (ones == boundary)
                {
                    Xb.row(0) = Xe.row(ones_index(0));
                    Xb.row(1) = Xe.row(ones_index(1));

                    int g = 1; // OUTFLOW
                    localelement.LocalForce_s = LocalNeumann(Xb, gauss_linear_data, shapefunc_linear_data, g);

                    int f_1 = Te(ones_index(0));
                    int f_2 = Te(ones_index(1));

                    f_global(f_1) += localelement.LocalForce_s(0);
                    f_global(f_2) += localelement.LocalForce_s(1);
                }
                break;
            }
            case 3:   // CASE OF QUADRATIC NODES
            {
                if (zeros == boundary)
                {
                    Xb.row(0) = Xe.row(zero_index(0));
                    Xb.row(1) = Xe.row(zero_index(1));
                    Xb.row(2) = Xe.row(zero_index(2));

                    int g = -1;

                    localelement.LocalForce_s = LocalNeumann(Xb, gauss_linear_data, shapefunc_linear_data, g);

                    int f_1 = Te(zero_index(0));
                    int f_2 = Te(zero_index(1));
                    int f_3 = Te(zero_index(2));

                    f_global(f_1) += localelement.LocalForce_s(0);
                    f_global(f_2) += localelement.LocalForce_s(1);
                    f_global(f_3) += localelement.LocalForce_s(2);
                }

                else if (ones == boundary)
                {
                    Xb.row(0) = Xe.row(ones_index(0));
                    Xb.row(1) = Xe.row(ones_index(1));
                    Xb.row(2) = Xe.row(ones_index(2));

                    int g = 1;
                    localelement.LocalForce_s = LocalNeumann(Xb, gauss_linear_data, shapefunc_linear_data, g);

                    int f_1 = Te(ones_index(0));
                    int f_2 = Te(ones_index(1));
                    int f_3 = Te(ones_index(2));

                    f_global(f_1) += localelement.LocalForce_s(0);
                    f_global(f_2) += localelement.LocalForce_s(1);
                    f_global(f_3) += localelement.LocalForce_s(2);
                }
                break;
            }
            }
        }

        // Assemble Global Matrices

        for (int m = 0; m < Te.cols(); m++)
        {
            int a = Te(m);
            for (int n = 0; n < Te.cols(); n++)
            {

                int b = Te(n);
                k_global(a, b) = k_global(a, b) + localelement.LocalStiffness_s(m, n);
            }
        }
    }

    std::cout << "ok done\n";
    // Applying Dirichlet Conditions
    f_global(dirchlet_node) = 0;
    k_global.row(dirchlet_node) = VectorXd::Zero(k_global.cols());
    k_global(dirchlet_node, dirchlet_node) = 1;

    // Solve linear system of equation Ax = b
    VectorXd solution(nodes_mat.rows());
    solution = k_global.lu().solve(f_global);

    //NOT COMPLETEFD GET VELOCITY FILE (SMALL BUGS REMAINIG)
    // velo velocity_solutions;
    // velocity_solutions = GetVelocityField(gauss_data,  shapefunc_data, element_mat, nodes_mat, solution);
 


    saveData("solution.csv", solution);
    // saveData("velocity_coords.csv", velocity_solutions.gauss_coords);
    // saveData("velocity_points.csv", velocity_solutions.gausspoint);
    std::cout << "output complete\n";

    return 0;
}
