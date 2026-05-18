# 2D Poisson Solver in C++

Archived coursework project from 2022 implementing a finite-element solver for a 2D Poisson/Laplace problem in C++.

This repository is shared as a portfolio/reference project to demonstrate numerical-methods implementation, C++ programming, and solver assembly from scratch. It is not intended to be a polished production library.

## Overview

The project solves a 2D potential-flow-style Poisson/Laplace problem using a finite element approach.

The implementation includes:

- Gaussian quadrature for triangular and quadrilateral elements
- 1D quadrature for boundary integration
- Lagrangian shape functions for linear and quadratic elements
- local stiffness matrix construction
- global matrix and force-vector assembly
- Neumann boundary condition handling
- Dirichlet constraint application
- linear-system solution using Eigen
- CSV output for post-processing

## Repository Status

This is an archived academic project.

The code is provided as-is and has not been cleaned, refactored, or generalized for production use. Some parts of the project are experimental or incomplete.

In particular, velocity-field recovery was attempted during the coursework but is not considered a validated part of the solver.

## Background

This project was originally developed in 2022 for coursework in numerical methods / programming for engineers and scientists.

The goal was to implement the main finite-element workflow in C++, starting from mesh input files and producing numerical solution output.

## How It Works

At a high level, the solver:

1. Reads node and element connectivity files.
2. Selects the element type and quadrature rule.
3. Evaluates shape functions and their derivatives.
4. Builds local element stiffness matrices.
5. Applies Neumann boundary conditions on the inlet and outlet boundaries.
6. Assembles the global linear system.
7. Applies a Dirichlet reference condition.
8. Solves the resulting system using Eigen.
9. Writes the solution to a CSV file.

## Limitations

This repository reflects the state of the original coursework submission.

Known limitations include:

- mesh filenames and solver parameters are hardcoded in the main file
- the code is not fully generalized for arbitrary geometries or boundary conditions
- velocity-field post-processing is incomplete
- there is limited error handling
- the code structure is coursework-oriented rather than library-oriented

## Dependencies

- C++ compiler with C++11 support or newer
- Eigen

## Example Build

The original project was built by compiling each source file and linking the object files together.

Example:

```bash
g++ -I /path/to/eigen -c quadrature.cpp
g++ -I /path/to/eigen -c quadrature_linear.cpp
g++ -I /path/to/eigen -c shapefuncs.cpp
g++ -I /path/to/eigen -c shapefuncs_linear.cpp
g++ -I /path/to/eigen -c createlocal.cpp
g++ -I /path/to/eigen -c NeumannCondition.cpp
g++ -I /path/to/eigen -c write_output.cpp
g++ -I /path/to/eigen -c main.cpp

g++ quadrature.o quadrature_linear.o shapefuncs.o shapefuncs_linear.o createlocal.o NeumannCondition.o write_output.o main.o -o poisson_solver
```

Then run:

```bash
./poisson_solver
```

The program writes the solution to:

```bash
solution.csv
```

## License

No open-source license is currently provided.

This project is shared for portfolio/reference purposes. If this was developed collaboratively, contributor permission should be obtained before adding an open-source license.
