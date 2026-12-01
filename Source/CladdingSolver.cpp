#include <iostream>

#include "CladdingSolver.h"
#include "InputData.h"
#include "Grid.h"
#include "Discretization.h"
#include "FDSystem.h"
#include "LinearSolver.h"

void CladdingSolver::run()
{
    const Pressure pressure{ 2.0e6, 15.0e6 };
    const Geometry geometry{ 0.0040, 0.0045, 0.10 };
    const MaterialProperties material{ 95.0e9, 0.30 };
    const NodesData nodes{ 11, 31 };

    const InputData input{ pressure, geometry, material, nodes };


    const Grid grid{ input };
    const Discretization discretization{ grid };
    FDSystem system{ discretization, grid, input };

 
    LinearSolver solver{ system };

    solver.solve();
    solver.check();
}