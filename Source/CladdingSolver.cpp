#include <filesystem>
#include <iostream>

#include "CladdingSolver.h"
#include "Discretization.h"
#include "FDSystem.h"
#include "Grid.h"
#include "InputData.h"
#include "LinearSolver.h"
#include "PostProcessor.h"


void CladdingSolver::run()
{

    // Pressure: { Pgap [Pa], Pcool [Pa] }
    const Pressure pressure{ 20.0e6, 1.0e5 };

    // Geometry: { innerRadius [m], outerRadius [m], height [m] }
    const Geometry geometry{ 0.0035, 0.0045, 0.0300 };

    // MaterialProperties: { youngModulus [Pa], poissonRatio [-] }
    const MaterialProperties material{ 80.0e9, 0.33 };

    // NodesData: { Nodes_r, Nodes_z }
    const NodesData nodes{ 100, 3000 };



    const InputData input{ pressure, geometry, material, nodes };
    const Grid grid{ input };
    const Discretization discretization{ grid };
    const FDSystem system{ discretization, grid, input };
    LinearSolver solver{ system };

    solver.solve();
    solver.check();

    const PostProcessor post{ grid, input, solver.getResult() };
    const std::filesystem::path outputPath{
    std::filesystem::path{ PROJECT_ROOT_PATH } / "results.csv"
    };

    post.writeCSV(outputPath.string());

    std::cout << "Saved results to: " << outputPath << '\n';
}
