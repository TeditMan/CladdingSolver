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
    const Pressure pressure{ 2.0e6, 15.0e6 };

    // Geometry: { innerRadius [m], outerRadius [m], height [m] }
    const Geometry geometry{ 0.0040, 0.0045, 0.10 };

    // MaterialProperties: { youngModulus [Pa], poissonRatio [-] }
    const MaterialProperties material{ 95.0e9, 0.30 };

    // NodesData: { Nodes_r, Nodes_z }
    const NodesData nodes{ 11, 31 };


    const InputData input{ pressure, geometry, material, nodes };
    const Grid grid{ input };
    const Discretization discretization{ grid };
    const FDSystem system{ discretization, grid, input };
    LinearSolver solver{ system };

    solver.solve();
    solver.check();

    const PostProcessor post{ grid,input,solver.getResult() };


    post.writeCSV("results.csv");

    const NodeResult& sample{
        post.results().at(
            grid.convertIndices(grid.Nr() / 2, grid.Nz() / 2)
        )
    };

    std::cout << "Mid-wall, mid-height (r = "
        << sample.r << " m, z = "
        << sample.z << " m):\n"
        << "  radial displacement: " << sample.v << " m\n"
        << "  axial displacement:  " << sample.w << " m\n"
        << "  radial strain:       " << sample.strain.rr << "\n"
        << "  hoop strain:         " << sample.strain.tt << "\n"
        << "  radial stress:       " << sample.stress.rr << " Pa\n"
        << "  hoop stress:         " << sample.stress.tt << " Pa\n"
        << "  von Mises stress:    " << sample.stress.vonMises << " Pa\n";

    std::cout << "Exported " << post.results().size()
        << " nodes to "
        << std::filesystem::absolute("results.csv")
        << '\n';
}