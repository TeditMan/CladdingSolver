#include <fstream>
#include <iomanip>
#include <stdexcept>

#include "PostProcessor.h"

PostProcessor::PostProcessor(const Grid& grid, const InputData& input, const Eigen::VectorXd& x)
{
    const std::size_t nodeCount{ grid.Nr() * grid.Nz() };

    if (x.size() != static_cast<Eigen::Index>(2 * nodeCount))
    {
        throw std::invalid_argument{ "Invalid displacement vector size" };
    }

    results_.resize(nodeCount);

    for (std::size_t j{}; j < grid.Nz(); ++j)
    {
        for (std::size_t i{}; i < grid.Nr(); ++i)
        {
            const std::size_t k{ grid.convertIndices(i, j) };

            NodeResult& node{ results_[k] };

            node.i = i;
            node.j = j;

            node.r = input.geometry().innerRadius + i * grid.dr();
            node.z = j * grid.dz();

            node.v = x[2 * k];
            node.w = x[2 * k + 1];
        }
    }
}

void PostProcessor::writeCSV(const std::string& filename) const
{
    std::ofstream out{ filename };

    if (!out)
    {
        throw std::runtime_error{ "Cannot open CSV file: " + filename };
    }

    out << std::setprecision(17);

    out << "i,j,r_m,z_m,v_m,w_m\n";

    for (const NodeResult& node : results_)
    {
        out << node.i << ','
            << node.j << ','
            << node.r << ','
            << node.z << ','
            << node.v << ','
            << node.w << '\n';
    }

    if (!out)
    {
        throw std::runtime_error{ "Failed while writing CSV file: " + filename };
    }
}
