
#include <cmath>
#include <fstream>
#include <iomanip>
#include <stdexcept>

#include "Discretization.h"
#include "PostProcessor.h"

PostProcessor::PostProcessor(const Grid& grid, const InputData& input, const Eigen::VectorXd& x)
{
    const std::size_t nodeCount{ grid.Nr() * grid.Nz() };

    if (x.size() != static_cast<Eigen::Index>(2 * nodeCount))
    {
        throw std::invalid_argument{ "Invalid displacement vector size" };
    }

    results_.resize(nodeCount);

    // First pass: fill coordinates and displacements for every node.
    // All values must be available before evaluating finite-difference stencils.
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

    const MaterialProperties material{ input.properties() };
    const double E{ material.youngModulus };
    const double nu{ material.poissonRatio };
    const double mu{ E / (2.0 * (1.0 + nu)) };
    const double lambda{ E * nu / ((1.0 + nu) * (1.0 - 2.0 * nu)) };

    const Discretization discretization{ grid };

    // Second pass: calculate strains and stresses from displacement derivatives.
    for (std::size_t j{}; j < grid.Nz(); ++j)
    {
        for (std::size_t i{}; i < grid.Nr(); ++i)
        {
            const std::size_t k{ grid.convertIndices(i, j) };
            NodeResult& node{ results_[k] };

            std::vector<Triplet> radialStencil{};

            if (i == 0)
            {
                radialStencil = discretization.D_r_forward(i, j);
            }
            else if (i == grid.Nr() - 1)
            {
                radialStencil = discretization.D_r_backward(i, j);
            }
            else
            {
                radialStencil = discretization.D_r_central(i, j);
            }

            std::vector<Triplet> axialStencil{};

            if (j == 0)
            {
                axialStencil = discretization.D_z_forward(i, j);
            }
            else if (j == grid.Nz() - 1)
            {
                axialStencil = discretization.D_z_backward(i, j);
            }
            else
            {
                axialStencil = discretization.D_z_central(i, j);
            }

            const double dvdr{ evaluateStencil(radialStencil, 0, grid) };
            const double dwdr{ evaluateStencil(radialStencil, 1, grid) };
            const double dvdz{ evaluateStencil(axialStencil, 0, grid) };
            const double dwdz{ evaluateStencil(axialStencil, 1, grid) };

            // Axisymmetric strain components
            node.strain.rr = dvdr;
            node.strain.tt = node.v / node.r;
            node.strain.zz = dwdz;
            node.strain.rz = 0.5 * (dvdz + dwdr);

            const double trace{
                node.strain.rr +
                node.strain.tt +
                node.strain.zz
            };

            // Hooke's law for isotropic linear elasticity
            node.stress.rr = 2.0 * mu * node.strain.rr + lambda * trace;
            node.stress.tt = 2.0 * mu * node.strain.tt + lambda * trace;
            node.stress.zz = 2.0 * mu * node.strain.zz + lambda * trace;
            node.stress.rz = 2.0 * mu * node.strain.rz;

            // Von Mises equivalent stress
            const double a{ node.stress.rr - node.stress.tt };
            const double b{ node.stress.tt - node.stress.zz };
            const double c{ node.stress.zz - node.stress.rr };

            node.stress.vonMises = std::sqrt(
                0.5 * (a * a + b * b + c * c) +
                3.0 * node.stress.rz * node.stress.rz
            );
        }
    }
}

double PostProcessor::evaluateStencil(const std::vector<Triplet>& stencil, int component, const Grid& grid) const
{
    if (component != 0 && component != 1)
    {
        throw std::invalid_argument{ "Unknown displacement component" };
    }

    double result{};

    for (const Triplet& term : stencil)
    {
        const std::size_t k{ grid.convertIndices(term.i, term.j) };
        const NodeResult& node{ results_.at(k) };

        result += term.value * (component == 0 ? node.v : node.w);
    }

    return result;
}

void PostProcessor::writeCSV(const std::string& filename) const
{
    std::ofstream out{ filename };

    if (!out)
    {
        throw std::runtime_error{ "Cannot open CSV file: " + filename };
    }

    out << std::setprecision(17);

    out << "i,j,r_m,z_m,v_m,w_m,eps_rr,eps_tt,eps_zz,eps_rz,"
        "sigma_rr_Pa,sigma_tt_Pa,sigma_zz_Pa,sigma_rz_Pa,von_mises_Pa\n";

    for (const NodeResult& node : results_)
    {
        out << node.i << ',' << node.j << ','
            << node.r << ',' << node.z << ','
            << node.v << ',' << node.w << ','
            << node.strain.rr << ',' << node.strain.tt << ','
            << node.strain.zz << ',' << node.strain.rz << ','
            << node.stress.rr << ',' << node.stress.tt << ','
            << node.stress.zz << ',' << node.stress.rz << ','
            << node.stress.vonMises << '\n';
    }

    if (!out)
    {
        throw std::runtime_error{ "Failed while writing CSV file: " + filename };
    }
}
