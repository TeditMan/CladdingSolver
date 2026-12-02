#include <cstddef>
#include <iostream>
#include <stdexcept>

#include "LinearSolver.h"

LinearSolver::LinearSolver(const FDSystem& system)
    : A_(system.rhs().size(), system.rhs().size())
    , b_(system.rhs().size())
{
    for (std::size_t i{}; i < system.rhs().size(); ++i)
    {
        b_[i] = system.rhs()[i];
    }

    std::vector<Eigen::Triplet<double>> eigenTriplets{};
    eigenTriplets.reserve(system.matrix().size());

    for (const Triplet& tr : system.matrix())
    {
        eigenTriplets.emplace_back(tr.i, tr.j, tr.value);
    }

    A_.setFromTriplets(eigenTriplets.begin(), eigenTriplets.end());
}

void LinearSolver::solve()
{
    solver_.compute(A_);

    if (solver_.info() != Eigen::Success)
    {
        throw std::runtime_error{ "SparseLU factorization failed" };
    }

    x_ = solver_.solve(b_);

    if (solver_.info() != Eigen::Success)
    {
        throw std::runtime_error{ "SparseLU solution failed" };
    }
}

void LinearSolver::check()
{
    Eigen::VectorXd residual{ A_ * x_ - b_ };

    std::cout << "Residual norm: " << residual.norm() << '\n';

    const double residualNorm{ residual.norm() };
    const double rhsNorm{ b_.norm() };
    const double relativeResidual{ rhsNorm > 0.0 ? residualNorm / rhsNorm : residualNorm };

    std::cout << "Relative residual: " << relativeResidual << '\n';
}
