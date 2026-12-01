
#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "Grid.h"
#include "InputData.h"
#include "Triplet.h"

struct Strain
{
    double rr{};
    double tt{};
    double zz{};
    double rz{};
};

struct Stress
{
    double rr{};
    double tt{};
    double zz{};
    double rz{};
    double vonMises{};
};

struct NodeResult
{
    std::size_t i{};
    std::size_t j{};

    double r{};
    double z{};

    double v{};
    double w{};

    Strain strain{};
    Stress stress{};
};

class PostProcessor
{
public:
    PostProcessor(const Grid& grid, const InputData& input, const Eigen::VectorXd& x);

    const std::vector<NodeResult>& results() const { return results_; }
    void writeCSV(const std::string& filename) const;

private:
    double evaluateStencil(const std::vector<Triplet>& stencil, int component, const Grid& grid) const;

    std::vector<NodeResult> results_{};
};
