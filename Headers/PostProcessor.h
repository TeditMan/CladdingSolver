#pragma once

#include <cstddef>
#include <string>
#include <vector>

#include <Eigen/Core>

#include "Grid.h"
#include "InputData.h"

struct NodeResult
{
    std::size_t i{};
    std::size_t j{};

    double r{};
    double z{};

    double v{};
    double w{};
};

class PostProcessor
{
public:
    PostProcessor(const Grid& grid, const InputData& input, const Eigen::VectorXd& x);

    const std::vector<NodeResult>& results() const { return results_; }

    void writeCSV(const std::string& filename) const;

private:
    std::vector<NodeResult> results_{};
};
