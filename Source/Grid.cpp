#include <stdexcept>

#include "Grid.h"
#include "InputData.h"

Grid::Grid(const InputData& inputData)
    : Nr_(inputData.nodes().Nodes_r_)
    , Nz_(inputData.nodes().Nodes_z_)
    , Ri_(inputData.geometry().innerRadius)
    , Ro_(inputData.geometry().outerRadius)
    , H_(inputData.geometry().height)
{ 
    dr_ = (Ro_ - Ri_) / (Nr_ - 1);
    dz_ = H_ / (Nz_ - 1);
}

std::size_t Grid::convertIndices(std::size_t i, std::size_t j) const
{
    return { Nr_ * j + i };
}
