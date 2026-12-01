#pragma once

#include <vector>
#include <Eigen/Sparse>
#include <Eigen/SparseLU>

#include "FDSystem.h"

class LinearSolver
{
public:
	explicit LinearSolver(const FDSystem& system);

	void solve();

	void check();

	const Eigen::VectorXd& getResult() const { return x_; }

private:
	Eigen::SparseMatrix<double> A_{};
	Eigen::VectorXd b_{};
	Eigen::VectorXd x_{};

	Eigen::SparseLU<Eigen::SparseMatrix<double>> solver_{};
};