#pragma once
#include <RcppEigen.h>

namespace pev {
using Eigen::VectorXd;
using Eigen::MatrixXd;
using Mat = Eigen::Ref<const MatrixXd>;

// X is column-centred. Callers with a fixed design can reuse total = ||X||^2.
MatrixXd scores(Mat X, Mat W);
VectorXd raw(Mat T, double total);
VectorXd qr(Mat T, double total);
VectorXd weights(Mat X, Mat W, double total);
VectorXd cumulative(VectorXd x);
double cpev_qr(Mat X, Mat W, double total);
double cpev_weights(Mat X, Mat W, double total);
void pq(Mat X, Mat P, Mat Q, double total, double& value, VectorXd& comp);
}
