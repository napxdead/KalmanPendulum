#include "kalman_filter.hpp"

namespace kalman_project
{

    LinearKalmanFilter::LinearKalmanFilter(const PendulumModel &model) : model_(model) {
        x_ = Vec2::zero();
        P_ = Mat2x2::identity();
    }

    void LinearKalmanFilter::init(const Vec2 &x0, const Mat2x2 &P0) {
        x_ = x0;
        P_ = P0;
    }

    void LinearKalmanFilter::predict() {
        // Заглушка
    }

    void LinearKalmanFilter::update(double z) {
        // Заглушка
    }

    Vec2 LinearKalmanFilter::state() const {
        return x_;
    }

    Mat2x2 LinearKalmanFilter::covariance() const {
        return P_;
    }

} // namespace kalman_project