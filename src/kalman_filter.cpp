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
        // 1. Экстраполяция состояния: x = F * x
        Mat2x2 F = model_.linearMatrixF();
        x_ = F * x_;

        // 2. Экстраполяция ковариации: P = F * P * F^T + Q
        P_ = F * P_ * F.transpose() + model_.params().Q;
    }

    void LinearKalmanFilter::update(double z) {
        // 1. Матрица измерений H и шум R
        Mat1x2 H = model_.matrixH();
        Mat1x1 R = model_.params().R;

        // 2. Невязка (innovation): y = z - H * x
        Mat1x1 y;
        y(0, 0) = z - (H * x_)(0, 0);

        // 3. Ковариация невязки: S = H * P * H^T + R
        Mat1x1 S = H * P_ * H.transpose() + R;

        // 4. Коэффициент усиления Калмана: K = P * H^T * S^-1
        Mat2x1 K = P_ * H.transpose() * S.inverse();

        // 5. Обновление оценки состояния: x = x + K * y
        x_ = x_ + K * y;

        // 6. Обновление ковариации: P = (I - K * H) * P
        Mat2x2 I = Mat2x2::identity();
        P_ = (I - K * H) * P_;
    }

    Vec2 LinearKalmanFilter::state() const {
        return x_;
    }

    Mat2x2 LinearKalmanFilter::covariance() const {
        return P_;
    }

} // namespace kalman_project