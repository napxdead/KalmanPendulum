#pragma once
#include "matrix.hpp"
#include "pendulum_model.hpp"
#include "filter_interface.hpp"

namespace kalman_project
{

    class LinearKalmanFilter : public IFilter {
    public:
        explicit LinearKalmanFilter(const PendulumModel &model);

        void init(const Vec2 &x0, const Mat2x2 &P0) override;
        void predict() override;
        void update(double z) override;
        Vec2 state() const override;
        Mat2x2 covariance() const override;

    private:
        PendulumModel model_;
        Vec2 x_;
        Mat2x2 P_;
    };

} // namespace kalman_project