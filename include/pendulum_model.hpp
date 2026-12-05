#pragma once
#include "matrix.hpp"
#include <vector>

namespace kalman_project
{

    struct ModelParams {
        double g = 9.81;
        double L = 1.0;
        double k = 0.2;
        double dt = 0.01;
        Mat2x2 Q;
        Mat1x1 R;
        ModelParams();
    };

    struct SimulationSample {
        double t;
        Vec2 true_state;
        double measurement;
    };

    class PendulumModel {
    public:
        explicit PendulumModel(const ModelParams &params);

        Vec2 stepTrueRK4(const Vec2 &state) const;
        Vec2 stepNonlinearEuler(const Vec2 &state) const;
        Mat2x2 linearMatrixF() const;
        Mat1x2 matrixH() const;
        const ModelParams &params() const;

        std::vector<SimulationSample> simulateTrajectory(
            const Vec2 &x0, int num_steps, unsigned int seed) const;

    private:
        ModelParams params_;
    };

} // namespace kalman_project