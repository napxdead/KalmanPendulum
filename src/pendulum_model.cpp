#include "pendulum_model.hpp"

namespace kalman_project
{

    ModelParams::ModelParams() {
        Q = Mat2x2::zero();
        Q(0, 0) = 1e-5;
        Q(1, 1) = 1e-4;
        R = Mat1x1::zero();
        R(0, 0) = 0.01;
    }

    PendulumModel::PendulumModel(const ModelParams &params) : params_(params) {}

    Vec2 PendulumModel::stepTrueRK4(const Vec2 &state) const {
        return state; // Заглушка
    }

    Vec2 PendulumModel::stepNonlinearEuler(const Vec2 &state) const {
        return state; // Заглушка
    }

    Mat2x2 PendulumModel::linearMatrixF() const {
        return Mat2x2::identity(); // Заглушка
    }

    Mat1x2 PendulumModel::matrixH() const {
        return Mat1x2::zero(); // Заглушка
    }

    const ModelParams &PendulumModel::params() const {
        return params_;
    }

    std::vector<SimulationSample> PendulumModel::simulateTrajectory(const Vec2 &x0, int num_steps, unsigned int seed) const {
        std::vector<SimulationSample> traj;
        for (int i = 0; i < num_steps; ++i) {
            traj.push_back({ (i + 1) * params_.dt, x0, 0.0 });
        }
        return traj;
    }

} // namespace kalman_project