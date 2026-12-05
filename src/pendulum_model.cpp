#include "pendulum_model.hpp"
#include <random>
#include <cmath>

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

    // Вспомогательная функция для правой части ОДУ (для RK4)
    static Vec2 pendulum_deriv(const Vec2 &x, const ModelParams &p) {
        Vec2 dx;
        dx(0, 0) = x(1, 0); // d(theta)/dt = omega
        dx(1, 0) = -p.k * x(1, 0) - (p.g / p.L) * std::sin(x(0, 0)); // d(omega)/dt
        return dx;
    }

    Vec2 PendulumModel::stepTrueRK4(const Vec2 &state) const {
        double dt = params_.dt;
        Vec2 k1 = pendulum_deriv(state, params_);
        Vec2 k2 = pendulum_deriv(state + k1 * (dt / 2.0), params_);
        Vec2 k3 = pendulum_deriv(state + k2 * (dt / 2.0), params_);
        Vec2 k4 = pendulum_deriv(state + k3 * dt, params_);

        return state + (k1 + k2 * 2.0 + k3 * 2.0 + k4) * (dt / 6.0);
    }

    Vec2 PendulumModel::stepNonlinearEuler(const Vec2 &state) const {
        Vec2 dx = pendulum_deriv(state, params_);
        return state + dx * params_.dt;
    }

    Mat2x2 PendulumModel::linearMatrixF() const {
        Mat2x2 F;
        F(0, 0) = 1.0;
        F(0, 1) = params_.dt;
        F(1, 0) = -(params_.g / params_.L) * params_.dt;
        F(1, 1) = 1.0 - params_.k * params_.dt;
        return F;
    }

    Mat1x2 PendulumModel::matrixH() const {
        Mat1x2 H;
        H(0, 0) = 1.0;
        H(0, 1) = 0.0;
        return H;
    }

    const ModelParams &PendulumModel::params() const {
        return params_;
    }

    std::vector<SimulationSample> PendulumModel::simulateTrajectory(const Vec2 &x0, int num_steps, unsigned int seed) const {
        std::vector<SimulationSample> traj;
        traj.reserve(num_steps);

        Vec2 x_true = x0;

        // Генератор случайных чисел
        std::mt19937 gen(seed);

        // Распределения для шумов процесса (Q) и измерения (R)
        std::normal_distribution<double> noise_theta(0.0, std::sqrt(params_.Q(0, 0)));
        std::normal_distribution<double> noise_omega(0.0, std::sqrt(params_.Q(1, 1)));
        std::normal_distribution<double> noise_z(0.0, std::sqrt(params_.R(0, 0)));

        for (int i = 0; i < num_steps; ++i) {
            // 1. Шаг истинной модели
            x_true = stepTrueRK4(x_true);

            // 2. Добавляем шум процесса
            Vec2 v;
            v(0, 0) = noise_theta(gen);
            v(1, 0) = noise_omega(gen);
            x_true = x_true + v;

            // 3. Генерируем измерение (угол + шум)
            double z = x_true(0, 0) + noise_z(gen);

            traj.push_back({ (i + 1) * params_.dt, x_true, z });
        }

        return traj;
    }

} // namespace kalman_project