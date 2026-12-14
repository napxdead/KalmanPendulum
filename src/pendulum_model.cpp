#include "pendulum_model.hpp"

#include <cmath>
#include <random>

namespace kalman_project
{

   ModelParams::ModelParams()
   {
      Q = Mat2x2::zero();
      Q(0, 0) = 1e-5;
      Q(1, 1) = 1e-4;
      R = Mat1x1::zero();
      R(0, 0) = 0.01;
   }

   PendulumModel::PendulumModel(const ModelParams &params) : params_(params) {}

   // Правая часть системы ОДУ dx_t/dt = F(x_t) (для RK4 и дискретизации по Эйлеру)
   static Vec2 pendulum_deriv(const Vec2 &x, const ModelParams &p)
   {
      Vec2 dx;
      dx(0, 0) = x(1, 0); // d(theta)/dt = omega
      dx(1, 0) = -p.k * x(1, 0) - (p.g / p.L) * std::sin(x(0, 0)); // d(omega)/dt
      return dx;
   }

   Vec2 PendulumModel::stepTrueRK4(const Vec2 &state) const
   {
      const double dt = params_.dt;
      const Vec2 k1 = pendulum_deriv(state, params_);
      const Vec2 k2 = pendulum_deriv(state + k1 * (dt / 2.0), params_);
      const Vec2 k3 = pendulum_deriv(state + k2 * (dt / 2.0), params_);
      const Vec2 k4 = pendulum_deriv(state + k3 * dt, params_);

      return state + (k1 + k2 * 2.0 + k3 * 2.0 + k4) * (dt / 6.0);
   }

   Vec2 PendulumModel::stepNonlinearEuler(const Vec2 &state) const
   {
      const Vec2 dx = pendulum_deriv(state, params_);
      return state + dx * params_.dt;
   }

   Mat1x2 PendulumModel::matrixH() const
   {
      Mat1x2 H;
      H(0, 0) = 1.0;
      H(0, 1) = 0.0;
      return H;
   }

   const ModelParams &PendulumModel::params() const
   {
      return params_;
   }

   std::vector<SimulationSample> PendulumModel::simulateTrajectory(
      const Vec2 &x0, int num_steps, unsigned int seed) const
   {
      std::vector<SimulationSample> traj;
      traj.reserve(num_steps);

      Vec2 x_true = x0;

      std::mt19937 gen(seed);

      // Распределения для шума процесса w_k ~ N(0, Q_k) и шума измерения v_{k+1} ~ N(0, R_{k+1})
      std::normal_distribution<double> noise_w_theta(0.0, std::sqrt(params_.Q(0, 0)));
      std::normal_distribution<double> noise_w_omega(0.0, std::sqrt(params_.Q(1, 1)));
      std::normal_distribution<double> noise_v(0.0, std::sqrt(params_.R(0, 0)));

      for (int k = 0; k < num_steps; ++k)
      {
         // 1. Шаг детерминированной динамики истинной модели
         x_true = stepTrueRK4(x_true);

         // 2. Добавляем шум процесса w_k (при G_k = E)
         Vec2 w;
         w(0, 0) = noise_w_theta(gen);
         w(1, 0) = noise_w_omega(gen);
         x_true = x_true + w;

         // 3. Генерируем измерение y_{k+1} = H * x_{k+1} + v_{k+1}
         const double y = x_true(0, 0) + noise_v(gen);

         traj.push_back({ (k + 1) * params_.dt, x_true, y });
      }

      return traj;
   }

} // namespace kalman_project