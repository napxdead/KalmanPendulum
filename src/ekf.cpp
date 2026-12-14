#include "ekf.hpp"

#include <cmath>
#include <stdexcept>

namespace kalman_project
{

   ExtendedKalmanFilter::ExtendedKalmanFilter(const PendulumModel &model)
      : model_(model), x_(Vec2::zero()), P_(Mat2x2::zero())
   {}

   void ExtendedKalmanFilter::init(const Vec2 &x0, const Mat2x2 &P0)
   {
      x_ = x0;
      P_ = P0;
      initialized_ = true;
   }

   Mat2x2 ExtendedKalmanFilter::computeJacobianPhi(const Vec2 &x) const
   {
      const ModelParams &p = model_.params();
      const double theta = x(0, 0);

      // Дискретная модель перехода f(x_k):
      //   theta_{k+1} = theta_k + omega_k * dt
      //   omega_{k+1} = omega_k + (-k * omega_k - (g / L) * sin(theta_k)) * dt
      // Матрица частных производных Phi(x) = \nabla_x^T f(x):
      //   [ 1,                          dt         ]
      //   [ -(g / L) * cos(theta) * dt, 1 - k * dt ]
      Mat2x2 Phi;
      Phi(0, 0) = 1.0;
      Phi(0, 1) = p.dt;
      Phi(1, 0) = -(p.g / p.L) * std::cos(theta) * p.dt;
      Phi(1, 1) = 1.0 - p.k * p.dt;
      return Phi;
   }

   void ExtendedKalmanFilter::predict()
   {
      if (!initialized_)
      {
         throw std::logic_error("ExtendedKalmanFilter::predict(): фильтр не инициализирован.");
      }

      // 1. Якобиан перехода Phi(x(k|k)) вычисляется в точке текущей оценки x(k|k)
      //    ДО обновления вектора состояния прогнозом (формула 6.53).
      const Mat2x2 Phi = computeJacobianPhi(x_);

      // 2. Экстраполяция состояния: x(k+1|k) = f(x(k|k)) (формула 6.51).
      x_ = model_.stepNonlinearEuler(x_);

      // 3. Ковариация ошибки экстраполяции: P(k+1|k) = Phi * P(k|k) * Phi^T + Q_k,
      //    где G_k = E (единичная матрица) (формула 6.52).
      P_ = Phi * P_ * Phi.transpose() + model_.params().Q;
   }

   void ExtendedKalmanFilter::update(double y)
   {
      Mat1x1 y_meas;
      y_meas(0, 0) = y;
      update(y_meas, model_.matrixH(), model_.params().R);
   }

   Vec2 ExtendedKalmanFilter::state() const
   {
      return x_;
   }

   Mat2x2 ExtendedKalmanFilter::covariance() const
   {
      return P_;
   }

} // namespace kalman_project