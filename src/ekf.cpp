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

   Mat2x2 ExtendedKalmanFilter::computeJacobianF(const Vec2 &x) const
   {
      const ModelParams &p = model_.params();
      const double theta = x(0, 0);

      // Дискретная модель перехода f(x):
      //   theta_next = theta + omega * dt
      //   omega_next = omega + (-k * omega - (g / L) * sin(theta)) * dt
      // Матрица частных производных df/dx:
      //   [ 1,                          dt         ]
      //   [ -(g / L) * cos(theta) * dt, 1 - k * dt ]
      Mat2x2 F;
      F(0, 0) = 1.0;
      F(0, 1) = p.dt;
      F(1, 0) = -(p.g / p.L) * std::cos(theta) * p.dt;
      F(1, 1) = 1.0 - p.k * p.dt;
      return F;
   }

   void ExtendedKalmanFilter::predict()
   {
      if (!initialized_)
      {
         throw std::logic_error("ExtendedKalmanFilter::predict(): фильтр не инициализирован.");
      }

      // 1. Якобиан вычисляется в точке предыдущей апостериорной оценки x_{m-1|m-1}
      //    ДО обновления вектора состояния прогнозом.
      const Mat2x2 F = computeJacobianF(x_);

      // 2. Нелинейный прогноз состояния: x_{m|m-1} = f(x_{m-1|m-1}).
      x_ = model_.stepNonlinearEuler(x_);

      // 3. Прогноз ковариации ошибки: P_{m|m-1} = F * P_{m-1|m-1} * F^T + Q.
      P_ = F * P_ * F.transpose() + model_.params().Q;
   }

   void ExtendedKalmanFilter::update(double z)
   {
      if (!initialized_)
      {
         throw std::logic_error("ExtendedKalmanFilter::update(): фильтр не инициализирован.");
      }

      const Mat1x2 H = model_.matrixH();
      const Mat1x1 &R = model_.params().R;

      // 1. Невязка измерения (инновация): y_m = z_m - H * x_{m|m-1}.
      Mat1x1 z_meas;
      z_meas(0, 0) = z;
      const Mat1x1 innovation = z_meas - H * x_;

      // 2. Ковариация невязки: S_m = H * P_{m|m-1} * H^T + R.
      const Mat1x1 S = H * P_ * H.transpose() + R;

      // 3. Коэффициент усиления Калмана: K_m = P_{m|m-1} * H^T * S_m^{-1}.
      //    При вырожденной S метод inverse() бросит std::runtime_error.
      const Mat2x1 K = P_ * H.transpose() * S.inverse();

      // 4. Коррекция оценки состояния: x_{m|m} = x_{m|m-1} + K_m * y_m.
      x_ = x_ + K * innovation;

      // 5. Коррекция ковариации по стабилизированной формуле Джозефа:
      //    P_{m|m} = (I - K * H) * P_{m|m-1} * (I - K * H)^T + K * R * K^T.
      const Mat2x2 I = Mat2x2::identity();
      const Mat2x2 I_minus_KH = I - K * H;
      P_ = I_minus_KH * P_ * I_minus_KH.transpose() + K * R * K.transpose();

      // Явная симметризация для устранения погрешности округления на уровне 1e-16.
      const double off_diag = 0.5 * (P_(0, 1) + P_(1, 0));
      P_(0, 1) = off_diag;
      P_(1, 0) = off_diag;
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