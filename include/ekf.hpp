#pragma once

#include "filter_interface.hpp"
#include "pendulum_model.hpp"

namespace kalman_project
{

// Расширенный фильтр Калмана 1-го порядка (EKF) для нелинейной модели маятника.
   class ExtendedKalmanFilter : public IFilter
   {
   public:
       // Ссылка на модель должна оставаться валидной на протяжении жизни фильтра.
      explicit ExtendedKalmanFilter(const PendulumModel &model);

      void init(const Vec2 &x0, const Mat2x2 &P0) override;
      void predict() override;
      void update(double z) override;

      Vec2 state() const override;
      Mat2x2 covariance() const override;

   private:
       // Вычисляет аналитическую матрицу Якоби F_m = df/dx в заданной точке x.
      Mat2x2 computeJacobianF(const Vec2 &x) const;

      const PendulumModel &model_;
      Vec2 x_;
      Mat2x2 P_;
      bool initialized_ = false;
   };

} // namespace kalman_project