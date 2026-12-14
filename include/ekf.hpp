#pragma once

#include "filter_interface.hpp"
#include "pendulum_model.hpp"

#include <cstddef>
#include <stdexcept>

namespace kalman_project
{

   // Расширенный дискретный фильтр Калмана (Задача 6.4 из пособия).
   class ExtendedKalmanFilter : public IFilter
   {
   public:
      // Ссылка на модель должна оставаться валидной на протяжении жизни фильтра.
      explicit ExtendedKalmanFilter(const PendulumModel &model);

      void init(const Vec2 &x0, const Mat2x2 &P0) override;
      void predict() override;
      void update(double y) override;

      // Алгоритм фильтрации для вектора измерений y(k+1) размерности MeasDim (1, 2, ...).
      template <std::size_t MeasDim>
      void update(
         const Matrix<MeasDim, 1> &y,
         const Matrix<MeasDim, 2> &H,
         const Matrix<MeasDim, MeasDim> &R)
      {
         if (!initialized_)
         {
            throw std::logic_error("ExtendedKalmanFilter::update(): фильтр не инициализирован.");
         }

         // 1. Вектор обновления (невязка): epsilon(k+1) = y(k+1) - H * x(k+1|k).
         const Matrix<MeasDim, 1> epsilon = y - H * x_;

         // 2. Ковариация невязки: B(k+1) = H * P(k+1|k) * H^T + R_{k+1}
         //    (матрица под обращением в (6.56); в Гл. 9.6 обозначена через B).
         const Matrix<MeasDim, MeasDim> B = H * P_ * H.transpose() + R;

         // 3. Коэффициент усиления Калмана: K_{k+1} = P(k+1|k) * H^T * B(k+1)^{-1} (формула 6.56).
         //    При вырожденной B метод inverse() бросит std::runtime_error.
         const Matrix<2, MeasDim> K = P_ * H.transpose() * B.inverse();

         // 4. Оценка фильтрации: x(k+1|k+1) = x(k+1|k) + K_{k+1} * epsilon(k+1) (формула 6.54).
         x_ = x_ + K * epsilon;

         // 5. Ковариационная матрица ошибки фильтрации P(k+1|k+1) по стабилизированной
         //    форме Джозефа (алгебраически эквивалентна (6.55): P = (E - K * H) * P(k+1|k)):
         //    P(k+1|k+1) = (E - K * H) * P(k+1|k) * (E - K * H)^T + K * R * K^T.
         const Mat2x2 E = Mat2x2::identity();
         const Mat2x2 E_minus_KH = E - K * H;
         P_ = E_minus_KH * P_ * E_minus_KH.transpose() + K * R * K.transpose();

         // Явная симметризация для устранения погрешности округления на уровне 1e-16.
         const double off_diag = 0.5 * (P_(0, 1) + P_(1, 0));
         P_(0, 1) = off_diag;
         P_(1, 0) = off_diag;
      }

      Vec2 state() const override;
      Mat2x2 covariance() const override;

   private:
      // Вычисляет аналитический якобиан Phi(x) = \nabla_x^T f(x) в точке x (формула 6.53).
      Mat2x2 computeJacobianPhi(const Vec2 &x) const;

      const PendulumModel &model_;
      Vec2 x_;
      Mat2x2 P_;
      bool initialized_ = false;
   };

} // namespace kalman_project