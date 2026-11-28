#pragma once

#include "matrix.hpp"

namespace kalman_project
{

   class IFilter
   {
   public:
      virtual ~IFilter() = default;
      virtual void init(const Vec2 &x0, const Mat2x2 &P0) = 0;
      virtual void predict() = 0;
      virtual void update(double z) = 0;
      virtual Vec2 state() const = 0;
      virtual Mat2x2 covariance() const = 0;
   };

} // namespace kalman_project