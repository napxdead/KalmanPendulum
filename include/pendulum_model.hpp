#pragma once

#include "matrix.hpp"
#include <vector>
#include <cstddef>

struct PendulumParams {
    double m;  // масса
    double l;  // длина
    double g;  // ускорение свободного падения
    double b;  // коэффициент трения
    double dt; // шаг времени
};

// Шаг симуляции: x_{k+1} = f(x_k, dt)
Vec2 pendulumStep(const Vec2 &x, const PendulumParams &p);

// Генерация траектории ровно из num_steps шагов
// [0] = t_1 = dt, [num_steps-1] = t_M = M * dt
std::vector<Vec2> simulateTrajectory(const Vec2 &x0,
    std::size_t num_steps,
    unsigned seed);