#include "pendulum_model.hpp"

Vec2 pendulumStep(const Vec2 &x, const PendulumParams &p) {
    return x; // Заглушка: возвращаем то же состояние
}

std::vector<Vec2> simulateTrajectory(const Vec2 &x0, std::size_t num_steps, unsigned seed) {
    // Заглушка: возвращаем вектор правильного размера, как договаривались
    return std::vector<Vec2>(num_steps, x0);
}