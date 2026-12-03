#include "kalman_filter.hpp"

Vec1 EKF::h(const Vec2 &x) const {
    return Vec1(); // Заглушка
}

Matrix<1, 2> EKF::H(const Vec2 &x) const {
    return Matrix<1, 2>(); // Заглушка
}

void EKF::predict() {
    // Заглушка
}

void EKF::update(const Vec1 &z) {
    // Заглушка
}