#pragma once

#include "matrix.hpp"
#include "pendulum_model.hpp"

// Базовый интерфейс (чтобы сокомандник мог подтянуть свой EKF)
class FilterInterface {
public:
    virtual ~FilterInterface() = default;
    virtual void predict() = 0;
    virtual void update(const Vec1 &z) = 0;
};

// Контракт EKF (как ты просил для связи с его кодом)
struct EKF : public FilterInterface {
    Vec2 x;         // Вектор состояния
    Mat22 P;        // Ковариационная матрица ошибки
    Mat22 Q;        // Ковариация шума процесса
    Mat22 R;        // Ковариация шума измерения (упрощенно 2x2 для совместимости)

    PendulumParams params;

    // Функция измерения (h)
    Vec1 h(const Vec2 &x) const;

    // Якобиан измерения (H)
    Matrix<1, 2> H(const Vec2 &x) const;

    // Методы из интерфейса
    void predict() override;
    void update(const Vec1 &z) override;
};