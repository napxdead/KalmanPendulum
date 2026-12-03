#pragma once

#include <array>
#include <cstddef>
#include <stdexcept>

template <std::size_t R, std::size_t C, typename T = double>
struct Matrix {
    std::array<T, R *C> data{};

    // Доступ к элементам
    T &operator()(std::size_t r, std::size_t c) { return data[r * C + c]; }
    const T &operator()(std::size_t r, std::size_t c) const { return data[r * C + c]; }

    // Единичная матрица (только для квадратных)
    static Matrix identity() {
        static_assert(R == C, "Identity matrix must be square");
        Matrix m;
        for (std::size_t i = 0; i < R; ++i) m(i, i) = T(1);
        return m;
    }

    // Сложение
    Matrix operator+(const Matrix &other) const {
        Matrix res;
        for (std::size_t i = 0; i < R * C; ++i) res.data[i] = data[i] + other.data[i];
        return res;
    }

    // Умножение матриц (R x C) * (C x K) -> (R x K)
    template <std::size_t K>
    Matrix<R, K, T> operator*(const Matrix<C, K, T> &other) const {
        Matrix<R, K, T> res;
        for (std::size_t i = 0; i < R; ++i) {
            for (std::size_t j = 0; j < K; ++j) {
                T sum = T(0);
                for (std::size_t k = 0; k < C; ++k) {
                    sum += (*this)(i, k) * other(k, j);
                }
                res(i, j) = sum;
            }
        }
        return res;
    }
};

// Удобные псевдонимы для нашей задачи
using Vec2 = Matrix<2, 1>; // Состояние (угол, угловая скорость)
using Vec1 = Matrix<1, 1>; // Измерение (угол)
using Mat22 = Matrix<2, 2>; // Ковариация P, шум Q