#pragma once
#include <cstddef>
#include <stdexcept>
#include <cmath>
#include <array>

namespace kalman_project
{

    constexpr double kPi = 3.14159265358979323846;

    template <std::size_t Rows, std::size_t Cols>
    class Matrix {
    private:
        std::array<double, Rows *Cols> data_{};
    public:
        Matrix() { data_.fill(0.0); }

        double &operator()(std::size_t r, std::size_t c) { return data_[r * Cols + c]; }
        double operator()(std::size_t r, std::size_t c) const { return data_[r * Cols + c]; }

        static Matrix<Rows, Cols> zero() { return Matrix<Rows, Cols>(); }

        static Matrix<Rows, Rows> identity() {
            static_assert(Rows == Cols, "Identity only for square matrices");
            Matrix<Rows, Rows> m;
            for (std::size_t i = 0; i < Rows; ++i) m(i, i) = 1.0;
            return m;
        }

        Matrix<Rows, Cols> operator+(const Matrix<Rows, Cols> &rhs) const {
            Matrix<Rows, Cols> res;
            for (std::size_t i = 0; i < Rows * Cols; ++i) res.data_[i] = data_[i] + rhs.data_[i];
            return res;
        }

        Matrix<Rows, Cols> operator-(const Matrix<Rows, Cols> &rhs) const {
            Matrix<Rows, Cols> res;
            for (std::size_t i = 0; i < Rows * Cols; ++i) res.data_[i] = data_[i] - rhs.data_[i];
            return res;
        }

        Matrix<Rows, Cols> operator*(double scalar) const {
            Matrix<Rows, Cols> res;
            for (std::size_t i = 0; i < Rows * Cols; ++i) res.data_[i] = data_[i] * scalar;
            return res;
        }

        template <std::size_t OtherCols>
        Matrix<Rows, OtherCols> operator*(const Matrix<Cols, OtherCols> &rhs) const {
            Matrix<Rows, OtherCols> res;
            for (std::size_t i = 0; i < Rows; ++i) {
                for (std::size_t j = 0; j < OtherCols; ++j) {
                    double sum = 0.0;
                    for (std::size_t k = 0; k < Cols; ++k) {
                        sum += (*this)(i, k) * rhs(k, j);
                    }
                    res(i, j) = sum;
                }
            }
            return res;
        }

        Matrix<Cols, Rows> transpose() const {
            Matrix<Cols, Rows> res;
            for (std::size_t i = 0; i < Rows; ++i)
                for (std::size_t j = 0; j < Cols; ++j)
                    res(j, i) = (*this)(i, j);
            return res;
        }

        double determinant() const {
            static_assert(Rows == Cols, "Determinant requires square matrix");
            if constexpr (Rows == 1) {
                return (*this)(0, 0);
            }
            else if constexpr (Rows == 2) {
                return (*this)(0, 0) * (*this)(1, 1) - (*this)(0, 1) * (*this)(1, 0);
            }
            else {
                throw std::logic_error("Determinant not implemented for this size");
            }
        }

        Matrix<Rows, Rows> inverse() const {
            static_assert(Rows == Cols, "Inverse requires square matrix");
            double det = determinant();
            if (std::abs(det) < 1e-12) throw std::runtime_error("Матрица вырождена");
            Matrix<Rows, Rows> inv;
            if constexpr (Rows == 1) {
                inv(0, 0) = 1.0 / det;
            }
            else if constexpr (Rows == 2) {
                inv(0, 0) = (*this)(1, 1) / det;
                inv(0, 1) = -(*this)(0, 1) / det;
                inv(1, 0) = -(*this)(1, 0) / det;
                inv(1, 1) = (*this)(0, 0) / det;
            }
            return inv;
        }
    };

    using Vec2 = Matrix<2, 1>;
    using Mat2x2 = Matrix<2, 2>;
    using Mat1x2 = Matrix<1, 2>;
    using Mat2x1 = Matrix<2, 1>;
    using Mat1x1 = Matrix<1, 1>;

} // namespace kalman_project