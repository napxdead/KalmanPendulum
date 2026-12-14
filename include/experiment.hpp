#pragma once

#include "pendulum_model.hpp"
#include "ekf.hpp"
#include <string>
#include <vector>

namespace kalman_project
{

   enum class SensorMode
   {
      OneSensorAngle,     // Измеряется только угол theta (1 датчик)
      TwoSensorsAngleOmega // Измеряются угол theta и скорость omega (2 датчика)
   };

   struct EkfExperimentConfig
   {
      std::string name;
      Vec2 x0_true;
      Vec2 x0_est;
      Mat2x2 P0;
      ModelParams true_params;   // Параметры для генерации истинной траектории и шумов
      ModelParams filter_params; // Параметры, используемые внутри EKF (Q, R, dt, g, L, k)
      SensorMode sensor_mode = SensorMode::OneSensorAngle;
      double r_omega = 0.04;     // Дисперсия шума 2-го датчика (угловая скорость), если включён
      int num_steps = 200;
      int monte_carlo_runs = 1000;
      unsigned int base_seed = 42u;
   };

   struct StepMetrics
   {
      double time = 0.0;
      double rmse_theta = 0.0;
      double rmse_omega = 0.0;
      double sigma_theta = 0.0; // Среднее sqrt(P_00) по прогонам
      double sigma_omega = 0.0; // Среднее sqrt(P_11) по прогонам
   };

   struct SampleTrajectoryPoint
   {
      double time = 0.0;
      double theta_true = 0.0;
      double omega_true = 0.0;
      double z_theta = 0.0;
      double z_omega = 0.0; // 0.0 в режиме одного датчика
      double theta_ekf = 0.0;
      double omega_ekf = 0.0;
   };

   struct EkfExperimentResult
   {
      std::string name;
      SensorMode sensor_mode = SensorMode::OneSensorAngle;
      double armse_theta = 0.0;
      double armse_omega = 0.0;
      std::vector<StepMetrics> step_metrics;
      std::vector<SampleTrajectoryPoint> sample_trajectory; // Первый прогон для визуализации
   };

   EkfExperimentResult runEkfMonteCarlo(const EkfExperimentConfig &cfg);
   void saveEkfResultCsv(const EkfExperimentResult &res, const std::string &prefix_path);

} // namespace kalman_project