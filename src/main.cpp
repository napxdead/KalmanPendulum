#include "experiment.hpp"
#include <windows.h>
#include <filesystem>
#include <iomanip>
#include <iostream>
#include <string>
#include <vector>
#include <sstream>

namespace
{
   const char *sensorModeLabel(kalman_project::SensorMode mode)
   {
      switch (mode)
      {
         case kalman_project::SensorMode::OneSensorAngle:
            return "1 (theta)";
         case kalman_project::SensorMode::TwoSensorsAngleOmega:
            return "2 (th+om)";
         default:
            return "unknown";
      }
   }
} // namespace

int main()
{
   SetConsoleOutputCP(CP_UTF8);
   SetConsoleCP(CP_UTF8);

   using namespace kalman_project;

   try
   {
      std::filesystem::create_directories("results");

      ModelParams base_params;
      base_params.g = 9.81;
      base_params.L = 1.0;
      base_params.k = 0.2;
      base_params.dt = 0.01;
      base_params.Q(0, 0) = 1e-6;
      base_params.Q(1, 1) = 1e-4;
      base_params.R(0, 0) = 0.01;

      ModelParams high_r_params = base_params;
      high_r_params.R(0, 0) = 0.09; // Увеличенная дисперсия шума датчика угла (sigma = 0.3 рад)

      ModelParams high_q_params = base_params;
      high_q_params.Q(0, 0) = 1e-4;
      high_q_params.Q(1, 1) = 1e-2; // Увеличенный шум процесса

      Vec2 x0_true;
      x0_true(0, 0) = 1.0472; // ~60 град
      x0_true(1, 0) = 0.0;

      Vec2 x0_est;
      x0_est(0, 0) = 0.0;
      x0_est(1, 0) = 0.0;

      Mat2x2 P0 = Mat2x2::identity();

      const double r_omega = 0.04;
      const int num_steps = 200;
      const int mc_runs = 1000;
      const unsigned int common_seed = 100u;

      std::vector<EkfExperimentConfig> configs = {
          // Базовая конфигурация EKF (1 датчик, номинальные Q и R)
          {
              "ekf_base_1s",
              x0_true, x0_est, P0,
              base_params, base_params,
              SensorMode::OneSensorAngle, r_omega,
              num_steps, mc_runs, common_seed
          },
          // Серия шумов: повышенный шум измерения R
          {
              "ekf_high_R_1s",
              x0_true, x0_est, P0,
              high_r_params, high_r_params,
              SensorMode::OneSensorAngle, r_omega,
              num_steps, mc_runs, common_seed
          },
          // Серия шумов: повышенный шум процесса Q
          {
              "ekf_high_Q_1s",
              x0_true, x0_est, P0,
              high_q_params, high_q_params,
              SensorMode::OneSensorAngle, r_omega,
              num_steps, mc_runs, common_seed
          },
          // Серия датчиков: 2 датчика при номинальных шумах
          {
              "ekf_base_2s",
              x0_true, x0_est, P0,
              base_params, base_params,
              SensorMode::TwoSensorsAngleOmega, r_omega,
              num_steps, mc_runs, common_seed
          },
          // Кросс-проверка: 2 датчика при повышенном шуме измерения угла R
          {
              "ekf_high_R_2s",
              x0_true, x0_est, P0,
              high_r_params, high_r_params,
              SensorMode::TwoSensorsAngleOmega, r_omega,
              num_steps, mc_runs, common_seed
          }
      };

      std::vector<EkfExperimentResult> results;
      results.reserve(configs.size());

      for (const auto &cfg : configs)
      {
         EkfExperimentResult res = runEkfMonteCarlo(cfg);
         saveEkfResultCsv(res, "results/" + cfg.name);
         results.push_back(res);
      }
      std::cout << std::left
         << std::setw(18) << "Конфигурация      "
         << std::setw(18) << "Датчики       "
         << std::setw(16) << "Q_11 / R_00"
         << std::setw(16) << "ARMSE_theta"
         << std::setw(16) << "ARMSE_omega" << "\n";
      std::cout << std::string(80, '-') << "\n";

      for (std::size_t i = 0; i < configs.size(); ++i)
      {
         const auto &cfg = configs[i];
         const auto &res = results[i];

         std::ostringstream qr_stream;
         qr_stream << std::defaultfloat << std::setprecision(3)
            << cfg.filter_params.Q(1, 1) << " / " << cfg.filter_params.R(0, 0);

         std::cout << std::left
            << std::setw(18) << res.name
            << std::setw(14) << sensorModeLabel(res.sensor_mode)
            << std::setw(16) << qr_stream.str()
            << std::setw(16) << std::fixed << std::setprecision(6) << res.armse_theta
            << std::setw(16) << std::fixed << std::setprecision(6) << res.armse_omega << "\n";
      }

      std::cout << "\nCSV-файлы сохранены в каталог results/\n";
      return 0;
   }
   catch (const std::exception &ex)
   {
      std::cerr << "Ошибка выполнения: " << ex.what() << "\n";
      return 1;
   }
}