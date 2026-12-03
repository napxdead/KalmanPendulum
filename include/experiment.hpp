#pragma once

#include <string>
#include <vector>

#include "pendulum_model.hpp"

namespace kalman_project
{

// Параметры отдельного режима моделирования.
   struct ExperimentMode
   {
      std::string name;        // Идентификатор режима для имён CSV-файлов ("small", "medium", "large")
      std::string description; // Пояснение режима на русском языке для консольного отчёта
      double theta0_deg = 0.0; // Начальный угол отклонения (градусы)
      double omega0 = 0.0;     // Начальная угловая скорость (рад/с)
   };

   // Общие настройки прогонов Монте-Карло и экспорта результатов.
   struct ExperimentConfig
   {
      int num_steps = 1000;            // Число шагов дискретизации M (при dt = 0.01 с -> T = 10.0 с)
      int num_runs = 200;              // Число независимых реализаций Монте-Карло N
      unsigned int base_seed = 42u;    // Базовое зерно генератора (прогон i получает base_seed + i)
      double init_var_theta = 0.1;     // Начальная дисперсия ошибки по углу P_{0|0}(0, 0)
      double init_var_omega = 0.1;     // Начальная дисперсия ошибки по скорости P_{0|0}(1, 1)
      std::string output_dir = "results"; // Каталог для сохранения CSV-файлов
   };

   // Сводные метрики точности ARMSE для одного режима.
   struct ModeSummary
   {
      std::string mode_name;
      std::string description;
      double theta0_deg = 0.0;

      double armse_theta_kf = 0.0;
      double armse_theta_ekf = 0.0;
      double diff_theta = 0.0;
      double gain_theta_pct = 0.0;

      double armse_omega_kf = 0.0;
      double armse_omega_ekf = 0.0;
      double diff_omega = 0.0;
      double gain_omega_pct = 0.0;

      double armse_total_kf = 0.0;
      double armse_total_ekf = 0.0;
      double gain_total_pct = 0.0;
   };

   // Возвращает три штатных режима эксперимента из контракта: small (10°), medium (60°), large (150°).
   std::vector<ExperimentMode> defaultExperimentModes();

   // Выполняет N прогонов Монте-Карло для заданного режима, сохраняет trajectory_<mode>.csv и rmse_<mode>.csv.
   ModeSummary runModeExperiment(
      const PendulumModel &model,
      const ExperimentMode &mode,
      const ExperimentConfig &config = ExperimentConfig{ });

  // Запускает все штатные режимы и сохраняет сводную таблицу armse_table.csv.
   std::vector<ModeSummary> runAllExperiments(
      const PendulumModel &model,
      const ExperimentConfig &config = ExperimentConfig{ });

  // Записывает сводную таблицу ARMSE в CSV-файл по контракту.
   void writeArmseTableCsv(
      const std::vector<ModeSummary> &summaries,
      const std::string &output_dir = "results");

  // Выводит сводную таблицу ARMSE в консоль в UTF-8.
   void printArmseTableConsole(const std::vector<ModeSummary> &summaries);

} // namespace kalman_project