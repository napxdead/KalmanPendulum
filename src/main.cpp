#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>

#include <cmath>
#include <exception>
#include <iomanip>
#include <iostream>

#include "experiment.hpp"
#include "pendulum_model.hpp"

int main()
{
   SetConsoleOutputCP(CP_UTF8);
   SetConsoleCP(CP_UTF8);

   try
   {
      using namespace kalman_project;

      const ModelParams params;
      const PendulumModel model(params);
      const ExperimentConfig config;

      std::cout << "=== Сравнение классического KF и Расширенного фильтра Калмана (EKF) ===\n";
      std::cout << "Модель: нелинейный математический маятник с затуханием\n";
      std::cout << std::fixed << std::setprecision(2)
         << "Параметры: g = " << params.g << " м/с^2, L = " << params.L
         << " м, k = " << params.k << " с^-1, dt = " << params.dt
         << " с, шагов M = " << config.num_steps
         << ", прогонов N = " << config.num_runs << "\n\n";

      std::cout << "Выполняется моделирование Монте-Карло по режимам small, medium, large...\n";
      const std::vector<ModeSummary> summaries = runAllExperiments(model, config);

      // Валидационный контроль на малом угле (small): оценки KF и EKF должны быть близки.
      for (const ModeSummary &s : summaries)
      {
         if (s.mode_name == "small")
         {
            std::cout << std::fixed << std::setprecision(6)
               << "[Тест валидации small (10 град)] Разница ARMSE_theta (KF - EKF) = "
               << s.diff_theta << " рад, ARMSE_omega (KF - EKF) = "
               << s.diff_omega << " рад/с.\n";
         }
      }

      printArmseTableConsole(summaries);
      std::cout << "Результаты экспортированы в CSV-файлы в каталоге results/.\n";
      return 0;
   }
   catch (const std::exception &ex)
   {
      std::cerr << "Ошибка выполнения: " << ex.what() << '\n';
      return 1;
   }
}