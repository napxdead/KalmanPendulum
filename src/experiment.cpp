#include "experiment.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <iomanip>
#include <iostream>
#include <locale>
#include <sstream>
#include <stdexcept>

#include "ekf.hpp"
#include "kalman_filter.hpp"

namespace kalman_project
{
   namespace
   {

      struct TrajectoryRow
      {
         double t = 0.0;
         double theta_true = 0.0;
         double omega_true = 0.0;
         double z_meas = 0.0;
         double theta_kf = 0.0;
         double omega_kf = 0.0;
         double theta_ekf = 0.0;
         double omega_ekf = 0.0;
         double sigma_theta_kf = 0.0;
         double sigma_omega_kf = 0.0;
         double sigma_theta_ekf = 0.0;
         double sigma_omega_ekf = 0.0;
      };

      // Определяет корректный путь к папке results независимо от того, запущен .exe
      // из корня проекта (MSVS) или из подкаталога сборки (x64/Debug или x64/Release).
      std::filesystem::path resolveOutputDirectory(const std::string &configured_dir)
      {
         namespace fs = std::filesystem;
         const fs::path direct_path(configured_dir);
         if (fs::exists(direct_path))
         {
            return direct_path;
         }

         const fs::path parent_path = fs::path("..") / ".." / configured_dir;
         if (fs::exists(parent_path))
         {
            return parent_path;
         }

         fs::create_directories(direct_path);
         return direct_path;
      }

      double computeGainPercent(double kf_value, double ekf_value)
      {
         if (kf_value <= 0.0)
         {
            return 0.0;
         }
         return ((kf_value - ekf_value) / kf_value) * 100.0;
      }

      // Подсчитывает число символов (кодовых точек) в строке UTF-8 для ровного выравнивания кириллицы.
      std::size_t utf8Length(const std::string &text)
      {
         std::size_t count = 0;
         for (unsigned char ch : text)
         {
            if ((ch & 0xC0u) != 0x80u)
            {
               ++count;
            }
         }
         return count;
      }

      std::string padRightUtf8(const std::string &text, std::size_t width)
      {
         const std::size_t len = utf8Length(text);
         if (len >= width)
         {
            return text;
         }
         return text + std::string(width - len, ' ');
      }

      void writeTrajectoryCsv(
         const std::filesystem::path &file_path,
         const std::vector<TrajectoryRow> &rows)
      {
         std::ofstream out(file_path);
         if (!out.is_open())
         {
            throw std::runtime_error("Не удалось открыть файл для записи: " + file_path.string());
         }

         // Классическая локаль гарантирует точку в качестве десятичного разделителя в CSV.
         out.imbue(std::locale::classic());
         out << std::setprecision(10);

         out << "t,theta_true,omega_true,z_meas,"
            << "theta_kf,omega_kf,theta_ekf,omega_ekf,"
            << "sigma_theta_kf,sigma_omega_kf,sigma_theta_ekf,sigma_omega_ekf\n";

         for (const TrajectoryRow &row : rows)
         {
            out << row.t << ','
               << row.theta_true << ','
               << row.omega_true << ','
               << row.z_meas << ','
               << row.theta_kf << ','
               << row.omega_kf << ','
               << row.theta_ekf << ','
               << row.omega_ekf << ','
               << row.sigma_theta_kf << ','
               << row.sigma_omega_kf << ','
               << row.sigma_theta_ekf << ','
               << row.sigma_omega_ekf << '\n';
         }
      }

      void writeRmseCsv(
         const std::filesystem::path &file_path,
         const std::vector<double> &time_grid,
         const std::vector<double> &rmse_theta_kf,
         const std::vector<double> &rmse_omega_kf,
         const std::vector<double> &rmse_theta_ekf,
         const std::vector<double> &rmse_omega_ekf,
         const std::vector<double> &mean_sigma_theta_ekf,
         const std::vector<double> &mean_sigma_omega_ekf)
      {
         std::ofstream out(file_path);
         if (!out.is_open())
         {
            throw std::runtime_error("Не удалось открыть файл для записи: " + file_path.string());
         }

         out.imbue(std::locale::classic());
         out << std::setprecision(10);

         out << "t,rmse_theta_kf,rmse_omega_kf,"
            << "rmse_theta_ekf,rmse_omega_ekf,"
            << "mean_sigma_theta_ekf,mean_sigma_omega_ekf\n";

         const std::size_t steps = time_grid.size();
         for (std::size_t m = 0; m < steps; ++m)
         {
            out << time_grid[m] << ','
               << rmse_theta_kf[m] << ','
               << rmse_omega_kf[m] << ','
               << rmse_theta_ekf[m] << ','
               << rmse_omega_ekf[m] << ','
               << mean_sigma_theta_ekf[m] << ','
               << mean_sigma_omega_ekf[m] << '\n';
         }
      }

   } // namespace

   std::vector<ExperimentMode> defaultExperimentModes()
   {
      return {
          { "small",  "Валидация (малые углы)",     10.0,  0.0 },
          { "medium", "Умеренная нелинейность",     60.0,  0.0 },
          { "large",  "Сильная нелинейность",       150.0, 0.0 }
      };
   }

   ModeSummary runModeExperiment(
      const PendulumModel &model,
      const ExperimentMode &mode,
      const ExperimentConfig &config)
   {
      if (config.num_steps <= 0 || config.num_runs <= 0)
      {
         throw std::invalid_argument("Число шагов и число прогонов Монте-Карло должны быть положительными.");
      }

      const std::size_t M = static_cast<std::size_t>(config.num_steps);
      const std::size_t N = static_cast<std::size_t>(config.num_runs);

      const double theta0_rad = mode.theta0_deg * kPi / 180.0;
      Vec2 x0;
      x0(0, 0) = theta0_rad;
      x0(1, 0) = mode.omega0;

      Mat2x2 P0 = Mat2x2::zero();
      P0(0, 0) = config.init_var_theta;
      P0(1, 1) = config.init_var_omega;

      std::vector<double> time_grid(M, 0.0);
      std::vector<double> sum_sq_err_theta_kf(M, 0.0);
      std::vector<double> sum_sq_err_omega_kf(M, 0.0);
      std::vector<double> sum_sq_err_theta_ekf(M, 0.0);
      std::vector<double> sum_sq_err_omega_ekf(M, 0.0);
      std::vector<double> sum_var_theta_ekf(M, 0.0);
      std::vector<double> sum_var_omega_ekf(M, 0.0);

      std::vector<TrajectoryRow> first_run_rows;
      first_run_rows.reserve(M);

      for (std::size_t run = 0; run < N; ++run)
      {
         const unsigned int seed = config.base_seed + static_cast<unsigned int>(run);
         const std::vector<SimulationSample> samples =
            model.simulateTrajectory(x0, config.num_steps, seed);

         if (samples.size() != M)
         {
            throw std::runtime_error(
               "simulateTrajectory вернул неожиданное число отсчётов (ожидалось num_steps).");
         }

         // Оба фильтра получают строго одинаковое начальное состояние и одни и те же измерения.
         LinearKalmanFilter kf(model);
         ExtendedKalmanFilter ekf(model);
         kf.init(x0, P0);
         ekf.init(x0, P0);

         for (std::size_t m = 0; m < M; ++m)
         {
            const SimulationSample &sample = samples[m];
            if (run == 0)
            {
               time_grid[m] = sample.t;
            }

            kf.predict();
            kf.update(sample.measurement);

            ekf.predict();
            ekf.update(sample.measurement);

            const Vec2 x_kf = kf.state();
            const Mat2x2 P_kf = kf.covariance();
            const Vec2 x_ekf = ekf.state();
            const Mat2x2 P_ekf = ekf.covariance();

            const double err_theta_kf = sample.true_state(0, 0) - x_kf(0, 0);
            const double err_omega_kf = sample.true_state(1, 0) - x_kf(1, 0);
            const double err_theta_ekf = sample.true_state(0, 0) - x_ekf(0, 0);
            const double err_omega_ekf = sample.true_state(1, 0) - x_ekf(1, 0);

            sum_sq_err_theta_kf[m] += err_theta_kf * err_theta_kf;
            sum_sq_err_omega_kf[m] += err_omega_kf * err_omega_kf;
            sum_sq_err_theta_ekf[m] += err_theta_ekf * err_theta_ekf;
            sum_sq_err_omega_ekf[m] += err_omega_ekf * err_omega_ekf;

            const double var_theta_ekf = std::max(0.0, P_ekf(0, 0));
            const double var_omega_ekf = std::max(0.0, P_ekf(1, 1));
            sum_var_theta_ekf[m] += var_theta_ekf;
            sum_var_omega_ekf[m] += var_omega_ekf;

            if (run == 0)
            {
               TrajectoryRow row;
               row.t = sample.t;
               row.theta_true = sample.true_state(0, 0);
               row.omega_true = sample.true_state(1, 0);
               row.z_meas = sample.measurement;
               row.theta_kf = x_kf(0, 0);
               row.omega_kf = x_kf(1, 0);
               row.theta_ekf = x_ekf(0, 0);
               row.omega_ekf = x_ekf(1, 0);
               row.sigma_theta_kf = std::sqrt(std::max(0.0, P_kf(0, 0)));
               row.sigma_omega_kf = std::sqrt(std::max(0.0, P_kf(1, 1)));
               row.sigma_theta_ekf = std::sqrt(var_theta_ekf);
               row.sigma_omega_ekf = std::sqrt(var_omega_ekf);
               first_run_rows.push_back(row);
            }
         }
      }

      std::vector<double> rmse_theta_kf(M, 0.0);
      std::vector<double> rmse_omega_kf(M, 0.0);
      std::vector<double> rmse_theta_ekf(M, 0.0);
      std::vector<double> rmse_omega_ekf(M, 0.0);
      std::vector<double> mean_sigma_theta_ekf(M, 0.0);
      std::vector<double> mean_sigma_omega_ekf(M, 0.0);

      double sum_rmse_theta_kf = 0.0;
      double sum_rmse_omega_kf = 0.0;
      double sum_rmse_theta_ekf = 0.0;
      double sum_rmse_omega_ekf = 0.0;
      double sum_rmse_total_kf = 0.0;
      double sum_rmse_total_ekf = 0.0;

      const double inv_N = 1.0 / static_cast<double>(N);
      for (std::size_t m = 0; m < M; ++m)
      {
         const double mse_theta_kf = sum_sq_err_theta_kf[m] * inv_N;
         const double mse_omega_kf = sum_sq_err_omega_kf[m] * inv_N;
         const double mse_theta_ekf = sum_sq_err_theta_ekf[m] * inv_N;
         const double mse_omega_ekf = sum_sq_err_omega_ekf[m] * inv_N;

         rmse_theta_kf[m] = std::sqrt(mse_theta_kf);
         rmse_omega_kf[m] = std::sqrt(mse_omega_kf);
         rmse_theta_ekf[m] = std::sqrt(mse_theta_ekf);
         rmse_omega_ekf[m] = std::sqrt(mse_omega_ekf);

         mean_sigma_theta_ekf[m] = std::sqrt(sum_var_theta_ekf[m] * inv_N);
         mean_sigma_omega_ekf[m] = std::sqrt(sum_var_omega_ekf[m] * inv_N);

         sum_rmse_theta_kf += rmse_theta_kf[m];
         sum_rmse_omega_kf += rmse_omega_kf[m];
         sum_rmse_theta_ekf += rmse_theta_ekf[m];
         sum_rmse_omega_ekf += rmse_omega_ekf[m];

         // ||x - x_hat||_2^2 = e_theta^2 + e_omega^2, поэтому среднее по N равно mse_theta + mse_omega.
         sum_rmse_total_kf += std::sqrt(mse_theta_kf + mse_omega_kf);
         sum_rmse_total_ekf += std::sqrt(mse_theta_ekf + mse_omega_ekf);
      }

      const std::filesystem::path out_dir = resolveOutputDirectory(config.output_dir);
      writeTrajectoryCsv(out_dir / ("trajectory_" + mode.name + ".csv"), first_run_rows);
      writeRmseCsv(
         out_dir / ("rmse_" + mode.name + ".csv"),
         time_grid,
         rmse_theta_kf,
         rmse_omega_kf,
         rmse_theta_ekf,
         rmse_omega_ekf,
         mean_sigma_theta_ekf,
         mean_sigma_omega_ekf);

      const double inv_M = 1.0 / static_cast<double>(M);

      ModeSummary summary;
      summary.mode_name = mode.name;
      summary.description = mode.description;
      summary.theta0_deg = mode.theta0_deg;

      summary.armse_theta_kf = sum_rmse_theta_kf * inv_M;
      summary.armse_theta_ekf = sum_rmse_theta_ekf * inv_M;
      summary.diff_theta = summary.armse_theta_kf - summary.armse_theta_ekf;
      summary.gain_theta_pct = computeGainPercent(summary.armse_theta_kf, summary.armse_theta_ekf);

      summary.armse_omega_kf = sum_rmse_omega_kf * inv_M;
      summary.armse_omega_ekf = sum_rmse_omega_ekf * inv_M;
      summary.diff_omega = summary.armse_omega_kf - summary.armse_omega_ekf;
      summary.gain_omega_pct = computeGainPercent(summary.armse_omega_kf, summary.armse_omega_ekf);

      summary.armse_total_kf = sum_rmse_total_kf * inv_M;
      summary.armse_total_ekf = sum_rmse_total_ekf * inv_M;
      summary.gain_total_pct = computeGainPercent(summary.armse_total_kf, summary.armse_total_ekf);

      return summary;
   }

   std::vector<ModeSummary> runAllExperiments(
      const PendulumModel &model,
      const ExperimentConfig &config)
   {
      const std::vector<ExperimentMode> modes = defaultExperimentModes();
      std::vector<ModeSummary> summaries;
      summaries.reserve(modes.size());

      for (const ExperimentMode &mode : modes)
      {
         summaries.push_back(runModeExperiment(model, mode, config));
      }

      writeArmseTableCsv(summaries, config.output_dir);
      return summaries;
   }

   void writeArmseTableCsv(
      const std::vector<ModeSummary> &summaries,
      const std::string &output_dir)
   {
      const std::filesystem::path out_dir = resolveOutputDirectory(output_dir);
      const std::filesystem::path file_path = out_dir / "armse_table.csv";

      std::ofstream out(file_path);
      if (!out.is_open())
      {
         throw std::runtime_error("Не удалось открыть файл для записи: " + file_path.string());
      }

      out.imbue(std::locale::classic());
      out << std::setprecision(10);

      out << "mode,theta0_deg,"
         << "armse_theta_kf,armse_theta_ekf,diff_theta,gain_theta_pct,"
         << "armse_omega_kf,armse_omega_ekf,diff_omega,gain_omega_pct,"
         << "armse_total_kf,armse_total_ekf,gain_total_pct\n";

      for (const ModeSummary &s : summaries)
      {
         out << s.mode_name << ','
            << s.theta0_deg << ','
            << s.armse_theta_kf << ','
            << s.armse_theta_ekf << ','
            << s.diff_theta << ','
            << s.gain_theta_pct << ','
            << s.armse_omega_kf << ','
            << s.armse_omega_ekf << ','
            << s.diff_omega << ','
            << s.gain_omega_pct << ','
            << s.armse_total_kf << ','
            << s.armse_total_ekf << ','
            << s.gain_total_pct << '\n';
      }
   }

   void printArmseTableConsole(const std::vector<ModeSummary> &summaries)
   {
      const std::string divider(114, '-');

      std::cout << "\nСводная таблица точности фильтрации (ARMSE, усреднение по Монте-Карло и времени):\n";
      std::cout << divider << '\n';
      std::cout << padRightUtf8("Режим", 10)
         << padRightUtf8("Угол_0", 9)
         << padRightUtf8("ARMSE_th KF", 14)
         << padRightUtf8("ARMSE_th EKF", 14)
         << padRightUtf8("Выигр. th", 12)
         << padRightUtf8("ARMSE_om KF", 14)
         << padRightUtf8("ARMSE_om EKF", 14)
         << padRightUtf8("Выигр. om", 12)
         << padRightUtf8("Выигр. общ.", 13) << '\n';
      std::cout << divider << '\n';

      for (const ModeSummary &s : summaries)
      {
         std::ostringstream deg_ss;
         deg_ss << std::fixed << std::setprecision(0) << s.theta0_deg << " град";

         std::ostringstream th_kf_ss, th_ekf_ss, th_gain_ss;
         th_kf_ss << std::fixed << std::setprecision(5) << s.armse_theta_kf;
         th_ekf_ss << std::fixed << std::setprecision(5) << s.armse_theta_ekf;
         th_gain_ss << std::fixed << std::setprecision(1) << std::showpos << s.gain_theta_pct << '%';

         std::ostringstream om_kf_ss, om_ekf_ss, om_gain_ss, tot_gain_ss;
         om_kf_ss << std::fixed << std::setprecision(5) << s.armse_omega_kf;
         om_ekf_ss << std::fixed << std::setprecision(5) << s.armse_omega_ekf;
         om_gain_ss << std::fixed << std::setprecision(1) << std::showpos << s.gain_omega_pct << '%';
         tot_gain_ss << std::fixed << std::setprecision(1) << std::showpos << s.gain_total_pct << '%';

         std::cout << padRightUtf8(s.mode_name, 10)
            << padRightUtf8(deg_ss.str(), 9)
            << padRightUtf8(th_kf_ss.str(), 14)
            << padRightUtf8(th_ekf_ss.str(), 14)
            << padRightUtf8(th_gain_ss.str(), 12)
            << padRightUtf8(om_kf_ss.str(), 14)
            << padRightUtf8(om_ekf_ss.str(), 14)
            << padRightUtf8(om_gain_ss.str(), 12)
            << padRightUtf8(tot_gain_ss.str(), 13) << '\n';
      }
      std::cout << divider << "\n\n";
   }

} // namespace kalman_project