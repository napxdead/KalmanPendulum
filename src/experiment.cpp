#include "experiment.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <random>
#include <stdexcept>

namespace kalman_project
{

   EkfExperimentResult runEkfMonteCarlo(const EkfExperimentConfig &cfg)
   {
      if (cfg.num_steps <= 0 || cfg.monte_carlo_runs <= 0)
      {
         throw std::invalid_argument("num_steps and monte_carlo_runs must be positive");
      }

      PendulumModel true_model(cfg.true_params);
      PendulumModel filter_model(cfg.filter_params);

      EkfExperimentResult res;
      res.name = cfg.name;
      res.sensor_mode = cfg.sensor_mode;
      res.step_metrics.resize(cfg.num_steps);

      std::vector<double> sum_sq_theta(cfg.num_steps, 0.0);
      std::vector<double> sum_sq_omega(cfg.num_steps, 0.0);
      std::vector<double> sum_var_theta(cfg.num_steps, 0.0);
      std::vector<double> sum_var_omega(cfg.num_steps, 0.0);

      const double dt = cfg.true_params.dt;
      const double sigma_v_omega = std::sqrt(cfg.r_omega);

      // Матрица измерений H = E и матрица ковариации шума измерений R_{k+1} для 2 датчиков
      const Mat2x2 H_two = Mat2x2::identity();
      Mat2x2 R_two = Mat2x2::zero();
      R_two(0, 0) = cfg.filter_params.R(0, 0);
      R_two(1, 1) = cfg.r_omega;

      for (int run = 0; run < cfg.monte_carlo_runs; ++run)
      {
         const unsigned int run_seed = cfg.base_seed + static_cast<unsigned int>(run) * 7919u;
         const std::vector<SimulationSample> traj = true_model.simulateTrajectory(
            cfg.x0_true, cfg.num_steps, run_seed);

         std::mt19937 v_omega_rng(run_seed + 104729u);
         std::normal_distribution<double> noise_v_omega(0.0, sigma_v_omega);

         ExtendedKalmanFilter ekf(filter_model);
         ekf.init(cfg.x0_est, cfg.P0);

         if (run == 0)
         {
            res.sample_trajectory.reserve(cfg.num_steps);
         }

         for (int k = 0; k < cfg.num_steps; ++k)
         {
            const Vec2 &x_true = traj[k].true_state;
            const double y_theta = traj[k].y;
            const double y_omega = (cfg.sensor_mode == SensorMode::TwoSensorsAngleOmega)
               ? (x_true(1, 0) + noise_v_omega(v_omega_rng))
               : 0.0;

            ekf.predict();
            if (cfg.sensor_mode == SensorMode::OneSensorAngle)
            {
               ekf.update(y_theta);
            }
            else
            {
               Vec2 y_vec;
               y_vec(0, 0) = y_theta;
               y_vec(1, 0) = y_omega;
               ekf.update(y_vec, H_two, R_two);
            }

            const Vec2 x_hat = ekf.state();
            const Mat2x2 P_hat = ekf.covariance();

            const double err_theta = x_true(0, 0) - x_hat(0, 0);
            const double err_omega = x_true(1, 0) - x_hat(1, 0);

            sum_sq_theta[k] += err_theta * err_theta;
            sum_sq_omega[k] += err_omega * err_omega;
            sum_var_theta[k] += std::max(0.0, P_hat(0, 0));
            sum_var_omega[k] += std::max(0.0, P_hat(1, 1));

            if (run == 0)
            {
               res.sample_trajectory.push_back({
                   traj[k].t,
                   x_true(0, 0),
                   x_true(1, 0),
                   y_theta,
                   y_omega,
                   x_hat(0, 0),
                   x_hat(1, 0)
                  });
            }
         }
      }

      const double M = static_cast<double>(cfg.monte_carlo_runs);
      double armse_th_acc = 0.0;
      double armse_om_acc = 0.0;

      for (int k = 0; k < cfg.num_steps; ++k)
      {
         StepMetrics &m = res.step_metrics[k];
         m.time = (k + 1) * dt;
         m.rmse_theta = std::sqrt(sum_sq_theta[k] / M);
         m.rmse_omega = std::sqrt(sum_sq_omega[k] / M);
         m.sigma_theta = std::sqrt(sum_var_theta[k] / M);
         m.sigma_omega = std::sqrt(sum_var_omega[k] / M);

         armse_th_acc += m.rmse_theta;
         armse_om_acc += m.rmse_omega;
      }

      res.armse_theta = armse_th_acc / static_cast<double>(cfg.num_steps);
      res.armse_omega = armse_om_acc / static_cast<double>(cfg.num_steps);

      return res;
   }

   void saveEkfResultCsv(const EkfExperimentResult &res, const std::string &prefix_path)
   {
      std::ofstream rmse_file(prefix_path + "_rmse.csv");
      rmse_file << "time,rmse_theta,rmse_omega,sigma_theta,sigma_omega\n";
      rmse_file << std::setprecision(8);
      for (const auto &m : res.step_metrics)
      {
         rmse_file << m.time << ","
            << m.rmse_theta << ","
            << m.rmse_omega << ","
            << m.sigma_theta << ","
            << m.sigma_omega << "\n";
      }

      std::ofstream traj_file(prefix_path + "_traj.csv");
      traj_file << "time,theta_true,omega_true,y_theta,y_omega,theta_ekf,omega_ekf\n";
      traj_file << std::setprecision(8);
      for (const auto &p : res.sample_trajectory)
      {
         traj_file << p.time << ","
            << p.theta_true << ","
            << p.omega_true << ","
            << p.y_theta << ","
            << p.y_omega << ","
            << p.theta_ekf << ","
            << p.omega_ekf << "\n";
      }
   }

} // namespace kalman_project