#include "experiment.hpp"
#include <algorithm>
#include <cmath>
#include <fstream>
#include <iomanip>
#include <random>
#include <stdexcept>

namespace kalman_project
{

   namespace
   {
      void ekfStepOneSensor(
         ExtendedKalmanFilter &ekf,
         double z_theta)
      {
         ekf.predict();
         ekf.update(z_theta);
      }

      void ekfStepTwoSensors(
         const PendulumModel &model,
         Vec2 &x_est,
         Mat2x2 &P_est,
         double z_theta,
         double z_omega,
         double r_omega)
      {
         x_est = model.stepNonlinearEuler(x_est);

         const double dt = model.params().dt;
         const double g_over_L = model.params().g / model.params().L;
         const double damp = model.params().k;
         const double theta = x_est(0, 0);

         Mat2x2 F_jac;
         F_jac(0, 0) = 1.0;
         F_jac(0, 1) = dt;
         F_jac(1, 0) = -g_over_L * std::cos(theta) * dt;
         F_jac(1, 1) = 1.0 - damp * dt;

         P_est = F_jac * P_est * F_jac.transpose() + model.params().Q;

         const double r_theta = model.params().R(0, 0);
         const double s00 = P_est(0, 0) + r_theta;
         const double s01 = P_est(0, 1);
         const double s10 = P_est(1, 0);
         const double s11 = P_est(1, 1) + r_omega;

         const double det = s00 * s11 - s01 * s10;
         if (std::abs(det) < 1e-15)
         {
            throw std::runtime_error("Singular innovation covariance matrix in 2-sensor EKF");
         }

         Mat2x2 S_inv;
         S_inv(0, 0) = s11 / det;
         S_inv(0, 1) = -s01 / det;
         S_inv(1, 0) = -s10 / det;
         S_inv(1, 1) = s00 / det;

         Mat2x2 K = P_est * S_inv;

         Vec2 innov;
         innov(0, 0) = z_theta - x_est(0, 0);
         innov(1, 0) = z_omega - x_est(1, 0);

         x_est = x_est + K * innov;

         Mat2x2 I = Mat2x2::identity();
         P_est = (I - K) * P_est;
      }
   } // namespace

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
      const double sigma_z_omega = std::sqrt(cfg.r_omega);

      for (int run = 0; run < cfg.monte_carlo_runs; ++run)
      {
         const unsigned int run_seed = cfg.base_seed + static_cast<unsigned int>(run) * 7919u;
         std::vector<SimulationSample> traj = true_model.simulateTrajectory(
            cfg.x0_true, cfg.num_steps, run_seed);

         std::mt19937 omega_sensor_rng(run_seed + 104729u);
         std::normal_distribution<double> noise_z_omega(0.0, sigma_z_omega);

         ExtendedKalmanFilter ekf(filter_model);
         ekf.init(cfg.x0_est, cfg.P0);

         Vec2 x_two = cfg.x0_est;
         Mat2x2 P_two = cfg.P0;

         if (run == 0)
         {
            res.sample_trajectory.reserve(cfg.num_steps);
         }

         for (int k = 0; k < cfg.num_steps; ++k)
         {
            const Vec2 &x_true = traj[k].true_state;
            const double z_theta = traj[k].measurement;
            const double z_omega = (cfg.sensor_mode == SensorMode::TwoSensorsAngleOmega)
               ? (x_true(1, 0) + noise_z_omega(omega_sensor_rng))
               : 0.0;

            Vec2 x_hat;
            Mat2x2 P_hat;

            if (cfg.sensor_mode == SensorMode::OneSensorAngle)
            {
               ekfStepOneSensor(ekf, z_theta);
               x_hat = ekf.state();
               P_hat = ekf.covariance();
            }
            else
            {
               ekfStepTwoSensors(filter_model, x_two, P_two, z_theta, z_omega, cfg.r_omega);
               x_hat = x_two;
               P_hat = P_two;
            }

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
                   z_theta,
                   z_omega,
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
      traj_file << "time,theta_true,omega_true,z_theta,z_omega,theta_ekf,omega_ekf\n";
      traj_file << std::setprecision(8);
      for (const auto &p : res.sample_trajectory)
      {
         traj_file << p.time << ","
            << p.theta_true << ","
            << p.omega_true << ","
            << p.z_theta << ","
            << p.z_omega << ","
            << p.theta_ekf << ","
            << p.omega_ekf << "\n";
      }
   }

} // namespace kalman_project