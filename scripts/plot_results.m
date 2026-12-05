% Скрипт визуализации результатов моделирования KF и EKF
% для нелинейного математического маятника с затуханием.
%
% Считывает CSV-файлы из каталога results/ и сохраняет графики в PNG:
%   1) trajectory_<mode>.png  - оценки угла theta(t) и угловой скорости omega(t);
%   2) confidence_<mode>.png  - ошибки оценивания EKF и доверительный коридор +-2*sigma;
%   3) rmse_<mode>.png        - динамика RMSE(t) по прогонам Монте-Карло;
%   4) armse_comparison.png   - сводная диаграмма ARMSE по всем режимам.

clear;
clc;
close all;

% Определяем путь к каталогу results/ при запуске как из корня проекта,
% так и из подкаталога scripts/.
if exist('results', 'dir')
    results_dir = 'results';
elseif exist(fullfile('..', 'results'), 'dir')
    results_dir = fullfile('..', 'results');
else
    error(['Каталог results/ не найден. Сначала скомпилируйте и запустите ', ...
           'C++-программу KalmanPendulum для генерации CSV-файлов.']);
end

modes = {'small', 'medium', 'large'};
mode_titles = { ...
    'режим small (\theta_0 = 10^\circ, валидация)', ...
    'режим medium (\theta_0 = 60^\circ, умеренная нелинейность)', ...
    'режим large (\theta_0 = 150^\circ, сильная нелинейность)' ...
};

for idx = 1:numel(modes)
    mode = modes{idx};
    mode_label = mode_titles{idx};

    traj_file = fullfile(results_dir, ['trajectory_', mode, '.csv']);
    rmse_file = fullfile(results_dir, ['rmse_', mode, '.csv']);

    if ~exist(traj_file, 'file') || ~exist(rmse_file, 'file')
        error(['Не найдены файлы результатов для режима "', mode, '". ', ...
               'Убедитесь, что C++-программа отработала без ошибок.']);
    end

    % Пропускаем 1-ю строку с заголовками столбцов (смещение 1 строка, 0 столбцов).
    traj = dlmread(traj_file, ',', 1, 0);
    rmse_data = dlmread(rmse_file, ',', 1, 0);

    % Столбцы trajectory_<mode>.csv:
    % 1:t, 2:theta_true, 3:omega_true, 4:z_meas,
    % 5:theta_kf, 6:omega_kf, 7:theta_ekf, 8:omega_ekf,
    % 9:sigma_theta_kf, 10:sigma_omega_kf, 11:sigma_theta_ekf, 12:sigma_omega_ekf
    t = traj(:, 1);
    theta_true = traj(:, 2);
    omega_true = traj(:, 3);
    z_meas = traj(:, 4);
    theta_kf = traj(:, 5);
    omega_kf = traj(:, 6);
    theta_ekf = traj(:, 7);
    omega_ekf = traj(:, 8);
    sigma_theta_ekf = traj(:, 11);
    sigma_omega_ekf = traj(:, 12);

    % -------------------------------------------------------------------------
    % График 1: Траектории состояния theta(t) и omega(t) (единичный прогон)
    % -------------------------------------------------------------------------
    fig1 = figure('visible', 'off', 'position', [100, 100, 1000, 720]);

    subplot(2, 1, 1);
    plot(t, z_meas, '.', 'Color', [0.65, 0.65, 0.65], 'MarkerSize', 4);
    hold on;
    plot(t, theta_true, 'k-', 'LineWidth', 1.8);
    plot(t, theta_kf, 'r--', 'LineWidth', 1.5);
    plot(t, theta_ekf, 'b-', 'LineWidth', 1.5);
    grid on;
    xlabel('Время t, с');
    ylabel('Угол отклонения \theta, рад');
    title(['Оценка угла отклонения \theta(t) — ', mode_label]);
    legend({'Измерения датчика z(t)', 'Истинное значение \theta_{ист}(t)', ...
            'Линейный KF', 'Расширенный EKF'}, 'Location', 'northeast');

    subplot(2, 1, 2);
    plot(t, omega_true, 'k-', 'LineWidth', 1.8);
    hold on;
    plot(t, omega_kf, 'r--', 'LineWidth', 1.5);
    plot(t, omega_ekf, 'b-', 'LineWidth', 1.5);
    grid on;
    xlabel('Время t, с');
    ylabel('Угловая скорость \omega, рад/с');
    title(['Оценка неизмеряемой угловой скорости \omega(t) — ', mode_label]);
    legend({'Истинное значение \omega_{ист}(t)', 'Линейный KF', ...
            'Расширенный EKF'}, 'Location', 'northeast');

    out_traj = fullfile(results_dir, ['trajectory_', mode, '.png']);
    print(fig1, out_traj, '-dpng', '-r200');
    close(fig1);

    % -------------------------------------------------------------------------
    % График 2: Ошибка оценивания EKF и доверительный коридор +-2*sigma
    % -------------------------------------------------------------------------
    err_theta_ekf = theta_true - theta_ekf;
    err_omega_ekf = omega_true - omega_ekf;

    fig2 = figure('visible', 'off', 'position', [100, 100, 1000, 720]);

    subplot(2, 1, 1);
    fill([t; flipud(t)], [2.0 * sigma_theta_ekf; flipud(-2.0 * sigma_theta_ekf)], ...
         [0.85, 0.92, 1.0], 'EdgeColor', 'none');
    hold on;
    plot(t, 2.0 * sigma_theta_ekf, 'b--', 'LineWidth', 1.0);
    plot(t, -2.0 * sigma_theta_ekf, 'b--', 'LineWidth', 1.0);
    plot(t, err_theta_ekf, 'k-', 'LineWidth', 1.2);
    grid on;
    xlabel('Время t, с');
    ylabel('Ошибка по углу e_\theta, рад');
    title(['Ошибка EKF по углу и доверительный коридор \pm 2\sigma_\theta — ', mode_label]);
    legend({'Доверительный коридор \pm 2\sigma_\theta', '+2\sigma_\theta', ...
            '-2\sigma_\theta', 'Ошибка \theta_{ист} - \theta_{EKF}'}, ...
           'Location', 'northeast');

    subplot(2, 1, 2);
    fill([t; flipud(t)], [2.0 * sigma_omega_ekf; flipud(-2.0 * sigma_omega_ekf)], ...
         [0.85, 0.92, 1.0], 'EdgeColor', 'none');
    hold on;
    plot(t, 2.0 * sigma_omega_ekf, 'b--', 'LineWidth', 1.0);
    plot(t, -2.0 * sigma_omega_ekf, 'b--', 'LineWidth', 1.0);
    plot(t, err_omega_ekf, 'k-', 'LineWidth', 1.2);
    grid on;
    xlabel('Время t, с');
    ylabel('Ошибка по скорости e_\omega, рад/с');
    title(['Ошибка EKF по скорости и доверительный коридор \pm 2\sigma_\omega — ', mode_label]);
    legend({'Доверительный коридор \pm 2\sigma_\omega', '+2\sigma_\omega', ...
            '-2\sigma_\omega', 'Ошибка \omega_{ист} - \omega_{EKF}'}, ...
           'Location', 'northeast');

    out_conf = fullfile(results_dir, ['confidence_', mode, '.png']);
    print(fig2, out_conf, '-dpng', '-r200');
    close(fig2);

    % -------------------------------------------------------------------------
    % График 3: Динамика RMSE(t) по ансамблю Монте-Карло (N = 200)
    % -------------------------------------------------------------------------
    % Столбцы rmse_<mode>.csv:
    % 1:t, 2:rmse_theta_kf, 3:rmse_omega_kf,
    % 4:rmse_theta_ekf, 5:rmse_omega_ekf,
    % 6:mean_sigma_theta_ekf, 7:mean_sigma_omega_ekf
    t_rmse = rmse_data(:, 1);
    rmse_theta_kf = rmse_data(:, 2);
    rmse_omega_kf = rmse_data(:, 3);
    rmse_theta_ekf = rmse_data(:, 4);
    rmse_omega_ekf = rmse_data(:, 5);
    mean_sigma_theta_ekf = rmse_data(:, 6);
    mean_sigma_omega_ekf = rmse_data(:, 7);

    fig3 = figure('visible', 'off', 'position', [100, 100, 1000, 720]);

    subplot(2, 1, 1);
    plot(t_rmse, rmse_theta_kf, 'r-', 'LineWidth', 1.6);
    hold on;
    plot(t_rmse, rmse_theta_ekf, 'b-', 'LineWidth', 1.6);
    plot(t_rmse, mean_sigma_theta_ekf, 'k--', 'LineWidth', 1.2);
    grid on;
    xlabel('Время t, с');
    ylabel('RMSE_\theta(t), рад');
    title(['Среднеквадратическая ошибка по углу (200 прогонов) — ', mode_label]);
    legend({'Линейный KF', 'Расширенный EKF', 'Теоретическое СКО EKF (\sigma_\theta)'}, ...
           'Location', 'northeast');

    subplot(2, 1, 2);
    plot(t_rmse, rmse_omega_kf, 'r-', 'LineWidth', 1.6);
    hold on;
    plot(t_rmse, rmse_omega_ekf, 'b-', 'LineWidth', 1.6);
    plot(t_rmse, mean_sigma_omega_ekf, 'k--', 'LineWidth', 1.2);
    grid on;
    xlabel('Время t, с');
    ylabel('RMSE_\omega(t), рад/с');
    title(['Среднеквадратическая ошибка по скорости (200 прогонов) — ', mode_label]);
    legend({'Линейный KF', 'Расширенный EKF', 'Теоретическое СКО EKF (\sigma_\omega)'}, ...
           'Location', 'northeast');

    out_rmse = fullfile(results_dir, ['rmse_', mode, '.png']);
    print(fig3, out_rmse, '-dpng', '-r200');
    close(fig3);

    fprintf('Построены графики для режима %s.\n', mode);
end

% -----------------------------------------------------------------------------
% График 4: Сводная столбчатая диаграмма ARMSE по всем режимам
% -----------------------------------------------------------------------------
armse_file = fullfile(results_dir, 'armse_table.csv');
if exist(armse_file, 'file')
    % Пропускаем 1-ю строку заголовка и 1-й текстовый столбец (имя режима).
    % Столбцы после смещения:
    % 1:theta0_deg, 2:armse_theta_kf, 3:armse_theta_ekf, 4:diff_theta, 5:gain_theta_pct,
    % 6:armse_omega_kf, 7:armse_omega_ekf, 8:diff_omega, 9:gain_omega_pct, ...
    armse_num = dlmread(armse_file, ',', 1, 1);

    fig4 = figure('visible', 'off', 'position', [100, 100, 1000, 460]);
    x_labels = {'small (10^\circ)', 'medium (60^\circ)', 'large (150^\circ)'};

    subplot(1, 2, 1);
    bar([armse_num(:, 2), armse_num(:, 3)]);
    set(gca, 'XTickLabel', x_labels);
    grid on;
    xlabel('Режим начального отклонения');
    ylabel('ARMSE_\theta, рад');
    title('Сравнение ARMSE по углу \theta');
    legend({'Линейный KF', 'Расширенный EKF'}, 'Location', 'northwest');

    subplot(1, 2, 2);
    bar([armse_num(:, 6), armse_num(:, 7)]);
    set(gca, 'XTickLabel', x_labels);
    grid on;
    xlabel('Режим начального отклонения');
    ylabel('ARMSE_\omega, рад/с');
    title('Сравнение ARMSE по скорости \omega');
    legend({'Линейный KF', 'Расширенный EKF'}, 'Location', 'northwest');

    out_bar = fullfile(results_dir, 'armse_comparison.png');
    print(fig4, out_bar, '-dpng', '-r200');
    close(fig4);

    fprintf('Построена сводная диаграмма ARMSE: %s\n', out_bar);
end

fprintf('Визуализация успешно завершена. Все PNG-файлы сохранены в %s/.\n', results_dir);