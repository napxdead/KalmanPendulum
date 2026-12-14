clear; clc; close all;

% 1. Папка results на уровень выше папки scripts
script_dir = fileparts(mfilename("fullpath"));
if isempty(script_dir)
    script_dir = pwd();
end
results_dir = fullfile(fileparts(script_dir), "results");
printf("Папка результатов: %s\n", results_dir);

% 2. Настройка графического бэкенда ДО создания фигур
toolkits = available_graphics_toolkits();
if isunix() && isempty(getenv("DISPLAY")) && any(strcmp(toolkits, "gnuplot"))
    graphics_toolkit("gnuplot");
elseif any(strcmp(toolkits, "qt"))
    graphics_toolkit("qt");
elseif any(strcmp(toolkits, "gnuplot"))
    graphics_toolkit("gnuplot");
end
printf("Используется graphics_toolkit: %s\n", graphics_toolkit());

exp_names = {
    "ekf_base_1s",
    "ekf_high_R_1s",
    "ekf_high_Q_1s",
    "ekf_base_2s",
    "ekf_high_R_2s"
};

rmse_data = struct();
traj_data = struct();

% 3. Загрузка CSV с явным пропуском строки заголовка (строка 0 -> начинаем со строки 1)
for i = 1:numel(exp_names)
    name = exp_names{i};
    rmse_path = fullfile(results_dir, [name "_rmse.csv"]);
    traj_path = fullfile(results_dir, [name "_traj.csv"]);

    if exist(rmse_path, "file") == 2
        raw_rmse = dlmread(rmse_path, ",", 1, 0);
        if ~isempty(raw_rmse) && columns(raw_rmse) >= 5
            r = struct();
            r.time        = raw_rmse(:, 1);
            r.rmse_theta  = raw_rmse(:, 2);
            r.rmse_omega  = raw_rmse(:, 3);
            r.sigma_theta = raw_rmse(:, 4);
            r.sigma_omega = raw_rmse(:, 5);
            rmse_data.(name) = r;
        else
            warning("Файл %s пуст или имеет меньше 5 столбцов.", rmse_path);
        end
    else
        warning("Файл не найден: %s", rmse_path);
    end

    if exist(traj_path, "file") == 2
        raw_traj = dlmread(traj_path, ",", 1, 0);
        if ~isempty(raw_traj) && columns(raw_traj) >= 7
            tr = struct();
            tr.time       = raw_traj(:, 1);
            tr.theta_true = raw_traj(:, 2);
            tr.omega_true = raw_traj(:, 3);
            tr.z_theta    = raw_traj(:, 4);
            tr.z_omega    = raw_traj(:, 5);
            tr.theta_ekf  = raw_traj(:, 6);
            tr.omega_ekf  = raw_traj(:, 7);
            traj_data.(name) = tr;
        else
            warning("Файл %s пуст или имеет меньше 7 столбцов.", traj_path);
        end
    else
        warning("Файл не найден: %s", traj_path);
    end
end

% 4. Влияние шумов Q и R (1 датчик)
noise_keys = {"ekf_base_1s", "ekf_high_R_1s", "ekf_high_Q_1s"};
noise_labels = {
    "Base noise (1 sensor)",
    "High R (1 sensor)",
    "High Q (1 sensor)"
};

if all(cellfun(@(k) isfield(rmse_data, k), noise_keys))
    fig1 = figure("visible", "off", "Name", "EKF noise comparison");
    set(fig1, "paperunits", "inches", "paperposition", [0, 0, 8.5, 5.5]);

    subplot(2, 1, 1);
    hold on; grid on;
    for k = 1:numel(noise_keys)
        d = rmse_data.(noise_keys{k});
        plot(d.time, d.rmse_theta, "LineWidth", 1.8);
    end
    hold off;
    xlabel("Time t, s");
    ylabel("RMSE_{\\theta}, rad");
    title("EKF theta RMSE across noise levels");
    legend(noise_labels, "location", "northeastoutside");

    subplot(2, 1, 2);
    hold on; grid on;
    for k = 1:numel(noise_keys)
        d = rmse_data.(noise_keys{k});
        plot(d.time, d.rmse_omega, "LineWidth", 1.8);
    end
    hold off;
    xlabel("Time t, s");
    ylabel("RMSE_{\\omega}, rad/s");
    title("EKF omega RMSE across noise levels");
    legend(noise_labels, "location", "northeastoutside");

    out1 = fullfile(results_dir, "ekf_noise_rmse.png");
    try
        print(fig1, out1, "-dpng", "-r150");
    catch err
        warning("Ошибка -dpng (%s), пробуем -dpngcairo...", err.message);
        print(fig1, out1, "-dpngcairo", "-r150");
    end_try_catch
    close(fig1);
    printf("Сохранено: %s\n", out1);
else
    warning("График 1 пропущен: загружены не все файлы для noise_keys.");
end

% 5. Влияние числа датчиков (1 vs 2)
sensor_keys = {"ekf_base_1s", "ekf_base_2s", "ekf_high_R_1s", "ekf_high_R_2s"};
sensor_labels = {
    "1 sensor, base noise",
    "2 sensors, base noise",
    "1 sensor, high R",
    "2 sensors, high R"
};

if all(cellfun(@(k) isfield(rmse_data, k), sensor_keys))
    fig2 = figure("visible", "off", "Name", "EKF sensors comparison");
    set(fig2, "paperunits", "inches", "paperposition", [0, 0, 8.5, 5.5]);

    subplot(2, 1, 1);
    hold on; grid on;
    for k = 1:numel(sensor_keys)
        d = rmse_data.(sensor_keys{k});
        plot(d.time, d.rmse_theta, "LineWidth", 1.8);
    end
    hold off;
    xlabel("Time t, s");
    ylabel("RMSE_{\\theta}, rad/s");
    title("EKF theta RMSE: 1 vs 2 sensors");
    legend(sensor_labels, "location", "northeastoutside");

    subplot(2, 1, 2);
    hold on; grid on;
    for k = 1:numel(sensor_keys)
        d = rmse_data.(sensor_keys{k});
        plot(d.time, d.rmse_omega, "LineWidth", 1.8);
    end
    hold off;
    xlabel("Time t, s");
    ylabel("RMSE_{\\omega}, rad/s");
    title("EKF omega RMSE: 1 vs 2 sensors");
    legend(sensor_labels, "location", "northeastoutside");

    out2 = fullfile(results_dir, "ekf_sensors_rmse.png");
    try
        print(fig2, out2, "-dpng", "-r150");
    catch err
        warning("Ошибка -dpng (%s), пробуем -dpngcairo...", err.message);
        print(fig2, out2, "-dpngcairo", "-r150");
    end_try_catch
    close(fig2);
    printf("Сохранено: %s\n", out2);
else
    warning("График 2 пропущен: загружены не все файлы для sensor_keys.");
end

% 6. Траектория и оценка EKF (ekf_base_1s)
if isfield(traj_data, "ekf_base_1s")
    tr = traj_data.ekf_base_1s;
    fig3 = figure("visible", "off", "Name", "EKF base trajectory");
    set(fig3, "paperunits", "inches", "paperposition", [0, 0, 8.5, 5.5]);

    subplot(2, 1, 1);
    hold on; grid on;
    plot(tr.time, tr.theta_true, "LineWidth", 1.8);
    plot(tr.time, tr.theta_ekf, "--", "LineWidth", 1.8);
    plot(tr.time, tr.z_theta, ".", "MarkerSize", 6);
    hold off;
    xlabel("Time t, s");
    ylabel("theta, rad");
    title("Angle theta: true, EKF, measurement");
    legend({"True theta", "EKF theta", "z_{\\theta}"}, "location", "northeastoutside");

    subplot(2, 1, 2);
    hold on; grid on;
    plot(tr.time, tr.omega_true, "LineWidth", 1.8);
    plot(tr.time, tr.omega_ekf, "--", "LineWidth", 1.8);
    hold off;
    xlabel("Time t, s");
    ylabel("omega, rad/s");
    title("Angular velocity omega: true vs EKF");
    legend({"True omega", "EKF omega"}, "location", "northeastoutside");

    out3 = fullfile(results_dir, "ekf_base_trajectory.png");
    try
        print(fig3, out3, "-dpng", "-r150");
    catch err
        warning("Ошибка -dpng (%s), пробуем -dpngcairo...", err.message);
        print(fig3, out3, "-dpngcairo", "-r150");
    end_try_catch
    close(fig3);
    printf("Сохранено: %s\n", out3);
else
    warning("График 3 пропущен: не найден ekf_base_1s в traj_data.");
end