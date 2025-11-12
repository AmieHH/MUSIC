% AOA数据对比分析代码
% 计算data.angl和data.label_dist_angl(:,2)的MAE和RMSE，并绘制对比图

% 提取两个AOA数据集
%aoa_calculated = data.angl;                    % 计算得到的AOA数据
aoa_reference = data.label_dist_angl(:, 2);    % 参考AOA数据（第二列）
music_file_path = 'data_wood_test_main_lobby1_anglMeas.txt';
aoa_calculated = readmatrix(music_file_path);
% 确保数据长度一致
min_length = min(length(aoa_calculated), length(aoa_reference));
aoa_calculated = aoa_calculated(1:min_length);
aoa_reference = aoa_reference(1:min_length);

fprintf('数据长度: %d 个样本\n', min_length);
fprintf('计算AOA范围: [%.4f, %.4f] 弧度\n', min(aoa_calculated), max(aoa_calculated));
fprintf('参考AOA范围: [%.4f, %.4f] 弧度\n', min(aoa_reference), max(aoa_reference));

% 计算误差指标
errors = aoa_calculated - aoa_reference;
mae = mean(abs(errors));                       % 平均绝对误差
rmse = sqrt(mean(errors.^2));                  % 均方根误差
mean_error = mean(errors);                     % 平均误差（偏差）
std_error = std(errors);                       % 误差标准差

% 显示误差统计
fprintf('\n=== 误差统计 ===\n');
fprintf('MAE (平均绝对误差): %.6f 弧度 (%.2f 度)\n', mae, rad2deg(mae));
fprintf('RMSE (均方根误差): %.6f 弧度 (%.2f 度)\n', rmse, rad2deg(rmse));
fprintf('平均误差 (偏差): %.6f 弧度 (%.2f 度)\n', mean_error, rad2deg(mean_error));
fprintf('误差标准差: %.6f 弧度 (%.2f 度)\n', std_error, rad2deg(std_error));

% 计算相关系数
correlation = corrcoef(aoa_calculated, aoa_reference);
r_value = correlation(1, 2);
fprintf('相关系数 R: %.4f\n', r_value);

% 创建对比可视化图
figure('Position', [100, 100, 1200, 800]);

% 子图1: AOA对比曲线
subplot(2, 2, 1);
plot(1:min_length, aoa_calculated, 'b-', 'LineWidth', 1.5, 'DisplayName', '计算AOA');
hold on;
plot(1:min_length, aoa_reference, 'r-', 'LineWidth', 1.5, 'DisplayName', '参考AOA');
xlabel('数据点');
ylabel('AOA (弧度)');
title('AOA对比曲线');
legend('Location', 'best');
grid on;

% 子图2: 误差分布
subplot(2, 2, 2);
plot(1:min_length, errors, 'g-', 'LineWidth', 1);
hold on;
yline(0, 'k--', 'LineWidth', 1);
yline(mean_error, 'r--', 'LineWidth', 1, 'DisplayName', sprintf('平均误差: %.4f', mean_error));
xlabel('数据点');
ylabel('误差 (弧度)');
title('误差分布');
legend('Location', 'best');
grid on;

% 子图3: 散点图和拟合线
subplot(2, 2, 3);
scatter(aoa_reference, aoa_calculated, 30, 'filled', 'alpha', 0.6);
hold on;
% 绘制理想对角线 y=x
min_val = min([aoa_reference; aoa_calculated]);
max_val = max([aoa_reference; aoa_calculated]);
plot([min_val, max_val], [min_val, max_val], 'r--', 'LineWidth', 2, 'DisplayName', '理想线 y=x');

% 计算并绘制拟合线
p = polyfit(aoa_reference, aoa_calculated, 1);
fit_y = polyval(p, [min_val, max_val]);
plot([min_val, max_val], fit_y, 'b-', 'LineWidth', 2, ...
     'DisplayName', sprintf('拟合线 y=%.3fx+%.3f', p(1), p(2)));

xlabel('参考AOA (弧度)');
ylabel('计算AOA (弧度)');
title(sprintf('散点图 (R=%.3f)', r_value));
legend('Location', 'best');
grid on;
axis equal;

% 子图4: 误差直方图
subplot(2, 2, 4);
histogram(errors, 30, 'Normalization', 'probability', 'FaceAlpha', 0.7);
hold on;
xline(mean_error, 'r-', 'LineWidth', 2, 'DisplayName', sprintf('均值: %.4f', mean_error));
xline(mean_error + std_error, 'r--', 'LineWidth', 1, 'DisplayName', sprintf('+1σ: %.4f', mean_error + std_error));
xline(mean_error - std_error, 'r--', 'LineWidth', 1, 'DisplayName', sprintf('-1σ: %.4f', mean_error - std_error));
xlabel('误差 (弧度)');
ylabel('概率密度');
title('误差分布直方图');
legend('Location', 'best');
grid on;

% 添加总标题
sgtitle(sprintf('AOA对比分析 - MAE: %.4f弧度, RMSE: %.4f弧度', mae, rmse));

% 创建第二个图：详细的时序对比
figure('Position', [150, 150, 1000, 600]);

% 上半部分：AOA对比
subplot(2, 1, 1);
plot(1:min_length, rad2deg(aoa_calculated), 'b-', 'LineWidth', 1.5, 'DisplayName', '计算AOA');
hold on;
plot(1:min_length, rad2deg(aoa_reference), 'r-', 'LineWidth', 1.5, 'DisplayName', '参考AOA');
xlabel('数据点');
ylabel('AOA (度)');
title('AOA时序对比 (角度制)');
legend('Location', 'best');
grid on;

% 下半部分：误差时序
subplot(2, 1, 2);
plot(1:min_length, rad2deg(errors), 'g-', 'LineWidth', 1.5);
hold on;
yline(0, 'k--', 'LineWidth', 1);
yline(rad2deg(mean_error), 'r--', 'LineWidth', 1, 'DisplayName', sprintf('平均误差: %.2f°', rad2deg(mean_error)));
yline(rad2deg(mean_error + std_error), 'r:', 'LineWidth', 1, 'DisplayName', sprintf('+1σ: %.2f°', rad2deg(mean_error + std_error)));
yline(rad2deg(mean_error - std_error), 'r:', 'LineWidth', 1, 'DisplayName', sprintf('-1σ: %.2f°', rad2deg(mean_error - std_error)));
xlabel('数据点');
ylabel('误差 (度)');
title('误差时序分析');
legend('Location', 'best');
grid on;

% 保存结果
comparison_results = struct();
comparison_results.aoa_calculated = aoa_calculated;
comparison_results.aoa_reference = aoa_reference;
comparison_results.errors = errors;
comparison_results.mae = mae;
comparison_results.rmse = rmse;
comparison_results.mean_error = mean_error;
comparison_results.std_error = std_error;
comparison_results.correlation = r_value;
comparison_results.data_length = min_length;

% 保存到文件
save('AOA_comparison_results.mat', 'comparison_results');
fprintf('\n对比结果已保存到 AOA_comparison_results.mat\n');

% 输出详细统计信息
fprintf('\n=== 详细统计信息 ===\n');
fprintf('数据样本数: %d\n', min_length);
fprintf('计算AOA - 均值: %.4f弧度 (%.2f°), 标准差: %.4f弧度 (%.2f°)\n', ...
    mean(aoa_calculated), rad2deg(mean(aoa_calculated)), ...
    std(aoa_calculated), rad2deg(std(aoa_calculated)));
fprintf('参考AOA - 均值: %.4f弧度 (%.2f°), 标准差: %.4f弧度 (%.2f°)\n', ...
    mean(aoa_reference), rad2deg(mean(aoa_reference)), ...
    std(aoa_reference), rad2deg(std(aoa_reference)));

% 计算百分位数误差
error_percentiles = prctile(abs(errors), [50, 75, 90, 95, 99]);
fprintf('\n=== 误差百分位数 ===\n');
fprintf('50%%误差: %.4f弧度 (%.2f°)\n', error_percentiles(1), rad2deg(error_percentiles(1)));
fprintf('75%%误差: %.4f弧度 (%.2f°)\n', error_percentiles(2), rad2deg(error_percentiles(2)));
fprintf('90%%误差: %.4f弧度 (%.2f°)\n', error_percentiles(3), rad2deg(error_percentiles(3)));
fprintf('95%%误差: %.4f弧度 (%.2f°)\n', error_percentiles(4), rad2deg(error_percentiles(4)));
fprintf('99%%误差: %.4f弧度 (%.2f°)\n', error_percentiles(5), rad2deg(error_percentiles(5)));

fprintf('\n=== 分析完成 ===\n');