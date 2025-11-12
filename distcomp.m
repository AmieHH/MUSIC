% 距离数据对比分析代码
% 计算data.dist(:,1)和data.label_dist_angl(:,1)的MAE和RMSE，并绘制对比图

% 提取两个距离数据集
dist_calculated = data.dist(:, 1);                % 计算得到的距离数据（第一列）
dist_reference = data.label_dist_angl(:, 1);      % 参考距离数据（第一列）

% 确保数据长度一致
min_length = min(length(dist_calculated), length(dist_reference));
dist_calculated = dist_calculated(1:min_length);
dist_reference = dist_reference(1:min_length);

fprintf('数据长度: %d 个样本\n', min_length);
fprintf('计算距离范围: [%.3f, %.3f] 米\n', min(dist_calculated), max(dist_calculated));
fprintf('参考距离范围: [%.3f, %.3f] 米\n', min(dist_reference), max(dist_reference));

% 计算误差指标
errors = dist_calculated - dist_reference;
mae = mean(abs(errors));                       % 平均绝对误差
rmse = sqrt(mean(errors.^2));                  % 均方根误差
mean_error = mean(errors);                     % 平均误差（偏差）
std_error = std(errors);                       % 误差标准差
mape = mean(abs(errors ./ dist_reference)) * 100; % 平均绝对百分比误差

% 显示误差统计
fprintf('\n=== 距离误差统计 ===\n');
fprintf('MAE (平均绝对误差): %.6f 米\n', mae);
fprintf('RMSE (均方根误差): %.6f 米\n', rmse);
fprintf('平均误差 (偏差): %.6f 米\n', mean_error);
fprintf('误差标准差: %.6f 米\n', std_error);
fprintf('MAPE (平均绝对百分比误差): %.2f%%\n', mape);

% 计算相关系数
correlation = corrcoef(dist_calculated, dist_reference);
r_value = correlation(1, 2);
fprintf('相关系数 R: %.4f\n', r_value);

% 计算R²决定系数
ss_res = sum(errors.^2);
ss_tot = sum((dist_reference - mean(dist_reference)).^2);
r_squared = 1 - (ss_res / ss_tot);
fprintf('决定系数 R²: %.4f\n', r_squared);

% 创建对比可视化图
figure('Position', [100, 100, 1200, 800]);

% 子图1: 距离对比曲线
subplot(2, 2, 1);
plot(1:min_length, dist_calculated, 'b-', 'LineWidth', 1.5, 'DisplayName', '计算距离');
hold on;
plot(1:min_length, dist_reference, 'r-', 'LineWidth', 1.5, 'DisplayName', '参考距离');
xlabel('数据点');
ylabel('距离 (米)');
title('距离对比曲线');
legend('Location', 'best');
grid on;

% 子图2: 误差分布
subplot(2, 2, 2);
plot(1:min_length, errors, 'g-', 'LineWidth', 1);
hold on;
yline(0, 'k--', 'LineWidth', 1);
yline(mean_error, 'r--', 'LineWidth', 1, 'DisplayName', sprintf('平均误差: %.3f米', mean_error));
yline(mean_error + std_error, 'r:', 'LineWidth', 1, 'DisplayName', sprintf('+1σ: %.3f米', mean_error + std_error));
yline(mean_error - std_error, 'r:', 'LineWidth', 1, 'DisplayName', sprintf('-1σ: %.3f米', mean_error - std_error));
xlabel('数据点');
ylabel('误差 (米)');
title('距离误差分布');
legend('Location', 'best');
grid on;

% 子图3: 散点图和拟合线
subplot(2, 2, 3);
scatter(dist_reference, dist_calculated, 30, 'filled', 'alpha', 0.6);
hold on;
% 绘制理想对角线 y=x
min_val = min([dist_reference; dist_calculated]);
max_val = max([dist_reference; dist_calculated]);
plot([min_val, max_val], [min_val, max_val], 'r--', 'LineWidth', 2, 'DisplayName', '理想线 y=x');

% 计算并绘制拟合线
p = polyfit(dist_reference, dist_calculated, 1);
fit_y = polyval(p, [min_val, max_val]);
plot([min_val, max_val], fit_y, 'b-', 'LineWidth', 2, ...
     'DisplayName', sprintf('拟合线 y=%.3fx+%.3f', p(1), p(2)));

xlabel('参考距离 (米)');
ylabel('计算距离 (米)');
title(sprintf('散点图 (R=%.3f, R²=%.3f)', r_value, r_squared));
legend('Location', 'best');
grid on;
axis equal;

% 子图4: 误差直方图
subplot(2, 2, 4);
histogram(errors, 30, 'Normalization', 'probability', 'FaceAlpha', 0.7);
hold on;
xline(mean_error, 'r-', 'LineWidth', 2, 'DisplayName', sprintf('均值: %.3f米', mean_error));
xline(mean_error + std_error, 'r--', 'LineWidth', 1, 'DisplayName', sprintf('+1σ: %.3f米', mean_error + std_error));
xline(mean_error - std_error, 'r--', 'LineWidth', 1, 'DisplayName', sprintf('-1σ: %.3f米', mean_error - std_error));
xlabel('误差 (米)');
ylabel('概率密度');
title('距离误差分布直方图');
legend('Location', 'best');
grid on;

% 添加总标题
sgtitle(sprintf('距离对比分析 - MAE: %.3f米, RMSE: %.3f米, MAPE: %.1f%%', mae, rmse, mape));

% 创建第二个图：Bland-Altman图和相对误差分析
figure('Position', [150, 150, 1000, 600]);

% 上半部分：Bland-Altman图
subplot(2, 1, 1);
mean_distances = (dist_calculated + dist_reference) / 2;
scatter(mean_distances, errors, 30, 'filled', 'alpha', 0.6);
hold on;
yline(mean_error, 'r-', 'LineWidth', 2, 'DisplayName', sprintf('均值: %.3f米', mean_error));
yline(mean_error + 1.96*std_error, 'r--', 'LineWidth', 1, 'DisplayName', sprintf('+1.96σ: %.3f米', mean_error + 1.96*std_error));
yline(mean_error - 1.96*std_error, 'r--', 'LineWidth', 1, 'DisplayName', sprintf('-1.96σ: %.3f米', mean_error - 1.96*std_error));
yline(0, 'k:', 'LineWidth', 1);
xlabel('平均距离 (米)');
ylabel('差值 (计算值 - 参考值) (米)');
title('Bland-Altman图');
legend('Location', 'best');
grid on;

% 下半部分：相对误差分析
subplot(2, 1, 2);
relative_errors = (errors ./ dist_reference) * 100;  % 相对误差百分比
plot(1:min_length, relative_errors, 'g-', 'LineWidth', 1.5);
hold on;
yline(0, 'k--', 'LineWidth', 1);
yline(mean(relative_errors), 'r--', 'LineWidth', 1, 'DisplayName', sprintf('平均: %.2f%%', mean(relative_errors)));
yline(mean(relative_errors) + std(relative_errors), 'r:', 'LineWidth', 1, 'DisplayName', sprintf('+1σ: %.2f%%', mean(relative_errors) + std(relative_errors)));
yline(mean(relative_errors) - std(relative_errors), 'r:', 'LineWidth', 1, 'DisplayName', sprintf('-1σ: %.2f%%', mean(relative_errors) - std(relative_errors)));
xlabel('数据点');
ylabel('相对误差 (%)');
title('相对误差时序分析');
legend('Location', 'best');
grid on;

% 创建第三个图：距离vs距离的详细分析
figure('Position', [200, 200, 800, 600]);

% 按距离范围分析误差
distance_ranges = [0, 1, 2, 3, 5, 10, Inf];  % 距离区间
range_labels = {'0-1m', '1-2m', '2-3m', '3-5m', '5-10m', '>10m'};
range_mae = zeros(length(range_labels), 1);
range_rmse = zeros(length(range_labels), 1);
range_count = zeros(length(range_labels), 1);

for i = 1:length(range_labels)
    idx = (dist_reference >= distance_ranges(i)) & (dist_reference < distance_ranges(i+1));
    if sum(idx) > 0
        range_errors = errors(idx);
        range_mae(i) = mean(abs(range_errors));
        range_rmse(i) = sqrt(mean(range_errors.^2));
        range_count(i) = sum(idx);
    else
        range_mae(i) = NaN;
        range_rmse(i) = NaN;
        range_count(i) = 0;
    end
end

% 绘制各距离范围的误差统计
subplot(2, 1, 1);
x_pos = 1:length(range_labels);
valid_idx = ~isnan(range_mae) & range_count > 0;
bar(x_pos(valid_idx), [range_mae(valid_idx), range_rmse(valid_idx)]);
set(gca, 'XTickLabel', range_labels(valid_idx));
xlabel('距离范围');
ylabel('误差 (米)');
title('不同距离范围的误差统计');
legend('MAE', 'RMSE', 'Location', 'best');
grid on;

% 绘制样本数量分布
subplot(2, 1, 2);
bar(x_pos(valid_idx), range_count(valid_idx));
set(gca, 'XTickLabel', range_labels(valid_idx));
xlabel('距离范围');
ylabel('样本数量');
title('各距离范围的样本分布');
grid on;

% 保存结果
distance_comparison_results = struct();
distance_comparison_results.dist_calculated = dist_calculated;
distance_comparison_results.dist_reference = dist_reference;
distance_comparison_results.errors = errors;
distance_comparison_results.relative_errors = relative_errors;
distance_comparison_results.mae = mae;
distance_comparison_results.rmse = rmse;
distance_comparison_results.mean_error = mean_error;
distance_comparison_results.std_error = std_error;
distance_comparison_results.mape = mape;
distance_comparison_results.correlation = r_value;
distance_comparison_results.r_squared = r_squared;
distance_comparison_results.data_length = min_length;
distance_comparison_results.range_analysis.ranges = range_labels;
distance_comparison_results.range_analysis.mae = range_mae;
distance_comparison_results.range_analysis.rmse = range_rmse;
distance_comparison_results.range_analysis.count = range_count;

% 保存到文件
save('Distance_comparison_results.mat', 'distance_comparison_results');
fprintf('\n距离对比结果已保存到 Distance_comparison_results.mat\n');

% 输出详细统计信息
fprintf('\n=== 详细统计信息 ===\n');
fprintf('数据样本数: %d\n', min_length);
fprintf('计算距离 - 均值: %.3f米, 标准差: %.3f米\n', mean(dist_calculated), std(dist_calculated));
fprintf('参考距离 - 均值: %.3f米, 标准差: %.3f米\n', mean(dist_reference), std(dist_reference));

% 计算百分位数误差
error_percentiles = prctile(abs(errors), [50, 75, 90, 95, 99]);
fprintf('\n=== 误差百分位数 ===\n');
fprintf('50%%误差: %.3f米\n', error_percentiles(1));
fprintf('75%%误差: %.3f米\n', error_percentiles(2));
fprintf('90%%误差: %.3f米\n', error_percentiles(3));
fprintf('95%%误差: %.3f米\n', error_percentiles(4));
fprintf('99%%误差: %.3f米\n', error_percentiles(5));

% 输出分距离范围的统计
fprintf('\n=== 分距离范围误差统计 ===\n');
for i = 1:length(range_labels)
    if range_count(i) > 0
        fprintf('%s: MAE=%.3f米, RMSE=%.3f米, 样本数=%d\n', ...
            range_labels{i}, range_mae(i), range_rmse(i), range_count(i));
    end
end

fprintf('\n=== 距离分析完成 ===\n');