% 每个天线的AOA计算代码
% 假设数据已经加载到data变量中，data.meas包含测量数据

% 天线距离配置（相对于参考天线的距离，单位：米）
ant_dist = [0; 0.06; 0.105; 0.135; 0.15; -0.135; -0.105; -0.06];

% 从数据中提取相位差（第2列）
phase_data = data.meas(:, 2);  % 提取第2列的相位差数据

% 计算总的测量组数
total_samples = size(phase_data, 1);
num_groups = floor(total_samples / 8);  % 每8行为一组

% 初始化结果存储
AOA_individual = [];  % 存储每个天线的单独估计

fprintf('开始处理 %d 组数据...\n', num_groups);

% 逐组处理数据
for group_idx = 1:num_groups
    % 提取当前组的8个天线数据
    start_idx = (group_idx - 1) * 8 + 1;
    end_idx = group_idx * 8;
    
    current_phase = phase_data(start_idx:end_idx);
    
    % 计算每个天线的AOA估计
    individual_angles = zeros(8, 1);
    
    for ant_idx = 1:8
        if ant_dist(ant_idx) == 0
            % 参考天线，设为NaN
            individual_angles(ant_idx) = NaN;
        else
            % 计算到达角（弧度）
            cos_theta = (current_phase(ant_idx) * 0.067) / (2 * pi * ant_dist(ant_idx));
            
            % 检查cos值是否在有效范围内[-1, 1]
            if abs(cos_theta) <= 1
                individual_angles(ant_idx) = acos(abs(cos_theta));  % 取绝对值避免复数
            else
                individual_angles(ant_idx) = NaN;  % 无效值
                fprintf('警告：组 %d 天线 %d 的cos值超出范围: %.3f\n', group_idx, ant_idx, cos_theta);
            end
        end
    end
    
    % 存储结果（保持弧度单位）
    AOA_individual = [AOA_individual; individual_angles'];
    
    % 显示处理进度
    if mod(group_idx, 100) == 0 || group_idx <= 10
        valid_count = sum(~isnan(individual_angles));
        fprintf('组 %d: 有效天线数 = %d, 示例AOA = [%.3f, %.3f, %.3f, ...]弧度\n', ...
            group_idx, valid_count, individual_angles(2), individual_angles(3), individual_angles(4));
    end
end

% 创建结果结构体
AOA_results.individual_estimates = AOA_individual;  % 每个天线的单独估计 (N×8矩阵)
AOA_results.antenna_distances = ant_dist;           % 天线距离配置
AOA_results.wavelength = 0.067;                     % 使用的波长参数
AOA_results.num_groups = num_groups;                % 处理的组数
AOA_results.processing_time = datestr(now);         % 处理时间戳

%显示统计信息
fprintf('\n=== 每个天线的AOA计算完成 ===\n');
fprintf('总处理组数: %d\n', num_groups);
fprintf('数据矩阵大小: %d × %d\n', size(AOA_individual));

% 计算每个天线的统计信息
for ant_idx = 1:8
    ant_data = AOA_individual(:, ant_idx);
    valid_data = ant_data(~isnan(ant_data));
    if ~isempty(valid_data)
        fprintf('天线 %d: 有效数据 %d 个, 平均 = %.4f弧度, 标准差 = %.4f弧度\n', ...
            ant_idx, length(valid_data), mean(valid_data), std(valid_data));
    else
        fprintf('天线 %d: 无有效数据\n', ant_idx);
    end
end

% 保存结果到.mat文件
output_filename = 'AOA_individual_results.mat';
save(output_filename, 'AOA_results');
fprintf('结果已保存到: %s\n', output_filename);

% 可选：绘制每个天线的结果
figure;
for ant_idx = 2:8  % 跳过参考天线
    subplot(3, 3, ant_idx-1);
    plot(AOA_individual(:, ant_idx), 'LineWidth', 1);
    title(sprintf('天线 %d (距离=%.3fm)', ant_idx, ant_dist(ant_idx)));
    xlabel('样本组号');
    ylabel('AOA (弧度)');
    grid on;
end
sgtitle('各天线的AOA估计结果');

fprintf('绘图完成\n');