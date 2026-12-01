clear, clc, close all

p = ncread('pressure_subset.nc', 'botpres');
p_time = ncread('pressure_subset.nc', 'time');
temp = ncread('temperature_subset.nc', 'tempsfl_05');
temp_time = ncread('temperature_subset.nc', 'time');

% 결측치 조사
p_missing = sum(p==-9999, "all"); % 결측치 0
temp_missing = sum(temp==-9999, 'all'); % 결측치 0

p_dt = datetime(p_time, 'ConvertFrom', 'posixtime', 'TimeZone', 'UTC');
temp_dt = datetime(temp_time, 'ConvertFrom', 'posixtime', 'TimeZone', 'UTC');

figure;
subplot(2, 1, 1);
plot(p_dt, p);
title('Bottom Pressure', 'FontSize', 14);
ylabel('Pressure (psi)', 'FontSize', 14);
xlim('tight')
grid on;

subplot(2, 1, 2);
plot(temp_dt, temp);
title('Temperature 05', 'FontSize', 14);
ylabel('Temperature (°C)', 'FontSize', 14);
xlim('tight')
grid on;

% 이상치 조사
pOutlierIdx = isoutlier(p, 'quartiles');
pOutlier = sum(pOutlierIdx, 'all'); % count = 0
tempOutlierIdx = isoutlier(temp, 'quartiles');
tempOutlier = sum(tempOutlierIdx, 'all'); % count = 1176

% 1) 잡힌 이상치들의 최솟값과 최댓값 확인
fprintf('이상치로 분류된 값 범위: %.4f ~ %.4f\n', ...
    min(temp(tempOutlierIdx)), max(temp(tempOutlierIdx)));

% 2) 원본 시계열 위에 이상치 위치 시각화 (UTC 시간 적용)
figure;
plot(temp_dt, temp, 'Color', [0.7 0.7 0.7]); hold on;
plot(temp_dt(tempOutlierIdx), temp(tempOutlierIdx), 'ro', 'MarkerSize', 3);
title('IQR 이상치 탐지 결과 확인', 'FontSize', 14);
xlabel('Time (UTC)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('Temperature (°C)', 'FontSize', 14, 'FontWeight', 'bold');
xlim('tight');
grid on

