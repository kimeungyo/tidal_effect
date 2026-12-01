%% 3.3.3(선형 응답 민감도) & 3.3.4(비선형 M4/M2 비율) 시각화
clear; clc; close all;

% 1. 데이터 정의
constituents = {'O_1 (25.82h)', 'K_1 (23.93h)', 'M_2 (12.42h)', 'S_2 (12.00h)'};
x_idx = 1:4;

% (A) 단위 수압당 온도 응답비 (Delta T / Delta P, degC / psi) 및 95% 신뢰구간
gain_val = [0.0571, 0.0585, 0.0423, 0.0711];
gain_ci  = [0.0227, 0.0189, 0.0087, 0.0261];

% (B) 비선형 배조 비율 M4 / M2 (%)
m4_m2_labels = {'해저 압력 (botpres)', '열수 온도 (tempsfl\_05)'};
m4_m2_ratio  = [0.22, 53.6];

% 2. Figure 생성 (1x2 레이아웃)
fig = figure('Color', 'w', 'Position', [100, 100, 960, 440]);
tiledlayout(1, 2, 'Padding', 'compact', 'TileSpacing', 'loose');

%% [Panel 1] 3.3.3 주파수 독립적 선형 응답 민감도 (Transfer Gain)
nexttile;
hold on; grid on; box on;

% 선형 응답 수렴 구간 (0.04 ~ 0.07 degC/psi) 음영 및 평균선
fill([0.5 4.5 4.5 0.5], [0.04 0.04 0.07 0.07], [0.88 0.96 0.90], ...
    'FaceAlpha', 0.65, 'EdgeColor', 'none');
yline(mean(gain_val), '--', 'Color', [0.1 0.55 0.25], 'LineWidth', 1.6, ...
    'Label', sprintf('평균 응답비 (%.3f °C/psi)', mean(gain_val)), ...
    'LabelHorizontalAlignment', 'right', 'FontWeight', 'bold');

errorbar(x_idx, gain_val, gain_ci, 'o-', 'LineWidth', 1.8, 'MarkerSize', 8, ...
    'MarkerFaceColor', [0.1, 0.55, 0.3], 'Color', [0.1, 0.55, 0.3], 'CapSize', 8);

for i = 1:4
    text(x_idx(i) + 0.08, gain_val(i), sprintf('%.4f', gain_val(i)), ...
        'VerticalAlignment', 'middle', 'FontSize', 9.5, 'FontWeight', 'bold');
end

xticks(x_idx);
xticklabels(constituents);
ylim([0, 0.11]);
xlim([0.5, 4.5]);
ylabel('응답비 \DeltaT / \DeltaP (°C / psi)', 'FontWeight', 'bold');
title('(a) 주파수 독립적 선형 응답 민감도', 'FontSize', 12, 'FontWeight', 'bold');
set(gca, 'FontSize', 10);

%% [Panel 2] 3.3.4 비선형 배조 생성 비율 (M4 / M2)
nexttile;
hold on; grid on; box on;

b = bar(1:2, m4_m2_ratio, 0.48, 'FaceColor', 'flat');
b.CData(1, :) = [0.45, 0.55, 0.68]; % 압력: 차분한 블루그레이
b.CData(2, :) = [0.85, 0.33, 0.15]; % 온도: 강조 오렌지레드

for i = 1:2
    text(i, m4_m2_ratio(i) + 2.5, sprintf('%.2f%%', m4_m2_ratio(i)), ...
        'HorizontalAlignment', 'center', 'FontSize', 11, 'FontWeight', 'bold');
end

xticks(1:2);
xticklabels(m4_m2_labels);
ylim([0, 65]);
ylabel('진폭 비율 M_4 / M_2 (%)', 'FontWeight', 'bold');
title('(b) 비선형 배조 증폭 비율 (M_4 / M_2)', 'FontSize', 12, 'FontWeight', 'bold');
set(gca, 'FontSize', 10);

% 전체 제목
sgtitle('Axial Seamount 열수 분출구의 선형 응답 민감도 및 비선형성 분석', 'FontSize', 14, 'FontWeight', 'bold');