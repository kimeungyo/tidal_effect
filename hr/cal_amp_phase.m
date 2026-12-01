clear, clc

p = double(ncread('pressure_subset.nc', 'botpres'));
temp = double(ncread('temperature_subset.nc', 'tempsfl_05'));
tp = double(ncread('pressure_subset.nc', 'time'));
tt = double(ncread('temperature_subset.nc', 'time'));

p = p(:); temp = temp(:); tp = tp(:); tt = tt(:);
assert(isequal(tp, tt), '압력과 온도의 관측 시각이 다릅니다.');

% 1. 결측치 선형 보간 및 선형 추세 제거
p(~isfinite(p) | p == -9999) = NaN;
p = fillmissing(p, 'linear', 'EndValues', 'nearest');

temp(~isfinite(temp) | temp == -9999) = NaN;
temp = fillmissing(temp, 'linear', 'EndValues', 'nearest');

t_days = (tp - tp(1)) / 86400;      % 경과 일수 [day]
p_det = detrend(p);
temp_det = detrend(temp);

% 2. 주요 조석 분조 정의
names = {'O1', 'K1', 'N2', 'M2', 'S2', 'M4'};
freqs = [0.929536, 1.002738, 1.895982, 1.932274, 2.000000, 3.864547]; % cpd
periods_hr = 24 ./ freqs;                                             % 주기 [hr]

% 3. 조화회귀로 계수(a, b), 진폭(amp), 위상(phase) 계산
[p_amp, p_phase, p_a, p_b, p_yhat] = calc_harmonic_params(t_days, p_det, freqs);
[t_amp, t_phase, t_a, t_b, t_yhat] = calc_harmonic_params(t_days, temp_det, freqs);

% 4. 위상 차이 계산 (0~360도 범위 및 -180~+180도 부호 포함 범위)
phase_diff_360    = mod(t_phase - p_phase, 360);                 % [0, 360) deg
phase_diff_signed = mod(t_phase - p_phase + 180, 360) - 180;     % [-180, +180) deg

% 시간 지연(hr) 환산
lag_hr_signed = (phase_diff_signed / 360) .* periods_hr';        % 부호 포함 시차 (-T/2 ~ +T/2)
lag_hr_pos    = (phase_diff_360 / 360) .* periods_hr';           % 양수 기준 지연 시간 (0 ~ T)

% 진폭 비 (온도 변화 민감도 / Transfer Gain, °C / psi)
gain_C_per_psi = t_amp ./ p_amp;

% 5. 전체 결과 테이블 출력
res_table = table(names', freqs', periods_hr', ...
    p_amp, p_phase, ...
    t_amp, t_phase, ...
    gain_C_per_psi, ...
    phase_diff_360, phase_diff_signed, lag_hr_pos, lag_hr_signed, ...
    'VariableNames', { ...
    '분조', '주파수_cpd', '주기_hr', ...
    '압력진폭_psi', '압력위상_deg', ...
    '온도진폭_C', '온도위상_deg', ...
    '응답비_C_per_psi', ...
    '위상차_0_360_deg', '위상차_부호_deg', '지연시간_양수_hr', '시차_부호_hr'});

disp(res_table);

% 6. 진폭 및 위상차 시각화 (막대그래프 + 극좌표 위상 벡터 다이어그램)
figure('Name', '조석 분조별 진폭 및 위상 차이 분석');
tiledlayout(2, 2, 'TileSpacing', 'compact');

% [좌상] 압력 진폭
nexttile;
bar(categorical(names, names), p_amp, 'FaceColor', [0 0.4470 0.7410]);
ylabel('진폭 (psi)');
title('해저 압력 분조별 진폭');
xlim('tight')
grid on;

% [우상] 온도 진폭
nexttile;
bar(categorical(names, names), t_amp, 'FaceColor', [0.8500 0.3250 0.0980]);
ylabel('진폭 (°C)');
title('열수 온도 분조별 진폭');
xlim('tight')
grid on;

% [좌하] 위상 차이 (-180 ~ +180도, ±180도 점선 = 완전 역위상 기준선)
nexttile;
bar(categorical(names, names), phase_diff_signed, 'FaceColor', [0.4660 0.6740 0.1880]);
hold on;
yline(180, '--r', '역위상 (+180°)');
yline(-180, '--r', '역위상 (-180°)');
yline(0, ':k', '동위상 (0°)');
hold off;
ylim([-210 210]);
ylabel('위상차 \Delta\phi (deg)');
title('압력 대비 온도 위상 차이 (\phi_T - \phi_P)');
xlim('tight')
grid on;

% [우하] 극좌표 위상 벡터(Phasor) 비교 (압력 위상을 0도로 기준 정렬했을 때 온도 벡터 방향)
polaraxes_tile = polaraxes(tiledlayout(1,1)); % 임시 생성 방지용 아래 방식 사용
delete(polaraxes_tile);
ax_polar = polaraxes('Position', [0.57 0.08 0.36 0.36]);
polarplot(ax_polar, [0 0], [0 1], 'k--', 'LineWidth', 1.5); % 기준: 압력 위상 (0도)
hold(ax_polar, 'on');
colors = lines(length(names));
for k = 1:length(names)
    theta = deg2rad(phase_diff_signed(k));
    r = t_amp(k) / max(t_amp); % 진폭 정규화 (0~1)
    polarplot(ax_polar, [0 theta], [0 r], '-o', 'LineWidth', 1.8, 'Color', colors(k,:));
end
hold(ax_polar, 'off');
title(ax_polar, '상대 위상 벡터 (0° = 압력 최고점)');
xlim('tight')
legend(ax_polar, [{'압력 기준(0°)'}, names], 'Location', 'eastoutside', 'FontSize', 8);

% ---------------------------------------------------------
% 로컬 함수: 조화회귀 계수, 진폭, 위상 계산
% ---------------------------------------------------------
function [amp, phase_deg, a_coef, b_coef, y_hat] = calc_harmonic_params(t_days, y, freqs)
    N = length(t_days);
    M = length(freqs);
    
    X = ones(N, 2*M + 1);
    for k = 1:M
        w = 2 * pi * freqs(k);
        X(:, 2*k)   = cos(w * t_days);
        X(:, 2*k+1) = sin(w * t_days);
    end
    
    beta = X \ y;
    y_hat = X * beta;
    
    amp = zeros(M, 1);
    phase_deg = zeros(M, 1);
    a_coef = zeros(M, 1);
    b_coef = zeros(M, 1);
    
    for k = 1:M
        a = beta(2*k);
        b = beta(2*k+1);
        a_coef(k) = a;
        b_coef(k) = b;
        
        % 진폭 및 위상 계산
        amp(k) = hypot(a, b);                  % sqrt(a^2 + b^2)
        phase_deg(k) = mod(atan2d(b, a), 360); % 0 ~ 360도 변환
    end
end