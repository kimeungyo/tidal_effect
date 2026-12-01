clear, clc, close all

p = double(ncread('pressure_subset.nc', 'botpres'));
temp = double(ncread('temperature_subset.nc', 'tempsfl_05'));
tp = double(ncread('pressure_subset.nc', 'time'));
tt = double(ncread('temperature_subset.nc', 'time'));

p = p(:); temp = temp(:); tp = tp(:); tt = tt(:);
assert(isequal(tp, tt), '압력과 온도의 관측 시각이 다릅니다.');

% 1. 결측치 선형 보간
p(~isfinite(p) | p == -9999) = NaN;
p = fillmissing(p, 'linear', 'EndValues', 'nearest');

temp(~isfinite(temp) | temp == -9999) = NaN;
temp = fillmissing(temp, 'linear', 'EndValues', 'nearest');

% 시간 축 설정 (기준 시각 t = 0: 데이터 첫 관측 시각, 단위: 일 [day])
t_utc = datetime(tp, 'ConvertFrom', 'posixtime', 'TimeZone', 'UTC');
t_days = (tp - tp(1)) / 86400;
dt = median(diff(tp));
Fs = 86400 / dt;                    % 하루당 표본 수

% 선형 추세 제거
p_det = detrend(p);
temp_det = detrend(temp);

% 2. 주요 조석 분조 정의 (주파수 단위: cpd)
names = {'O1', 'K1', 'N2', 'M2', 'S2', 'M4'};
freqs = [0.929536, 1.002738, 1.895982, 1.932274, 2.000000, 3.864547];
periods_hr = 24 ./ freqs';

% 자기상관(Red noise) 보정 시차 설정: 1일(24시간) 시차까지 공분산 반영
max_lag = round(1.0 * Fs);

% 3. 최소제곱법 기반 조화회귀 및 오차범위(HAC SE) 수행
res_p = fit_harmonic_regression(t_days, p_det, freqs, names, max_lag);
res_t = fit_harmonic_regression(t_days, temp_det, freqs, names, max_lag);

% 4. 위상차, 시간지연, 응답비 및 전파된 오차범위(95% CI) 계산
phase_diff_deg    = mod(res_t.phase_deg - res_p.phase_deg, 360);
phase_diff_signed = mod(phase_diff_deg + 180, 360) - 180;
phase_diff_se     = hypot(res_t.phase_se, res_p.phase_se);

lag_hours         = (phase_diff_signed / 360) .* periods_hr;
lag_hours_se      = (phase_diff_se / 360) .* periods_hr;

gain              = res_t.amp ./ res_p.amp;
gain_se           = gain .* hypot(res_t.amp_se ./ res_t.amp, res_p.amp_se ./ res_p.amp);

z95 = 1.95996; % 95% 신뢰구간 임계값
fmt_ci = @(val, se, dec) arrayfun(@(v, s) sprintf(['%.' num2str(dec) 'f ± %.' num2str(dec) 'f'], v, z95*s), ...
    val, se, 'UniformOutput', false);

% 95% 신뢰구간(±1.96 SE) 포함 요약 테이블
summary_ci_tbl = table(names', freqs', periods_hr, ...
    fmt_ci(res_p.amp, res_p.amp_se, 5), ...
    fmt_ci(res_p.phase_deg, res_p.phase_se, 2), ...
    fmt_ci(res_t.amp, res_t.amp_se, 5), ...
    fmt_ci(res_t.phase_deg, res_t.phase_se, 2), ...
    fmt_ci(gain, gain_se, 4), ...
    fmt_ci(phase_diff_signed, phase_diff_se, 2), ...
    fmt_ci(lag_hours, lag_hours_se, 3), ...
    'VariableNames', {'분조', '주파수_cpd', '주기_hr', ...
                      '압력진폭_psi_95CI', '압력위상_deg_95CI', ...
                      '온도진폭_C_95CI', '온도위상_deg_95CI', ...
                      '응답비_C_psi_95CI', '위상차_deg_95CI', '시간지연_hr_95CI'});

fprintf('=========================================================================\n');
fprintf('기준 시각 (t = 0): %s UTC\n', char(t_utc(1)));
fprintf('압력 조화회귀 설명력 (R^2): %.4f (%.2f%%)\n', res_p.R2, res_p.R2 * 100);
fprintf('온도 조화회귀 설명력 (R^2): %.4f (%.2f%%)\n', res_t.R2, res_t.R2 * 100);
fprintf('모든 오차범위는 자기상관 보정(Newey-West HAC) 기반 95%% 신뢰구간(±1.96 SE)\n');
fprintf('=========================================================================\n\n');
disp(summary_ci_tbl);

% 5. 회귀방정식 문자열 출력
fprintf('--- [해저 압력 조화회귀식 (psi), t: 경과 일수] ---\n');
disp(res_p.equation_str);
fprintf('\n--- [열수 온도 조화회귀식 (°C), t: 경과 일수] ---\n');
disp(res_t.equation_str);

% 6. 통계적 유의성(F-검정), 조석 대역 내 R^2, 30일 구간별 R^2 검증
N = length(temp_det);
p_num = size(res_t.beta, 1) - 1;
F_stat = (res_t.R2 / p_num) / ((1 - res_t.R2) / (N - p_num - 1));
p_val = fcdf(F_stat, p_num, N - p_num - 1, 'upper');

temp_tidal_band = movmean(temp_det, max(1, round(3600 / dt))) ...
                  - movmean(temp_det, round(1.5 * Fs));
R2_band = 1 - sum((temp_tidal_band - res_t.y_hat).^2) / sum((temp_tidal_band - mean(temp_tidal_band)).^2);

L = round(30 * Fs);
step = round(15 * Fs);
starts = 1:step:(N - L + 1);
win_R2 = zeros(length(starts), 1);

for k = 1:length(starts)
    idx = starts(k) : starts(k) + L - 1;
    sub_res = fit_harmonic_regression(t_days(idx), detrend(temp(idx)), freqs, names, 0);
    win_R2(k) = sub_res.R2;
end

% 상수항(첫 번째 계수)을 제외한 모든 파동 계수에 대한 결합 유의성 검정
beta_sub = res_t.beta(2:end);
Cov_sub  = res_t.Cov_beta(2:end, 2:end);
p_num    = length(beta_sub);

% HAC 보정 F-통계량 및 p-value
F_hac = (beta_sub' * (Cov_sub \ beta_sub)) / p_num;
p_hac = fcdf(F_hac, p_num, N - p_num - 1, 'upper');

fprintf('HAC 보정 F-통계량: %.2f, p-value: %.4e\n', F_hac, p_hac);

% 6-2. 수온 회귀선 통계량 95% 신뢰구간 산출 (24시간 Block Bootstrap, 2,000회 반복)
rng(42);
n_boot = 2000;
block_len = round(1.0 * Fs);
n_blocks = ceil(N / block_len);

boot_R2      = zeros(n_boot, 1);
boot_F       = zeros(n_boot, 1);
boot_R2_band = zeros(n_boot, 1);

for b = 1:n_boot
    start_idx = randi(N - block_len + 1, n_blocks, 1);
    b_idx = zeros(n_blocks * block_len, 1);
    for j = 1:n_blocks
        b_idx((j-1)*block_len + 1 : j*block_len) = start_idx(j) : (start_idx(j) + block_len - 1);
    end
    b_idx = b_idx(1:N);
    
    sub_b = fit_harmonic_regression(t_days(b_idx), temp_det(b_idx), freqs, names, 0);
    boot_R2(b) = sub_b.R2;
    boot_F(b)  = (sub_b.R2 / p_num) / ((1 - sub_b.R2) / (N - p_num - 1));
    
    y_band_b = temp_tidal_band(b_idx);
    y_hat_b  = res_t.y_hat(b_idx);
    boot_R2_band(b) = 1 - sum((y_band_b - y_hat_b).^2) / sum((y_band_b - mean(y_band_b)).^2);
end

ci_R2      = prctile(boot_R2, [2.5, 97.5]);
ci_F       = prctile(boot_F, [2.5, 97.5]);
ci_R2_band = prctile(boot_R2_band, [2.5, 97.5]);
ci_win_R2  = prctile(win_R2, [2.5, 97.5]);

fprintf('\n=== [슬라이드 12 표기용: 95%% 신뢰구간 포함 통계량] ===\n');
fprintf('• 열수 온도 전체 R^2: %.4f (95%% CI: [%.4f, %.4f])\n', res_t.R2, ci_R2(1), ci_R2(2));
fprintf('• F-통계량: %.2f (95%% CI: [%.2f, %.2f], p-value: %.3e)\n', F_stat, ci_F(1), ci_F(2), p_val);
fprintf('• 조석 주기 대역(1h~36h) R^2_band: %.4f (95%% CI: [%.4f, %.4f])\n', R2_band, ci_R2_band(1), ci_R2_band(2));
fprintf('• 30일 구간별 R^2: 중앙값 %.4f (95%% 구간: [%.4f, %.4f], 전체 범위: %.4f ~ %.4f)\n\n', ...
    median(win_R2), ci_win_R2(1), ci_win_R2(2), min(win_R2), max(win_R2));

% 7. [Figure 1] 관측값 vs 조화회귀 적합 곡선 시각화 (전체 기간 + 최근 15일 확대)
figure('Name', '조화회귀 적합 결과 비교', 'Position', [50, 50, 1450, 880]);
tiledlayout(2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% 수식 항 1개씩 깔끔하게 줄바꿈 (괄호 안 위상 '-' 기호 잘림 방지)
eq_p_wrapped = strrep(res_p.equation_str, ' + ', sprintf('\n  + '));
eq_t_wrapped = strrep(res_t.equation_str, ' + ', sprintf('\n  + '));

idx_recent_15d = t_days >= (max(t_days) - 15);

ax1 = nexttile;
plot(t_utc, p_det, 'Color', [0.7 0.7 0.7], 'LineWidth', 0.6); hold on;
plot(t_utc, res_p.y_hat, 'Color', [0 0.4470 0.7410], 'LineWidth', 1.1); hold off;
ylabel('압력 편차 (psi)', 'FontSize', 14, 'FontWeight', 'bold');
title(sprintf('해저 압력 조화회귀 (전체 기간, R^2 = %.3f)', res_p.R2), 'FontSize', 14, 'FontWeight', 'bold');
legend({'관측(Detrend)', '조화회귀 모델'}, 'Location', 'southeast', 'FontSize', 14);
grid on; xlim('tight');
ylim([-3.2, 6.2]);

text(0.02, 0.96, eq_p_wrapped, 'Units', 'normalized', ...
    'VerticalAlignment', 'top', 'HorizontalAlignment', 'left', ...
    'FontSize', 11, 'FontWeight', 'bold', ...
    'BackgroundColor', [1 1 1 0.88], 'EdgeColor', [0 0.4470 0.7410], 'LineWidth', 1);

ax2 = nexttile;
plot(t_utc(idx_recent_15d), p_det(idx_recent_15d), 'Color', [0.65 0.65 0.65], 'LineWidth', 1.0); hold on;
plot(t_utc(idx_recent_15d), res_p.y_hat(idx_recent_15d), 'Color', [0 0.4470 0.7410], 'LineWidth', 1.4); hold off;
ylabel('압력 편차 (psi)', 'FontSize', 14, 'FontWeight', 'bold');
xlim('tight'); ylim([-3.2, 6.2]);
title('해저 압력 확대 (최근 15일)', 'FontSize', 14, 'FontWeight', 'bold'); grid on;

ax3 = nexttile;
plot(t_utc, temp_det, 'Color', [0.75 0.75 0.75], 'LineWidth', 0.6); hold on;
plot(t_utc, res_t.y_hat, 'Color', [0.8500 0.3250 0.0980], 'LineWidth', 1.1); hold off;
ylabel('온도 편차 (°C)', 'FontSize', 14, 'FontWeight', 'bold');
xlabel('관측 시각 (UTC)', 'FontSize', 14, 'FontWeight', 'bold');
title(sprintf('열수 온도 조화회귀 (전체 기간, R^2 = %.3f)', res_t.R2), 'FontSize', 14, 'FontWeight', 'bold');
legend({'관측(Detrend)', '조화회귀 모델'}, 'Location', 'southeast', 'FontSize', 14);
grid on; xlim('tight');
ylim([-0.45, 1.85]);

text(0.02, 0.96, eq_t_wrapped, 'Units', 'normalized', ...
    'VerticalAlignment', 'top', 'HorizontalAlignment', 'left', ...
    'FontSize', 11, 'FontWeight', 'bold', ...
    'BackgroundColor', [1 1 1 0.88], 'EdgeColor', [0.8500 0.3250 0.0980], 'LineWidth', 1);

ax4 = nexttile;
plot(t_utc(idx_recent_15d), temp_det(idx_recent_15d), 'Color', [0.7 0.7 0.7], 'LineWidth', 0.8); hold on;
plot(t_utc(idx_recent_15d), res_t.y_hat(idx_recent_15d), 'Color', [0.8500 0.3250 0.0980], 'LineWidth', 1.4); hold off;
ylabel('온도 편차 (°C)', 'FontSize', 14, 'FontWeight', 'bold');
xlabel('관측 시각 (UTC)', 'FontSize', 14, 'FontWeight', 'bold');
xlim('tight');
title('열수 온도 확대 (최근 15일)', 'FontSize', 14, 'FontWeight', 'bold'); grid on;

set([ax1 ax2 ax3 ax4], 'FontSize', 14, 'FontWeight', 'bold', 'LineWidth', 1.2);
linkaxes([ax1 ax3], 'x');
linkaxes([ax2 ax4], 'x');
exportgraphics(gcf, 'harmonic_regression_recent15d.png', 'Resolution', 300);

% 8. [Figure 2] 분조별 진폭 및 위상차 95% 신뢰구간 오차막대 시각화
figure('Name', '조석 분조별 진폭 및 위상차 95% 신뢰구간', 'Position', [100, 100, 1100, 850]);
tiledlayout(3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
x_cat = categorical(names, names);

ax_b1 = nexttile;
bar(x_cat, res_p.amp, 'FaceColor', [0 0.4470 0.7410]); hold on;
errorbar(x_cat, res_p.amp, z95 * res_p.amp_se, 'k.', 'LineWidth', 1.4, 'CapSize', 8); hold off;
ylabel('진폭 (psi)', 'FontSize', 14, 'FontWeight', 'bold');
title('해저 압력 분조별 진폭 (±95% CI)', 'FontSize', 14, 'FontWeight', 'bold'); grid on;

ax_b2 = nexttile;
bar(x_cat, res_t.amp, 'FaceColor', [0.8500 0.3250 0.0980]); hold on;
errorbar(x_cat, res_t.amp, z95 * res_t.amp_se, 'k.', 'LineWidth', 1.4, 'CapSize', 8); hold off;
ylabel('진폭 (°C)', 'FontSize', 14, 'FontWeight', 'bold');
title('열수 온도 분조별 진폭 (±95% CI)', 'FontSize', 14, 'FontWeight', 'bold'); grid on;

ax_b3 = nexttile;
bar(x_cat, phase_diff_signed, 'FaceColor', [0.4660 0.6740 0.1880]); hold on;
errorbar(x_cat, phase_diff_signed, z95 * phase_diff_se, 'k.', 'LineWidth', 1.4, 'CapSize', 8);
yline(180, '--r', '역위상 (+180°)', 'LineWidth', 1.2, 'FontSize', 12, 'FontWeight', 'bold');
yline(-180, '--r', '역위상 (-180°)', 'LineWidth', 1.2, 'FontSize', 12, 'FontWeight', 'bold'); hold off;
ylim([-235 235]);
ylabel('위상차 \Delta\phi (deg)', 'FontSize', 14, 'FontWeight', 'bold');
xlabel('조석 분조', 'FontSize', 14, 'FontWeight', 'bold');
title('압력 대비 온도 위상 차이 \Delta\phi (±95% CI)', 'FontSize', 14, 'FontWeight', 'bold'); grid on;

set([ax_b1 ax_b2 ax_b3], 'FontSize', 14, 'FontWeight', 'bold', 'LineWidth', 1.2);
exportgraphics(gcf, 'harmonic_bar_ci.png', 'Resolution', 300);

% 9. [Figure 3] 수온 회귀선 통계량 검증 (가독성 개선 버전)
figure('Name', '수온 조화회귀 설명력 검증', 'Position', [80, 80, 1350, 500]);
tiledlayout(1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');

% --- [왼쪽] 조석 주기 대역(1h~36h) 스펙트럼 비교 ---
ax_v1 = nexttile;
win_len = min(length(temp_det), round(15 * Fs));
noverlap = round(win_len / 2);
step_w = win_len - noverlap;
nfft = 2^nextpow2(win_len);
w_hann = 0.5 * (1 - cos(2 * pi * (0:win_len-1)' / (win_len - 1)));
U_norm = sum(w_hann.^2);
starts_w = 1:step_w:(length(temp_det) - win_len + 1);

pxx_obs = zeros(floor(nfft/2) + 1, 1);
pxx_mod = zeros(floor(nfft/2) + 1, 1);

for i = 1:length(starts_w)
    idx_w = starts_w(i) : (starts_w(i) + win_len - 1);
    
    Y_obs = fft(detrend(temp_det(idx_w)) .* w_hann, nfft);
    P_obs = (abs(Y_obs(1:floor(nfft/2)+1)).^2) / (Fs * U_norm);
    P_obs(2:end-1) = 2 * P_obs(2:end-1);
    pxx_obs = pxx_obs + P_obs;
    
    Y_mod = fft(detrend(res_t.y_hat(idx_w)) .* w_hann, nfft);
    P_mod = (abs(Y_mod(1:floor(nfft/2)+1)).^2) / (Fs * U_norm);
    P_mod(2:end-1) = 2 * P_mod(2:end-1);
    pxx_mod = pxx_mod + P_mod;
end

pxx_obs = pxx_obs / length(starts_w);
pxx_mod = pxx_mod / length(starts_w);
f_cpd = (0:floor(nfft/2))' * (Fs / nfft);

valid = f_cpd > 0;
period_hr = 24 ./ f_cpd(valid);

h1 = loglog(period_hr, pxx_obs(valid), 'Color', [0.55 0.55 0.55], 'LineWidth', 1.4); hold on;
h2 = loglog(period_hr, pxx_mod(valid), 'Color', [0.8500 0.3250 0.0980], 'LineWidth', 2.0);

% y축 범위를 실제 에너지 구간(10^-6 ~ 10^0)으로 집중시켜 피크가 크게 보이도록 조정
ylim([1e-6, 1e0]);
xlim([1, 200]);
yl = ylim;

h3 = patch([1 36 36 1], [yl(1) yl(1) yl(2) yl(2)], [1.0 0.85 0.7], ...
    'FaceAlpha', 0.25, 'EdgeColor', 'none');
uistack(h3, 'bottom');

% 주요 조석 피크 위치 표시 (청중 이해용)
text(24, 3e-2, '일주조', 'FontSize', 11, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
text(12.4, 5e-2, '반일주조', 'FontSize', 11, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');
text(6.2, 2e-2, 'M_4', 'FontSize', 11, 'FontWeight', 'bold', 'HorizontalAlignment', 'center');

xlabel('주기 (Period, hours)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('파워 스펙트럼 밀도 (PSD)', 'FontSize', 14, 'FontWeight', 'bold');
title(sprintf('조석 대역 내 R^2_{band} = %.3f (95%% CI: [%.3f, %.3f])', ...
    R2_band, ci_R2_band(1), ci_R2_band(2)), 'FontSize', 14, 'FontWeight', 'bold');
legend([h1, h2, h3], {'관측 수온(Detrend)', '조화회귀 모델', '조석 주기 대역 (1~36h)'}, 'Location', 'southwest', 'FontSize', 12);
grid on;
% --- [오른쪽] 30일 이동 구간별 R^2 일관성 (로컬 함수 없이 부분 실행 100% 가능) ---
ax_v2 = nexttile;
step_dense = round(5 * Fs);
starts_d = 1:step_dense:(N - L + 1);
win_R2_d = zeros(length(starts_d), 1);

for k = 1:length(starts_d)
    idx_d = starts_d(k) : starts_d(k) + L - 1;
    t_sub = t_days(idx_d);
    y_sub = detrend(temp(idx_d));
    
    % 로컬 함수 호출 대신 직접 행렬 회귀로 R^2 계산
    X_sub = [ones(length(t_sub), 1), cos(2*pi*t_sub*freqs), sin(2*pi*t_sub*freqs)];
    y_hat_sub = X_sub * (X_sub \ y_sub);
    win_R2_d(k) = 1 - sum((y_sub - y_hat_sub).^2) / sum((y_sub - mean(y_sub)).^2);
end
t_win_center = t_utc(starts_d + floor(L/2));

plot(t_win_center, win_R2_d, '-o', 'Color', [0.8500 0.3250 0.0980], ...
    'LineWidth', 2.0, 'MarkerSize', 6, 'MarkerFaceColor', [0.8500 0.3250 0.0980]); hold on;

yline(median(win_R2_d), '--k', sprintf('중앙값: %.4f', median(win_R2_d)), ...
    'LineWidth', 1.5, 'FontSize', 12, 'FontWeight', 'bold', ...
    'LabelVerticalAlignment', 'top', 'LabelHorizontalAlignment', 'right');

yline(ci_win_R2(1), ':b', sprintf('95%% 하한: %.4f', ci_win_R2(1)), ...
    'LineWidth', 1.3, 'FontSize', 11, 'FontWeight', 'bold', ...
    'LabelVerticalAlignment', 'bottom', 'LabelHorizontalAlignment', 'left');

yline(ci_win_R2(2), ':b', sprintf('95%% 상한: %.4f', ci_win_R2(2)), ...
    'LineWidth', 1.3, 'FontSize', 11, 'FontWeight', 'bold', ...
    'LabelVerticalAlignment', 'top', 'LabelHorizontalAlignment', 'left');
hold off;

y_min = min([win_R2_d; ci_win_R2(1)]) - 0.015;
y_max = max([win_R2_d; ci_win_R2(2)]) + 0.015;
ylim([y_min, y_max]);
xlim('tight');

xlabel('관측 시각 (UTC, 30일 윈도우 중심)', 'FontSize', 14, 'FontWeight', 'bold');
ylabel('결정계수 (R^2)', 'FontSize', 14, 'FontWeight', 'bold');
title('30일 이동 구간별 R^2 일관성 및 95% 분포', 'FontSize', 14, 'FontWeight', 'bold');
grid on;

set([ax_v1 ax_v2], 'FontSize', 14, 'FontWeight', 'bold', 'LineWidth', 1.2);
exportgraphics(gcf, 'r2_validation_plots.png', 'Resolution', 300);

% ---------------------------------------------------------
% 로컬 함수: 최소제곱 조화회귀 + Newey-West HAC 공분산 + Delta Method 오차
% ---------------------------------------------------------
function res = fit_harmonic_regression(t_days, y, freqs, names, max_lag)
    if nargin < 5, max_lag = 0; end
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
    e = y - y_hat;
    
    SS_res = sum(e.^2);
    SS_tot = sum((y - mean(y)).^2);
    R2 = 1 - (SS_res / SS_tot);
    
    XtX_inv = inv(X' * X);
    if max_lag > 0
        Xe = X .* e;
        S = Xe' * Xe;
        for lag = 1:max_lag
            w_bartlett = 1 - lag / (max_lag + 1);
            Gamma = Xe(lag+1:end, :)' * Xe(1:end-lag, :);
            S = S + w_bartlett * (Gamma + Gamma');
        end
        Cov_beta = XtX_inv * S * XtX_inv;
    else
        s2 = SS_res / (N - (2*M + 1));
        Cov_beta = s2 * XtX_inv;
    end
    
    amp       = zeros(M, 1);
    amp_se    = zeros(M, 1);
    phase_deg = zeros(M, 1);
    phase_se  = zeros(M, 1);
    a_coef    = zeros(M, 1);
    b_coef    = zeros(M, 1);
    
    eq_parts = cell(M + 1, 1);
    eq_parts{1} = sprintf('%.5f', beta(1));
    
    for k = 1:M
        idx = [2*k, 2*k+1];
        a = beta(idx(1));
        b = beta(idx(2));
        C = Cov_beta(idx, idx);
        
        a_coef(k) = a;
        b_coef(k) = b;
        
        A = hypot(a, b);
        amp(k) = A;
        phase_deg(k) = mod(atan2d(b, a), 360);
        
        grad_A = [a; b] / A;
        amp_se(k) = sqrt(grad_A' * C * grad_A);
        
        grad_phi = [-b; a] / (A^2);
        phase_se(k) = rad2deg(sqrt(grad_phi' * C * grad_phi));
        
        eq_parts{k+1} = sprintf(' + %.5f*cos(2*pi*%.6f*t - %.2f°)[%s]', ...
            amp(k), freqs(k), phase_deg(k), names{k});
    end
    
    res.beta = beta;
    res.Cov_beta = Cov_beta;
    res.c0 = beta(1);
    res.a = a_coef;
    res.b = b_coef;
    res.amp = amp;
    res.amp_se = amp_se;
    res.phase_deg = phase_deg;
    res.phase_se = phase_se;
    res.y_hat = y_hat;
    res.R2 = R2;
    res.equation_str = strjoin(eq_parts, '');
end
