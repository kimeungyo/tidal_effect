clear, clc, close all

p = double(ncread('pressure_subset.nc', 'botpres'));
temp = double(ncread('temperature_subset.nc', 'tempsfl_05'));
tp = double(ncread('pressure_subset.nc', 'time'));

p = p(:); temp = temp(:); tp = tp(:);
p(~isfinite(p) | p == -9999) = NaN;
p = fillmissing(p, 'linear', 'EndValues', 'nearest');
temp(~isfinite(temp) | temp == -9999) = NaN;
temp = fillmissing(temp, 'linear', 'EndValues', 'nearest');

dt = median(diff(tp));
Fs = 86400 / dt;

% 비교할 기간 목록 (단위: 일)
win_days = [1, 3, 7, 14, 30, 90];
labels = {'1일', '3일', '7일', '14일', '1개월 (30일)', '3개월 (90일)'};

% 시작 인덱스 (데이터 초반 안정화를 위해 15일차부터 시작)
start_idx = round(15 * Fs) + 1;

figure('Name', '분석 기간별 진폭 스펙트럼 비교');
tiledlayout(length(win_days), 2, 'TileSpacing', 'compact', 'Padding', 'compact');

for i = 1:length(win_days)
    N_win = round(win_days(i) * Fs);
    end_idx = min(start_idx + N_win - 1, length(p));
    
    p_sub = p(start_idx:end_idx);
    t_sub = temp(start_idx:end_idx);
    
    [f, pSpec] = calc_amp_spectrum(p_sub - mean(p_sub), Fs);
    [~, tSpec] = calc_amp_spectrum(t_sub - mean(t_sub), Fs);
    
    % 왼쪽 열: 해저 압력
    ax1 = nexttile;
    plot(f, pSpec, 'LineWidth', 1.1, 'Color', [0 0.4470 0.7410]);
    xlim([0 4.5]);
    ylabel('psi');
    title(['압력 - ' labels{i}]);
    grid on;
    if i < length(win_days), set(ax1, 'XTickLabel', []); else, xlabel('주파수 (cpd)'); end
    
    % 오른쪽 열: 열수 온도
    ax2 = nexttile;
    plot(f, tSpec, 'LineWidth', 1.1, 'Color', [0.8500 0.3250 0.0980]);
    xlim([0 4.5]);
    ylabel('°C');
    title(['온도 - ' labels{i}]);
    grid on;
    if i < length(win_days), set(ax2, 'XTickLabel', []); else, xlabel('주파수 (cpd)'); end
end

function [f, amp] = calc_amp_spectrum(x, Fs)
    N = length(x);
    Y = fft(x);
    P2 = abs(Y / N);
    amp = P2(1:floor(N/2)+1);
    amp(2:end-1) = 2 * amp(2:end-1);
    f = Fs * (0:floor(N/2))' / N;
end