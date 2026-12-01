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

dt = median(diff(tp));
Fs = 86400 / dt;

% 2. 선형 추세 제거(detrend) 후 전체 기간 단일 FFT
[f, pSpec] = calc_amp_spectrum(detrend(p), Fs);
[~, tSpec] = calc_amp_spectrum(detrend(temp), Fs);

% 주요 조석 분조 가이드라인
tidal_freqs  = [0.9295, 1.0027, 1.9323, 2.0000, 3.8645];
tidal_labels = {'O_1', 'K_1', 'M_2', 'S_2', 'M_4'};

% 시각화
figure('Name', '진폭 스펙트럼 (Detrend + 단일 FFT)');
tiledlayout(2, 1, 'TileSpacing', 'compact');

ax(1) = nexttile;
plot(f, pSpec, 'LineWidth', 0.9, 'Color', [0 0.4470 0.7410]);
hold on;
for k = 1:length(tidal_freqs)
    xline(tidal_freqs(k), '--', tidal_labels{k}, 'Color', [0.45 0.45 0.45], 'LabelVerticalAlignment', 'top');
end
hold off;
xlim([0 4.5]);
ylabel('진폭 (psi)');
title('해저 압력 진폭 스펙트럼');
grid on;

ax(2) = nexttile;
plot(f, tSpec, 'LineWidth', 0.9, 'Color', [0.8500 0.3250 0.0980]);
hold on;
for k = 1:length(tidal_freqs)
    xline(tidal_freqs(k), '--', tidal_labels{k}, 'Color', [0.45 0.45 0.45], 'LabelVerticalAlignment', 'top');
end
hold off;
xlim([0 4.5]);
ylabel('진폭 (°C)');
xlabel('주파수 (cpd)');
title('열수 온도 진폭 스펙트럼');
grid on;

linkaxes(ax, 'x');

% 단측 진폭 스펙트럼 함수
function [f, amp] = calc_amp_spectrum(x, Fs)
    N = length(x);
    Y = fft(x);
    P2 = abs(Y / N);
    amp = P2(1:floor(N/2)+1);
    amp(2:end-1) = 2 * amp(2:end-1);
    f = Fs * (0:floor(N/2))' / N;
end