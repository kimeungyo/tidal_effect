p = double(ncread('pressure_subset.nc', 'botpres'));
temp = double(ncread('temperature_subset.nc', 'tempsfl_05'));
tp = double(ncread('pressure_subset.nc', 'time'));
tt = double(ncread('temperature_subset.nc', 'time'));

% 열벡터로 통일
p = p(:);
temp = temp(:);
tp = tp(:);
tt = tt(:);

% 압력과 온도 모두 결측치 제거 및 선형 보간
p(~isfinite(p) | p == -9999) = NaN;
p = fillmissing(p, 'linear', 'EndValues', 'nearest');

temp(~isfinite(temp) | temp == -9999) = NaN;
temp = fillmissing(temp, 'linear', 'EndValues', 'nearest');

dt = median(diff(tp));              % 관측 간격 [초]
Fs = 86400 / dt;                    % 하루당 표본 수 (cpd)
N = length(tp);                     % 전체 데이터 길이

% 단측 진폭 스펙트럼 계산 (평균값 제거 후 FFT)
[f, pSpec] = calc_amp_spectrum(p - mean(p), Fs);
[~, tSpec] = calc_amp_spectrum(temp - mean(temp), Fs);

% 시각화 (반일주 피크가 잘 보이도록 x축을 0 ~ 5 cpd로 제한)
figure;
tiledlayout(2, 1);

ax(1) = nexttile;
plot(f, pSpec, 'LineWidth', 1.2);
xlim([0 5]);                        % 필요시 [0 Fs/2]로 전체 대역 확인 가능
ylabel('진폭 (psi)');
title('해저 압력 진폭 스펙트럼 (FFT)');
grid on;

ax(2) = nexttile;
plot(f, tSpec, 'LineWidth', 1.2);
xlim([0 5]);
ylabel('진폭 (°C)');
xlabel('주파수 (cycles per day, cpd)');
title('열수 온도 진폭 스펙트럼 (FFT)');
grid on;

linkaxes(ax, 'x');

% ---------------------------------------------------------
% 로컬 함수: 물리적 단위를 보존하는 단측 진폭 스펙트럼 계산
% ---------------------------------------------------------
function [f, amp] = calc_amp_spectrum(x, Fs)
    N = length(x);
    Y = fft(x);
    
    % 양의 주파수 절반만 추출
    P2 = abs(Y / N);
    amp = P2(1:floor(N/2)+1);
    amp(2:end-1) = 2 * amp(2:end-1); % 음의 주파수 에너지를 합산해 실제 사인파 진폭 복원
    
    % 주파수 축 (단위: cpd)
    f = Fs * (0:floor(N/2))' / N;
end
