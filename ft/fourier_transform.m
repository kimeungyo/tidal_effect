clear, clc, close all

load 'fft_example.mat'

figure;
plot(t, data);

dt = t(2) - t(1); % 시간 간격, sampling rate, unit= second
Fs = 1/dt; % sampling frequency, unit = Hz
f_N = Fs / 2; % Nyquist frequency, unit = Hz - 의미를 부여할 수 있는 최대주파수
N = length(data); % 데이터 개수
df = Fs / N; % freqency interval (주파수 간격) - x값의 간격지정

A = fft(data); % fourier transform
% -> complex double; 복소수 형태로 저장. 오일러 공식
% 코사인의 개수와 사인의 개수 (위상 표현)

%%
A2 = abs(A)/N % 진폭이 구해짐. 복소수를 제곱해서 루트 / 개수로 나눔
% 주파수에 따른 진폭값 (양쪽)
%figure(A2)= 대칭인데, 절반으로 취득
A1 = A2(1:ceil(N/2))*2; %주파수에 따른 진폭값 (한쪽), yrkqt
f = (0:ceil(N/2)-1)*df; % x축 값

figure;
plot(f, A1);
set(gca, 'xlim', [0 5]);
xlabel('freqeuncy, unit=[Hz]');
ylabel('Amplitude');

%% ifft

data2=ifft(A);
figure;
plot(t, data2); % 원래 그래프로 그려짐
