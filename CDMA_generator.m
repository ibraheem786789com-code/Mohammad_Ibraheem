close all; clc; clear;

%% -------------------- 1. Read and Quantize Audio --------------------
[x, gs] = audioread('voice1.wav');
[y, fs] = audioread('voice2.wav');
x = mean(x, 2);     
x = x(1:gs*0.1); 
y = mean(y, 2);     
y = y(1:fs*0.1); 

num_bits = 8;
levels = 2^num_bits;
step_size = 2 / (levels - 1);

xq = round((x + 1) / step_size);
yq = round((y + 1) / step_size);

bin_stream1 = de2bi(xq, 8, 'left-msb');
tx_bits1 = reshape(bin_stream1.',[], 1);

bin_stream2 = de2bi(yq, 8, 'left-msb');
tx_bits2 = reshape(bin_stream2.',[], 1);

%% -------------------- 2. CDMA Spreading --------------------
N = 64; 
walsh = hadamard(N);  
user_id1 = 3;  
user_id2 = 4;

code1 = walsh(user_id1, :);
code2 = walsh(user_id2, :);

spread_bits1 = zeros(1, length(tx_bits1) * length(code1));
spread_bits2 = zeros(1, length(tx_bits2) * length(code2));

for i = 1:length(tx_bits1)
    bit1 = 2 * tx_bits1(i) - 1;          
    spread_bits1((i-1)*length(code1)+1 : i*length(code1)) = bit1 * code1;
end

for i = 1:length(tx_bits2)
    bit2 = 2 * tx_bits2(i) - 1;          
    spread_bits2((i-1)*length(code2)+1 : i*length(code2)) = bit2 * code2;
end

a = spread_bits1;
b = spread_bits2;
c = (a + 1)'/2;   % convert bipolar to binary for modulation

%% -------------------- 3. QPSK Modulation --------------------
if license('test', 'Communication_Toolbox')
    qpskModulator = comm.QPSKModulator('BitInput', true, 'PhaseOffset', pi/4);
    modulatedSignal = qpskModulator(c);
end

%% -------------------- 4. Plot I and Q --------------------
figure;
subplot(2,1,1);
plot(real(modulatedSignal(1:1000)), 'b');
title('QPSK Modulated Signal - In-phase (I)');
xlabel('Sample'); ylabel('Amplitude'); grid on;

subplot(2,1,2);
plot(imag(modulatedSignal(1:1000)), 'r');
title('QPSK Modulated Signal - Quadrature (Q)');
xlabel('Sample'); ylabel('Amplitude'); grid on;

%% -------------------- 5. Upconversion --------------------
I = real(modulatedSignal);
Q = imag(modulatedSignal);
fs = 1e6;
fc = 800e6;    

t = (0:length(I)-1)' / fs;

s_RF = I .* cos(2*pi*fc*t) - Q .* sin(2*pi*fc*t);

figure;
subplot(3,1,1);
plot(t(1:500), I(1:500)); title('I(t)'); grid on;
subplot(3,1,2);
plot(t(1:500), Q(1:500)); title('Q(t)'); grid on;
subplot(3,1,3);
plot(t(1:500), s_RF(1:500)); title('RF Upconverted Signal'); grid on;
xlabel('Time (s)');
%% ----------- 6. Spectrum Analysis (Baseband + RF, scaled correctly) -----------

fs = 1e6;       % sampling rate
fc = 800e6;     % carrier frequency
L  = 2^nextpow2(length(modulatedSignal));

% Compute spectra
spec_cdma = 20*log10(abs(fftshift(fft(spread_bits1, L)))/max(abs(fft(spread_bits1, L))) + 1e-6);
spec_qpsk = 20*log10(abs(fftshift(fft(modulatedSignal, L)))/max(abs(fft(modulatedSignal, L))) + 1e-6);
spec_rf   = 20*log10(abs(fftshift(fft(s_RF, L)))/max(abs(fft(s_RF, L))) + 1e-6);

% Frequency axes
f_baseband = linspace(-fs/2, fs/2, L);
f_RF       = linspace(-fs/2, fs/2, L) + fc;

figure;

% --- CDMA spread signal ---
subplot(3,1,1);
plot(f_baseband/1e3, spec_cdma, 'LineWidth', 1.2);
xlim([-300 300]); % zoom to ±300 kHz
title('CDMA Spread Spectrum (Baseband)');
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)'); grid on;
hold on; yline(-3,'--r','3 dB BW marker');

% --- QPSK baseband ---
subplot(3,1,2);
plot(f_baseband/1e3, spec_qpsk, 'LineWidth', 1.2);
xlim([-300 300]); % show only ±300 kHz
title('QPSK Baseband Spectrum (Expected BW ≈ ±128 kHz)');
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
grid on;
xline(-128,'--r','-128 kHz'); xline(128,'--r','+128 kHz');

% --- Upconverted RF ---
subplot(3,1,3);
plot(f_RF/1e6, spec_rf, 'LineWidth', 1.2);
title('Upconverted RF Spectrum (centered at 800 MHz)');
xlabel('Frequency (MHz)'); ylabel('Magnitude (dB)');
xlim([799.6 800.4]); % zoom around carrier ±400 kHz
grid on;
