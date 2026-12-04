clc; clear; close all;


freq_str = '2500Hz';

% File names
file_in  = ['input_q15_', freq_str, '.txt'];
file_mat = ['output_q15_', freq_str, '.txt'];
file_c   = ['output_C_', freq_str, '.txt'];

if ~exist(file_in, 'file') || ~exist(file_mat, 'file') || ~exist(file_c, 'file')
    error('One or more files for %s are missing from the folder!', freq_str);
end

% Load and normalize
x = double(load(file_in)) / 32767;
y_matlab = double(load(file_mat)) / 32767;
y_c = double(load(file_c)) / 32767;

% Parameters
Fs = 52.1e3;
Nfft = 4096;
half = 1:Nfft/2;
f = (0:Nfft-1)*(Fs/Nfft);

% FFT and dB Conversion
X_dB = 20*log10(abs(fft(x, Nfft)));
Y_matlab_dB = 20*log10(abs(fft(y_matlab, Nfft)));
Y_c_dB = 20*log10(abs(fft(y_c, Nfft)));

% Plot
figure('Color', 'w');
plot(f(half), X_dB(half), 'k', 'LineWidth', 1.5); hold on;
plot(f(half), Y_matlab_dB(half), 'b', 'LineWidth', 2.5); 
plot(f(half), Y_c_dB(half), 'r', 'LineWidth', 1.2); 

legend('Input Signal','MATLAB Reference','C Implementation');
title(['FFT Comparison at ', freq_str]);
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
xlim([0 10000]);
grid on;