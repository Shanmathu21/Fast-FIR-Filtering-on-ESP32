%% filter_visualize.m
% Visualise the 128-tap Kaiser low-pass FIR used in this project.
% Replaces the deleted filterDesigner-era scripts (filter.m, kaiser.m, compare.m, ...).
%
% Figure 1: frequency response of the design (double vs Q15 coefficients)
%           magnitude, passband zoom, impulse response, phase and group delay
% Figure 2: window comparison at N = 128 (why Kaiser): Rectangular, Hann,
%           Hamming, Blackman, Kaiser beta = 6
% Figure 3: Kaiser beta trade-off (beta = 2, 4, 6, 8)
% Saves PNGs in ./figures and prints the key numbers.

clc; clear; close all;

%% Specification (same as input_ref.m)
Fs   = 52.1e3;      % sample rate (Hz)
Fc   = 3e3;         % cut-off (Hz)
Ntap = 128;         % number of taps
N    = Ntap - 1;    % filter order
beta = 6;           % Kaiser beta

b  = fir1(N, Fc/(Fs/2), 'low', kaiser(Ntap, beta));   % double-precision design
B  = round(b * 32768);                                % Q15 coefficients (as in the C code)
bq = B / 32768;                                       % Q15 values back as gains

nfft = 8192;
[H,  f] = freqz(b,  1, nfft, Fs);
[Hq, ~] = freqz(bq, 1, nfft, Fs);
HdB  = 20*log10(abs(H));
HqdB = 20*log10(abs(Hq));

figDir = fullfile(fileparts(mfilename('fullpath')), '..', 'figures');
if ~exist(figDir, 'dir'), mkdir(figDir); end

%% Key numbers
f3   = f(find(HdB < -3, 1));
f6   = f(find(HdB < -6, 1));
pb   = f <= 1500;                         % flat part of the passband (roll-off starts above this)
sb   = f >= 4000;                         % stopband region
ripple = max(HdB(pb)) - min(HdB(pb));
fprintf('--- 128-tap Kaiser (beta = %g) low-pass, Fs = %.1f kHz, Fc = %.1f kHz ---\n', beta, Fs/1e3, Fc/1e3);
fprintf('-3 dB frequency            : %.0f Hz\n', f3);
fprintf('-6 dB frequency            : %.0f Hz\n', f6);
fprintf('Passband ripple (0-1.5 kHz): %.4f dB\n', ripple);
fprintf('Stopband peak  (>= 4 kHz)  : %.1f dB (double), %.1f dB (Q15)\n', max(HdB(sb)), max(HqdB(sb)));
fprintf('DC gain                    : %.5f (double), %.5f (Q15, sum(B) = %d)\n', sum(b), sum(bq), sum(B));
fprintf('Group delay                : %.1f samples = %.3f ms (linear phase)\n', N/2, (N/2)/Fs*1e3);
fprintf('Coefficients symmetric     : %d\n', isequal(B, fliplr(B)));

%% Figure 1: the design
fig1 = figure('Color', 'w', 'Position', [100 100 1100 750], 'Name', 'Filter design');

subplot(2,2,1);
plot(f/1e3, HdB, 'b', 'LineWidth', 1.4); hold on;
plot(f/1e3, HqdB, 'r--', 'LineWidth', 1.0);
xline(Fc/1e3, 'k:', '3 kHz');
grid on; xlim([0 Fs/2e3]); ylim([-120 10]);
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
title('Magnitude response');
legend('Double', 'Q15 (C code)', 'Location', 'southwest');

subplot(2,2,2);
plot(f/1e3, HdB, 'b', 'LineWidth', 1.4); hold on;
plot(f/1e3, HqdB, 'r--', 'LineWidth', 1.0);
yline(-3, 'k:', '-3 dB'); yline(-6, 'k:', '-6 dB');
grid on; xlim([0 4]); ylim([-10 1]);
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
title('Passband and transition (zoom)');

subplot(2,2,3);
stem(0:N, B, 'filled', 'MarkerSize', 3);
grid on; xlim([0 N]);
xlabel('Tap n'); ylabel('B[n] (Q15 integer)');
title('Impulse response (symmetric, 128 taps)');

subplot(2,2,4);
yyaxis left;
plot(f/1e3, unwrap(angle(H)), 'LineWidth', 1.2);
ylabel('Phase (rad)');
yyaxis right;
[gd, fg] = grpdelay(b, 1, nfft, Fs);
plot(fg/1e3, gd, 'LineWidth', 1.2); ylim([0 2*N/2]);
ylabel('Group delay (samples)');
grid on; xlim([0 Fc*1.5/1e3]);
xlabel('Frequency (kHz)');
title(sprintf('Linear phase: constant group delay = %.1f samples', N/2));

exportgraphics(fig1, fullfile(figDir, 'filter_response.png'), 'Resolution', 150);

%% Figure 2: window comparison at the same length
wins = {rectwin(Ntap), hann(Ntap), hamming(Ntap), blackman(Ntap), kaiser(Ntap, beta)};
names = {'Rectangular', 'Hann', 'Hamming', 'Blackman', sprintf('Kaiser (\\beta = %g)', beta)};
fig2 = figure('Color', 'w', 'Position', [120 120 1000 450], 'Name', 'Window comparison');
hold on;
fprintf('\n--- Window comparison (N = %d, Fc = 3 kHz) ---\n', Ntap);
fprintf('%-18s %10s %14s %14s\n', 'Window', '-6 dB (Hz)', 'Ripple (dB)', 'Stopband (dB)');
for k = 1:numel(wins)
    bk = fir1(N, Fc/(Fs/2), 'low', wins{k});
    Hk = 20*log10(abs(freqz(bk, 1, nfft, Fs)));
    plot(f/1e3, Hk, 'LineWidth', 1.1);
    fprintf('%-18s %10.0f %14.3f %14.1f\n', strrep(names{k}, '\beta', 'beta'), ...
        f(find(Hk < -6, 1)), max(Hk(pb)) - min(Hk(pb)), max(Hk(sb)));
end
grid on; xlim([0 10]); ylim([-140 5]);
xline(Fc/1e3, 'k:');
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
title(sprintf('Window comparison, %d taps, F_c = 3 kHz', Ntap));
legend(names, 'Location', 'northeast');
exportgraphics(fig2, fullfile(figDir, 'window_comparison.png'), 'Resolution', 150);

%% Figure 3: Kaiser beta trade-off
betas = [2 4 6 8];
fig3 = figure('Color', 'w', 'Position', [140 140 1000 450], 'Name', 'Kaiser beta');
hold on;
fprintf('\n--- Kaiser beta trade-off ---\n');
fprintf('%-6s %16s %14s\n', 'beta', 'Transition (Hz)', 'Stopband (dB)');
for k = 1:numel(betas)
    bk = fir1(N, Fc/(Fs/2), 'low', kaiser(Ntap, betas(k)));
    Hk = 20*log10(abs(freqz(bk, 1, nfft, Fs)));
    plot(f/1e3, Hk, 'LineWidth', 1.1);
    fpass = f(find(Hk < -1, 1));          % -1 dB edge
    fstop = f(find(Hk < -60, 1));         % -60 dB edge
    if isempty(fstop), fstop = NaN; end
    fprintf('%-6g %16.0f %14.1f\n', betas(k), fstop - fpass, max(Hk(f >= Fc + 1500)));
end
grid on; xlim([0 10]); ylim([-140 5]);
xline(Fc/1e3, 'k:');
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
title('Kaiser window: larger \beta = lower stopband, wider transition');
legend(arrayfun(@(x) sprintf('\\beta = %g', x), betas, 'UniformOutput', false), 'Location', 'northeast');
exportgraphics(fig3, fullfile(figDir, 'kaiser_beta.png'), 'Resolution', 150);

fprintf('\nFigures saved in ./figures\n');
