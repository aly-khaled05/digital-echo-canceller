%% Phase 3: The Channel Seen by the Canceller (Q24 - Q30)
% Digital Echo Canceller for a Hands-Free Sound System
% Complies with all project rules:
%   - No banned rate-conversion functions (resample, decimate, downsample, interp, upsample, etc.)
%   - All fine-grid analog filters designed in ZPK form and applied as Lx6 SOS matrices via sosfilt
%   - Loads calibrated room & converter parameters from phase2_calibrated.mat (or recomputes if absent)
%   - Saves discrete equivalent channels h_A, h_B, calibrated sigma_v, and struct P_base to phase3_calibrated.mat
clear; close all; clc;

%% Load Phase 2 Calibrated Parameters (or Reconstruct Standalone)
if isfile('phase2_calibrated.mat')
    load('phase2_calibrated.mat', 'Fa', 'fs', 'OSR', 'fp', 'fst', 'sos_base', ...
        'tau_A', 'a_A_scaled', 'hc_A_scaled', 'tau_B', 'a_B_scaled', 'hc_B_scaled', ...
        'room_scale', 'GD', 'GA', 'BA', 'BD');
else
    assert(isfile('room_A.txt') && isfile('room_B.txt'), ...
        'Missing phase2_calibrated.mat and room_A.txt / room_B.txt.');
    Fa  = 192000;
    fs  = 16000;
    OSR = Fa / fs; % 12
    fp  = 7200;
    fst = fs - fp; % 8800 Hz
    [sos_base, ~] = design_lowpass('ellip', fp, fst, Fa);

    RA = load('room_A.txt'); tau_A = RA(:, 1); a_A = RA(:, 2);
    RB = load('room_B.txt'); tau_B = RB(:, 1); a_B = RB(:, 2);
    hc_A = room_grid(tau_A, a_A, Fa);

    rng(2026);
    x_cal = 0.25 * randn(5 * fs, 1);
    [xc_cal, ~] = dac_model(x_cal, OSR, sos_base, Inf, 1);
    d_cal       = adc_model(fftfilt(hc_A, xc_cal), OSR, sos_base, Inf, 1);
    erl_raw     = 10 * log10(mean(x_cal.^2) / mean(d_cal.^2));
    room_scale  = 10 ^ ((erl_raw - 6.0) / 20);

    a_A_scaled  = a_A * room_scale;
    a_B_scaled  = a_B * room_scale;
    hc_A_scaled = hc_A * room_scale;
    hc_B_scaled = room_grid(tau_B, a_B_scaled, Fa);

    GD = agc_gain(x_cal, 0);
    GA = agc_gain(d_cal * room_scale, 0);
    BA = 14;
    BD = 14;
end

% Define baseline parameter structure P
P_base.OSR = OSR;
P_base.rec = sos_base;
P_base.aa  = sos_base;
P_base.BD  = BD;
P_base.GD  = GD;
P_base.BA  = BA;
P_base.GA  = GA;

% Ideal (unquantized, noiseless) parameter structure for LTI channel measurement
P_ideal     = P_base;
P_ideal.BD  = Inf;
P_ideal.BA  = Inf;

%% ========================================================================
%  Q24 & Q25: Measure Discrete-Time Impulse Response h[n] of Baseline Room
%  ========================================================================
fprintf('=== Q24 & Q25: Discrete-Time Equivalent Channel h[n] Measurement ===\n');
N_imp = 1024; % 64 ms at fs = 16 kHz (captures full 60 ms room + filter tail)
imp   = [1; zeros(N_imp - 1, 1)];

h_A = sound_system(imp, hc_A_scaled, [], 0, P_ideal);
h_B = sound_system(imp, hc_B_scaled, [], 0, P_ideal);

% Direct-path delay vs. largest discrete tap
tau0_s    = min(tau_A);
tau0_ms   = tau0_s * 1000;
tau0_samp = tau0_s * fs;

[~, idx_max] = max(abs(h_A));
n_max        = idx_max - 1;          % 0-based discrete tap index
t_max_ms     = (n_max / fs) * 1000;  % Time in ms

% Group delay of ZOH + rec + aa at 1 kHz in samples at fs
gd_flt_fine = grpdelay(sos_base, [1000, 2000], Fa);
d_chain_ms  = 1000 * (2 * gd_flt_fine(1) / Fa + 1 / (2 * fs));
d_chain_smp = d_chain_ms * 1e-3 * fs;

fprintf('  Direct-path delay tau0             : %.4f ms (%.2f samples at fs = 16 kHz)\n', ...
    tau0_ms, tau0_samp);
fprintf('  Converter chain group delay (1 kHz): %.4f ms (%.2f samples at fs = 16 kHz)\n', ...
    d_chain_ms, d_chain_smp);
fprintf('  Largest discrete tap of h[n]       : n = %d (t = %.4f ms, value = %+.6f)\n', ...
    n_max, t_max_ms, h_A(idx_max));
fprintf('  Shift past direct-path delay       : +%.4f ms (+%.2f samples)\n', ...
    t_max_ms - tau0_ms, n_max - tau0_samp);

figure('Name', 'Q25: Equivalent Discrete Channel h[n] vs. Analog Room Paths', ...
    'Position', [100 110 1020 560]);

subplot(2, 1, 1);
n_vec = (0 : N_imp - 1)';
t_ms  = (n_vec / fs) * 1000;
stem(tau_A * 1000, a_A_scaled, 'Color', [0.75 0.75 0.75], 'Marker', 'none', ...
    'LineWidth', 0.8, 'DisplayName', 'Scaled analog paths a_i \delta(t - \tau_i)'); hold on;
plot(t_ms, h_A, 'b-o', 'MarkerSize', 3, 'LineWidth', 1.0, ...
    'DisplayName', 'Discrete equivalent h[n] (f_s = 16 kHz)');
plot(t_max_ms, h_A(idx_max), 'rv', 'MarkerFaceColor', 'r', 'MarkerSize', 7, ...
    'DisplayName', sprintf('Largest tap: n = %d (%.3f ms)', n_max, t_max_ms));
xline(tau0_ms, '--k', sprintf('\\tau_0 = %.3f ms', tau0_ms), 'LineWidth', 1.1, ...
    'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
grid on; xlim([0 64]);
xlabel('Time (ms)'); ylabel('Amplitude');
title('Q25a: Full Discrete-Time Channel h[n] and Scaled Analog Paths (0 to 64 ms)');
legend('Location', 'northeast');

subplot(2, 1, 2);
stem(tau_A * 1000, a_A_scaled, 'r^', 'MarkerFaceColor', 'r', 'MarkerSize', 5, ...
    'LineWidth', 1.0, 'DisplayName', 'Analog paths a_i at \tau_i'); hold on;
stem(t_ms, h_A, 'bo', 'MarkerFaceColor', 'b', 'MarkerSize', 4.5, ...
    'LineWidth', 1.1, 'DisplayName', 'Discrete taps h[n] at nT_s');
xline(tau0_ms, '--k', 'Direct path \tau_0', 'LineWidth', 1.1, ...
    'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
grid on; xlim([0 6]);
xlabel('Time (ms)'); ylabel('Amplitude');
title('Q25b: Early Reflections Zoom (0 to 6 ms) — Converter Group Delay Shifts Peak Past \tau_0');
legend('Location', 'northeast');

%% ========================================================================
%  Q26: Compare sound_system with filter(h, 1, x) (With & Without AA Filter)
%  ========================================================================
fprintf('\n=== Q26: FIR Equivalence & Anti-Aliasing Filter Comparison ===\n');
rng(101);
N_wn = 2 * fs; % 2 seconds of white noise at 16 kHz
x_wn = 0.25 * randn(N_wn, 1);

% 1. With anti-aliasing filter (sos_base)
d_with_aa = sound_system(x_wn, hc_A_scaled, [], 0, P_ideal);
y_fir_aa  = filter(h_A, 1, x_wn);

err_with_aa_db = 10 * log10(mean((d_with_aa - y_fir_aa).^2) / mean(d_with_aa.^2));
max_err_aa     = max(abs(d_with_aa - y_fir_aa));

% 2. Without anti-aliasing filter (P.aa = [])
P_no_aa    = P_ideal;
P_no_aa.aa = [];
d_no_aa    = sound_system(x_wn, hc_A_scaled, [], 0, P_no_aa);
h_no_aa    = sound_system(imp,  hc_A_scaled, [], 0, P_no_aa);
y_fir_noaa = filter(h_no_aa, 1, x_wn);

% Compare d_no_aa against (a) filter(h_A, 1, x) [anti-aliased channel] and (b) its own LTI FIR
diff_vs_aa_fir_db   = 10 * log10(mean((d_no_aa - y_fir_aa).^2)   / mean(y_fir_aa.^2));
diff_vs_noaa_fir_db = 10 * log10(mean((d_no_aa - y_fir_noaa).^2) / mean(d_no_aa.^2));

fprintf('  With AA filter   : sound_system vs filter(h_A, 1, x)     = %+.2f dB (max diff = %.2e)\n', ...
    err_with_aa_db, max_err_aa);
fprintf('  Without AA filter: sound_system vs filter(h_A, 1, x)     = %+.2f dB (aliasing distortion)\n', ...
    diff_vs_aa_fir_db);
fprintf('  Without AA filter: sound_system vs filter(h_noAA, 1, x)  = %+.2f dB (still LTI)\n', ...
    diff_vs_noaa_fir_db);

%% ========================================================================
%  Q27: DTFT of h[n] vs. Product of Analog Frequency Responses (|f| < fs/2)
%  ========================================================================
fprintf('\n=== Q27: DTFT of h[n] vs. Analog Frequency Response Product ===\n');
nfft_dtft = 16384;
H_dtft    = fft(h_A, nfft_dtft);
bins_pos  = 1 : (nfft_dtft / 2 + 1);
f_dtft    = (0 : nfft_dtft / 2)' * (fs / nfft_dtft);
H_dtft    = H_dtft(bins_pos);

% Continuous-time analog product:
%   ZOH: (1/Ts) * integral_0^Ts exp(-j*2*pi*f*t) dt = sinc(f*Ts) * exp(-j*pi*f*Ts)
%   Note: check both exp(-j*pi*f*Ts) (exact ZOH phase) and exp(-j*2*pi*f*Ts)
Ts = 1 / fs;
sinc_term = ones(size(f_dtft));
nz = f_dtft > 0;
sinc_term(nz) = sin(pi * f_dtft(nz) * Ts) ./ (pi * f_dtft(nz) * Ts);

H_rec_f = sos_freqz(sos_base, f_dtft, Fa);
H_aa_f  = sos_freqz(sos_base, f_dtft, Fa);
H_c_f   = exp(-1j * 2 * pi * f_dtft * tau_A') * a_A_scaled;

H_prod_exact_phase = sinc_term .* exp(-1j * pi * f_dtft * Ts)     .* H_rec_f .* H_c_f .* H_aa_f;
H_prod_2pi_phase   = sinc_term .* exp(-1j * 2 * pi * f_dtft * Ts) .* H_rec_f .* H_c_f .* H_aa_f;

mag_err_db = abs(20*log10(abs(H_dtft) + eps) - 20*log10(abs(H_prod_exact_phase) + eps));
mask_pb    = f_dtft <= fp;
mask_tb    = f_dtft > fp & f_dtft < fs/2;

fprintf('  Max magnitude difference in passband (0 - 7.2 kHz)      : %.4f dB\n', max(mag_err_db(mask_pb)));
fprintf('  Max magnitude difference in transition (7.2 - 8.0 kHz)  : %.4f dB (at f = %.1f Hz)\n', ...
    max(mag_err_db(mask_tb)), f_dtft(find(mag_err_db == max(mag_err_db(mask_tb)), 1)));
fprintf('  Magnitude difference exactly at Nyquist (f = 8.0 kHz)   : %.4f dB\n', mag_err_db(end));

figure('Name', 'Q27: DTFT of h[n] vs. Analog Product Response', 'Position', [120 110 1020 580]);

subplot(2, 1, 1);
plot(f_dtft/1000, 20*log10(abs(H_dtft) + eps), 'b-', 'LineWidth', 1.2, ...
    'DisplayName', 'DTFT |H(e^{j2\pifT_s})|'); hold on;
plot(f_dtft/1000, 20*log10(abs(H_prod_exact_phase) + eps), 'r--', 'LineWidth', 1.1, ...
    'DisplayName', '|sinc(fT_s) H_{rec}(f) H_c(f) H_{aa}(f)|');
xline(fp/1000, ':k', 'f_p = 7.2 kHz', 'LineWidth', 1.1, 'HandleVisibility', 'off');
grid on; xlim([0 fs/2000]); ylim([-60 10]);
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
title('Q27a: Magnitude of Discrete Channel DTFT vs. Analog Response Product (0 to f_s/2)');
legend('Location', 'southwest');

subplot(2, 1, 2);
plot(f_dtft/1000, mag_err_db, 'k-', 'LineWidth', 1.1, ...
    'DisplayName', '| |H_{DTFT}|_{dB} - |H_{analog}|_{dB} |'); hold on;
xline(fp/1000, '--r', 'f_p = 7.2 kHz (Stopband edge f_s - f_p = 8.8 kHz folds here)', ...
    'LineWidth', 1.1, 'LabelVerticalAlignment', 'top', 'HandleVisibility', 'off');
grid on; xlim([0 fs/2000]);
xlabel('Frequency (kHz)'); ylabel('Magnitude Error (dB)');
title('Q27b: Aliasing Discrepancy Near Nyquist Edge (f \rightarrow f_s/2 = 8 kHz)');
legend('Location', 'northwest');

%% ========================================================================
%  Q28: Zeros of 40-Tap Two-Path (1 ms) Channel & Stability Analysis
%  ========================================================================
fprintf('\n=== Q28: Zeros of 40-Tap Two-Path (1 ms) Channel ===\n');
hc_2p_1ms = room_grid([0; 1e-3], [1; 0.7], Fa);
h_2p_full = sound_system(imp, hc_2p_1ms, [], 0, P_ideal);
h_2p_40   = h_2p_full(1 : 40);

z_2p      = roots(h_2p_40);
z_angles  = angle(z_2p);
z_freqs   = abs(z_angles) * fs / (2 * pi);
z_radii   = abs(z_2p);

% Select zeros in upper half-plane (0 <= f <= fs/2) closest to unit circle (r > 0.85)
upper_mask = (imag(z_2p) >= -1e-9) & (z_radii > 0.85);
f_zeros_comb = sort(z_freqs(upper_mask));
r_zeros_comb = z_radii(upper_mask);

% Theoretical Q19 comb notch frequencies in [0, 8 kHz]: (2k+1)*500 Hz
f_notches_q19 = (2*(0:7)' + 1) * 500;

fprintf('  40-tap FIR filter has %d zeros (and 39 poles at z = 0 -> always BIBO stable).\n', length(z_2p));
fprintf('  Upper-half-plane comb zeros near unit circle (radius > 0.85):\n');
for k = 1:numel(f_zeros_comb)
    fprintf('    Zero %d: f = %7.1f Hz (radius |z| = %.4f)\n', k, f_zeros_comb(k), r_zeros_comb(k));
end
fprintf('  Theoretical Q19 comb notches (0 - 8 kHz): [%s] Hz\n', num2str(f_notches_q19', ' %d'));

figure('Name', 'Q28: Z-Plane Zeros of 40-Tap Two-Path (1 ms) Channel', 'Position', [140 120 620 580]);
theta_uc = linspace(0, 2*pi, 512);
plot(cos(theta_uc), sin(theta_uc), 'k--', 'LineWidth', 1.1, 'DisplayName', 'Unit circle |z| = 1'); hold on;
plot(real(z_2p), imag(z_2p), 'bo', 'MarkerSize', 7, 'LineWidth', 1.3, 'DisplayName', 'Zeros of 40-tap h[n]');
% Mark theoretical Q19 notch angles on unit circle
theta_notches = 2 * pi * f_notches_q19 / fs;
plot(cos(theta_notches), sin(theta_notches), 'rx', 'MarkerSize', 8, 'LineWidth', 1.4, ...
    'DisplayName', 'Q19 comb notches e^{\pm j2\pif_k/f_s}');
plot(cos(theta_notches), -sin(theta_notches), 'rx', 'MarkerSize', 8, 'LineWidth', 1.4, ...
    'HandleVisibility', 'off');
axis equal; grid on; xlim([-1.3 1.3]); ylim([-1.3 1.3]);
xlabel('Real Part Re(z)'); ylabel('Imaginary Part Im(z)');
title('Q28: Zeros of 40-Tap Two-Path (1 ms) Channel in the Complex z-Plane');
legend('Location', 'southwest');

%% ========================================================================
%  Q29: 6 dB ERL Proof, AGC Invariance & sigma_v Calibration for ENR = 30 dB
%  ========================================================================
fprintf('\n=== Q29: ERL = 6 dB, AGC Invariance & Microphone Noise Calibration ===\n');
erl_from_hA = -20 * log10(norm(h_A));
erl_from_hB = -20 * log10(norm(h_B));

% Verify h[n] invariance when baseline AGCs (GD, GA) are included
h_A_with_agc_unq = sound_system(imp, hc_A_scaled, [], 0, P_ideal); % P_ideal has GD, GA, B=Inf
P_no_agc = P_ideal; P_no_agc.GD = 1; P_no_agc.GA = 1;
h_A_no_agc_unq   = sound_system(imp, hc_A_scaled, [], 0, P_no_agc);
h_A_quant_14bit  = sound_system(imp, hc_A_scaled, [], 0, P_base);

diff_agc_unq = max(abs(h_A_with_agc_unq - h_A_no_agc_unq));
diff_agc_14b = max(abs(h_A_quant_14bit  - h_A_no_agc_unq));

fprintf('  ERL = -20*log10(||h_A||)              : %.4f dB (target: 6.00 dB)\n', erl_from_hA);
fprintf('  ERL = -20*log10(||h_B||) [moved mic]  : %.4f dB\n', erl_from_hB);
fprintf('  Max |h_A(GD,GA) - h_A(1,1)| (B = Inf) : %.2e (exact invariance)\n', diff_agc_unq);
fprintf('  Max |h_A(GD,GA) - h_A(1,1)| (B = 14)  : %.2e (14-bit LSB step)\n', diff_agc_14b);

% Choose sigma_v on the fine grid so that ENR = 30 dB at ADC output for training signal
% Training signal: zero-mean white noise x_train with same RMS level as Phase 2 calibration (sigma_x = 0.25)
rng(2026);
N_train = 5 * fs; % 5 s training signal
x_train = 0.25 * randn(N_train, 1);

% Echo-only discrete output at ADC
d_echo_only = sound_system(x_train, hc_A_scaled, [], 0, P_base);
P_echo      = mean(d_echo_only.^2);

% Unit-variance fine-grid noise passed through ADC anti-aliasing filter & sampler (unquantized gain)
v_unit_fine  = randn(N_train * OSR, 1);
d_noise_unit = adc_model(v_unit_fine, OSR, sos_base, Inf, 1);
noise_gain_sq = mean(d_noise_unit.^2); % Theoretical value = ||h_aa||_2^2

% Target noise power for ENR = 30 dB: 10*log10(P_echo / P_noise_target) = 30 dB
ENR_target_db  = 30.0;
P_noise_target = P_echo / (10 ^ (ENR_target_db / 10));
sigma_v        = sqrt(P_noise_target / noise_gain_sq);

% Empirical verification with full quantized sound_system
rng(777);
d_noisy_full = sound_system(x_train, hc_A_scaled, [], sigma_v, P_base);
d_noise_meas = d_noisy_full - d_echo_only;
P_noise_meas = mean(d_noise_meas.^2);
ENR_meas_db  = 10 * log10(P_echo / P_noise_meas);

fprintf('  Training signal power E[x^2]          : %.6e (%.2f dBFS)\n', ...
    mean(x_train.^2), 10*log10(mean(x_train.^2)));
fprintf('  ADC echo power P_echo                 : %.6e (%.2f dBFS)\n', ...
    P_echo, 10*log10(P_echo));
fprintf('  Calibrated fine-grid noise std sigma_v: %.6f\n', sigma_v);
fprintf('  Measured ADC noise power P_noise      : %.6e (%.2f dBFS)\n', ...
    P_noise_meas, 10*log10(P_noise_meas));
fprintf('  Verified ADC output ENR               : %.2f dB (target: %.2f dB)\n', ...
    ENR_meas_db, ENR_target_db);

%% ========================================================================
%  Q30: Grid Oversampling Convergence (Fa = 64, 96, 192, 384 vs. 768 kHz)
%  ========================================================================
fprintf('\n=== Q30: Oversampling Grid Convergence vs. Fa = 768 kHz ===\n');
Fa_list  = [64000, 96000, 192000, 384000, 768000];
h_fa_all = cell(numel(Fa_list), 1);
t_run_ms = zeros(numel(Fa_list), 1);

for idx_f = 1:numel(Fa_list)
    Fa_cur  = Fa_list(idx_f);
    OSR_cur = Fa_cur / fs;
    
    t_start = tic;
    [sos_cur, ~] = design_lowpass('ellip', fp, fst, Fa_cur);
    hc_cur       = room_grid(tau_A, a_A_scaled, Fa_cur);
    
    P_cur     = P_ideal;
    P_cur.OSR = OSR_cur;
    P_cur.rec = sos_cur;
    P_cur.aa  = sos_cur;
    
    h_fa_all{idx_f} = sound_system(imp, hc_cur, [], 0, P_cur);
    t_run_ms(idx_f) = toc(t_start) * 1000;
end

h_ref_768 = h_fa_all{end};
err_rel_db = zeros(numel(Fa_list) - 1, 1);

fprintf('%-10s | %-6s | %-13s | %-18s | %-14s\n', ...
    'Fa (kHz)', 'OSR', 'Grid dt (us)', 'Rel. Error (dB)', 'Runtime (ms)');
fprintf('%s\n', repmat('-', 1, 70));

for idx_f = 1:(numel(Fa_list) - 1)
    Fa_cur  = Fa_list(idx_f);
    OSR_cur = Fa_cur / fs;
    err_rel_db(idx_f) = 20 * log10(norm(h_fa_all{idx_f} - h_ref_768) / norm(h_ref_768));
    fprintf('%8.0f   | %4d   | %11.2f   | %16.2f   | %12.2f\n', ...
        Fa_cur/1000, OSR_cur, 1e6 / Fa_cur, err_rel_db(idx_f), t_run_ms(idx_f));
end
fprintf('%8.0f   | %4d   | %11.2f   | %16s   | %12.2f\n', ...
    768, 768000/fs, 1e6 / 768000, 'Reference', t_run_ms(end));

figure('Name', 'Q30: Oversampling Rate Convergence (vs. Fa = 768 kHz)', 'Position', [160 130 880 420]);
plot(Fa_list(1:end-1)/1000, err_rel_db, 'b-o', 'LineWidth', 1.4, 'MarkerSize', 6, ...
    'DisplayName', '20 log_{10}(||h_{F_a} - h_{768k}|| / ||h_{768k}||)'); hold on;
plot(192, err_rel_db(3), 'rs', 'MarkerFaceColor', 'r', 'MarkerSize', 8, ...
    'DisplayName', sprintf('Baseline F_a = 192 kHz (OSR = 12): %.2f dB', err_rel_db(3)));
grid on;
xticks(Fa_list(1:end-1)/1000);
xlabel('Fine Simulation Grid Rate F_a (kHz)');
ylabel('Relative Channel Error vs. 768 kHz (dB)');
title('Q30: Discrete Equivalent Channel Convergence vs. Fine-Grid Oversampling Rate');
legend('Location', 'northeast');

%% Save Phase 3 Calibrated Channels & Noise Level for Phase 4+
save('phase3_calibrated.mat', 'Fa', 'fs', 'OSR', 'fp', 'fst', 'sos_base', ...
    'tau_A', 'a_A_scaled', 'hc_A_scaled', 'tau_B', 'a_B_scaled', 'hc_B_scaled', ...
    'room_scale', 'GD', 'GA', 'BA', 'BD', 'P_base', 'h_A', 'h_B', 'sigma_v');

%% ========================================================================
%  REQUIRED PHASE 3 COMPLETE MIXED-SIGNAL SYSTEM FUNCTION
%  ========================================================================
function d = sound_system(x, hc, sc, sigma_v, P)
    % Complete mixed-signal chain:
    %   x[n] -> DAC (BD, GD, P.rec) -> room hc -> + sc + v_c(t) -> ADC (BA, GA, P.aa) -> d[n]
    x = x(:);
    [xc, ~] = dac_model(x, P.OSR, P.rec, P.BD, P.GD);
    mc = fftfilt(hc, xc);

    if ~isempty(sc)
        L = min(length(mc), length(sc));
        mc(1:L) = mc(1:L) + sc(1:L);
    end

    if ~isempty(sigma_v) && sigma_v > 0
        mc = mc + sigma_v * randn(size(mc));
    end

    d = adc_model(mc, P.OSR, P.aa, P.BA, P.GA);
end

%% ========================================================================
%  SUPPORTING PHASE 1 & PHASE 2 FUNCTIONS
%  ========================================================================
function hc = room_grid(tau, a, Fa)
    hc = accumarray(round(tau(:) * Fa) + 1, a(:));
end

function G = agc_gain(w, p)
    w_abs = sort(abs(w(:)), 'ascend');
    K = length(w_abs);
    idx = ceil((1 - p) * K);
    idx = max(1, min(K, idx));
    G = 1 / w_abs(idx);
end

function [xc, xs, xq] = dac_model(x, OSR, rec, B, G)
    x = x(:);
    if isinf(B)
        xq = x;
    else
        q  = 2 / (2^B);
        y  = G * x;
        yq = round(y / q) * q;
        yq = min(max(yq, -1), 1 - q);
        xq = yq / G;
    end
    xs = repelem(xq, OSR);
    if isempty(rec)
        xc = xs;
    else
        xc = sosfilt(rec, xs);
    end
end

function d = adc_model(mc, OSR, aa, B, G)
    mc = mc(:);
    if isempty(aa)
        yf = mc;
    else
        yf = sosfilt(aa, mc);
    end
    ys = yf(1 : OSR : end);
    if isinf(B)
        d = ys;
    else
        q  = 2 / (2^B);
        y  = G * ys;
        yq = round(y / q) * q;
        yq = min(max(yq, -1), 1 - q);
        d  = yq / G;
    end
end

function [sos, n] = design_lowpass(type, fp, fst, Fa)
    Rp = 1;
    Rs = 40;
    Wp = fp  / (Fa / 2);
    Ws = fst / (Fa / 2);
    switch lower(type)
        case 'butter'
            [n, Wn]   = buttord(Wp, Ws, Rp, Rs);
            [z, p, k] = butter(n, Wn, 'low');
        case 'ellip'
            [n, ~]    = ellipord(Wp, Ws, Rp, Rs);
            [z, p, k] = ellip(n, Rp, Rs, Wp, 'low');
        otherwise
            error('Unknown filter type "%s". Use ''butter'' or ''ellip''.', type);
    end
    sos = zp2sos(z, p, k);
end

function H = sos_freqz(sos, f_hz, Fa)
    w = 2 * pi * f_hz(:) / Fa;
    ejw  = exp(-1j * w);
    ej2w = exp(-2j * w);
    H = ones(size(w));
    for m = 1:size(sos, 1)
        num = sos(m,1) + sos(m,2)*ejw + sos(m,3)*ej2w;
        den = sos(m,4) + sos(m,5)*ejw + sos(m,6)*ej2w;
        H = H .* (num ./ den);
    end
end
