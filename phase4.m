%% Phase 4: Channel Estimation (Q31 - Q37)
% Digital Echo Canceller for a Hands-Free Sound System
% Requires: phase3_calibrated.mat, ls_channel.m, ResearcherA.wav, ResearcherB.wav
clear; close all; clc;
addpath('functions');
load('phase3_calibrated.mat');
N = 1024;           % Baseline channel model length (64 ms at 16 kHz)
M = 32000;          % Baseline training length (2 s at 16 kHz)
ENR_dB = 30;        % Baseline echo-to-noise ratio (set by sigma_v in Phase 3)

%% ========================================================================
%  Q31: Hand-Calculation Verification (Noiseless & Noisy)
%  ========================================================================
fprintf('=== Q31: Small-Example Verification ===\n');
x_31 = [2; 1; -1; 2];
h_31 = [0.5; 0.25];
X_31 = toeplitz(x_31, [x_31(1); 0]);
R_31 = X_31' * X_31;

% 1. Noiseless case
d_clean     = X_31 * h_31;
p_clean     = X_31' * d_clean;
h_hat_clean = ls_channel(x_31, d_clean, 2, 0);

% 2. Noisy case
v_31        = [0.1; -0.1; 0.1; -0.1];
d_noisy     = d_clean + v_31;
p_noisy     = X_31' * d_noisy;
h_hat_noisy = ls_channel(x_31, d_noisy, 2, 0);
e_31        = d_noisy - X_31 * h_hat_noisy;
orth_check  = X_31' * e_31;

fprintf('  X =\n'); disp(X_31);
fprintf('  X''*X = [%g, %g; %g, %g]\n', R_31(1,1), R_31(1,2), R_31(2,1), R_31(2,2));
fprintf('  Noiseless: d = [%s]\n', num2str(d_clean', '%.4f '));
fprintf('             X''*d = [%.4f, %.4f] -> h_hat = [%.4f, %.4f]\n', p_clean, h_hat_clean);
fprintf('  Noisy    : d = [%s]\n', num2str(d_noisy', '%.4f '));
fprintf('             X''*d = [%.4f, %.4f] -> h_hat = [%.4f, %.4f]\n', p_noisy, h_hat_noisy);
fprintf('  Error e  = [%.4f, %.4f, %.4f, %.4f]\n', e_31);
fprintf('  Check X''*e = [%.2e, %.2e]\n', orth_check);

%% ========================================================================
%  Q32: Baseline Channel Estimation from 2 s White Noise
%  ========================================================================
fprintf('\n=== Q32: Baseline Channel Estimate ===\n');
rng(42);
x_train = 0.25 * randn(M, 1);
% xq_train = samples really converted by the DAC = reference of the canceller
[d_train, xq_train] = sound_system(x_train, hc_A_scaled, [], sigma_v, P_base);

h_hat = ls_channel(xq_train, d_train, N, 0);
M_q32_dB    = calc_misalignment(h_A, h_hat);
M_q32_theory = 10 * log10(N / ((M - N - 1) * 10^(ENR_dB/10)));
fprintf('  Baseline Misalignment (M = %d, N = %d, ENR = %d dB): %.2f dB (theory %.2f dB)\n', ...
    M, N, ENR_dB, M_q32_dB, M_q32_theory);

figure('Name', 'Q32: Baseline Channel Estimate vs True Channel', 'Position', [80 120 960 440]);
n_idx = (0:N-1)';
stem(n_idx, h_A,   'b',  'MarkerSize', 3, 'DisplayName', 'True channel $h[n]$'); hold on;
stem(n_idx, h_hat, 'r.', 'MarkerSize', 5, 'DisplayName', 'Estimated channel $\hat{h}[n]$');
grid on; xlim([0 N-1]);
xlabel('Tap index n');
ylabel('Amplitude');
title(sprintf('Q32: Estimated vs. True Channel (Misalignment = %.2f dB)', M_q32_dB));
legend('Location', 'northeast', 'Interpreter', 'latex');

%% ========================================================================
%  Q33: Comparison of Solvers (pinv, Normal Eq., Backslash, Cross-Corr)
%  ========================================================================
fprintf('\n=== Q33: Solver Comparison (Misalignment & Runtime) ===\n');
fprintf('  Running pinv(X)*d on %dx%d matrix (please wait, can take a minute)...\n', M, N);

X_mat = toeplitz(xq_train, [xq_train(1); zeros(N - 1, 1)]);

% 1. Moore-Penrose pseudo-inverse: pinv(X)*d
t0 = tic;
h_pinv = pinv(X_mat) * d_train;
t_pinv = toc(t0);

% 2. Normal equations: (X'*X) \ (X'*d)
t0 = tic;
h_norm = (X_mat' * X_mat) \ (X_mat' * d_train);
t_norm = toc(t0);

% 3. QR / Backslash directly on X: X \ d
t0 = tic;
h_bs = X_mat \ d_train;
t_bs = toc(t0);

% 4. Cross-correlation estimate: p_hat[k] / sigma_x^2
t0 = tic;
p_hat_xc = (X_mat' * d_train) / M;      % p_hat[k] = (1/M) sum_n d[n] x[n-k], k = 0..N-1
sigma_x2 = mean(xq_train.^2);
h_xcorr  = p_hat_xc / sigma_x2;
t_xcorr  = toc(t0);

fprintf('%-26s | %-18s | %-12s\n', 'Method', 'Misalignment (dB)', 'Runtime (s)');
fprintf('%s\n', repmat('-', 1, 62));
fprintf('%-26s | %16.2f   | %10.4f\n', 'pinv(X) * d',         calc_misalignment(h_A, h_pinv),  t_pinv);
fprintf('%-26s | %16.2f   | %10.4f\n', '(X''*X) \ (X''*d)',  calc_misalignment(h_A, h_norm),  t_norm);
fprintf('%-26s | %16.2f   | %10.4f\n', 'X \ d',               calc_misalignment(h_A, h_bs),    t_bs);
fprintf('%-26s | %16.2f   | %10.4f\n', 'p_hat/var(x) (cross-corr)', calc_misalignment(h_A, h_xcorr), t_xcorr);

% Condition number of X'*X for white noise, from the singular values of X
% (forming X'*X would lose precision), then free the large matrix.
sv_wn   = svd(X_mat);
cond_wn = (sv_wn(1) / sv_wn(end))^2;
clear X_mat h_pinv h_norm h_bs sv_wn

%% ========================================================================
%  Q34: Misalignment vs. M/N and vs. ENR (+ Theoretical Expression)
%  ========================================================================
%  For Gaussian white x: E[(X'X)^-1] = I / (sigma_x^2 (M-N-1)), so
%      E[misalignment] = sigma_v^2 * N / (sigma_x^2 (M-N-1) ||h||^2) = N / ((M-N-1) ENR)
fprintf('\n=== Q34: Misalignment vs. M/N and ENR ===\n');

% --- Sweep 1: M/N from 1.1 to 32 at baseline ENR ---
ratio_list = [1.1, 1.2, 1.5, 2, 4, 8, 16, 32];
M_vs_ratio_meas   = zeros(size(ratio_list));
M_vs_ratio_theory = zeros(size(ratio_list));
n_trials_used     = zeros(size(ratio_list));

rng(100);
for k = 1:numel(ratio_list)
    M_cur    = round(ratio_list(k) * N);
    n_trials = max(5, ceil(40 / ratio_list(k)));   % many trials where variance is large
    n_trials_used(k) = n_trials;
    mis_trials = zeros(n_trials, 1);
    for tr = 1:n_trials
        xk = 0.25 * randn(M_cur, 1);
        [dk, xqk] = sound_system(xk, hc_A_scaled, [], sigma_v, P_base);
        hk = ls_channel(xqk, dk, N, 0);
        mis_trials(tr) = 10^(calc_misalignment(h_A, hk) / 10);
    end
    M_vs_ratio_meas(k)   = 10 * log10(mean(mis_trials));   % average in linear power
    M_vs_ratio_theory(k) = 10 * log10(N / ((M_cur - N - 1) * 10^(ENR_dB/10)));
end

% --- Sweep 2: ENR from 0 to 50 dB at baseline M = 32000 ---
enr_list = [0, 10, 20, 30, 40, 50];
M_vs_enr_meas   = zeros(size(enr_list));
M_vs_enr_theory = zeros(size(enr_list));
enr_clip        = zeros(size(enr_list));   % ADC samples at full scale (theory assumes none)
q_ba_34         = 2 / 2^P_base.BA;

rng(200);
for k = 1:numel(enr_list)
    % Baseline sigma_v gives ENR = 30 dB; scale for target ENR
    sv_cur = sigma_v * 10^((ENR_dB - enr_list(k)) / 20);
    xk = 0.25 * randn(M, 1);
    [dk, xqk] = sound_system(xk, hc_A_scaled, [], sv_cur, P_base);
    hk = ls_channel(xqk, dk, N, 0);
    enr_clip(k) = sum(dk * P_base.GA >= 1 - q_ba_34 - 1e-9 | dk * P_base.GA <= -1 + 1e-9);
    M_vs_enr_meas(k)   = calc_misalignment(h_A, hk);
    M_vs_enr_theory(k) = 10 * log10(N / ((M - N - 1) * 10^(enr_list(k)/10)));
end

fprintf('  M/N Sweep (ENR = %d dB):\n', ENR_dB);
for k = 1:numel(ratio_list)
    fprintf('    M/N = %5.1f (%2d trials): Measured = %6.2f dB | Theory = %6.2f dB\n', ...
        ratio_list(k), n_trials_used(k), M_vs_ratio_meas(k), M_vs_ratio_theory(k));
end
fprintf('  ENR Sweep (M = %d, M/N = %.2f):\n', M, M/N);
for k = 1:numel(enr_list)
    fprintf('    ENR = %2d dB: Measured = %6.2f dB | Theory = %6.2f dB | ADC samples at full scale: %d\n', ...
        enr_list(k), M_vs_enr_meas(k), M_vs_enr_theory(k), enr_clip(k));
end

figure('Name', 'Q34: Misalignment vs M/N and ENR', 'Position', [100 110 1050 440]);

subplot(1, 2, 1);
semilogx(ratio_list, M_vs_ratio_meas,   'bo-', 'LineWidth', 1.4, 'MarkerSize', 6, ...
    'DisplayName', 'Measured'); hold on;
semilogx(ratio_list, M_vs_ratio_theory, 'r--', 'LineWidth', 1.4, ...
    'DisplayName', 'Theory: 10 log_{10}(N/((M-N-1) ENR))');
grid on;
xlabel('Training Length Ratio M / N');
ylabel('Misalignment (dB)');
title(sprintf('Q34a: Misalignment vs. M/N (ENR = %d dB)', ENR_dB));
legend('Location', 'northeast');

subplot(1, 2, 2);
plot(enr_list, M_vs_enr_meas,   'bo-', 'LineWidth', 1.4, 'MarkerSize', 6, ...
    'DisplayName', 'Measured'); hold on;
plot(enr_list, M_vs_enr_theory, 'r--', 'LineWidth', 1.4, ...
    'DisplayName', 'Theory: 10 log_{10}(N/((M-N-1) ENR))');
grid on;
xlabel('Echo-to-Noise Ratio ENR (dB)');
ylabel('Misalignment (dB)');
title(sprintf('Q34b: Misalignment vs. ENR (M/N = %.2f)', M/N));
legend('Location', 'northeast');

%% ========================================================================
%  Q35: Overfitting Check — Training ERLE vs. Test ERLE (M = 1.5N & 32N)
%  ========================================================================
fprintf('\n=== Q35: Training ERLE vs. New White-Noise ERLE ===\n');
rng(300);
x_test_wn = 0.25 * randn(M, 1);
[d_test_wn, xq_test_wn] = sound_system(x_test_wn, hc_A_scaled, [], sigma_v, P_base);

M_q35_list = [round(1.5 * N), 32 * N];
fprintf('%-12s | %-18s | %-18s | %-16s\n', ...
    'M', 'Train ERLE (dB)', 'Test ERLE (dB)', 'Misalignment (dB)');
fprintf('%s\n', repmat('-', 1, 72));

for k = 1:numel(M_q35_list)
    Mk = M_q35_list(k);
    xk = 0.25 * randn(Mk, 1);
    [dk, xqk] = sound_system(xk, hc_A_scaled, [], sigma_v, P_base);
    hk = ls_channel(xqk, dk, N, 0);

    e_tr = dk - filter(hk, 1, xqk);
    e_te = d_test_wn - filter(hk, 1, xq_test_wn);

    fprintf('M = %5d    | %16.2f   | %16.2f   | %14.2f\n', ...
        Mk, calc_erle(dk, e_tr), calc_erle(d_test_wn, e_te), calc_misalignment(h_A, hk));
end

%% ========================================================================
%  Load Voices on Fine Grid for Q36 & Q37 (Matching Phase 0–2 Scaling)
%  ========================================================================
fprintf('\nLoading & upsampling voices for Q36 & Q37 (takes a few seconds)...\n');
[xA_rec, fr] = audioread('ResearcherA.wav');
[xB_rec, ~]  = audioread('ResearcherB.wav');
xA_rec = xA_rec(:, 1);      % channels are identical (Q1): keep the first
xB_rec = xB_rec(:, 1);

L_up = Fa / fr;
xA_up = my_upsample_bandlimited(xA_rec, L_up);
xB_up = my_upsample_bandlimited(xB_rec, L_up);

ac = (0.9 / max(abs(xA_up))) * xA_up;
sc = (0.2 / max(abs(xB_up))) * xB_up;
clear xA_up xB_up xA_rec xB_rec

% Extract the 15 s excerpts from Phase 1/2: A [60s, 75s], B [122s, 137s]
exA_fine = ac(round(60*Fa)+1 : round(75*Fa));
exB_fine = sc(round(122*Fa)+1 : round(137*Fa));
% Full voices at fs for Phase 6 (Q52 needs >= 60 s of howling-free conversation).
%   a_full_16k: far-end voice through the far-end ADC (AGC calibrated on the whole voice)
%   s_full_16k: near-end voice + microphone noise through the near-end ADC
%               (= "s" of the closed loop: ADC output when the far end is silent)
xA_full_unq = adc_model(ac, P_base.OSR, P_base.aa, Inf, 1);
GA_far_full = agc_gain(xA_full_unq, 0);
a_full_16k  = adc_model(ac, P_base.OSR, P_base.aa, P_base.BA, GA_far_full);
rng(600);
s_full_16k  = adc_model(sc + sigma_v * randn(size(sc)), P_base.OSR, P_base.aa, ...
                        P_base.BA, P_base.GA);
clear xA_full_unq ac sc   % full fine-grid voices are large; only 16 kHz versions are kept

% Sample Researcher A excerpt with baseline far-end ADC (14 bits, p = 0)
xA_unq = adc_model(exA_fine, P_base.OSR, P_base.aa, Inf, 1);
GA_far = agc_gain(xA_unq, 0);
xA_16k = adc_model(exA_fine, P_base.OSR, P_base.aa, P_base.BA, GA_far);

%% ========================================================================
%  Q36: Training with 2 s of Speech & Regularization (lambda)
%  ========================================================================
fprintf('\n=== Q36: Training with 2 s of Speech (Condition Number & Regularization) ===\n');

% Training window: the most active 2 s of the excerpt (searched in 0.25 s steps);
% test: the 5 s of speech that follow it.
win_tr = 2 * fs;  win_te = 5 * fs;  step = fs / 4;
best_eng = -1;  s0 = 1;
for s = 1 : step : length(xA_16k) - win_tr - win_te + 1
    eng = sum(xA_16k(s : s + win_tr - 1).^2);
    if eng > best_eng, best_eng = eng; s0 = s; end
end
x_sp_train = xA_16k(s0 : s0 + win_tr - 1);
x_sp_test  = xA_16k(s0 + win_tr : s0 + win_tr + win_te - 1);
t_tr = 60 + (s0 - 1) / fs;
fprintf('  Training segment: t = %.2f - %.2f s | test segment: t = %.2f - %.2f s\n', ...
    t_tr, t_tr + 2, t_tr + 2, t_tr + 7);

rng(400);
[d_sp_train, xq_sp_train] = sound_system(x_sp_train, hc_A_scaled, [], sigma_v, P_base);
[d_sp_test,  xq_sp_test]  = sound_system(x_sp_test,  hc_A_scaled, [], sigma_v, P_base);

mask_te = active_mask(xq_sp_test, fs);
fprintf('  Active frames (within 30 dB of the loudest 20 ms frame): train %.0f %%, test %.0f %%\n', ...
    100 * mean(active_mask(xq_sp_train, fs)), 100 * mean(mask_te));

% Compare condition numbers of X'*X for white noise vs. speech
% (cond_wn was computed after Q33; cond(X'X) = cond(X)^2 from the singular values of X)
X_sp    = toeplitz(xq_sp_train, [xq_sp_train(1); zeros(N - 1, 1)]);
sv_sp   = svd(X_sp);
cond_sp = (sv_sp(1) / sv_sp(end))^2;

% Unregularized (lambda = 0)
lastwarn('');
h_sp_0    = ls_channel(xq_sp_train, d_sp_train, N, 0);
if ~isempty(lastwarn)
    fprintf('  Note (lambda = 0, speech): %s\n', lastwarn);   % rank-deficiency warning, if any
end
mis_sp_0  = calc_misalignment(h_A, h_sp_0);
e_sp_0    = d_sp_test - filter(h_sp_0, 1, xq_sp_test);
erle_sp_0 = calc_erle(d_sp_test, e_sp_0);
erle_sp_0_act = calc_erle(d_sp_test(mask_te), e_sp_0(mask_te));

% Regularized: lambda = 1e-4 * lambda_max(X'*X)
lambda_max = sv_sp(1)^2;   % largest eigenvalue of X'*X; always real and positive
lambda_reg = 1e-4 * lambda_max;

h_sp_reg    = ls_channel(xq_sp_train, d_sp_train, N, lambda_reg);
mis_sp_reg  = calc_misalignment(h_A, h_sp_reg);
e_sp_reg    = d_sp_test - filter(h_sp_reg, 1, xq_sp_test);
erle_sp_reg = calc_erle(d_sp_test, e_sp_reg);
erle_sp_reg_act = calc_erle(d_sp_test(mask_te), e_sp_reg(mask_te));

fprintf('  cond(X''*X) for white noise     : %.3e\n', cond_wn);
fprintf('  cond(X''*X) for 2 s speech      : %.3e\n', cond_sp);
fprintf('  lambda_max(X''*X) [speech]      : %.4f  ->  lambda = %.4e\n', lambda_max, lambda_reg);
fprintf('  Speech (lambda = 0)            : Misalignment = %+6.2f dB | Test ERLE all = %6.2f dB, active frames = %6.2f dB\n', ...
    mis_sp_0, erle_sp_0, erle_sp_0_act);
fprintf('  Speech (lambda = 1e-4*l_max)   : Misalignment = %+6.2f dB | Test ERLE all = %6.2f dB, active frames = %6.2f dB\n', ...
    mis_sp_reg, erle_sp_reg, erle_sp_reg_act);

% Also plot |H - H_hat| in frequency domain to visually see why misalignment & ERLE disagree
nfft = 4096;
f_ax = (0:nfft/2)' * (fs / nfft) / 1000;
E_f0   = abs(fft(h_A - h_sp_0,   nfft));
E_freg = abs(fft(h_A - h_sp_reg, nfft));
H_f    = abs(fft(h_A,            nfft));

figure('Name', 'Q36: Speech Training Error Spectrum (Unregularized vs Regularized)', ...
    'Position', [120 110 960 440]);
plot(f_ax, 20*log10(H_f(1:nfft/2+1) + eps),    'k-',  'LineWidth', 1.0, 'DisplayName', '|H(f)| (True channel)'); hold on;
plot(f_ax, 20*log10(E_f0(1:nfft/2+1) + eps),   'r-',  'LineWidth', 1.1, 'DisplayName', '|H - H_{hat}| (\lambda = 0)');
plot(f_ax, 20*log10(E_freg(1:nfft/2+1) + eps), 'b-',  'LineWidth', 1.2, 'DisplayName', '|H - H_{hat}| (\lambda = 10^{-4}\lambda_{max})');
grid on; xlim([0 fs/2000]); ylim([-60 40]);
xlabel('Frequency (kHz)');
ylabel('Magnitude (dB)');
title('Q36: Channel Estimation Error vs. Frequency When Training on Speech');
legend('Location', 'northwest');

%% ========================================================================
%  Q37: Near-End Voice Present During Training (As Strong as Echo at ADC)
%  ========================================================================
fprintf('\n=== Q37: Training with Near-End Voice Active (P_s = P_y at ADC) ===\n');

% Pure echo power at ADC for baseline training signal x_train
y_echo_adc = sound_system(x_train, hc_A_scaled, [], 0, P_base);
P_y_adc    = mean(y_echo_adc.^2);

% Pick the most active 2 s window of Researcher B excerpt
L_2s_fine = 2 * Fa;
best_eng = -1; best_idx = 1;
for s_idx = 1 : round(0.5*Fa) : (length(exB_fine) - L_2s_fine + 1)
    eng = sum(exB_fine(s_idx : s_idx + L_2s_fine - 1).^2);
    if eng > best_eng
        best_eng = eng;
        best_idx = s_idx;
    end
end
sc_2s_raw = exB_fine(best_idx : best_idx + L_2s_fine - 1);

% Scale sc_2s so its ADC-output power equals P_y_adc (0 dB echo-to-near-end ratio)
s_adc_raw = adc_model(sc_2s_raw, P_base.OSR, P_base.aa, Inf, 1);
sc_2s_eq  = sc_2s_raw * sqrt(P_y_adc / mean(s_adc_raw.^2));

rng(500);
[d_q37, xq_q37] = sound_system(x_train, hc_A_scaled, sc_2s_eq, sigma_v, P_base);
h_hat_q37 = ls_channel(xq_q37, d_q37, N, 0);

% Clipping check: samples at the ADC range limits (G*d = 1-q or -1)
q_ba   = 2 / 2^P_base.BA;
n_clip = sum(d_q37 * P_base.GA >= 1 - q_ba - 1e-9 | d_q37 * P_base.GA <= -1 + 1e-9);

mis_q37_meas   = calc_misalignment(h_A, h_hat_q37);
% Effective ENR: P_y / (P_s + P_v) -> since P_s = P_y and P_v = P_y*10^(-ENR/10)
ENR_eff_dB     = 10 * log10(P_y_adc / (P_y_adc + P_y_adc * 10^(-ENR_dB/10)));
mis_q37_theory = 10 * log10(N / ((M - N - 1) * 10^(ENR_eff_dB/10)));

fprintf('  Echo power P_y at ADC          : %.4e (%.2f dBFS)\n', P_y_adc, 10*log10(P_y_adc));
fprintf('  Effective ENR during training  : %.2f dB\n', ENR_eff_dB);
fprintf('  ADC samples at full scale      : %d of %d\n', n_clip, length(d_q37));
fprintf('  Measured Misalignment (Q37)    : %.2f dB\n', mis_q37_meas);
fprintf('  Predicted by Q34 formula       : %.2f dB\n', mis_q37_theory);

%% Save Results for Phase 5 & Phase 6 (excerpts only, not the full voices)
save('phase4_results.mat', 'h_hat', 'x_train', 'xq_train', 'd_train', ...
    'exA_fine', 'exB_fine', 'xA_16k', 'GA_far', ...
    'a_full_16k', 's_full_16k', 'GA_far_full');
fprintf('\nSaved phase4_results.mat successfully.\n');
%% Save all figures to the report folder
outDir = 'D:\signal_project\Signals_project_report\phase_4';
if ~exist(outDir, 'dir'), mkdir(outDir); end

drawnow;
figs = findall(groot, 'Type', 'figure');
[~, order] = sort([figs.Number]);
figs = figs(order);

for k = 1:numel(figs)
    nm = regexprep(figs(k).Name, '[^\w]+', '_');
    nm = regexprep(nm, '_+$', '');
    exportgraphics(figs(k), fullfile(outDir, [nm '.png']), 'Resolution', 300);
    fprintf('Saved: %s.png\n', nm);
end
%% ========================================================================
%  LOCAL HELPER FUNCTIONS
%  ========================================================================
function M_dB = calc_misalignment(h_true, h_hat)
    L  = max(length(h_true), length(h_hat));
    h1 = [h_true(:); zeros(L - length(h_true), 1)];
    h2 = [h_hat(:);  zeros(L - length(h_hat),  1)];
    M_dB = 10 * log10(sum((h1 - h2).^2) / sum(h1.^2));
end

function erle_dB = calc_erle(d, e)
    erle_dB = 10 * log10(mean(d(:).^2) / mean(e(:).^2));
end

function mask = active_mask(x, fs)
    % true for samples inside 20 ms frames within 30 dB of the loudest frame
    Lf = round(0.02 * fs);
    nF = floor(length(x) / Lf);
    pf = mean(reshape(x(1:nF*Lf).^2, Lf, nF), 1);
    act = pf > 1e-3 * max(pf);
    mask = false(length(x), 1);
    for k = find(act)
        mask((k-1)*Lf + 1 : k*Lf) = true;
    end
end

function [d, xq] = sound_system(x, hc, sc, sigma_v, P)
    % d  : ADC output samples
    % xq : samples really converted by the DAC (reference of the canceller)
    x = x(:);
    [xc, ~, xq] = dac_model(x, P.OSR, P.rec, P.BD, P.GD);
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

function G = agc_gain(w, p)
    w_abs = sort(abs(w(:)), 'ascend');
    K = length(w_abs);
    idx = ceil((1 - p) * K);
    idx = max(1, min(K, idx));
    G = 1 / w_abs(idx);
end

function y = my_upsample_bandlimited(x, L)
    % Same filter as Phase 0/1; the convolution is done with fftfilt (faster).
    x = x(:);
    N_in = length(x);
    x_zero = zeros(L * N_in, 1);
    x_zero(1:L:end) = x;
    half_len = 64 * L;
    n_idx    = (-half_len : half_len)';
    fc_norm  = 0.95 / L;
    h_ideal  = fc_norm * sinc(fc_norm * n_idx);
    win      = kaiser(length(n_idx), 8.0);
    h        = L * (h_ideal .* win) / sum(h_ideal .* win);
    y_conv   = fftfilt(h, [x_zero; zeros(length(h) - 1, 1)]);   % full convolution
    y        = y_conv(half_len + 1 : half_len + L * N_in);
end
