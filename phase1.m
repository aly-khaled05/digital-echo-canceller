%% Phase 1: The Converters (Q7 - Q16)
% Digital Echo Canceller for a Hands-Free Sound System
% Complies with all project rules:
%   - No banned rate-conversion functions (resample, decimate, downsample, interp, upsample, etc.)
%   - All fine-grid analog filters designed in ZPK form and applied as Lx6 SOS matrices via sosfilt
%   - Filter specs from Section 3, eq. (4): Rp = 1 dB, Rs = 40 dB, SNR >= 60 dB
clear; close all; clc;
addpath('functions');
ENABLE_AUDIO = false; % Set to true to play all required listening excerpts

%% Load Phase 0 Voices & Build Fine-Grid Signals (Fa = 192 kHz)
files = {'ResearcherA.wav', 'ResearcherB.wav'};
for i = 1:numel(files)
    assert(isfile(files{i}), 'File "%s" not found in the current folder.', files{i});
end
[xA_rec, fr] = audioread('ResearcherA.wav');
[xB_rec, ~]  = audioread('ResearcherB.wav');
xA_rec = mean(xA_rec, 2);
xB_rec = mean(xB_rec, 2);

Fa = 192000;
L_up = Fa / fr; % L_up = 4

xA_up = my_upsample_bandlimited(xA_rec, L_up);
xB_up = my_upsample_bandlimited(xB_rec, L_up);

% Peak scaling from Phase 0 Q6: ac peak = 0.9, sc peak = 0.2
ac = (0.9 / max(abs(xA_up))) * xA_up;
sc = (0.2 / max(abs(xB_up))) * xB_up;

%% ========================================================================
%  Q7: Converter Models (agc_gain, dac_model, adc_model) & Verification
%  ========================================================================
fprintf('=== Q7: Verification of Converter Models ===\n');
sos_test = [0.5 0.5 0 1 0 0];
mc_test  = [0.30 0.71 -0.42 0.95 -1.30 0.06 0.90 1.20]';
w_test   = [0.1 -0.5 0.2 0.4 -0.3 0.05 0.25 -0.15 0.35 0.45]';

[xc1, xs1]   = dac_model([1; -0.5; 0.25], 3, [], Inf, 1);
xc2          = dac_model([1; -0.5; 0.25], 3, sos_test, Inf, 1);
[~, ~, xq3]  = dac_model([0.3; -0.71; 1.2], 1, [], 3, 1.5);
d4           = adc_model(mc_test, 2, [], Inf, 1);
d5           = adc_model(mc_test, 2, [], 3, 1);
d6           = adc_model(mc_test, 2, sos_test, Inf, 1);
d7           = adc_model(mc_test, 2, sos_test, 4, 1);
d8           = adc_model(mc_test, 2, [], 3, 2);
g9           = [agc_gain(w_test, 0.1), agc_gain(w_test, 0.3), agc_gain(w_test, 0)];

tests_actual = {xc1', xs1', xc2', xq3', d4', d5', d6', d7', d8', g9};
tests_expect = { ...
    [1, 1, 1, -0.5, -0.5, -0.5, 0.25, 0.25, 0.25], ...
    [1, 1, 1, -0.5, -0.5, -0.5, 0.25, 0.25, 0.25], ...
    [0.5, 1, 1, 0.25, -0.5, -0.5, -0.125, 0.25, 0.25], ...
    [0.3333, -0.6667, 0.5], ...
    [0.30, -0.42, -1.30, 0.90], ...
    [0.25, -0.50, -1.00, 0.75], ...
    [0.15, 0.145, -0.175, 0.48], ...
    [0.125, 0.125, -0.125, 0.5], ...
    [0.25, -0.375, -0.5, 0.375], ...
    [2.2222, 2.8571, 2] };
test_names = { ...
    'dac_model([1;-0.5;0.25],3,[],Inf,1) -> xc', ...
    'dac_model([1;-0.5;0.25],3,[],Inf,1) -> xs', ...
    'dac_model([1;-0.5;0.25],3,sos,Inf,1) -> xc', ...
    'dac_model([0.3;-0.71;1.2],1,[],3,1.5) -> xq', ...
    'adc_model(mc,2,[],Inf,1)', ...
    'adc_model(mc,2,[],3,1)', ...
    'adc_model(mc,2,sos,Inf,1)', ...
    'adc_model(mc,2,sos,4,1)', ...
    'adc_model(mc,2,[],3,2)', ...
    '[agc_gain(w,0.1), agc_gain(w,0.3), agc_gain(w,0)]' };

for k = 1:numel(tests_actual)
    err = max(abs(tests_actual{k} - tests_expect{k}));
    assert(err < 1e-4, 'Q7 verification failed on %s (err = %g)', test_names{k}, err);
    fprintf('  [PASS] %-50s -> [%s]\n', test_names{k}, num2str(tests_actual{k}, ' %.4g'));
end

%% ========================================================================
%  Q8: Aliasing of Cosine Tones & Discrete-Time Periodicity
%  ========================================================================
fprintf('\n=== Q8: Cosine Aliasing & Discrete Periodicity ===\n');
f_tones = [1000, 3000, 5000, 7000, 9000];
fs_q8   = 8000;
OSR_q8  = Fa / fs_q8; % 24
t_tone  = (0 : round(0.5 * Fa) - 1)' / Fa;

tones_fine = zeros(length(t_tone), numel(f_tones));
tones_samp = cell(1, numel(f_tones));

for i = 1:numel(f_tones)
    tones_fine(:, i) = 0.5 * cos(2 * pi * f_tones(i) * t_tone);
    tones_samp{i}    = adc_model(tones_fine(:, i), OSR_q8, [], Inf, 1);
    % Folding rule into [0, fs/2]: |f0 - round(f0/fs)*fs|
    f_alias = abs(f_tones(i) - round(f_tones(i) / fs_q8) * fs_q8);
    fprintf('  f0 = %d kHz -> folded frequency in [0, 4 kHz] = %d kHz\n', ...
        f_tones(i)/1000, f_alias/1000);
end

fprintf('  Max diff (1 kHz vs 7 kHz samples): %.2e | (1 kHz vs 9 kHz): %.2e\n', ...
    max(abs(tones_samp{1} - tones_samp{4})), max(abs(tones_samp{1} - tones_samp{5})));
fprintf('  Max diff (3 kHz vs 5 kHz samples): %.2e\n', ...
    max(abs(tones_samp{2} - tones_samp{3})));

% Discrete periodicity check:
% f0 = 1.0 kHz -> f0/fs = 1/8   -> Period N = 8 samples (1.0 ms)
% f0 = 1.1 kHz -> f0/fs = 11/80 -> Period N = 80 samples (10.0 ms)
n_chk = (0:200)';
x_1k0 = cos(2 * pi * (1000 / fs_q8) * n_chk);
x_1k1 = cos(2 * pi * (1100 / fs_q8) * n_chk);
fprintf('  Periodicity check: f0=1.0 kHz max|x[n+8]-x[n]| = %.2e (N=8 samples = 1 ms)\n', ...
    max(abs(x_1k0(9:end) - x_1k0(1:end-8))));
fprintf('  Periodicity check: f0=1.1 kHz max|x[n+80]-x[n]| = %.2e (N=80 samples = 10 ms)\n', ...
    max(abs(x_1k1(81:end) - x_1k1(1:end-80))));

figure('Name', 'Q8: Sinusoid Aliasing at fs = 8 kHz (First 2 ms)', 'Position', [80 80 1000 720]);
t_s_ms = (0 : length(tones_samp{1}) - 1)' / fs_q8 * 1000;
for i = 1:numel(f_tones)
    subplot(5, 1, i);
    plot(t_tone * 1000, tones_fine(:, i), 'b-', 'LineWidth', 1.0); hold on;
    stem(t_s_ms, tones_samp{i}, 'ro', 'MarkerSize', 4.5, 'LineWidth', 1.0);
    grid on; xlim([0 2]); ylim([-0.6 0.6]);
    f_al = abs(f_tones(i) - round(f_tones(i) / fs_q8) * fs_q8);
    title(sprintf('f_0 = %d kHz (aliases to %d kHz at f_s = 8 kHz)', f_tones(i)/1000, f_al/1000));
    ylabel('Amp');
    if i == 5, xlabel('Time (ms)'); end
end

if ENABLE_AUDIO
    for i = 1:numel(f_tones)
        fprintf('  Playing Q8 sampled tone f0 = %d kHz...\n', f_tones(i)/1000);
        play_audio(tones_samp{i}, fs_q8, fs_q8, Fa, fr); pause(0.6);
    end
end

%% ========================================================================
%  Q9: Audio Band Definition fp (99% Energy Rule) & Ideal Brick-Wall Listening
%  ========================================================================
fprintf('\n=== Q9: Audio Band fp from Cumulative Energy E(f) ===\n');
[fA_grid, EA] = cumulative_energy(xA_rec, fr);
[fB_grid, EB] = cumulative_energy(xB_rec, fr);

f99_A = fA_grid(find(EA >= 0.99, 1, 'first'));
f99_B = fB_grid(find(EB >= 0.99, 1, 'first'));
fp    = ceil(max(f99_A, f99_B) / 100) * 100; % Smallest multiple of 100 Hz >= both

fprintf('  99%% energy frequency: ResearcherA = %.1f Hz, ResearcherB = %.1f Hz\n', f99_A, f99_B);
fprintf('  Chosen audio band passband edge fp = %.1f kHz (%d Hz)\n', fp/1000, fp);

% 15 s listening excerpts: ResearcherA [60s, 75s], ResearcherB [122s, 137s]
exA_fine = ac(round(60*Fa)+1 : round(75*Fa));
exB_fine = sc(round(122*Fa)+1 : round(137*Fa));

if ENABLE_AUDIO
    cutoffs_q9 = [3400, 5000, fp];
    fprintf('  Playing Q9 original Researcher B excerpt (122-137 s)...\n');
    play_audio(exB_fine, Fa, [], Fa, fr); pause(15.5);
    for fc_bw = cutoffs_q9
        fprintf('  Playing Q9 brick-wall filtered Researcher B at %.1f kHz...\n', fc_bw/1000);
        y_bw = ideal_brickwall(exB_fine, fc_bw, Fa);
        play_audio(y_bw, Fa, [], Fa, fr); pause(15.5);
    end
end

%% ========================================================================
%  Q10: Unfiltered Alias-to-Signal Ratio & Energy Comparison at 8 kHz
%  ========================================================================
fprintf('\n=== Q10: Unfiltered Alias-to-Signal Ratio (ASR) ===\n');
fs_list = [8000, 12000, 16000, 24000];
fprintf('%-10s | %-12s | %-14s | %-14s | %-14s\n', ...
    'fs (kHz)', 'Nyquist (kHz)', 'E_A(fs/2) (%)', 'ASR_A (dB)', 'ASR_B (dB)');
fprintf('%s\n', repmat('-', 1, 74));

asr_unfilt_A = zeros(size(fs_list));
asr_unfilt_B = zeros(size(fs_list));

for i = 1:numel(fs_list)
    fs_i = fs_list(i);
    nyq  = fs_i / 2;
    EA_nyq = EA(find(fA_grid <= nyq, 1, 'last'));
    EB_nyq = EB(find(fB_grid <= nyq, 1, 'last'));
    
    asr_unfilt_A(i) = 10 * log10((1 - EA_nyq) / EA_nyq);
    asr_unfilt_B(i) = 10 * log10((1 - EB_nyq) / EB_nyq);
    
    fprintf('%8.1f   | %10.1f   | %12.3f%%  | %12.2f   | %12.2f\n', ...
        fs_i/1000, nyq/1000, 100*EA_nyq, asr_unfilt_A(i), asr_unfilt_B(i));
end

% Energy comparison of sc(t) vs 8 kHz unfiltered samples
sB_8k_unfilt = adc_model(sc, Fa / 8000, [], Inf, 1);
E_sc_cont    = sum(sc.^2) / Fa;
E_sB_8k      = sum(sB_8k_unfilt.^2) / 8000;
fprintf('  Continuous energy of sc(t)          : %.6e\n', E_sc_cont);
fprintf('  Discrete energy at fs=8 kHz (unfilt): %.6e (rel diff = %.3f%%)\n', ...
    E_sB_8k, 100 * abs(E_sB_8k - E_sc_cont) / E_sc_cont);

if ENABLE_AUDIO
    exB_8k_unfilt = adc_model(exB_fine, Fa / 8000, [], Inf, 1);
    fprintf('  Playing Q10 unfiltered Researcher B sampled at 8 kHz...\n');
    play_audio(exB_8k_unfilt, 8000, 8000, Fa, fr); pause(15.5);
end

%% ========================================================================
%  Q11: Anti-Aliasing & Reconstruction Filter Design (Butterworth vs Elliptic)
%  ========================================================================
fprintf('\n=== Q11: Filter Orders (Rp = 1 dB, Rs = 40 dB) ===\n');
fprintf('%-10s | %-18s | %-18s | %-18s | %-18s\n', ...
    'fs (kHz)', 'Butter (fp=7.2k)', 'Ellip (fp=7.2k)', 'Butter (fp=3.4k)', 'Ellip (fp=3.4k)');
fprintf('%s\n', repmat('-', 1, 90));

for i = 1:numel(fs_list)
    fs_i = fs_list(i);
    % Band of Q9 (fp = 7.2 kHz)
    if fs_i - fp > fp
        [~, nb_q9] = design_lowpass('butter', fp, fs_i - fp, Fa);
        [~, ne_q9] = design_lowpass('ellip',  fp, fs_i - fp, Fa);
        s_bq9 = sprintf('n=%d (L=%d)', nb_q9, ceil(nb_q9/2));
        s_eq9 = sprintf('n=%d (L=%d)', ne_q9, ceil(ne_q9/2));
    else
        s_bq9 = '-';
        s_eq9 = '-';
    end
    % Telephone band (fp = 3.4 kHz)
    fp_tel = 3400;
    if fs_i - fp_tel > fp_tel
        [~, nb_tel] = design_lowpass('butter', fp_tel, fs_i - fp_tel, Fa);
        [~, ne_tel] = design_lowpass('ellip',  fp_tel, fs_i - fp_tel, Fa);
        s_btel = sprintf('n=%d (L=%d)', nb_tel, ceil(nb_tel/2));
        s_etel = sprintf('n=%d (L=%d)', ne_tel, ceil(ne_tel/2));
    else
        s_btel = '-';
        s_etel = '-';
    end
    fprintf('%8.1f   | %-18s | %-18s | %-18s | %-18s\n', ...
        fs_i/1000, s_bq9, s_eq9, s_btel, s_etel);
end

% Plot magnitude responses for fs = 16 kHz, fp = 7.2 kHz (fst = 8.8 kHz)
[sos_b16, nb16] = design_lowpass('butter', fp, 16000 - fp, Fa);
[sos_e16, ne16] = design_lowpass('ellip',  fp, 16000 - fp, Fa);

f_plot = linspace(0, 24000, 12000)';
Hb16_db = 20 * log10(abs(sos_freqz(sos_b16, f_plot, Fa)) + eps);
He16_db = 20 * log10(abs(sos_freqz(sos_e16, f_plot, Fa)) + eps);

figure('Name', 'Q11: Butterworth vs Elliptic Filter Responses (fs = 16 kHz, fp = 7.2 kHz)', ...
    'Position', [120 100 1000 560]);

subplot(2, 1, 1);
plot(f_plot/1000, Hb16_db, 'b-', 'LineWidth', 1.3, ...
    'DisplayName', sprintf('Butterworth (n = %d, L = %d)', nb16, ceil(nb16/2))); hold on;
plot(f_plot/1000, He16_db, 'r-', 'LineWidth', 1.3, ...
    'DisplayName', sprintf('Elliptic (n = %d, L = %d)', ne16, ceil(ne16/2)));
% Mask boundaries
plot([0, fp/1000], [-1, -1], 'k--', 'LineWidth', 1.1, 'DisplayName', 'Spec Mask (R_p=1 dB, R_s=40 dB)');
plot([fp/1000, fp/1000], [-60, -1], 'k--', 'LineWidth', 1.1, 'HandleVisibility', 'off');
plot([(16000-fp)/1000, 24], [-40, -40], 'k--', 'LineWidth', 1.1, 'HandleVisibility', 'off');
plot([(16000-fp)/1000, (16000-fp)/1000], [-40, 5], 'k--', 'LineWidth', 1.1, 'HandleVisibility', 'off');
grid on; xlim([0 24]); ylim([-70 5]);
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
title('Q11: Magnitude Response (0 to 24 kHz) for f_s = 16 kHz, f_p = 7.2 kHz, f_{st} = 8.8 kHz');
legend('Location', 'southwest');

subplot(2, 1, 2);
plot(f_plot/1000, Hb16_db, 'b-', 'LineWidth', 1.3, 'DisplayName', 'Butterworth'); hold on;
plot(f_plot/1000, He16_db, 'r-', 'LineWidth', 1.3, 'DisplayName', 'Elliptic');
yline(-1, 'k--', 'R_p = -1 dB', 'LineWidth', 1.1, 'HandleVisibility', 'off');
yline(0, 'k:', '0 dB', 'LineWidth', 0.9, 'HandleVisibility', 'off');
grid on; xlim([0 fp/1000]); ylim([-1.5 0.3]);
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
title('Q11: Passband Zoom (0 to f_p = 7.2 kHz)');
legend('Location', 'southwest');

%% ========================================================================
%  Q12: Alias-to-Signal Ratio with Elliptic Anti-Aliasing Filter
%  ========================================================================
fprintf('\n=== Q12: Filtered Alias-to-Signal Ratio (3 Configurations) ===\n');
cfgs = [ ...
    8000,  3400; ...
    16000, fp;   ...
    24000, fp ];
cfg_labels = {'8 kHz (Tel, fp=3.4k)', '16 kHz (fp=7.2k)', '24 kHz (fp=7.2k)'};

sos_ellip_cfgs  = cell(3, 1);
sos_butter_cfgs = cell(3, 1);
ord_ellip_cfgs  = zeros(3, 1);
asr_filt_A      = zeros(3, 1);
asr_filt_B      = zeros(3, 1);

fprintf('%-22s | %-14s | %-14s | %-14s | %-14s\n', ...
    'Configuration', 'ASR_A Filt(dB)', 'ASR_A Unf(dB)', 'ASR_B Filt(dB)', 'ASR_B Unf(dB)');
fprintf('%s\n', repmat('-', 1, 86));

for c = 1:3
    fs_c = cfgs(c, 1);
    fp_c = cfgs(c, 2);
    [sos_e, ne_c] = design_lowpass('ellip',  fp_c, fs_c - fp_c, Fa);
    [sos_b, ~]    = design_lowpass('butter', fp_c, fs_c - fp_c, Fa);
    sos_ellip_cfgs{c}  = sos_e;
    sos_butter_cfgs{c} = sos_b;
    ord_ellip_cfgs(c)  = ne_c;
    
    ac_filt = sosfilt(sos_e, ac);
    sc_filt = sosfilt(sos_e, sc);
    
    asr_filt_A(c) = band_ratio_db(ac_filt, Fa, fs_c/2, Fa/2, 0, fs_c/2);
    asr_filt_B(c) = band_ratio_db(sc_filt, Fa, fs_c/2, Fa/2, 0, fs_c/2);
    
    idx_fs = find(fs_list == fs_c);
    fprintf('%-22s | %12.2f   | %12.2f   | %12.2f   | %12.2f\n', ...
        cfg_labels{c}, asr_filt_A(c), asr_unfilt_A(idx_fs), asr_filt_B(c), asr_unfilt_B(idx_fs));
end

if ENABLE_AUDIO
    fprintf('  Playing Q12 fine-grid Researcher B excerpt...\n');
    play_audio(exB_fine, Fa, [], Fa, fr); pause(15.5);
    for c = 1:3
        fs_c = cfgs(c, 1);
        exB_samp = adc_model(exB_fine, Fa / fs_c, sos_ellip_cfgs{c}, Inf, 1);
        fprintf('  Playing Q12 filtered Researcher B sampled at %s...\n', cfg_labels{c});
        play_audio(exB_samp, fs_c, fs_c, Fa, fr); pause(15.5);
    end
end

%% ========================================================================
%  Q13: DAC Zero-Order Hold Droop & Spectral Images (16 kHz & 24 kHz)
%  ========================================================================
fprintf('\n=== Q13: DAC Hold Droop & First Image Band Level ===\n');
figure('Name', 'Q13: DAC Hold & Reconstruction Filter PSDs (16 kHz & 24 kHz)', ...
    'Position', [140 100 1020 580]);

for idx_c = 1:2
    c    = idx_c + 1; % Configs 2 (16 kHz) and 3 (24 kHz)
    fs_c = cfgs(c, 1);
    fp_c = cfgs(c, 2);
    OSR_c = Fa / fs_c;
    sos_e = sos_ellip_cfgs{c};
    
    % Sample ac(t) with anti-aliasing filter, then pass through DAC without/with rec filter
    x_dig = adc_model(ac, OSR_c, sos_e, Inf, 1);
    [~, xs_hold] = dac_model(x_dig, OSR_c, [],    Inf, 1);
    [xc_rec, ~]  = dac_model(x_dig, OSR_c, sos_e, Inf, 1);
    
    % Theoretical sinc droop at fp
    droop_fp_db = 20 * log10(abs(sin(pi * fp_c / fs_c) / (pi * fp_c / fs_c)));
    
    % First image band [fs - fp, fs + fp] relative to baseband [0, fp]
    img_before_db = band_ratio_db(xs_hold, Fa, fs_c - fp_c, fs_c + fp_c, 0, fp_c);
    img_after_db  = band_ratio_db(xc_rec,  Fa, fs_c - fp_c, fs_c + fp_c, 0, fp_c);
    
    fprintf('  fs = %d kHz: Sinc droop at fp = %.2f dB | 1st image [%.1f, %.1f kHz]: before = %.2f dB, after = %.2f dB\n', ...
        fs_c/1000, droop_fp_db, (fs_c-fp_c)/1000, (fs_c+fp_c)/1000, img_before_db, img_after_db);
    
    % Welch PSD on fine grid (0 to Fa/2 = 96 kHz)
    nfft_psd = 16384;
    [P_hold, f_psd] = pwelch(xs_hold, hann(nfft_psd), nfft_psd/2, nfft_psd, Fa);
    [P_rec,  ~]     = pwelch(xc_rec,  hann(nfft_psd), nfft_psd/2, nfft_psd, Fa);
    
    sinc_sq = ones(size(f_psd));
    nz = f_psd > 0;
    sinc_sq(nz) = (sin(pi * f_psd(nz) / fs_c) ./ (pi * f_psd(nz) / fs_c)).^2;
    
    % Align |sinc(f/fs)|^2 peak to passband PSD level for visual overlay
    ref_lvl = max(10*log10(P_hold(f_psd <= fp_c) + eps));
    
    subplot(2, 1, idx_c);
    plot(f_psd/1000, 10*log10(P_hold + eps), 'Color', [0.7 0.7 0.7], 'LineWidth', 0.9, ...
        'DisplayName', 'Hold output x_s(t) PSD'); hold on;
    plot(f_psd/1000, 10*log10(P_rec + eps), 'b-', 'LineWidth', 1.1, ...
        'DisplayName', 'Reconstructed x_c(t) PSD');
    plot(f_psd/1000, ref_lvl + 10*log10(sinc_sq + eps), 'r--', 'LineWidth', 1.2, ...
        'DisplayName', '|sinc(f/f_s)|^2 envelope');
    grid on; xlim([0 Fa/2000]); ylim([ref_lvl - 95, ref_lvl + 10]);
    xlabel('Frequency (kHz)'); ylabel('PSD (dB/Hz)');
    title(sprintf('Q13: DAC PSDs at f_s = %d kHz (Droop = %.2f dB, Suppression = %.1f dB)', ...
        fs_c/1000, droop_fp_db, img_before_db - img_after_db), 'FontSize', 10);
    legend('Location', 'northeast');
    
    if ENABLE_AUDIO
        ex_dig = adc_model(exA_fine, OSR_c, sos_e, Inf, 1);
        [~, ex_xs] = dac_model(ex_dig, OSR_c, [],    Inf, 1);
        [ex_xc, ~] = dac_model(ex_dig, OSR_c, sos_e, Inf, 1);
        fprintf('  Playing Q13 DAC hold (unfiltered) at %d kHz...\n', fs_c/1000);
        play_audio(ex_xs, Fa, [], Fa, fr); pause(15.5);
        fprintf('  Playing Q13 DAC reconstructed (filtered) at %d kHz...\n', fs_c/1000);
        play_audio(ex_xc, Fa, [], Fa, fr); pause(15.5);
    end
end

%% ========================================================================
%  Q14: Converter Chain Delay at 1 kHz (Reconstruction + ZOH + Anti-Aliasing)
%  ========================================================================
fprintf('\n=== Q14: Converter Chain Delay at 1 kHz (ms) ===\n');
fprintf('%-22s | %-12s | %-14s | %-14s | %-14s\n', ...
    'Configuration', 'ZOH (ms)', '1 Filter (ms)', 'Ellip Chain', 'Butter Chain');
fprintf('%s\n', repmat('-', 1, 84));

delay_ellip_chain = zeros(3, 1);
for c = 1:3
    fs_c  = cfgs(c, 1);
    d_zoh = 1000 / (2 * fs_c); % Ts/2 in ms
    
    % Group delay at 1 kHz on fine grid Fa
    gd_e_samp = grpdelay(sos_ellip_cfgs{c},  [1000, 2000], Fa);
    gd_b_samp = grpdelay(sos_butter_cfgs{c}, [1000, 2000], Fa);
    
    d_e_1flt = 1000 * gd_e_samp(1) / Fa;
    d_b_1flt = 1000 * gd_b_samp(1) / Fa;
    
    delay_ellip_chain(c) = 2 * d_e_1flt + d_zoh;
    d_butter_chain       = 2 * d_b_1flt + d_zoh;
    
    fprintf('%-22s | %10.4f   | %12.4f   | %11.4f ms | %11.4f ms\n', ...
        cfg_labels{c}, d_zoh, d_e_1flt, delay_ellip_chain(c), d_butter_chain);
end

%% ========================================================================
%  Q15: AGC Clipping Fraction p vs Quantizer Bit Depth B
%  ========================================================================
fprintf('\n=== Q15: Quantization & Clipping SNR Analysis (fs = 16 kHz, fp = 7.2 kHz) ===\n');
x_q15 = adc_model(ac, Fa / 16000, sos_ellip_cfgs{2}, Inf, 1);

p_vals  = [1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 0];
BA_vals = [8, 10, 12, 14, 16];
snr_mat = zeros(numel(BA_vals), numel(p_vals));

for ib = 1:numel(BA_vals)
    B_cur = BA_vals(ib);
    for ip = 1:numel(p_vals)
        G_cur = agc_gain(x_q15, p_vals(ip));
        [~, ~, xq_cur] = dac_model(x_q15, 1, [], B_cur, G_cur);
        snr_mat(ib, ip) = 10 * log10(sum(x_q15.^2) / sum((xq_cur - x_q15).^2));
    end
end

figure('Name', 'Q15: Quantizer SNR vs Clipping Fraction p & Bit Depth B', 'Position', [160 100 1020 560]);

subplot(1, 2, 1);
p_plot_x = [1e-1, 1e-2, 1e-3, 1e-4, 1e-5, 1e-6, 1e-7]; % Map p=0 to 1e-7 on log axis
for ib = 1:numel(BA_vals)
    semilogx(p_plot_x, snr_mat(ib, :), '-o', 'LineWidth', 1.3, ...
        'DisplayName', sprintf('B_A = %d bits', BA_vals(ib))); hold on;
end
yline(60, 'k--', '60 dB Target', 'LineWidth', 1.2, 'HandleVisibility', 'off');
set(gca, 'XDir', 'reverse');
xticks(fliplr(p_plot_x));
xticklabels({'0', '10^{-6}', '10^{-5}', '10^{-4}', '10^{-3}', '10^{-2}', '10^{-1}'});
grid on; xlabel('Clipping fraction p'); ylabel('SNR (dB)');
title('Q15a: SNR vs. Clipping Fraction p');
legend('Location', 'southwest');

% Choose p = 0 (no clipping; highest SNR for high-resolution converters >= 12 bits)
p_chosen = 0;
G_chosen = agc_gain(x_q15, p_chosen);
B_sweep  = 4:16;
snr_vs_B = zeros(size(B_sweep));
for k = 1:numel(B_sweep)
    [~, ~, xq_k] = dac_model(x_q15, 1, [], B_sweep(k), G_chosen);
    snr_vs_B(k)  = 10 * log10(sum(x_q15.^2) / sum((xq_k - x_q15).^2));
end

min_BA_60dB = B_sweep(find(snr_vs_B >= 60, 1, 'first'));
min_BD_60dB = min_BA_60dB; % Identical gainless quantizer on floating-point far-end samples

[~, ~, xq_dac_13] = dac_model(x_q15, 1, [], 13, G_chosen);
[~, ~, xq_dac_14] = dac_model(x_q15, 1, [], min_BD_60dB, G_chosen);
snr_dac_13 = 10 * log10(sum(x_q15.^2) / sum((xq_dac_13 - x_q15).^2));
snr_dac_14 = 10 * log10(sum(x_q15.^2) / sum((xq_dac_14 - x_q15).^2));

fprintf('  With chosen p = %g (G = %.4f):\n', p_chosen, G_chosen);
fprintf('    ADC minimum BA for SNR >= 60 dB: %d bits (SNR = %.2f dB; 13 bits gives %.2f dB)\n', ...
    min_BA_60dB, snr_vs_B(B_sweep == min_BA_60dB), snr_vs_B(B_sweep == 13));
fprintf('    DAC minimum BD for SNR >= 60 dB: %d bits (SNR = %.2f dB; 13 bits gives %.2f dB)\n', ...
    min_BD_60dB, snr_dac_14, snr_dac_13);

subplot(1, 2, 2);
plot(B_sweep, snr_vs_B, 'b-o', 'LineWidth', 1.4, 'DisplayName', 'Measured Speech SNR (p = 0)'); hold on;
plot(B_sweep, 6.02 * B_sweep + 1.76, 'r--', 'LineWidth', 1.3, 'DisplayName', 'Ideal Sine: 6.02B + 1.76 dB');
yline(60, 'k:', '60 dB Spec', 'LineWidth', 1.1, 'HandleVisibility', 'off');
grid on; xlim([4 16]);
xlabel('Bit Depth B_A (bits)'); ylabel('SNR (dB)');
title(sprintf('Q15b: Speech SNR vs. B_A (Min B_A for 60 dB = %d bits)', min_BA_60dB));
legend('Location', 'northwest');

if ENABLE_AUDIO
    exA_16k = adc_model(exA_fine, Fa / 16000, sos_ellip_cfgs{2}, Inf, 1);
    G_1pct  = agc_gain(exA_16k, 0.01);
    [~, ~, exA_clip1] = dac_model(exA_16k, 1, [], Inf, G_1pct);
    [~, ~, exA_4b]    = dac_model(exA_16k, 1, [], 4, G_chosen);
    [~, ~, exA_8b]    = dac_model(exA_16k, 1, [], 8, G_chosen);
    [~, ~, exA_opt]   = dac_model(exA_16k, 1, [], min_BA_60dB, G_chosen);
    
    fprintf('  Playing Q15 Researcher A with 1%% clipping...\n');
    play_audio(exA_clip1, 16000, 16000, Fa, fr); pause(15.5);
    fprintf('  Playing Q15 Researcher A at 4 bits...\n');
    play_audio(exA_4b, 16000, 16000, Fa, fr); pause(15.5);
    fprintf('  Playing Q15 4-bit quantization error alone...\n');
    play_audio(exA_4b - exA_16k, 16000, 16000, Fa, fr); pause(15.5);
    fprintf('  Playing Q15 Researcher A at 8 bits...\n');
    play_audio(exA_8b, 16000, 16000, Fa, fr); pause(15.5);
    fprintf('  Playing Q15 Researcher A at %d bits...\n', min_BA_60dB);
    play_audio(exA_opt, 16000, 16000, Fa, fr); pause(15.5);
end

%% ========================================================================
%  Q16: System Trade-Off Summary Table (BA = 14 bits, 64 ms Echo Tail)
%  ========================================================================
fprintf('\n=== Q16: Converter Configuration Trade-Off Summary (B = 14 bits, 64 ms Tail) ===\n');
fprintf('%-21s | %-8s | %-8s | %-6s | %-9s | %-9s | %-9s | %-11s | %-12s\n', ...
    'Config', 'E_A(%)', 'E_B(%)', 'Order', 'Delay(ms)', 'ASR_A(dB)', 'ASR_B(dB)', 'Rate(kb/s)', 'Taps / MAC/s');
fprintf('%s\n', repmat('-', 1, 114));

B_sys = min_BA_60dB;
for c = 1:3
    fs_c = cfgs(c, 1);
    fp_c = cfgs(c, 2);
    EA_p = 100 * EA(find(fA_grid <= fp_c, 1, 'last'));
    EB_p = 100 * EB(find(fB_grid <= fp_c, 1, 'last'));
    rate_kbps = (fs_c * B_sys) / 1000;
    N_taps    = ceil(0.064 * fs_c);
    mac_per_s = fs_c * N_taps;
    
    fprintf('%-21s | %6.2f%%  | %6.2f%%  | %4d   | %7.3f   | %7.2f   | %7.2f   | %9.1f   | %4d / %6.2fM\n', ...
        cfg_labels{c}, EA_p, EB_p, ord_ellip_cfgs(c), delay_ellip_chain(c), ...
        asr_filt_A(c), asr_filt_B(c), rate_kbps, N_taps, mac_per_s / 1e6);
end

%% ========================================================================
%  REQUIRED PHASE 1 CONVERTER & FILTER FUNCTIONS
%  ========================================================================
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
    Rp = 1;  % Passband ripple (dB) from Section 3, eq. (4)
    Rs = 40; % Stopband attenuation (dB) from Section 3, eq. (4)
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

%% ========================================================================
%  SUPPORTING HELPER FUNCTIONS
%  ========================================================================
function [f_axis, E_cum] = cumulative_energy(x, fs)
    N = length(x);
    X = fft(x, N);
    n_bins = floor(N/2) + 1;
    f_axis = (0:n_bins-1)' * (fs / N);
    P_one  = abs(X(1:n_bins)).^2;
    if rem(N, 2) == 0
        P_one(2:end-1) = 2 * P_one(2:end-1);
    else
        P_one(2:end)   = 2 * P_one(2:end);
    end
    E_cum = cumsum(P_one) / sum(P_one);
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

function r_db = band_ratio_db(x, fs, f_num1, f_num2, f_den1, f_den2)
    N = length(x);
    X = fft(x, N);
    n_bins = floor(N/2) + 1;
    f_ax   = (0:n_bins-1)' * (fs / N);
    P_one  = abs(X(1:n_bins)).^2;
    if rem(N, 2) == 0
        P_one(2:end-1) = 2 * P_one(2:end-1);
    else
        P_one(2:end)   = 2 * P_one(2:end);
    end
    P_num = sum(P_one(f_ax >= f_num1 & f_ax <= f_num2));
    P_den = sum(P_one(f_ax >= f_den1 & f_ax <= f_den2));
    r_db  = 10 * log10((P_num + eps) / (P_den + eps));
end

function y = ideal_brickwall(x, fc, fs)
    N = length(x);
    X = fft(x, N);
    freqs = (0:N-1)' * (fs / N);
    freqs(freqs > fs/2) = fs - freqs(freqs > fs/2);
    X(freqs > fc) = 0;
    y = real(ifft(X, N));
end

function play_audio(sig, sig_rate, out_rate, Fa, fr)
    if isempty(out_rate) % Fine-grid signal -> resample to fr via adc_model
        flt = design_lowpass('ellip', 20000, fr - 20000, Fa);
        y   = adc_model(sig, Fa / fr, flt, Inf, 1);
        fs_play = fr;
    else
        y = sig;
        fs_play = out_rate;
    end
    pk = max(abs(y));
    if pk > 1
        y = y / pk;
    end
    sound(y, fs_play);
end

function y = my_upsample_bandlimited(x, L)
    x = x(:);
    N = length(x);
    x_zero = zeros(L * N, 1);
    x_zero(1:L:end) = x;
    half_len = 64 * L;
    n_idx    = (-half_len : half_len)';
    fc_norm  = 0.95 / L;
    h_ideal  = fc_norm * sinc(fc_norm * n_idx);
    win      = kaiser(length(n_idx), 8.0);
    h        = L * (h_ideal .* win) / sum(h_ideal .* win);
    y_conv   = conv(x_zero, h);
    y        = y_conv(half_len + 1 : half_len + L * N);
end
