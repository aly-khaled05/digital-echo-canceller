%% Phase 0: Speech Signal Inspection (Q1 - Q6)
% Configured for ResearcherA.wav (Far-End) and ResearcherB.wav (Near-End)
% Complies with project rules: no resample, decimate, downsample, interp, etc.
clear; close all; clc;

%% Create Output Folder for Figures (outputs/phase0 in script directory)
script_dir = fileparts(mfilename('fullpath'));
if isempty(script_dir), script_dir = pwd; end
out_dir = fullfile(script_dir, 'outputs', 'phase0');
if ~exist(out_dir, 'dir')
    mkdir(out_dir);
end

%% Load Provided Speech Files
files     = {'ResearcherA.wav', 'ResearcherB.wav'};
labels    = {'Far-End (ResearcherA)', 'Near-End (ResearcherB)'};
num_files = numel(files);

signals = cell(1, num_files);
fs_list = zeros(1, num_files);

for i = 1:num_files
    assert(isfile(files{i}), 'File "%s" not found in the current MATLAB folder.', files{i});
    [x, fs] = audioread(files{i});
    x = mean(x, 2); % Ensure mono
    signals{i} = x;
    fs_list(i) = fs;
end

%% Q1: Time-Domain Statistics (Sampling Rate, Duration, RMS, Crest Factor, Activity)
fprintf('=== Q1: Time-Domain Statistics ===\n');
fprintf('%-24s | %8s | %8s | %10s | %10s | %11s\n', ...
    'Signal', 'fs (Hz)', 'Dur (s)', 'RMS (dBFS)', 'Crest (dB)', 'Active (%)');
fprintf('%s\n', repmat('-', 1, 82));

figure('Name', 'Q1: Individual Time-Domain Waveforms', 'Position', [100 100 950 520]);
for i = 1:num_files
    x  = signals{i};
    fs = fs_list(i);
    t  = (0:length(x)-1) / fs;
    
    x_rms    = rms(x);
    x_peak   = max(abs(x));
    rms_dbfs = 20*log10(x_rms + eps);
    crest_db = 20*log10((x_peak + eps) / (x_rms + eps));
    
    % Frame-based Voice Activity Detection (20 ms frames, 10 ms hop)
    win_len      = round(0.020 * fs);
    hop_len      = round(0.010 * fs);
    frames       = buffer(x, win_len, win_len - hop_len, 'nodelay');
    frame_db     = 10*log10(mean(frames.^2, 1) + eps);
    thresh_db    = max(frame_db) - 35; % 35 dB below peak frame energy
    active_ratio = 100 * mean(frame_db > thresh_db);
    
    fprintf('%-24s | %8d | %8.2f | %10.2f | %10.2f | %10.1f%%\n', ...
        labels{i}, fs, length(x)/fs, rms_dbfs, crest_db, active_ratio);
    
    subplot(num_files, 1, i);
    plot(t, x, 'LineWidth', 0.6);
    grid on; ylim([-1 1] * max(1.05*x_peak, 0.05));
    title(sprintf('%s (fs = %d Hz, Crest = %.1f dB, Active = %.1f%%)', ...
        labels{i}, fs, crest_db, active_ratio));
    ylabel('Amplitude');
    if i == num_files, xlabel('Time (s)'); end
end
saveas(gcf, fullfile(out_dir, 'Q1_waveforms.png'));

%% Q2: Time-Domain Overlay & Non-Overlapping Speech Interval Verification
assert(fs_list(1) == fs_list(2), 'Sampling rates of ResearcherA and ResearcherB must match.');
fr = fs_list(1);

N  = max(length(signals{1}), length(signals{2}));
xA = [signals{1}; zeros(N - length(signals{1}), 1)];
xB = [signals{2}; zeros(N - length(signals{2}), 1)];
t  = (0:N-1)' / fr; % Time axis in seconds from t = 0 to the end

% Detect active speech intervals via 25 ms sliding RMS envelope
win_len = round(0.025 * fr);
envA    = sqrt(movmean(xA.^2, win_len));
envB    = sqrt(movmean(xB.^2, win_len));

threshA = max(envA) * 10^(-30/20);
threshB = max(envB) * 10^(-30/20);

activeA = envA > threshA;
activeB = envB > threshB;

get_intervals = @(mask, t_vec) [ ...
    t_vec(diff([0; mask]) ==  1), ...
    t_vec(diff([mask; 0]) == -1) ];

intA = merge_helper(get_intervals(activeA, t), 0.15); % Merge <150 ms inter-word pauses
intB = merge_helper(get_intervals(activeB, t), 0.15);

% Rebuild clean masks from merged intervals to verify zero overlap
cleanA = false(N, 1);
for k = 1:size(intA, 1)
    cleanA(t >= intA(k,1) & t <= intA(k,2)) = true;
end
cleanB = false(N, 1);
for k = 1:size(intB, 1)
    cleanB(t >= intB(k,1) & t <= intB(k,2)) = true;
end

overlap_samples = sum(cleanA & cleanB);
overlap_sec     = overlap_samples / fr;

fprintf('\n=== Q2: Speech Activity Intervals & Overlap Check ===\n');
fprintf('ResearcherA (Far-End) active intervals (s):\n');
for k = 1:size(intA, 1)
    fprintf('  Interval %d: [%.2f s, %.2f s]\n', k, intA(k,1), intA(k,2));
end
fprintf('ResearcherB (Near-End) active intervals (s):\n');
for k = 1:size(intB, 1)
    fprintf('  Interval %d: [%.2f s, %.2f s]\n', k, intB(k,1), intB(k,2));
end
fprintf('Total overlapping speech duration: %.4f s (%d samples)\n', overlap_sec, overlap_samples);
if overlap_samples == 0
    fprintf('VERIFIED: ResearcherA and ResearcherB speech intervals DO NOT overlap.\n');
else
    fprintf('WARNING: Overlap detected (check threshold if caused by background noise).\n');
end

figure('Name', 'Q2: Time-Domain Overlay & Active Speech Intervals', 'Position', [150 130 1050 450]);
hold on; grid on;
y_lim = 1.15 * max([abs(xA); abs(xB)]);

hPatchA = gobjects(1);
for k = 1:size(intA, 1)
    hPatchA = patch([intA(k,1) intA(k,2) intA(k,2) intA(k,1)], ...
                    [-y_lim -y_lim y_lim y_lim], ...
                    [0.2 0.6 1.0], 'FaceAlpha', 0.18, 'EdgeColor', 'none');
end

hPatchB = gobjects(1);
for k = 1:size(intB, 1)
    hPatchB = patch([intB(k,1) intB(k,2) intB(k,2) intB(k,1)], ...
                    [-y_lim -y_lim y_lim y_lim], ...
                    [1.0 0.4 0.2], 'FaceAlpha', 0.18, 'EdgeColor', 'none');
end

hWaveA = plot(t, xA, 'Color', [0 0.447 0.741], 'LineWidth', 0.7);
hWaveB = plot(t, xB, 'Color', [0.850 0.325 0.098], 'LineWidth', 0.7);

xlim([0 t(end)]);
ylim([-y_lim y_lim]);
xlabel('Time (s)');
ylabel('Amplitude');
title('Q2: Overlaid Speech Waveforms & Marked Active Intervals (ResearcherA vs. ResearcherB)');
legend([hWaveA, hWaveB, hPatchA, hPatchB], ...
    {'ResearcherA (Far-End)', 'ResearcherB (Near-End)', ...
     'ResearcherA Active Region', 'ResearcherB Active Region'}, ...
    'Location', 'northeast');
saveas(gcf, fullfile(out_dir, 'Q2_overlay_intervals.png'));

%% Q3: One-Sided FFT Magnitude Spectrum (0 to fr/2 and 0 to 1 kHz)
XA = fft(xA, N);
XB = fft(xB, N);

% One-sided spectrum indices: k = 0 to floor(N/2)
num_bins = floor(N/2) + 1;
f_axis   = (0:num_bins-1)' * (fr / N); % Frequency axis in Hz
df       = fr / N;                     % Frequency resolution in Hz

% One-sided magnitude scaling (double interior bins, keep DC and Nyquist unscaled)
magA = abs(XA(1:num_bins)) / N;
magB = abs(XB(1:num_bins)) / N;
if rem(N, 2) == 0
    magA(2:end-1) = 2 * magA(2:end-1);
    magB(2:end-1) = 2 * magB(2:end-1);
else
    magA(2:end) = 2 * magA(2:end);
    magB(2:end) = 2 * magB(2:end);
end

magA_db = 20*log10(magA + eps);
magB_db = 20*log10(magB + eps);

fprintf('\n=== Q3: FFT Frequency Resolution ===\n');
fprintf('Sampling rate fr       : %d Hz\n', fr);
fprintf('Number of samples N    : %d samples (Duration T = %.3f s)\n', N, N/fr);
fprintf('Frequency resolution df: %.6f Hz (df = fr / N)\n', df);

figure('Name', 'Q3: One-Sided FFT Magnitude Spectrum', 'Position', [180 120 1000 560]);

subplot(2, 1, 1);
plot(f_axis, magA_db, 'Color', [0 0.447 0.741], 'LineWidth', 0.6); hold on;
plot(f_axis, magB_db, 'Color', [0.850 0.325 0.098], 'LineWidth', 0.6);
grid on;
xlim([0 fr/2]);
ylim([max([magA_db; magB_db])-110, max([magA_db; magB_db])+5]);
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
title(sprintf('Q3: One-Sided FFT Spectrum (0 to f_r/2 = %d Hz) | \\Deltaf = %.4f Hz', fr/2, df));
legend({'ResearcherA (Far-End)', 'ResearcherB (Near-End)'}, 'Location', 'northeast');

subplot(2, 1, 2);
plot(f_axis, magA_db, 'Color', [0 0.447 0.741], 'LineWidth', 0.8); hold on;
plot(f_axis, magB_db, 'Color', [0.850 0.325 0.098], 'LineWidth', 0.8);
grid on;
xlim([0 1000]);
ylim([max([magA_db; magB_db])-90, max([magA_db; magB_db])+5]);
xlabel('Frequency (Hz)');
ylabel('Magnitude (dB)');
title(sprintf('Q3: One-Sided FFT Spectrum Zoom (0 to 1000 Hz) | \\Deltaf = %.4f Hz', df));
legend({'ResearcherA (Far-End)', 'ResearcherB (Near-End)'}, 'Location', 'northeast');
saveas(gcf, fullfile(out_dir, 'Q3_fft_spectrum.png'));

%% Q4: Voiced Pitch Period (T0) & Harmonic Spacing (F0) at Exact Timestamps
% ResearcherA: 50 ms starting at t = 66.600 s
% ResearcherB: 50 ms starting at t = 173.075 s
t_starts = [66.600, 173.075];
dur_sec  = 0.050; % 50 ms segment
L_seg    = round(dur_sec * fr);
t_ms     = (0:L_seg-1)' / fr * 1000; % Time axis in milliseconds (0 to 50 ms)

fprintf('\n=== Q4: Pitch Period & Harmonic Spacing Analysis ===\n');
figure('Name', 'Q4: Voiced Segments (Time in ms & Spectrum 0-1.5 kHz)', 'Position', [200 100 1050 620]);

for i = 1:2
    x = signals{i};
    idx_start = round(t_starts(i) * fr) + 1;
    seg = x(idx_start : idx_start + L_seg - 1);
    
    % --- (a) Time-Domain Pitch Period T0 Estimation ---
    [r, lags] = xcorr(seg, 'unbiased');
    mid = find(lags == 0);
    lag_min = round(fr / 300); % Max F0 = 300 Hz -> min T0 = 3.33 ms
    lag_max = round(fr / 70);  % Min F0 = 70 Hz  -> max T0 = 14.3 ms
    [~, pk_idx] = max(r(mid + lag_min : mid + lag_max));
    T0_samples = lag_min + pk_idx - 1;
    T0_ms      = (T0_samples / fr) * 1000;
    F0_time    = 1000 / T0_ms;
    
    % --- (b) Frequency-Domain Harmonic Spacing Estimation ---
    nfft = 32768;
    win  = hann(L_seg);
    S    = abs(fft(seg .* win, nfft));
    S_db = 20*log10(S(1:nfft/2+1) + eps);
    S_db = S_db - max(S_db); % Normalize peak to 0 dB
    f_hz = (0:nfft/2)' * (fr / nfft);
    
    mask_1k5 = f_hz <= 1500;
    [pks, locs] = findpeaks(S_db(mask_1k5), f_hz(mask_1k5), ...
        'MinPeakDistance', 0.7 * F0_time, 'MinPeakProminence', 12, 'MinPeakHeight', -35);
    harm_freqs = locs(locs >= 70);
    F0_freq    = median(diff(harm_freqs));
    
    fprintf('%s (t = %.3f s):\n', labels{i}, t_starts(i));
    fprintf('  (a) Time-domain pitch period T0 = %.3f ms  --> F0 = %.2f Hz\n', T0_ms, F0_time);
    fprintf('  (b) Harmonic frequencies (Hz)   = [%s]\n', num2str(harm_freqs', ' %.1f'));
    fprintf('      Median harmonic spacing     --> F0 = %.2f Hz\n', F0_freq);
    
    % Left column: Time-domain waveform (0 to 50 ms)
    subplot(2, 2, 2*i - 1);
    plot(t_ms, seg, 'LineWidth', 1.0); hold on; grid on;
    [~, first_pk] = max(seg(1 : round(T0_samples*1.2)));
    t_pk1 = t_ms(first_pk);
    if t_pk1 + T0_ms <= 50
        xline(t_pk1, '--r', 'LineWidth', 1.1);
        xline(t_pk1 + T0_ms, '--r', sprintf('T_0 = %.2f ms', T0_ms), ...
            'LineWidth', 1.1, 'LabelVerticalAlignment', 'bottom');
    end
    xlim([0 50]);
    xlabel('Time (ms)');
    ylabel('Amplitude');
    title(sprintf('%s (t = %.3f s) — T_0 = %.2f ms (F_0 = %.1f Hz)', ...
        labels{i}, t_starts(i), T0_ms, F0_time));
    
    % Right column: Magnitude spectrum (0 to 1.5 kHz)
    subplot(2, 2, 2*i);
    plot(f_hz, S_db, 'LineWidth', 1.1); hold on; grid on;
    plot(harm_freqs, pks(locs >= 70), 'rv', 'MarkerFaceColor', 'r', 'MarkerSize', 5);
    xlim([0 1500]);
    ylim([-60 5]);
    xlabel('Frequency (Hz)');
    ylabel('Magnitude (dB)');
    title(sprintf('%s — Spectrum (0–1.5 kHz) | Harmonic \\Deltaf = %.1f Hz', ...
        labels{i}, F0_freq));
end
saveas(gcf, fullfile(out_dir, 'Q4_voiced_pitch.png'));

%% Q5: Cumulative DFT Energy E(f) & Classical Telephony Bandwidth (3.4 kHz / 4 kHz)
fprintf('\n=== Q5: Cumulative DFT Energy & Telephony Band Analysis ===\n');
fprintf('%-24s | %14s | %16s | %18s\n', ...
    'Signal', '99% Freq (Hz)', 'E(<=3.4 kHz) (%)', 'Energy >3.4 kHz (%)');
fprintf('%s\n', repmat('-', 1, 80));

figure('Name', 'Q5: Cumulative DFT Energy E(f) (Log Frequency Axis)', 'Position', [220 130 980 460]);
colors = [0 0.447 0.741; 0.850 0.325 0.098];

for i = 1:num_files
    x    = signals{i};
    fr_i = fs_list(i);
    Ni   = length(x);
    
    % Full-recording DFT X_k
    X = fft(x, Ni);
    
    % Fold negative frequencies into one-sided bins (0 <= f_k <= fr/2)
    n_bins = floor(Ni/2) + 1;
    f_k    = (0:n_bins-1)' * (fr_i / Ni);
    
    P_one = abs(X(1:n_bins)).^2;
    if rem(Ni, 2) == 0
        P_one(2:end-1) = 2 * P_one(2:end-1);
    else
        P_one(2:end)   = 2 * P_one(2:end);
    end
    
    % Cumulative energy E(f) in %
    E_pct = 100 * cumsum(P_one) / sum(P_one);
    
    % Frequency below which 99% of energy lies
    idx_99 = find(E_pct >= 99.0, 1, 'first');
    f_99   = f_k(idx_99);
    
    % Fraction of energy above 3.4 kHz
    idx_3k4    = find(f_k <= 3400, 1, 'last');
    E_below3k4 = E_pct(idx_3k4);
    E_above3k4 = 100.0 - E_below3k4;
    
    fprintf('%-24s | %14.1f | %15.2f%% | %17.2f%%\n', ...
        labels{i}, f_99, E_below3k4, E_above3k4);
    
    % Plot E(f) in % on logarithmic frequency axis from 50 Hz to fr/2
    semilogx(f_k(f_k >= 50), E_pct(f_k >= 50), 'Color', colors(i,:), 'LineWidth', 1.6, ...
        'DisplayName', labels{i});
    hold on;
end

grid on;
xline(3400, '--r', '3.4 kHz (Tel. Edge)', 'LineWidth', 1.3, 'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
xline(4000, '--k', '4.0 kHz (f_s/2)', 'LineWidth', 1.3, 'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
yline(99, ':b', '99% Energy', 'LineWidth', 1.1, 'HandleVisibility', 'off');

xlim([50, max(fs_list)/2]);
ylim([0 102]);
xticks([50 100 200 500 1000 2000 3400 4000 8000 16000 24000]);
xticklabels({'50','100','200','500','1k','2k','3.4k','4k','8k','16k','24k'});
xlabel('Frequency f (Hz, log scale)');
ylabel('Cumulative Energy E(f) (%)');
title('Q5: Cumulative Spectral Energy E(f) vs. Frequency (50 Hz to f_r/2)');
legend('Location', 'southeast');
saveas(gcf, fullfile(out_dir, 'Q5_cumulative_energy.png'));

%% Q6: Upsampling to Analog Grid (Fa = 192 kHz) & Verification
Fa = 192000;       % 192 kHz analog simulation grid
L  = Fa / fr;      % Integer upsampling factor (L = 4)
assert(mod(Fa, fr) == 0, 'Fa must be an integer multiple of fr.');

% 1) Upsample ResearcherA and ResearcherB using custom bandlimited interpolator
xA_up = my_upsample_bandlimited(signals{1}, L);
xB_up = my_upsample_bandlimited(signals{2}, L);

% 2) Amplitude scaling:
%    ac(t): peak = 0.9 (far-end voice before sampling)
%    sc(t): peak = 0.2 (near-end voice in the room)
scaleA = 0.9 / max(abs(xA_up));
scaleB = 0.2 / max(abs(xB_up));

ac = scaleA * xA_up;
sc = scaleB * xB_up;
sB_scaled = scaleB * signals{2}; % Recorded samples of B multiplied by the exact same factor

fprintf('\n=== Q6: Analog Grid Upsampling (fr = %d Hz -> Fa = %d Hz, L = %d) ===\n', fr, Fa, L);
fprintf('Scale factor for ResearcherA (peak 0.9): %.6f\n', scaleA);
fprintf('Scale factor for ResearcherB (peak 0.2): %.6f\n', scaleB);

% --- Bullet 1: Time-Domain Plot (20 ms and 1 ms from t = 173.075 s) ---
t0 = 173.075;
dur_20ms = 0.020;

idx_r_start = round(t0 * fr) + 1;
idx_r_end   = idx_r_start + round(dur_20ms * fr) - 1;
t_r_ms      = ((idx_r_start:idx_r_end)' - 1) / fr * 1000 - t0 * 1000;
seg_r       = sB_scaled(idx_r_start:idx_r_end);

idx_a_start = (idx_r_start - 1) * L + 1;
idx_a_end   = idx_r_end * L;
t_a_ms      = ((idx_a_start:idx_a_end)' - 1) / Fa * 1000 - t0 * 1000;
seg_a       = sc(idx_a_start:idx_a_end);

% Maximum sample discrepancy on the 20 ms window
sc_at_rec = sc((idx_r_start - 1)*L + 1 : L : (idx_r_end - 1)*L + 1);
max_err_20ms = max(abs(seg_r - sc_at_rec));
fprintf('Max sample difference between scaled recording and sc(t) in 20 ms window: %.3e\n', max_err_20ms);

figure('Name', 'Q6a: Time-Domain sc(t) vs. Recorded Samples of B', 'Position', [240 100 1000 560]);

subplot(2, 1, 1);
plot(t_a_ms, seg_a, 'b-', 'LineWidth', 1.1, 'DisplayName', 's_c(t) on F_a = 192 kHz grid'); hold on;
stem(t_r_ms, seg_r, 'ro', 'MarkerSize', 3.5, 'LineWidth', 0.8, 'DisplayName', 'Scaled recorded samples (f_r = 48 kHz)');
grid on; xlim([0 20]);
xlabel('Time relative to t = 173.075 s (ms)');
ylabel('Amplitude');
title('Q6: 20 ms Segment of s_c(t) and Recorded Samples of ResearcherB');
legend('Location', 'northeast');

subplot(2, 1, 2);
plot(t_a_ms, seg_a, 'b-', 'LineWidth', 1.3, 'DisplayName', 's_c(t) on F_a = 192 kHz grid'); hold on;
stem(t_r_ms, seg_r, 'ro', 'MarkerSize', 5, 'LineWidth', 1.0, 'DisplayName', 'Scaled recorded samples (f_r = 48 kHz)');
grid on; xlim([0 1]);
xlabel('Time relative to t = 173.075 s (ms)');
ylabel('Amplitude');
title('Q6: First 1 ms Zoom (Every Recorded Sample Lies on the Interpolated Curve)');
legend('Location', 'northeast');
saveas(gcf, fullfile(out_dir, 'Q6a_upsample_time.png'));

% --- Bullet 2: Magnitude Spectra Comparison (0 to Fa/2 = 96 kHz) ---
Nr = length(sB_scaled);
Na = length(sc);

% Normalize one-sided FFT by sample count (2/N for interior bins) so physical sinusoidal
% amplitudes in dB are invariant to sampling rate and directly comparable.
Sr = fft(sB_scaled, Nr);
bins_r = floor(Nr/2) + 1;
f_r_axis = (0:bins_r-1)' * (fr / Nr);
mag_r = abs(Sr(1:bins_r)) / Nr;
mag_r(2:end-1) = 2 * mag_r(2:end-1);

Sa = fft(sc, Na);
bins_a = floor(Na/2) + 1;
f_a_axis = (0:bins_a-1)' * (Fa / Na);
mag_a = abs(Sa(1:bins_a)) / Na;
mag_a(2:end-1) = 2 * mag_a(2:end-1);

figure('Name', 'Q6b: Magnitude Spectra (0 to Fa/2)', 'Position', [260 130 1000 460]);
plot(f_a_axis/1000, 20*log10(mag_a + eps), 'Color', [0 0.447 0.741], 'LineWidth', 0.6, ...
    'DisplayName', 's_c(t) Spectrum (F_a = 192 kHz)'); hold on;
plot(f_r_axis/1000, 20*log10(mag_r + eps), 'Color', [0.850 0.325 0.098], 'LineWidth', 0.6, ...
    'DisplayName', 'Scaled Recording B Spectrum (0 to f_r/2 = 24 kHz)');
xline(fr/2000, '--k', 'f_r/2 = 24 kHz', 'LineWidth', 1.2, 'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
grid on;
xlim([0 Fa/2000]);
ylim([max(20*log10(mag_a + eps))-120, max(20*log10(mag_a + eps))+5]);
xlabel('Frequency (kHz)');
ylabel('One-Sided Magnitude (dB)');
title('Q6: Comparable Magnitude Spectra of s_c(t) and Scaled Recording B (0 to F_a/2 = 96 kHz)');
legend('Location', 'northeast');
saveas(gcf, fullfile(out_dir, 'Q6b_upsample_spectrum.png'));

% --- Bullet 3: Continuous-Time Energy Integral & Out-of-Band Energy Fraction ---
E_rec  = sum(sB_scaled.^2) / fr; % Integral approx on recording grid (dt = 1/fr)
E_fine = sum(sc.^2) / Fa;        % Integral approx on fine analog grid (dt = 1/Fa)

% Fraction of energy of sc(t) above fr/2 (24 kHz) via Parseval's theorem
P_one_a = abs(Sa(1:bins_a)).^2;
if rem(Na, 2) == 0
    P_one_a(2:end-1) = 2 * P_one_a(2:end-1);
else
    P_one_a(2:end)   = 2 * P_one_a(2:end);
end

E_total_spec = sum(P_one_a);
E_oob_spec   = sum(P_one_a(f_a_axis > fr/2));
oob_frac_db  = 10 * log10((E_oob_spec + eps) / E_total_spec);

fprintf('Energy integral from recorded samples (1/fr * sum): %.6e\n', E_rec);
fprintf('Energy integral from fine grid sc(t)  (1/Fa * sum): %.6e (rel diff = %.4f%%)\n', ...
    E_fine, 100 * abs(E_fine - E_rec) / E_rec);
fprintf('Fraction of sc(t) energy above fr/2 (24 kHz)      : %.2f dB\n', oob_frac_db);

fprintf('\nAll figures saved to: %s\n', out_dir);

%% Local Helper Functions
function out = merge_helper(iv, min_gap)
    if isempty(iv), out = iv; return; end
    out = iv(1, :);
    for k = 2:size(iv, 1)
        if iv(k, 1) - out(end, 2) < min_gap
            out(end, 2) = iv(k, 2);
        else
            out(end+1, :) = iv(k, :); %#ok<AGROW>
        end
    end
end

function y = my_upsample_bandlimited(x, L)
    x = x(:);
    N = length(x);
    
    % 1. Zero-stuff by factor L
    x_zero = zeros(L * N, 1);
    x_zero(1:L:end) = x;
    
    % 2. Linear-phase windowed-sinc FIR low-pass anti-imaging filter
    %    Cutoff at 0.95 * (1/L) normalized Nyquist (= 0.95 * fr/2), gain = L
    half_len = 64 * L;               % Even filter order = 2 * half_len (integer group delay = half_len)
    n_idx    = (-half_len : half_len)';
    fc_norm  = 0.95 / L;             % Normalized to Fa/2
    h_ideal  = fc_norm * sinc(fc_norm * n_idx);
    win      = kaiser(length(n_idx), 8.0); % Kaiser window (~85 dB stopband attenuation)
    h        = L * (h_ideal .* win) / sum(h_ideal .* win);
    
    % 3. Convolve and remove exact integer group delay
    y_conv = conv(x_zero, h);
    y      = y_conv(half_len + 1 : half_len + L * N);
end
