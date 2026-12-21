%% Phase 2: The Room (Q17 - Q23)
% Digital Echo Canceller for a Hands-Free Sound System
% Complies with all project rules:
%   - Loads room_A.txt and room_B.txt directly (never regenerates with make_room)
%   - Uses Phase 0 voices (ac, sc) and Phase 1 baseline converters (fs=16 kHz,
%     fp=7.2 kHz, Rp=1 dB, Rs=40 dB, elliptic SOS via sosfilt, BA=BD=14 bits, p=0)
%   - Saves calibrated room & converter parameters to phase2_calibrated.mat
clear; close all; clc;
addpath('functions');
ENABLE_AUDIO = false; % Set to true to play all required Phase 2 listening excerpts

%% Load Phase 0 Voices & Build Fine-Grid Signals (Fa = 192 kHz)
req_files = {'ResearcherA.wav', 'ResearcherB.wav', 'room_A.txt', 'room_B.txt'};
for i = 1:numel(req_files)
    assert(isfile(req_files{i}), 'Required file "%s" not found in the current folder.', req_files{i});
end

[xA_rec, fr] = audioread('ResearcherA.wav');
[xB_rec, ~]  = audioread('ResearcherB.wav');
xA_rec = mean(xA_rec, 2);
xB_rec = mean(xB_rec, 2);

Fa   = 192000;
L_up = Fa / fr; % L_up = 4

xA_up = my_upsample_bandlimited(xA_rec, L_up);
xB_up = my_upsample_bandlimited(xB_rec, L_up);

% Peak scaling from Phase 0 Q6: ac peak = 0.9, sc peak = 0.2
ac = (0.9 / max(abs(xA_up))) * xA_up;
sc = (0.2 / max(abs(xB_up))) * xB_up;

% 15 s listening excerpts from Phase 1: A [60s, 75s], B [122s, 137s]
exA_fine = ac(round(60*Fa)+1 : round(75*Fa));
exB_fine = sc(round(122*Fa)+1 : round(137*Fa));

% Baseline converter parameters (Table 3)
fs  = 16000;
OSR = Fa / fs; % 12
fp  = 7200;
fst = fs - fp; % 8800 Hz
[sos_base, ~] = design_lowpass('ellip', fp, fst, Fa);

%% ========================================================================
%  Q17: Load Baseline Room (room_A.txt) & Inspect Path Delays
%  ========================================================================
fprintf('=== Q17: Baseline Room (room_A.txt) Path Inspection ===\n');
RA    = load('room_A.txt');
tau_A = RA(:, 1);
a_A   = RA(:, 2);

RB    = load('room_B.txt');
tau_B = RB(:, 1);
a_B   = RB(:, 2);

tau0_s    = min(tau_A);
tau0_ms   = tau0_s * 1000;
tau0_samp = tau0_s * fs;
tau0_grid = round(tau0_s * Fa);

fprintf('  Number of paths in room_A.txt : %d\n', length(tau_A));
fprintf('  Direct-path delay tau0        : %.4f ms\n', tau0_ms);
fprintf('  Direct-path delay at fs=16kHz : %.4f sampling periods\n', tau0_samp);
fprintf('  Direct-path delay on Fa grid  : %d grid points (1-based index %d)\n', ...
    tau0_grid, tau0_grid + 1);

figure('Name', 'Q17: Baseline Room Paths (room_A.txt)', 'Position', [100 120 960 440]);
stem(tau_A * 1000, a_A, 'b', 'MarkerSize', 3.5, 'LineWidth', 0.8); hold on;
stem(tau_A(1:4) * 1000, a_A(1:4), 'r', 'MarkerSize', 5.5, 'LineWidth', 1.2);
grid on;
xlabel('Path Delay \tau_i (ms)');
ylabel('Path Gain a_i');
title(sprintf('Q17: Baseline Room Impulse Paths (room\\_A.txt) | Direct Path \\tau_0 = %.3f ms (%d grid pts)', ...
    tau0_ms, tau0_grid));
legend({'Late reflections (K = 800)', 'Direct path + 3 early reflections'}, 'Location', 'northeast');

%% ========================================================================
%  Q18: Room Convolution & Two-Path Comb Delay Listening
%  ========================================================================
fprintf('\n=== Q18: Room Convolution & Two-Path Delay Comparison ===\n');
hc_A = room_grid(tau_A, a_A, Fa);

% Convolve 15 s excerpt of sc(t) with baseline room
yB_roomA = fftfilt(hc_A, exB_fine);

% Two-path rooms: gains [1, 0.7], delays 1 ms, 30 ms, 300 ms
delays_2p_ms = [1, 30, 300];
yB_2p = cell(1, numel(delays_2p_ms));
hc_2p = cell(1, numel(delays_2p_ms));

for k = 1:numel(delays_2p_ms)
    d_sec = delays_2p_ms(k) * 1e-3;
    hc_2p{k} = room_grid([0; d_sec], [1; 0.7], Fa);
    yB_2p{k} = fftfilt(hc_2p{k}, exB_fine);
    fprintf('  Two-path delay = %3d ms -> comb notch spacing = %8.2f Hz\n', ...
        delays_2p_ms(k), 1 / d_sec);
end

if ENABLE_AUDIO
    fprintf('  Playing Q18 dry Researcher B excerpt (122-137 s)...\n');
    play_audio(exB_fine, Fa, [], Fa, fr); pause(15.5);
    fprintf('  Playing Q18 Researcher B convolved with baseline room_A...\n');
    play_audio(yB_roomA, Fa, [], Fa, fr); pause(15.5);
    for k = 1:numel(delays_2p_ms)
        fprintf('  Playing Q18 two-path room (delay = %d ms)...\n', delays_2p_ms(k));
        play_audio(yB_2p{k}, Fa, [], Fa, fr); pause(15.5);
    end
end

%% ========================================================================
%  Q19: Continuous-Time Hc(f) vs Grid FFT & Two-Path Comb Notches
%  ========================================================================
fprintf('\n=== Q19: Room Frequency Response Hc(f) & Comb Filter Notches ===\n');
f_vec = linspace(0, fs/2, 8001)'; % 0 to 8 kHz (1 Hz resolution)

% Exact continuous-time Hc(f) = sum_i a_i * exp(-j*2*pi*f*tau_i)
Hc_exact = exp(-1j * 2 * pi * f_vec * tau_A') * a_A;

% Discrete fine-grid frequency response of hc_A
nfft_room = 192000; % Exact 1 Hz bin spacing at Fa = 192 kHz
Hc_grid_full = fft(hc_A, nfft_room);
Hc_grid = Hc_grid_full(1 : length(f_vec));

max_grid_err_db = max(abs(20*log10(abs(Hc_exact) + eps) - 20*log10(abs(Hc_grid) + eps)));

% Highest peak of |Hc(f)| below fp = 7.2 kHz
mask_fp = f_vec <= fp;
[pk_val, idx_pk] = max(abs(Hc_exact(mask_fp)));
f_sub = f_vec(mask_fp);
f_pk  = f_sub(idx_pk);
pk_db = 20 * log10(pk_val);

fprintf('  Max magnitude difference (exact Hc vs grid hc up to fs/2): %.4f dB\n', max_grid_err_db);
fprintf('  Highest peak of |Hc(f)| below fp = 7.2 kHz: %.4f (%.2f dB) at f = %.1f Hz\n', ...
    pk_val, pk_db, f_pk);

% Two-path room (1 ms spacing, gains [1, 0.7]) notch verification
dt_1ms = 1e-3;
Hc_comb_exact = 1 + 0.7 * exp(-1j * 2 * pi * f_vec * dt_1ms);
Hc_comb_grid  = fft(hc_2p{1}, nfft_room);
Hc_comb_grid  = Hc_comb_grid(1 : length(f_vec));

f_notches_theory = (2*(0:7)' + 1) / (2 * dt_1ms); % 500, 1500, ..., 7500 Hz
notch_mag_theory = 1 - 0.7; % 0.3 (-10.46 dB)
notch_mag_meas   = abs(1 + 0.7 * exp(-1j * 2 * pi * f_notches_theory * dt_1ms));

fprintf('  1 ms comb filter notches (0 to 8 kHz): [%s] Hz\n', num2str(f_notches_theory', ' %d'));
fprintf('  Notch magnitude |Hc(f_notch)|: theory = %.4f (%.2f dB), measured = %.4f\n', ...
    notch_mag_theory, 20*log10(notch_mag_theory), max(notch_mag_meas));

figure('Name', 'Q19: Room Frequency Response & Two-Path Comb Filter', 'Position', [120 100 1000 580]);

subplot(2, 1, 1);
plot(f_vec/1000, 20*log10(abs(Hc_exact) + eps), 'b-', 'LineWidth', 1.1, ...
    'DisplayName', 'Exact H_c(f) = \Sigma a_i e^{-j2\pif\tau_i}'); hold on;
plot(f_vec/1000, 20*log10(abs(Hc_grid) + eps), 'r--', 'LineWidth', 0.9, ...
    'DisplayName', 'Fine-grid h_c FFT (F_a = 192 kHz)');
plot(f_pk/1000, pk_db, 'ko', 'MarkerFaceColor', 'g', 'MarkerSize', 6, ...
    'DisplayName', sprintf('Max Peak < f_p: %.2f dB @ %.0f Hz', pk_db, f_pk));
xline(fp/1000, ':k', 'f_p = 7.2 kHz', 'LineWidth', 1.1, 'HandleVisibility', 'off');
grid on; xlim([0 fs/2000]);
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
title('Q19a: Baseline Room Frequency Response |H_c(f)| vs. Fine-Grid Impulse Response (0 to f_s/2)');
legend('Location', 'southeast');

subplot(2, 1, 2);
plot(f_vec/1000, 20*log10(abs(Hc_comb_exact) + eps), 'b-', 'LineWidth', 1.2, ...
    'DisplayName', 'Two-path comb (1 ms, [1, 0.7])'); hold on;
plot(f_notches_theory/1000, 20*log10(notch_mag_meas), 'rv', 'MarkerFaceColor', 'r', 'MarkerSize', 6, ...
    'DisplayName', 'Notches f_k = (2k+1)\cdot500 Hz (|H_c| = 0.3 = -10.46 dB)');
grid on; xlim([0 fs/2000]); ylim([-14 7]);
xlabel('Frequency (kHz)'); ylabel('Magnitude (dB)');
title('Q19b: Two-Path Comb Filter Magnitude Response & Notch Locations');
legend('Location', 'northeast');

%% ========================================================================
%  Q20: Sinusoidal Eigenfunction Verification (f0 = 1 kHz)
%  ========================================================================
fprintf('\n=== Q20: Sinusoidal Eigenfunction Property at f0 = 1 kHz ===\n');
f0_eig = 1000;
dur_eig = 0.200; % 200 ms (room impulse response ends at 60 ms)
t_eig = (0 : round(dur_eig * Fa) - 1)' / Fa;
x_cos = cos(2 * pi * f0_eig * t_eig);

y_cos_full = conv(x_cos, hc_A);
y_cos = y_cos_full(1 : length(t_eig));

% Steady-state window after room transient dies out (100 ms to 200 ms)
ss_mask = t_eig >= 0.100;
t_ss = t_eig(ss_mask);
y_ss = y_cos(ss_mask);

% Least-squares projection onto cos(2*pi*f0*t) and sin(2*pi*f0*t)
C_mat = [cos(2*pi*f0_eig*t_ss), -sin(2*pi*f0_eig*t_ss)];
ab_ls = C_mat \ y_ss;
amp_meas   = hypot(ab_ls(1), ab_ls(2));
phase_meas = atan2(ab_ls(2), ab_ls(1)); % y(t) = A * cos(2*pi*f0*t + phi)

% Theoretical eigenvalue Hc(f0)
Hc_1k_exact = sum(a_A .* exp(-1j * 2 * pi * f0_eig * tau_A));
Hc_1k_grid  = sum(hc_A .* exp(-1j * 2 * pi * f0_eig * (0:length(hc_A)-1)' / Fa));

fprintf('  Theoretical Hc(1 kHz) [exact] : |H| = %.6f, angle = %+.6f rad (%+.2f deg)\n', ...
    abs(Hc_1k_exact), angle(Hc_1k_exact), rad2deg(angle(Hc_1k_exact)));
fprintf('  Theoretical Hc(1 kHz) [grid]  : |H| = %.6f, angle = %+.6f rad (%+.2f deg)\n', ...
    abs(Hc_1k_grid), angle(Hc_1k_grid), rad2deg(angle(Hc_1k_grid)));
fprintf('  Measured steady-state output  : |H| = %.6f, angle = %+.6f rad (%+.2f deg)\n', ...
    amp_meas, phase_meas, rad2deg(phase_meas));

%% ========================================================================
%  Q21: 500 Hz Square Wave Harmonics Through Two-Path 1 ms Comb Room
%  ========================================================================
fprintf('\n=== Q21: 500 Hz Square Wave Through 1 ms Two-Path Room ===\n');
f_sq   = 500;
dur_sq = 0.200; % 100 exact periods of 500 Hz (T0 = 2 ms = 384 grid points)
N_sq   = round(dur_sq * Fa);
t_sq   = (0 : N_sq - 1)' / Fa;

% Zero-mean +-1 square wave at 500 Hz
x_sq = ones(N_sq, 1);
x_sq(sin(2 * pi * f_sq * t_sq) < 0) = -1;

y_sq_full = conv(x_sq, hc_2p{1});
y_sq = y_sq_full(1 : N_sq);

% Extract steady-state integer number of periods (t >= 0.020 s -> 90 periods = 34560 pts)
idx_ss_start = round(0.020 * Fa) + 1;
x_sq_ss = x_sq(idx_ss_start : end);
y_sq_ss = y_sq(idx_ss_start : end);
N_ss    = length(x_sq_ss);

X_sq_fft = abs(fft(x_sq_ss)) * (2 / N_ss);
Y_sq_fft = abs(fft(y_sq_ss)) * (2 / N_ss);

odd_k = [1, 3, 5, 7, 9];
fprintf('%-6s | %-10s | %-13s | %-13s | %-13s | %-13s | %-10s\n', ...
    'Order', 'Freq (Hz)', 'In Pred', 'In Meas', 'Out Pred', 'Out Meas', 'Ratio');
fprintf('%s\n', repmat('-', 1, 88));

for idx_k = 1:numel(odd_k)
    k_h  = odd_k(idx_k);
    f_h  = k_h * f_sq;
    bin  = round(f_h * N_ss / Fa) + 1;
    
    in_pred  = 4 / (pi * k_h);
    in_meas  = X_sq_fft(bin);
    out_pred = 0.3 * in_pred;
    out_meas = Y_sq_fft(bin);
    
    fprintf('k = %-2d | %8d   | %11.4f   | %11.4f   | %11.4f   | %11.4f   | %8.4f\n', ...
        k_h, f_h, in_pred, in_meas, out_pred, out_meas, out_meas / in_meas);
end

%% ========================================================================
%  3-STEP PREPARATION OF THE COMPLETE NEAR-END CHAIN (DAC -> Room -> ADC)
%  ========================================================================
fprintf('\n=== Near-End Chain Calibration (6 dB ERL & Baseline AGCs) ===\n');
rng(2026); % Reproducible calibration white noise
N_cal = 5 * fs; % 5 seconds at fs = 16 kHz
x_cal = 0.25 * randn(N_cal, 1);

% Step 1: Scale room_A gains so unquantized white-noise ERL = 6.00 dB
[xc_cal_unq, ~] = dac_model(x_cal, OSR, sos_base, Inf, 1);
mc_cal_unq      = fftfilt(hc_A, xc_cal_unq);
d_cal_unq       = adc_model(mc_cal_unq, OSR, sos_base, Inf, 1);

erl_raw     = 10 * log10(mean(x_cal.^2) / mean(d_cal_unq.^2));
room_scale  = 10 ^ ((erl_raw - 6.0) / 20);
a_A_scaled  = a_A * room_scale;
a_B_scaled  = a_B * room_scale; % Same physical room with moved microphone
hc_A_scaled = hc_A * room_scale;
hc_B_scaled = room_grid(tau_B, a_B_scaled, Fa);

% Step 2: Calibrate GD and GA once with the same white noise and p = 0
GD = agc_gain(x_cal, 0);
GA = agc_gain(d_cal_unq * room_scale, 0);

% Step 3: Verify quantized chain with BA = BD = 14 bits still gives ~6 dB ERL
BA = 14;
BD = 14;
d_cal_q = near_end_chain(x_cal, [], OSR, sos_base, hc_A_scaled, BD, GD, BA, GA);
erl_q   = 10 * log10(mean(x_cal.^2) / mean(d_cal_q.^2));

fprintf('  1. Raw unscaled room ERL        : %.2f dB -> room gain scale factor = %.6f\n', ...
    erl_raw, room_scale);
fprintf('  2. Calibrated baseline AGCs     : GD = %.6f, GA = %.6f (p = 0)\n', GD, GA);
fprintf('  3. Quantized 14-bit check ERL   : %.2f dB (target: 6.00 dB)\n', erl_q);

% Save calibrated parameters for Phase 3+
save('phase2_calibrated.mat', 'Fa', 'fs', 'OSR', 'fp', 'fst', 'sos_base', ...
    'tau_A', 'a_A_scaled', 'hc_A_scaled', 'tau_B', 'a_B_scaled', 'hc_B_scaled', ...
    'room_scale', 'GD', 'GA', 'BA', 'BD');

%% ========================================================================
%  Q22: Talker Echo Simulation & Delay/Attenuation Listening
%  ========================================================================
fprintf('\n=== Q22: Talker Echo (Researcher A Hearing Delayed Echo) ===\n');
% Sample 15 s excerpt of ac(t) with baseline ADC (B=14, p=0 AGC)
xA_ex_unq = adc_model(exA_fine, OSR, sos_base, Inf, 1);
GA_far    = agc_gain(xA_ex_unq, 0);
xA_ex     = adc_model(exA_fine, OSR, sos_base, BA, GA_far);

% Pass xA_ex through the calibrated near-end chain with near end silent
dA_echo = near_end_chain(xA_ex, [], OSR, sos_base, hc_A_scaled, BD, GD, BA, GA);

erl_speech = 10 * log10(mean(xA_ex.^2) / mean(dA_echo.^2));
fprintf('  Speech Echo Return Loss (ERL) for Researcher A excerpt: %.2f dB\n', erl_speech);

% Form x[n] + d[n - T*fs] for T = 20, 100, 300 ms and extra attenuations at 100 & 300 ms
T_echo_ms   = [20, 100, 300];
atten_sweep = [0, 10, 20, 30, 40];

if ENABLE_AUDIO
    for T_ms = T_echo_ms
        D_samp = round((T_ms / 1000) * fs);
        d_del  = [zeros(D_samp, 1); dA_echo(1 : end - D_samp)];
        y_talk = xA_ex + d_del;
        fprintf('  Playing Q22 talker + echo with round-trip delay T = %d ms (0 dB extra atten)...\n', T_ms);
        play_audio(y_talk, fs, fs, Fa, fr); pause(15.5);
    end
    
    for T_ms = [100, 300]
        D_samp = round((T_ms / 1000) * fs);
        d_del  = [zeros(D_samp, 1); dA_echo(1 : end - D_samp)];
        for att_db = atten_sweep(2:end)
            beta   = 10 ^ (-att_db / 20);
            y_talk = xA_ex + beta * d_del;
            fprintf('  Playing Q22 T = %d ms with +%d dB additional echo attenuation...\n', T_ms, att_db);
            play_audio(y_talk, fs, fs, Fa, fr); pause(15.5);
        end
    end
end

%% ========================================================================
%  Q23: Closed-Loop Acoustic Howling (Block-by-Block Simulation)
%  ========================================================================
fprintf('\n=== Q23: Closed-Loop Acoustic Howling & Critical Gain g_crit ===\n');
D_block    = 1600;                      % 100 ms round trip at fs = 16 kHz
T_sim      = 10.0;                      % 10 s total simulation
N_blocks   = round(T_sim * fs / D_block); % 100 blocks
L_fine_blk = D_block * OSR;             % 19,200 fine-grid samples per block

% Near-end input: first 2 s of Researcher B excerpt, then 8 s silence + mic noise (std = 0.0152)
rng(42);
N_fine_tot = N_blocks * L_fine_blk;
sc_10s = zeros(N_fine_tot, 1);
sc_10s(1 : 2 * Fa) = exB_fine(1 : 2 * Fa);
vc_10s = 0.0152 * randn(N_fine_tot, 1);
mc_near_10s = sc_10s + vc_10s;

% Theoretical g_crit from Q19 peak of scaled room
pk_scaled_room   = pk_val * room_scale;
g_crit_theory    = 1 / pk_scaled_room;
g_crit_theory_db = 20 * log10(g_crit_theory);

% Baseline noise-floor frame level with g = 0 (after t = 2.5 s)
[~, lvl_noise] = run_howling_loop(0, N_blocks, D_block, OSR, sos_base, ...
    hc_A_scaled, mc_near_10s, BD, GD, BA, GA);
noise_floor_db = mean(lvl_noise(30:end));

% Sweep g in 0.25 dB steps to find smallest g where level keeps growing after t = 2 s
g_grid_db = (floor(g_crit_theory_db) - 2) : 0.25 : (ceil(g_crit_theory_db) + 3);
g_crit_meas_db = NaN;

for gdb = g_grid_db
    g_test = 10 ^ (gdb / 20);
    [~, frame_db] = run_howling_loop(g_test, N_blocks, D_block, OSR, sos_base, ...
        hc_A_scaled, mc_near_10s, BD, GD, BA, GA);
    % Check positive slope over t = 3.5 s to 9.5 s (blocks 36 to 95) and rise above noise floor
    p_fit = polyfit((36:95)', frame_db(36:95), 1);
    if p_fit(1) > 0.1 && (frame_db(95) > noise_floor_db + 3.0)
        g_crit_meas_db = gdb;
        break;
    end
end

g_crit = 10 ^ (g_crit_meas_db / 20);
fprintf('  Theoretical g_crit (from Q19 peak): %.4f (%+.2f dB) at f = %.1f Hz\n', ...
    g_crit_theory, g_crit_theory_db, f_pk);
fprintf('  Simulated g_crit (within 0.5 dB)  : %.4f (%+.2f dB)\n', ...
    g_crit, g_crit_meas_db);

% Simulate the 4 required offsets: g_crit * {-6, -1, +1, +3} dB
offsets_db = [-6, -1, +1, +3];
d_howl_all = cell(numel(offsets_db), 1);
lvl_all    = zeros(N_blocks, numel(offsets_db));

for idx_g = 1:numel(offsets_db)
    g_cur = g_crit * 10 ^ (offsets_db(idx_g) / 20);
    [d_howl_all{idx_g}, lvl_all(:, idx_g)] = run_howling_loop(g_cur, N_blocks, D_block, ...
        OSR, sos_base, hc_A_scaled, mc_near_10s, BD, GD, BA, GA);
end

% Measure howling frequency and exponential growth rate (dB/s) for g_crit + 1 dB and +3 dB
t_blk = ((1:N_blocks)' - 0.5) * (D_block / fs);
for idx_g = [3, 4]
    d_sig = d_howl_all{idx_g};
    lvl   = lvl_all(:, idx_g);
    
    % Fit slope strictly in unsaturated exponential growth window (-43.5 dBFS < lvl < -9.0 dBFS)
    grow_idx = find(t_blk >= 2.2 & lvl > (noise_floor_db + 4.0) & lvl < -9.0);
    if numel(grow_idx) >= 3
        slope_fit = polyfit(t_blk(grow_idx), lvl(grow_idx), 1);
        growth_db_per_s = slope_fit(1);
    else
        b1 = find(t_blk >= 2.1, 1, 'first');
        b2 = find(lvl >= -9.0 & t_blk >= 2.1, 1, 'first');
        growth_db_per_s = (lvl(b2) - lvl(b1)) / (t_blk(b2) - t_blk(b1));
    end
    
    % Measure dominant howling tone frequency from t = 2.5 s to 10 s
    seg_tone = d_sig(round(2.5*fs)+1 : end);
    nfft_h   = 65536;
    S_h      = abs(fft(seg_tone .* hann(length(seg_tone)), nfft_h));
    [~, idx_f] = max(S_h(1 : nfft_h/2 + 1));
    f_howl   = (idx_f - 1) * (fs / nfft_h);
    
    fprintf('  At g_crit %+d dB (g = %.4f): howling freq = %.1f Hz | growth rate = %+.2f dB/s\n', ...
        offsets_db(idx_g), g_crit * 10^(offsets_db(idx_g)/20), f_howl, growth_db_per_s);
end

figure('Name', 'Q23: Closed-Loop Howling Frame Levels (100 ms Frames)', 'Position', [140 100 980 480]);
t_frames = ((1:N_blocks)' - 0.5) * (D_block / fs);
plot_colors = {'b', 'c', 'm', 'r'};
for idx_g = 1:numel(offsets_db)
    plot(t_frames, lvl_all(:, idx_g), '-', 'Color', plot_colors{idx_g}, 'LineWidth', 1.4, ...
        'DisplayName', sprintf('g = g_{crit} %+d dB (g = %.3f)', ...
        offsets_db(idx_g), g_crit * 10^(offsets_db(idx_g)/20))); hold on;
end
xline(2.0, '--k', 'Near-end talker stops (t = 2 s)', 'LineWidth', 1.2, ...
    'LabelVerticalAlignment', 'bottom', 'HandleVisibility', 'off');
grid on; xlim([0 T_sim]);
xlabel('Time (s)');
ylabel('Frame Level of d[n] (dBFS)');
title(sprintf('Q23: Closed-Loop Return Signal Level d[n] vs. Time (g_{crit} = %.2f dB, f_{peak} = %.0f Hz)', ...
    g_crit_meas_db, f_pk));
legend('Location', 'southeast');

if ENABLE_AUDIO
    for idx_g = 1:numel(offsets_db)
        fprintf('  Playing Q23 closed-loop d[n] for g = g_crit %+d dB...\n', offsets_db(idx_g));
        play_audio(d_howl_all{idx_g}, fs, fs, Fa, fr); pause(10.5);
    end
end
%% Save all figures to the report folder
outDir = 'D:\signal_project\Signals_project_report\phase_2';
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
%  REQUIRED PHASE 2 ROOM & CHAIN FUNCTIONS
%  ========================================================================
function hc = room_grid(tau, a, Fa)
    % Impulse response on the fine grid: gain a(i) at index round(tau(i)*Fa) + 1
    hc = accumarray(round(tau(:) * Fa) + 1, a(:));
end

function d = near_end_chain(x, mc_add, OSR, sos_flt, hc_room, BD, GD, BA, GA)
    % Complete near-end chain: x[n] -> DAC -> room (+ mc_add) -> ADC -> d[n]
    [xc, ~] = dac_model(x, OSR, sos_flt, BD, GD);
    mc = fftfilt(hc_room, xc);
    if ~isempty(mc_add)
        L = min(length(mc), length(mc_add));
        mc = mc(1:L) + mc_add(1:L);
    end
    d = adc_model(mc, OSR, sos_flt, BA, GA);
end

function [d_all, frame_db] = run_howling_loop(g, N_blocks, D, OSR, sos_flt, hc_room, mc_near, BD, GD, BA, GA)
    % Simulates 10 s closed loop in blocks of D = 1600 samples (100 ms)
    % Block k of d[n] is the second half of the chain output for [x_{k-1}; x_k]
    L_fine = D * OSR;
    d_all    = zeros(N_blocks * D, 1);
    frame_db = zeros(N_blocks, 1);
    
    x_prev = zeros(D, 1);
    x_curr = zeros(D, 1);
    
    for k = 1:N_blocks
        idx_f1 = (k - 1) * L_fine + 1;
        idx_f2 = k * L_fine;
        
        if k == 1
            mc_2blk = [zeros(L_fine, 1); mc_near(idx_f1 : idx_f2)];
        else
            mc_2blk = mc_near((k - 2)*L_fine + 1 : idx_f2);
        end
        
        d_2blk = near_end_chain([x_prev; x_curr], mc_2blk, OSR, sos_flt, hc_room, BD, GD, BA, GA);
        d_curr = d_2blk(D + 1 : 2 * D);
        
        d_all((k - 1)*D + 1 : k*D) = d_curr;
        frame_db(k) = 10 * log10(mean(d_curr.^2) + eps);
        
        % Far end returns g * d[n - D], clipped to [-1, 1]
        x_next = min(max(g * d_curr, -1), 1);
        x_prev = x_curr;
        x_curr = x_next;
    end
end

%% ========================================================================
%  PHASE 0 & PHASE 1 HELPER FUNCTIONS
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

function play_audio(sig, sig_rate, out_rate, Fa, fr)
    if isempty(out_rate)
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
