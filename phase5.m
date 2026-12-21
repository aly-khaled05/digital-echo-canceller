%% Phase 5: Echo Cancellation (Q38 - Q43)
% Digital Echo Canceller for a Hands-Free Sound System
% Requires: phase3_calibrated.mat, phase4_results.mat, and functions/ folder
%           (ls_channel, dac_model, adc_model, room_grid)
%
% Conversation (18 s, fs = 16 kHz):
%    0 -  2 s  training burst 1 (white noise, rms 0.25)   room A
%    2 -  7 s  far-end speech only                        room A
%    7 - 10 s  double talk                                room A
%   10 - 13 s  double talk, microphone moved              room B
%   13 - 15 s  training burst 2 (white noise)             room B
%   15 - 18 s  far-end speech only                        room B
clear; close all; clc;
addpath('functions');

load('phase3_calibrated.mat');                    % Fa, fs, h_A, h_B, hc_A_scaled, hc_B_scaled, sigma_v, P_base
load('phase4_results.mat', 'xA_16k', 'exB_fine');
N     = 1024;                                     % canceller length (64 ms)
OSR   = P_base.OSR;

%% ========================================================================
%  Build the 18 s conversation
%  ========================================================================
T    = 18;  Ns = T * fs;
t    = (0:Ns-1)' / fs;
seg_t    = [0 2; 2 7; 7 10; 10 13; 13 15; 15 18];
seg_name = {'0-2 s   training burst 1 (room A)', ...
            '2-7 s   far-end only (room A)', ...
            '7-10 s  double talk (room A)', ...
            '10-13 s double talk (room B)', ...
            '13-15 s training burst 2 (room B)', ...
            '15-18 s far-end only (room B)'};
seg_idx = cell(6, 1);
for k = 1:6
    seg_idx{k} = (seg_t(k,1)*fs + 1 : seg_t(k,2)*fs)';
end

% Far-end signal x[n] (digital, rate fs)
rng(51);
x_dig = zeros(Ns, 1);
x_dig(1 : 2*fs)             = 0.25 * randn(2*fs, 1);          % burst 1
x_dig(13*fs+1 : 15*fs)      = 0.25 * randn(2*fs, 1);          % burst 2
fe = xA_16k(1 : 14*fs);                                       % 14 s of far-end speech
x_dig(2*fs+1  : 13*fs)      = fe(1 : 11*fs);                  % 2-13 s
x_dig(15*fs+1 : 18*fs)      = fe(11*fs+1 : 14*fs);            % 15-18 s

% Near-end speech on the fine grid: the most active 6 s of the excerpt, played 7-13 s
L6 = 6 * Fa;  best_eng = -1;  best_idx = 1;
for s_idx = 1 : round(0.5*Fa) : (length(exB_fine) - L6 + 1)
    eng = sum(exB_fine(s_idx : s_idx + L6 - 1).^2);
    if eng > best_eng, best_eng = eng; best_idx = s_idx; end
end
sc_total = zeros(Ns * OSR, 1);
sc_total(7*Fa+1 : 13*Fa) = exB_fine(best_idx : best_idx + L6 - 1);

% Run the complete chain for both rooms; room B takes over at t = 10 s
n_sw = 10 * fs;
rng(52);  [d_A, xq] = sound_system_p5(x_dig, hc_A_scaled, sc_total, sigma_v, P_base);
rng(53);  d_B       = sound_system_p5(x_dig, hc_B_scaled, sc_total, sigma_v, P_base);
d = [d_A(1:n_sw); d_B(n_sw+1:end)];

% True echo y[n] at the ADC output (simulation only): LTI channel of the current room
y_A = filter(h_A, 1, xq);
y_B = filter(h_B, 1, xq);
y   = [y_A(1:n_sw); y_B(n_sw+1:end)];

% Clipping check at the near-end ADC
q_ba   = 2 / 2^P_base.BA;
n_clip = sum(d * P_base.GA >= 1 - q_ba - 1e-9 | d * P_base.GA <= -1 + 1e-9);
fprintf('ADC samples at full scale in the conversation: %d of %d\n', n_clip, Ns);

% Noise power at the ADC output (for the noise-limited ERLE ceiling)
rng(54);
v_only = sound_system_p5(zeros(2*fs, 1), hc_A_scaled, [], sigma_v, P_base);
Pv_adc = mean(v_only.^2);

%% ========================================================================
%  Q38: Canceller trained on burst 1 only; ERLE and true echo attenuation per segment
%  ========================================================================
fprintf('\n=== Q38: Canceller (burst 1 only) ===\n');
h_hat = ls_channel(xq(seg_idx{1}), d(seg_idx{1}), N, 0);     % no history before t = 0: zero padding is exact
fprintf('  Misalignment vs room A: %.2f dB\n', calc_misalignment(h_A, h_hat));

yhat = filter(h_hat, 1, xq);          % predicted echo (reference = quantised DAC input)
e    = d - yhat;                      % canceller output
yres = y - yhat;                      % residual echo (simulation only)

fprintf('%-34s | %9s | %9s | %9s | %9s | %12s\n', 'Segment', 'ERLE (dB)', 'ERLE act.', 'Aecho(dB)', 'Aecho act.', 'noise ceil.');
fprintf('%s\n', repmat('-', 1, 98));
for k = 1:6
    [er, ae, era, aea] = seg_stats(xq, d, e, y, yres, seg_idx{k}, fs);
    ceil_dB = 10 * log10((mean(y(seg_idx{k}).^2) + Pv_adc) / Pv_adc);
    fprintf('%-34s | %9.2f | %9.2f | %9.2f | %9.2f | %9.2f dB\n', seg_name{k}, er, era, ae, aea, ceil_dB);
end
fprintf(['  ERLE = 10log10(Pd/Pe) uses d, which contains noise (and the near-end voice in double talk);\n' ...
         '  Aecho = 10log10(Py/P(y-yhat)) uses the true echo only. "act." = active 20 ms frames within each segment.\n' ...
         '  noise ceil. = 10log10((Py+Pv)/Pv): ERLE cannot exceed it, noise is not echo.\n']);

% Figure: x[n], d[n], e[n]
figure('Name', 'Q38: x, d, e', 'Position', [60 60 1000 700]);
subplot(3,1,1); plot(t, x_dig, 'b'); grid on; ylabel('x[n]'); title('Q38: far-end signal x[n], microphone signal d[n], canceller output e[n]');
for tb = [2 7 10 13 15], xline(tb, 'k:'); end
subplot(3,1,2); plot(t, d, 'r'); grid on; ylabel('d[n]');
for tb = [2 7 10 13 15], xline(tb, 'k:'); end
subplot(3,1,3); plot(t, e, 'Color', [0 0.5 0]); grid on; ylabel('e[n]'); xlabel('Time (s)');
for tb = [2 7 10 13 15], xline(tb, 'k:'); end

% Helper for 100 ms frame levels in dB (used in Q40 figure)
Lf = fs / 10;  nF = Ns / Lf;  tF = ((0:nF-1)' + 0.5) * 0.1;
lev = @(z) 10*log10(mean(reshape(z, Lf, nF), 1)' + 1e-12);

%% ========================================================================
%  Q39: Double talk (7-10 s): residual echo vs near-end voice
%  ========================================================================
fprintf('\n=== Q39: Double talk, room A (7-10 s) ===\n');
s_adc  = adc_model(sc_total, OSR, P_base.aa, Inf, 1);     % near-end voice at the ADC output
idx_dt = seg_idx{3};
P_s    = mean(s_adc(idx_dt).^2);
P_echo = mean(y(idx_dt).^2);
P_res  = mean(yres(idx_dt).^2);
fprintf('  Near-end voice / echo before cancelling      : %6.2f dB\n', 10*log10(P_s / P_echo));
fprintf('  Near-end voice / residual echo after e[n]    : %6.2f dB\n', 10*log10(P_s / P_res));
fprintf('  Near-end voice / (all else in d), before     : %6.2f dB\n', 10*log10(P_s / mean((d(idx_dt) - s_adc(idx_dt)).^2)));
fprintf('  Near-end voice / (all else in e), after      : %6.2f dB\n', 10*log10(P_s / mean((e(idx_dt) - s_adc(idx_dt)).^2)));
cc = corrcoef(s_adc(idx_dt), e(idx_dt));
fprintf('  Correlation between near-end voice and e[n]  : %.4f\n', cc(1,2));
fprintf('  ERLE in double talk (d contains the voice)   : %.2f dB (only far-end single talk is meaningful)\n', ...
    10*log10(mean(d(idx_dt).^2) / mean(e(idx_dt).^2)));

% Figure: 50 ms zoom of the near-end voice and e[n]
[~, i_pk] = max(abs(s_adc(idx_dt)));
i0 = min(idx_dt(1) + max(i_pk - 400, 0), idx_dt(end) - 799);  iz = (i0 : i0 + 799)';   % keep zoom inside 7-10 s
figure('Name', 'Q39: near-end voice in e[n]', 'Position', [100 100 900 420]);
plot(t(iz)*1000, s_adc(iz), 'b', 'LineWidth', 1.2); hold on;
plot(t(iz)*1000, e(iz), 'r');
plot(t(iz)*1000, yres(iz), 'Color', [0 0.6 0]);
grid on; xlabel('Time (ms)'); ylabel('Amplitude');
legend('near-end voice s (at ADC)', 'canceller output e[n]', 'residual echo y - yhat', 'Location', 'best');
title('Q39: the near-end voice passes through the canceller unchanged');

%% ========================================================================
%  Q40: Room change (t = 10 s): stale estimate, then retraining on burst 2
%  ========================================================================
fprintf('\n=== Q40: Room change and retraining ===\n');
mis_stale = calc_misalignment(h_B, h_hat);
fprintf('  Stale h_hat (room A) against room B: misalignment = %.2f dB -> Aecho(white x) = %.2f dB\n', ...
    mis_stale, -mis_stale);
fprintf('  ||h_A||^2 = %.4f, ||h_B||^2 = %.4f, <h_A,h_B>/(||h_A|| ||h_B||) = %.4f\n', ...
    sum(h_A.^2), sum(h_B.^2), (h_A' * h_B) / (norm(h_A) * norm(h_B)));
for k = 4:6
    [er, ae, era, aea] = seg_stats(xq, d, e, y, yres, seg_idx{k}, fs);
    fprintf('  Stale     %-32s : ERLE %7.2f dB (act. %7.2f) | Aecho %7.2f dB (act. %7.2f)\n', seg_name{k}, er, era, ae, aea);
end

% Retrain on burst 2 (13-15 s) using true past of x (no zero padding) and 20 ms guard
% to let the near-end voice stopping at 13 s clear the ADC anti-aliasing filter.
i0b = seg_idx{5}(1) + round(0.02 * fs);  i1b = seg_idx{5}(end);
h_hat2 = ls_channel_hist(xq, d, i0b, i1b, N, 0);
fprintf('  Retrained h_hat2: misalignment vs room B = %.2f dB\n', calc_misalignment(h_B, h_hat2));
yhat2 = filter(h_hat2, 1, xq);
yres2 = y - yhat2;
e2    = d - yhat2;
for k = [5 6]
    [er, ae, era, aea] = seg_stats(xq, d, e2, y, yres2, seg_idx{k}, fs);
    fprintf('  Retrained %-32s : ERLE %7.2f dB (act. %7.2f) | Aecho %7.2f dB (act. %7.2f)\n', seg_name{k}, er, era, ae, aea);
end

% Level figure (100 ms frames): d, e (stale), e (retrained from 15 s), true echo
n15 = 15 * fs;
e_ret = [e(1:n15); e2(n15+1:end)];
figure('Name', 'Q38/Q40: levels', 'Position', [60 60 1000 480]);
plot(tF, lev(d.^2),     'r',  'LineWidth', 1.1); hold on;
plot(tF, lev(y.^2),     'Color', [0.5 0.5 0.5], 'LineWidth', 1.0);
plot(tF, lev(e.^2),     'b',  'LineWidth', 1.1);
plot(tF, lev(e_ret.^2), 'Color', [0 0.6 0], 'LineWidth', 1.1);
grid on; xlabel('Time (s)'); ylabel('Level (dB, 100 ms frames)');
for tb = [2 7 10 13 15], xline(tb, 'k:'); end
legend('d[n]', 'true echo y[n]', 'e[n], canceller from burst 1', 'e[n], retrained on burst 2 (from 15 s)', 'Location', 'best');
title('Q38 / Q40: levels of d, echo and canceller output');

%% ========================================================================
%  Q41: Long reverberation (T60 = 300 ms): ERLE vs canceller length N
%  ========================================================================
fprintf('\n=== Q41: T60 = 300 ms, ERLE vs N ===\n');
T60_C = 0.30;
rng(41);
[tau_C, a_C] = make_room(0.5, T60_C, 0.40, 5000);
hcC_raw = room_grid(tau_C, a_C, Fa);

% Equivalent discrete channel (digital impulse, no noise, no quantisers) and ERL = 6 dB scaling
P_lin = P_base;  P_lin.BA = Inf;  P_lin.BD = Inf;  P_lin.GA = 1;  P_lin.GD = 1;
imp   = [1; zeros(8191, 1)];
h_raw = sound_system_p5(imp, hcC_raw, [], 0, P_lin);
scC   = 10^(-6/20) / norm(h_raw);
hcC   = scC * hcC_raw;
h_C   = scC * h_raw;

N_list = [128 256 512 1024 2048];
M41    = round(1.5 * fs);                         % 1.5 s of training
rng(410);  x_tr41 = 0.25 * randn(M41, 1);
x_te41 = 0.25 * randn(2*fs, 1);
[d_tr41, xq_tr41] = sound_system_p5(x_tr41, hcC, [], 0, P_lin);   % no noise
[d_te41, xq_te41] = sound_system_p5(x_te41, hcC, [], 0, P_lin);

ERLE41       = zeros(size(N_list));
ERLE41_trunc = zeros(size(N_list));
for k = 1:numel(N_list)
    Nk = N_list(k);
    hk = ls_channel(xq_tr41, d_tr41, Nk, 0);
    ek = d_te41 - filter(hk, 1, xq_te41);
    ERLE41(k)       = 10 * log10(mean(d_te41.^2) / mean(ek.^2));
    ERLE41_trunc(k) = 10 * log10(sum(h_C.^2) / sum(h_C(Nk+1:end).^2));
end

% Closed form: energy of the late tail beyond time N/fs falls as 10^(-6 (t - t_l)/T60)
E_early = sum(a_C(1:4).^2);   E_late = sum(a_C(5:end).^2);
t_l     = 0.5/343 + 0.010;                         % start of the late tail
ERLE41_exp = 10*log10(1 + E_early/E_late) + 60 * (N_list/fs - t_l) / T60_C;
ERLE41_exp(N_list/fs < t_l) = NaN;

fprintf('%8s | %10s | %17s | %17s\n', 'N', 'ERLE meas.', 'truncation model', 'exponential model');
for k = 1:numel(N_list)
    fprintf('%8d | %7.2f dB | %14.2f dB | %14.2f dB\n', N_list(k), ERLE41(k), ERLE41_trunc(k), ERLE41_exp(k));
end
pf = polyfit(N_list(2:end)/fs, ERLE41(2:end), 1);
fprintf('  Measured slope (N >= 256): %.1f dB per second of covered echo; theory 60/T60 = %.1f dB/s\n', pf(1), 60/T60_C);
fprintf('  (%.4f dB per tap; 60 dB are gained every T60 = %.0f ms = %d taps)\n', pf(1)/fs, 1000*T60_C, round(T60_C*fs));

figure('Name', 'Q41: ERLE vs N', 'Position', [100 100 850 450]);
plot(N_list, ERLE41, 'bo-', 'LineWidth', 1.4, 'MarkerSize', 6); hold on;
plot(N_list, ERLE41_trunc, 'r--', 'LineWidth', 1.3);
plot(N_list, ERLE41_exp, 'k:', 'LineWidth', 1.5);
grid on; xlabel('Canceller length N (taps)'); ylabel('ERLE on new white noise (dB)');
legend('Measured', 'Truncation model 10log_{10}(\Sigma h^2 / \Sigma_{k\geq N} h^2)', ...
       '10log_{10}(1+E_{early}/E_{late}) + 60 (N/f_s - t_l)/T_{60}', 'Location', 'northwest');
title('Q41: ERLE against canceller length, T_{60} = 300 ms');

%% ========================================================================
%  Q42: ERLE vs ADC resolution BA = 4 ... 16
%  ========================================================================
fprintf('\n=== Q42: ERLE vs ADC resolution ===\n');
BA_list = 4:16;
M42 = 2 * fs;
rng(420);
x_tr42 = 0.25 * randn(M42, 1);
x_te42 = 0.25 * randn(M42, 1);

P_noq = P_base;  P_noq.BA = Inf;
Py42  = mean(sound_system_p5(x_tr42, hc_A_scaled, [], 0, P_noq).^2);       % echo power at the ADC
rng(421);
Pv42  = mean(sound_system_p5(zeros(M42, 1), hc_A_scaled, [], sigma_v, P_noq).^2);   % microphone noise power

sv_opts = [sigma_v, 0];
ERLE42  = zeros(2, numel(BA_list));
ERLE42p = zeros(2, numel(BA_list));
for io = 1:2
    for k = 1:numel(BA_list)
        Pk = P_base;  Pk.BA = BA_list(k);
        rng(422);  [d_tr, xq_tr] = sound_system_p5(x_tr42, hc_A_scaled, [], sv_opts(io), Pk);
        rng(423);  [d_te, xq_te] = sound_system_p5(x_te42, hc_A_scaled, [], sv_opts(io), Pk);
        hk = ls_channel(xq_tr, d_tr, N, 0);
        ek = d_te - filter(hk, 1, xq_te);
        ERLE42(io, k) = 10 * log10(mean(d_te.^2) / mean(ek.^2));
        % prediction: noise = quantisation (+ microphone), plus estimation error N/(M-N-1)
        Pq = (2 / 2^BA_list(k) / P_base.GA)^2 / 12;
        Pn = Pq + (io == 1) * Pv42;
        ERLE42p(io, k) = 10 * log10((Py42 + Pn) / (Pn * (1 + N/(M42 - N - 1))));
    end
end
fprintf('%4s | %-22s | %-22s\n', 'BA', 'with mic noise (meas/pred)', 'no mic noise (meas/pred)');
for k = 1:numel(BA_list)
    fprintf('%4d | %9.2f / %9.2f dB | %9.2f / %9.2f dB\n', BA_list(k), ERLE42(1,k), ERLE42p(1,k), ERLE42(2,k), ERLE42p(2,k));
end
i14 = find(BA_list == P_base.BA);
fprintf('  Baseline BA = %d: ERLE %.2f dB (with noise) vs %.2f dB at BA = 16 -> loss %.2f dB\n', ...
    P_base.BA, ERLE42(1,i14), ERLE42(1,end), ERLE42(1,end) - ERLE42(1,i14));
fprintf('  Echo-to-mic-noise ratio of the baseline: %.2f dB (the ceiling when quantisation is negligible)\n', ...
    10*log10(Py42 / Pv42));

figure('Name', 'Q42: ERLE vs BA', 'Position', [100 100 850 450]);
plot(BA_list, ERLE42(1,:), 'bo-', 'LineWidth', 1.4); hold on;
plot(BA_list, ERLE42p(1,:), 'b--', 'LineWidth', 1.2);
plot(BA_list, ERLE42(2,:), 'rs-', 'LineWidth', 1.4);
plot(BA_list, ERLE42p(2,:), 'r--', 'LineWidth', 1.2);
xline(P_base.BA, 'k:');
grid on; xlabel('ADC resolution B_A (bits)'); ylabel('ERLE on new white noise (dB)');
legend('measured, with mic noise (ENR 30 dB)', 'predicted, with mic noise', 'measured, no mic noise', 'predicted, no mic noise', 'Location', 'northwest');
title('Q42: ERLE against ADC resolution');

%% ========================================================================
%  Q43: Distorting loudspeaker tanh(beta*u)/beta after the DAC
%  ========================================================================
fprintf('\n=== Q43: Loudspeaker distortion ===\n');
sv_opts   = [sigma_v, 0];           % standalone: with and without mic noise
beta_list = [0 1 3];                % beta = 0: linear reference
lvl_list  = [1 0.1];                % signal level (1 = baseline, 0.1 = one tenth)
M43 = 2 * fs;
rng(430);
xtr_base = 0.25 * randn(M43, 1);
xte_base = 0.25 * randn(M43, 1);

ERLE43 = zeros(2, numel(lvl_list), numel(beta_list));    % (noise option, level, beta)
CEIL43 = zeros(numel(lvl_list), numel(beta_list));       % Bussgang ceiling (no noise)
for il = 1:numel(lvl_list)
    for ib = 1:numel(beta_list)
        b = beta_list(ib);
        if b == 0, nl = @(u) u; else, nl = @(u) tanh(b * u) / b; end
        for io = 1:2
            rng(431);  [d_tr, xq_tr] = sound_system_p5(lvl_list(il) * xtr_base, hc_A_scaled, [], sv_opts(io), P_base, nl);
            rng(432);  [d_te, xq_te] = sound_system_p5(lvl_list(il) * xte_base, hc_A_scaled, [], sv_opts(io), P_base, nl);
            hk = ls_channel(xq_tr, d_tr, N, 0);
            ek = d_te - filter(hk, 1, xq_te);
            ERLE43(io, il, ib) = 10 * log10(mean(d_te.^2) / mean(ek.^2));
        end
        % Bussgang ceiling: power of the part of g(u) not linearly related to u
        u  = dac_model(lvl_list(il) * xte_base, OSR, P_base.rec, P_base.BD, P_base.GD);
        g  = nl(u);
        kk = (u' * g) / (u' * u);
        CEIL43(il, ib) = 10 * log10(mean(g.^2) / mean((g - kk * u).^2 + eps));
    end
end
for io = 1:2
    if io == 1, fprintf('  With microphone noise sigma_v (unchanged at the lower level):\n');
    else,       fprintf('  Without microphone noise:\n'); end
    fprintf('     level | beta = 0 | beta = 1 | beta = 3\n');
    for il = 1:numel(lvl_list)
        fprintf('     %5.1f | %6.2f dB | %6.2f dB | %6.2f dB\n', lvl_list(il), squeeze(ERLE43(io, il, :)));
    end
end
fprintf('  Distortion ceiling (memoryless estimate, loudspeaker input only):\n');
for il = 1:numel(lvl_list)
    fprintf('     level %4.1f : beta = 1 -> %6.2f dB | beta = 3 -> %6.2f dB\n', lvl_list(il), CEIL43(il, 2), CEIL43(il, 3));
end

figure('Name', 'Q43: ERLE vs distortion', 'Position', [100 100 950 420]);
subplot(1,2,1);
bar(squeeze(ERLE43(1, :, :))); grid on;
set(gca, 'XTickLabel', {'level 1', 'level 0.1'});
ylabel('ERLE (dB)'); legend('\beta = 0 (linear)', '\beta = 1', '\beta = 3', 'Location', 'best');
title('With microphone noise');
subplot(1,2,2);
bar(squeeze(ERLE43(2, :, :))); grid on;
set(gca, 'XTickLabel', {'level 1', 'level 0.1'});
ylabel('ERLE (dB)'); legend('\beta = 0 (linear)', '\beta = 1', '\beta = 3', 'Location', 'best');
title('Without microphone noise');

%% ========================================================================
%  Audio deliverables and results
%  ========================================================================
sc_wav = 0.3 / max(abs([x_dig; d; e; e_ret]));
audiowrite('phase5_farend.wav',                  sc_wav * x_dig, fs);
audiowrite('phase5_microphone.wav',              sc_wav * d,     fs);
audiowrite('phase5_canceller_out.wav',           sc_wav * e,     fs);
audiowrite('phase5_canceller_out_retrained.wav', sc_wav * e_ret, fs);
save('phase5_results.mat', 'x_dig', 'xq', 'd', 'e', 'e_ret', 'y', 'yres', 'yres2', 'h_hat', 'h_hat2', 'seg_t');
fprintf('\nSaved phase5_results.mat and the four WAV files.\n');
%% Save all figures to the report folder
outDir = 'D:\signal_project\Signals_project_report\phase_5';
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
%  LOCAL HELPER FUNCTIONS (Phase 5 only — uses repo's functions/ directly)
%  ========================================================================
function [d, xq] = sound_system_p5(x, hc, sc, sigma_v, P, nl)
    % Calls repo's dac_model and adc_model, also returning quantised xq and optional nonlinearity nl.
    if nargin < 6, nl = []; end
    x = x(:);
    if isinf(P.BD)
        xq = x;
    else
        q  = 2 / (2^P.BD);
        yq = min(max(round(P.GD * x / q) * q, -1), 1 - q);
        xq = yq / P.GD;
    end
    xc = dac_model(x, P.OSR, P.rec, P.BD, P.GD);
    if ~isempty(nl), xc = nl(xc); end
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

function [erle, aecho, erle_a, aecho_a] = seg_stats(xq, d, e, y, yres, idx, fs)
    erle  = 10 * log10(mean(d(idx).^2) / mean(e(idx).^2));
    aecho = 10 * log10(mean(y(idx).^2) / mean(yres(idx).^2));
    local_mask = active_mask(xq(idx), fs);
    ia = idx(local_mask);
    if isempty(ia)
        erle_a = NaN;  aecho_a = NaN;
    else
        erle_a  = 10 * log10(mean(d(ia).^2) / mean(e(ia).^2));
        aecho_a = 10 * log10(mean(y(ia).^2) / mean(yres(ia).^2));
    end
end

function h = ls_channel_hist(x, d, i0, i1, N, lambda)
    % Least squares on rows n = i0..i1 of d = X h using the TRUE past of x (no zero padding).
    assert(i0 >= N, 'ls_channel_hist: need N-1 samples of history before i0');
    X  = toeplitz(x(i0:i1), x(i0:-1:i0-N+1));
    dw = d(i0:i1);
    if lambda > 0
        h = [X; sqrt(lambda) * eye(N)] \ [dw; zeros(N, 1)];
    else
        h = X \ dw;
    end
end

function M_dB = calc_misalignment(h_true, h_hat)
    L  = max(length(h_true), length(h_hat));
    h1 = [h_true(:); zeros(L - length(h_true), 1)];
    h2 = [h_hat(:);  zeros(L - length(h_hat),  1)];
    M_dB = 10 * log10(sum((h1 - h2).^2) / sum(h1.^2));
end

function mask = active_mask(x, fs)
    % True for samples inside 20 ms frames within 30 dB of the loudest frame
    Lf = round(0.02 * fs);
    nF = floor(length(x) / Lf);
    pf = mean(reshape(x(1:nF*Lf).^2, Lf, nF), 1);
    act = pf > 1e-3 * max(pf);
    mask = false(length(x), 1);
    for k = find(act)
        mask((k-1)*Lf + 1 : k*Lf) = true;
    end
end

function [tau, a] = make_room(dist, T60, Tmax, K)
    % Acoustic paths with delays tau (seconds) and gains a
    c = 343; t0 = dist / c;
    tau = t0 + [0 2.4 4.4 7.0] * 1e-3;  a = [1 0.55 -0.40 0.32];
    tl = t0 + 0.010 + (Tmax - t0 - 0.010) * rand(1, K);
    al = 0.18 * randn(1, K) .* exp(-(tl - t0) / (T60 / (3*log(10))));
    tau = [tau tl];  a = [a al];
end
