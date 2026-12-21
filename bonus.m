%% Bonus A and B - The real room (B1 - B5) and extensions (B6 - B9)
% Signal Processing Fall 2026 - Digital Echo Canceller Project
%
% Self-contained: needs only the functions/ folder, ResearcherA.wav and room_A.txt
% (the last two only for the test signal and the simulated laptop). It does NOT
% need phase2_calibrated.mat ... phase6_results.mat.
%
% HOW TO RUN
%   MODE = 'auto'      uses data/bonus_play.wav + data/bonus_rec.wav if they exist,
%                      otherwise runs a SIMULATED laptop (so the script always runs)
%   MODE = 'record'    plays the test signal and records the microphone (real laptop),
%                      saves both files to data/, then analyses them
%   MODE = 'file'      analyses data/bonus_play.wav + data/bonus_rec.wav
%   MODE = 'simulate'  simulated laptop only
%
% BEFORE RECORDING: switch off all audio enhancements (noise suppression, AGC, echo
% cancellation), keep the volume fixed, leave the room quiet, do not touch the laptop.
%
% B6 - B9 (Bonus B) run on simulated channels (room_A.txt, room_B.txt, ResearcherA/B.wav) and, for B9, on the
% aligned recording of B1; they need ResearcherB.wav and room_B.txt as well.
%
% Test signal (Bonus A): 1 s silence, 3 s white noise (peak 0.3), 1 s silence,
% 10 s far-end speech (Researcher A, 60 - 70 s, peak 0.3).
clear; close all; clc;
addpath('functions');
rng(2026);

%% ------------------------------------------------------------------ settings
MODE      = 'auto';
REC_TAG   = '';         % '' = baseline recording; 'loud', 'moved', 'room2', 'repeat' (same volume and place as the baseline) = extra recording for B5 (saved as data/bonus_rec_<tag>.wav)
DRIFT_COMP = true;      % remove clock drift between playback and recording (own windowed-sinc interpolation)
dev_rate  = 16000;      % sound-card rate; must be fs or an integer multiple of fs
N         = 1024;       % canceller length (64 ms)
margin_ms = 5;          % safety margin kept before the direct sound (B1)

fs  = 16e3;  fp = 7.2e3;  fst = fs - fp;
mis_dB = @(ht, hs) 10 * log10(sum((ht - hs) .^ 2) / sum(ht .^ 2));
Fa  = 192e3; OSR = Fa / fs;
D   = 1600;             % round-trip delay of the loop in B4 (100 ms)

data_dir = 'data';
out_dir  = fullfile('outputs', 'bonus');
aud_dir  = fullfile('outputs', 'audio');
if ~exist(out_dir, 'dir'), mkdir(out_dir); end
if ~exist(aud_dir, 'dir'), mkdir(aud_dir); end
play_file = fullfile(data_dir, 'bonus_play.wav');
rec_file  = fullfile(data_dir, 'bonus_rec.wav');

fileA    = locate_file('ResearcherA.wav', data_dir);
fileRoom = locate_file('room_A.txt',      data_dir);

% Phase 5 reference values (simulation, far-end single talk, room A) for B3
ref5.erle_far = 17.53;   % dB, Q38 segment 2-7 s
ref5.ceiling  = 17.46;   % dB, noise ceiling of that segment

% Converter filter (elliptic, project baseline), on the fine grid
[sos_fs, ~] = design_lowpass('ellip', fp, fst, Fa);

%% ------------------------------------------------------------ test signal
if strcmp(MODE, 'file') || (strcmp(MODE, 'auto') && isfile(play_file) && isfile(rec_file))
    src = 'file';
elseif strcmp(MODE, 'record')
    src = 'record';
else
    src = 'simulate';
end

if isfile(play_file) && ~strcmp(src, 'simulate')
    [xplay, fpl] = audioread(play_file);  xplay = xplay(:, 1);          % the signal that was really played
    assert(fpl == fs, 'bonus_play.wav must be at fs = %d Hz', fs);
else
    xplay = build_test_signal(fs, Fa, OSR, sos_fs, fileA);
end
Lx    = numel(xplay) + fs;                  % play 15 s, keep 1 s of tail
xpad  = [xplay; zeros(fs, 1)];
i_noise  = fs + 1 : 4 * fs;                 % white-noise segment
i_speech = 5 * fs + 1 : 15 * fs;            % far-end speech segment

%% ------------------------------------------------------------ acquisition
if ~isempty(REC_TAG), rec_target = fullfile(data_dir, ['bonus_rec_' REC_TAG '.wav']); else, rec_target = rec_file; end
if strcmp(src, 'record')
    record_laptop(xplay, fs, fp, dev_rate, play_file, rec_target);
    if ~isempty(REC_TAG)
        fprintf('Extra recording "%s" saved. Analysing the baseline recording together with all extra recordings (B5).\n', REC_TAG);
        if ~isfile(rec_file), error('Record the baseline first (leave REC_TAG empty).'); end
    end
    src = 'file';
end
switch src
    case 'file'
        [rec_raw, fr_rec] = audioread(rec_file);  rec_raw = rec_raw(:, 1);
        rec = to_fs(rec_raw, fr_rec, fs, fp);
        fprintf('Source: recording %s (%d Hz, %.1f s)\n', rec_file, fr_rec, numel(rec_raw) / fr_rec);
        if max(abs(rec_raw)) > 0.99, warning('The recording clips: lower the volume or the mic gain.'); end
    otherwise
        lap.Db = 1237;  lap.beta = 1.5;  lap.sigma_v = 0.0151;  lap.drift_ppm = 0;
        rec = simulate_laptop(xplay, Fa, OSR, sos_fs, fileRoom, lap, fs);
        fprintf('Source: SIMULATED laptop (bulk delay %d samples = %.1f ms, speaker tanh beta = %.1f, 16-bit converters)\n', ...
            lap.Db, 1e3 * lap.Db / fs, lap.beta);
end

%% ===================================================================== B1
fprintf('\n=== B1: Removing the bulk delay (and the clock drift) ===\n');
al = align_recording(rec, xplay, fs, margin_ms, DRIFT_COMP, Lx);       % 'auto' (true) or 'off' (false)
d_al = al.d_al;  Dtot = al.Dtot;  Dr = al.Dr;  margin = al.margin;  lag_n = al.lag_n;  cc = al.cc;
fprintf('  Delay from cross-correlation with the noise segment: %.2f samples = %.2f ms\n', Dtot, 1e3 * Dtot / fs);
fprintf('  Safety margin kept: %d samples = %.1f ms -> removed %d samples = %.2f ms\n', margin, margin_ms, Dr, 1e3 * Dr / fs);
fprintf('  (If you start the recording first, your own pause before the playback is part of this delay.)\n');
fprintf('  Delay measured in %d windows (3 of noise, up to 5 of speech): %s samples\n', numel(al.dl), num2str(al.dl(:)', '%.1f '));
fprintf('  -> clock drift: %+.1f ppm (line fit through the window delays, residual %.2f samples rms)\n', al.drift_ppm, al.resid);
if al.comp
    fprintf('  Drift of %.1f samples over the call: compensated with a windowed-sinc time warp (own code)\n', al.slip);
elseif DRIFT_COMP
    fprintf('  Drift of %.1f samples over the call is below the 2-sample threshold (inside the estimation error): NOT compensated\n', al.slip);
else
    fprintf('  Drift compensation switched off (DRIFT_COMP = false); estimated slip over the call: %.1f samples\n', al.slip);
end

figure('Name', 'B1_bulk_delay', 'Position', [60 60 1000 600]);
subplot(2, 1, 1);
lagax = (0:numel(cc)-1)' / fs * 1e3;
plot(lagax, cc / max(abs(cc))); grid on; hold on;
plot(lag_n / fs * 1e3 * [1 1], [-1 1], 'r--');
xlabel('Lag of the recording (ms)'); ylabel('Normalised correlation');
title(sprintf('B1: cross-correlation recording x noise; first peak at %.2f ms', 1e3 * lag_n / fs));
subplot(2, 1, 2);
tt = (0:2*fs-1)' / fs;
plot(tt, xpad(1:2*fs), 'Color', [0.6 0.6 0.6]); hold on;
plot(tt, d_al(1:2*fs) / max(abs(d_al(1:2*fs))) * max(abs(xpad(1:2*fs))), 'b');
grid on; xlabel('Time (s)'); ylabel('Amplitude');
legend('x[n] played (noise starts at 1 s)', 'aligned recording (scaled)', 'Location', 'best');
title('After removing the bulk delay the echo starts about the margin after the noise');
savefig_safe(gcf, out_dir, 'B1_bulk_delay');

%% ===================================================================== B2
fprintf('\n=== B2: Channel estimate, direct sound, T60, loudspeaker band (N = %d) ===\n', N);
tr   = 0.5 * fs + 1 : 4.5 * fs;              % noise + 0.5 s lead + 0.5 s tail (x = 0 there)
tic; h = ls_toeplitz(xpad(tr), d_al(tr), N, 0); t_ls = toc;
fprintf('  Least squares on M = %d samples (%.1f s), solved in %.2f s\n', numel(tr), numel(tr) / fs, t_ls);

% cross-check against the project estimator ls_channel (QR on the data matrix), shorter segment
tr2 = 0.9 * fs + 1 : 2.5 * fs;
h_chk      = ls_channel(xpad(tr2), d_al(tr2), N, 0);
h_fast_chk = ls_toeplitz(xpad(tr2), d_al(tr2), N, 0);
fprintf('  Cross-check on %d samples: ||h_ls_channel - h_toeplitz|| / ||h_ls_channel|| = %.1f dB (edge effects of the autocorrelation form)\n', ...
    numel(tr2), 20 * log10(norm(h_chk - h_fast_chk) / norm(h_chk)));

n_dir  = find(abs(h) >= 0.3 * max(abs(h)), 1, 'first');
t_ms   = (0:N-1)' / fs * 1e3;
fprintf('  Direct sound (first tap above 30 %% of the maximum): tap %d at %.2f ms (aligned time)\n', n_dir - 1, t_ms(n_dir));
fprintf('  Total latency play -> direct sound: %.2f ms (bulk %.2f ms + %.2f ms)\n', ...
    1e3 * (Dr + n_dir - 1) / fs, 1e3 * Dr / fs, 1e3 * (n_dir - 1) / fs);
fprintf('  ERL of the estimate: %.2f dB (-20 log10 ||h||)\n', -20 * log10(norm(h)));

[edc_t, edc, T60, fit_idx] = edc_t60(h, fs, n_dir);
fprintf('  T60 from the energy decay curve (fit -5 ... -25 dB, extrapolated): %.0f ms\n', 1e3 * T60);
[flo, fhi, fax, Hdb, Hs] = usable_band(h, fs);
fprintf('  Usable loudspeaker band (smoothed level within 10 dB of its peak): %.0f Hz ... %.0f Hz\n', flo, fhi);

figure('Name', 'B2_channel_estimate', 'Position', [60 60 1000 800]);
subplot(3, 1, 1);
plot(t_ms, h); grid on; hold on;
plot(t_ms(n_dir), h(n_dir), 'ro', 'MarkerFaceColor', 'r');
xlabel('Time (ms), aligned frame'); ylabel('h-hat[n]');
title(sprintf('B2: estimated channel, N = %d; direct sound at %.2f ms (red)', N, t_ms(n_dir)));
subplot(3, 1, 2);
plot(edc_t, edc); grid on; hold on;
pf = polyfit(edc_t(fit_idx) / 1e3, edc(fit_idx), 1);
plot(edc_t(fit_idx), polyval(pf, edc_t(fit_idx) / 1e3), 'r', 'LineWidth', 1.5);
xlabel('Time after the direct sound (ms)'); ylabel('EDC (dB)'); ylim([-50 3]);
legend('energy decay curve', sprintf('fit: T60 = %.0f ms', 1e3 * T60), 'Location', 'northeast');
title('Schroeder backward integral of h-hat^2');
subplot(3, 1, 3);
plot(fax, Hdb, 'Color', [0.7 0.7 0.9]); hold on; plot(fax, Hs, 'b', 'LineWidth', 1.5); grid on;
plot(flo * [1 1], [-60 10], 'r--'); plot(fhi * [1 1], [-60 10], 'r--');
xlabel('Frequency (Hz)'); ylabel('|H(f)| (dB)'); ylim([-60 15]);
legend('|H|', 'smoothed (200 Hz)', 'usable band', 'Location', 'southwest');
title(sprintf('Frequency response; band within 10 dB of the peak: %.0f - %.0f Hz', flo, fhi));
savefig_safe(gcf, out_dir, 'B2_channel_estimate');

%% ===================================================================== B3
fprintf('\n=== B3: Echo cancellation of the speech segment ===\n');
yhat = filter(h, 1, xpad);
e    = d_al - yhat;
st   = erle_stats(xpad, d_al, e, fs, i_speech);
Pn   = mean(d_al(0.1 * fs + 1 : 0.9 * fs) .^ 2);            % ambient noise before the test
ceil_dB = 10 * log10(mean(d_al(i_speech) .^ 2) / Pn);
fprintf('  Speech (5 - 15 s): ERLE all frames %.2f dB, active frames %.2f dB\n', st.erle_all, st.erle_act);
fprintf('  Noise-only ceiling 10log10(Pd/Pnoise) in this segment: %.2f dB\n', ceil_dB);
st_tr = erle_stats(xpad, d_al, e, fs, i_noise);
fprintf('  Gap to the noise ceiling: %.2f dB (a small gap means the canceller is noise-limited, not model-limited)\n', ceil_dB - st.erle_all);
fprintf('  Training noise (1 - 4 s, in-sample): ERLE %.2f dB\n', st_tr.erle_all);
dly_b = model_delay_check(d_al, xpad, h, fs);
fprintf('  Alignment check: delay of the speech windows (5-7, 7-9, ... 13-15 s) against the echo predicted from the noise burst: %s samples\n', num2str(dly_b, '%+.1f '));
if max(abs(dly_b(~isnan(dly_b)))) > 1, fprintf('    -> more than 1 sample: the delay changed during the call, the fixed estimate cannot follow it\n'); else, fprintf('    -> within 1 sample: the alignment of the training burst holds for the whole call\n'); end
fprintf('  Simulation (Phase 5, Q38, far-end only): ERLE %.2f dB with a ceiling of %.2f dB\n', ref5.erle_far, ref5.ceiling);
fprintf('  Difference to the Phase 5 simulation: %+.2f dB (only comparable if the echo-to-noise ratios are comparable; compare the gaps to the ceilings)\n', st.erle_act - ref5.erle_far);
fprintf('  Likely causes of a difference (check each against the plots):\n');
fprintf('    1. loudspeaker/amplifier non-linearity: not modelled by the linear canceller (Q43)\n');
fprintf('    2. clock drift between playback and recording (%+.0f ppm measured above%s)\n', al.drift_ppm, ternary(al.comp, ', compensated', ', not compensated'));
fprintf('    3. echo tail longer than N taps (T60 = %.0f ms against %.0f ms covered)\n', 1e3 * T60, 1e3 * N / fs);
fprintf('    4. microphone / ambient noise ceiling and low-frequency noise\n');
fprintf('    5. a changing room (people, fan, temperature) between training and test\n');
fprintf('    6. device audio processing that is not switched off, and the 16-bit converters\n');

fl = round(0.1 * fs);
figure('Name', 'B3_cancellation', 'Position', [60 60 1000 700]);
subplot(2, 1, 1);
tl = ((0:floor(Lx / fl) - 1)' + 0.5) * 0.1;
plot(tl, frame_db(xpad, fl), 'k'); hold on;
plot(tl, frame_db(d_al, fl), 'b'); plot(tl, frame_db(e, fl), 'r'); grid on;
xlabel('Time (s)'); ylabel('Level (dBFS, 100 ms frames)');
legend('x[n]', 'd[n]', 'e[n]', 'Location', 'best');
title(sprintf('B3: ERLE on speech %.1f dB (active frames)', st.erle_act));
subplot(2, 1, 2);
[fp_, Pd_] = psd_avg(d_al(i_speech), fs, 1024);
[~,   Pe_] = psd_avg(e(i_speech),    fs, 1024);
ws = ones(9, 1) / 9;
plot(fp_, 10 * log10(conv(Pd_, ws, 'same') ./ conv(Pe_, ws, 'same'))); grid on; hold on;
plot(flo * [1 1], [-5 40], 'r--'); plot(fhi * [1 1], [-5 40], 'r--');
xlabel('Frequency (Hz)'); ylabel('ERLE(f) (dB)');
title('ERLE against frequency (speech segment); red: usable band');
savefig_safe(gcf, out_dir, 'B3_cancellation');

%% ===================================================================== B4
fprintf('\n=== B4: Howling frequency, critical gain and guard (simulated loop, never the real one) ===\n');
nf  = 2^16;
Hf  = fft(h, nf);  Hf = Hf(1:nf/2+1);  ff = (0:nf/2)' * fs / nf;
inb = ff >= max(flo, 100) & ff <= min(fhi, fp);
[Hmax, kmax] = max(abs(Hf(inb)));  fb = ff(inb);  f_howl = fb(kmax);
gpred  = 1 / Hmax;
wide = ff >= 100 & ff <= fp;
[Hmax_all, kall] = max(abs(Hf(wide)));  fw = ff(wide);
fprintf('  Highest peak of |H| in the usable band: %.2f dB at %.1f Hz -> g_crit (prediction) = %.4f (%.2f dB)\n', ...
    20 * log10(Hmax), f_howl, gpred, 20 * log10(gpred));
fprintf('  Highest peak of |H| over 100 Hz - fp: %.2f dB at %.1f Hz\n', 20 * log10(Hmax_all), fw(kall));
Pavg = 20 * log10(sqrt(mean(abs(Hf(inb)) .^ 2)));
fprintf('  Peak above the rms level of |H| in the band: %.1f dB\n', 20 * log10(Hmax) - Pavg);

sig_d = sqrt(Pn);                            % measured noise floor of d[n]
T_sim = 30;  nT = T_sim * fs;
u0 = zeros(nT, 1);
sp0 = xpad(5 * fs + 1 : 5.5 * fs);
u0(1 : 0.5 * fs) = 0.5 * sp0 / max(abs(sp0));
s0 = sig_d * randn(nT, 1);

lo = gpred * 10 ^ (-6 / 20);  hi = gpred * 10 ^ (6 / 20);
while loop_unstable(lo, u0, s0, h, D, [], fs) && lo > 1e-3, lo = lo / 2; end
while ~loop_unstable(hi, u0, s0, h, D, [], fs) && hi < 1e3,  hi = hi * 2; end
while 20 * log10(hi / lo) > 0.1
    mid = sqrt(lo * hi);
    if loop_unstable(mid, u0, s0, h, D, [], fs), hi = mid; else, lo = mid; end
end
gcrit = sqrt(lo * hi);
fprintf('  Simulated g_crit (no canceller, no guard, bisection to 0.1 dB): %.4f (%.2f dB); %+.2f dB from the prediction\n', ...
    gcrit, 20 * log10(gcrit), 20 * log10(gcrit / gpred));

% howling run at +3 dB, started from the microphone noise only: frequency and growth rate
g3 = gcrit * 10 ^ (3 / 20);
[~, ~, e3] = run_loop(g3, zeros(nT, 1), s0, h, D, []);
lv3 = frame_db(e3, fl);  t3 = ((0:numel(lv3)-1)' + 0.5) * 0.1;
f_h3 = tone_freq(e3(end - fs + 1 : end), fs);
ig = find(lv3 > 10 * log10(sig_d ^ 2) + 6, 1, 'first');
ie = find(lv3 > -25, 1, 'first');
if ~isempty(ig) && ~isempty(ie) && ie > ig + 3
    p_g = polyfit(t3(ig : ie), lv3(ig : ie), 1);  rate = p_g(1);
else
    rate = NaN;
end
fprintf('  g_crit +3 dB: howling tone %.1f Hz at saturation (strongest peak of |H|: %.1f Hz), growth rate %.1f dB/s (simple prediction %.1f dB/s)\n', ...
    f_h3, f_howl, rate, 3 * fs / D);
fprintf('  (the tone at saturation can be another loop mode than the strongest peak: modes compete once x[n] clips)\n');

% guard: detector + notch reaction (+1.5 dB: a notch-only guard needs many notches for more, see Q51)
g_g = gcrit * 10 ^ (1.5 / 20);
fprintf('  Guard test at g_crit +1.5 dB with the Phase 6 detector (howl_detect) and notch_filter (r = 0.98):\n');
sos_g = [];  notches = [];  t_first = NaN;  f_first = NaN;
for it = 1:10
    [~, ~, e_run] = run_loop(g_g, u0, s0, h, D, sos_g);
    [det_t, det_f] = first_detection(e_run, fs);
    if it == 1, t_first = det_t; f_first = det_f; end
    if isnan(det_t)
        fprintf('    iteration %d: no howl detected\n', it);
        break;
    end
    [bn_, an_] = notch_filter(det_f, 0.98, fs);
    sos_g   = [sos_g; bn_(:)', an_(:)'];
    notches(end + 1) = det_f; %#ok<SAGROW>
    fprintf('    iteration %d: howl detected at t = %.1f s, f0 = %.1f Hz -> notch placed\n', it, det_t, det_f);
end
[~, ~, e_g] = run_loop(g_g, u0, s0, h, D, sos_g);
stable_g = ~is_howling(e_g, s0, fs);
fprintf('  With %d notch(es) [%s] the loop at g_crit +1.5 dB is %s; first detection after %.1f s at %.1f Hz\n', ...
    numel(notches), num2str(round(notches)), ternary(stable_g, 'STABLE', 'still unstable'), t_first, f_first);

% false alarms in a stable loop with continuous speech
g_ok = gcrit * 10 ^ (-3 / 20);
u_sp = xpad(i_speech);  u_sp = u_sp / max(abs(u_sp)) * 0.5;
[~, ~, e_ok] = run_loop(g_ok, u_sp, sig_d * randn(numel(u_sp), 1), h, D, []);
nfa = count_detections(e_ok, fs);
fprintf('  False alarms at g_crit -3 dB with 10 s of speech: %d frames\n', nfa);

figure('Name', 'B4_howling', 'Position', [60 60 1000 700]);
subplot(2, 1, 1);
plot(ff, 20 * log10(abs(Hf))); grid on; hold on;
plot(f_howl, 20 * log10(Hmax), 'ro', 'MarkerFaceColor', 'r');
plot(flo * [1 1], [-60 15], 'r--'); plot(fhi * [1 1], [-60 15], 'r--');
xlabel('Frequency (Hz)'); ylabel('|H(e^{j\omega})| (dB)'); xlim([0 fs / 2]); ylim([-50 15]);
title(sprintf('B4: peak %.1f dB at %.0f Hz -> g_{crit} = %.2f (%.1f dB)', 20 * log10(Hmax), f_howl, gpred, 20 * log10(gpred)));
subplot(2, 1, 2);
hold on;
[~, ~, e_n3] = run_loop(g_g, u0, s0, h, D, []);
[~, ~, e_gd] = run_loop(g_g, u0, s0, h, D, sos_g);
plot(t3, frame_db(e3, fl), 'r'); plot(t3, frame_db(e_n3, fl), 'm'); plot(t3, frame_db(e_gd, fl), 'b');
grid on; xlabel('Time (s)'); ylabel('Level of e[n] (dBFS)');
legend('+3 dB, no guard (from noise)', '+1.5 dB, no guard', sprintf('+1.5 dB with %d notch(es)', numel(notches)), 'Location', 'best');
title('Howling grows from the microphone noise; the guard stops it');
savefig_safe(gcf, out_dir, 'B4_howling');

%% ===================================================================== B5
fprintf('\n=== B5: Model length N = 256 and N = 2048 (and the baseline) ===\n');
Nlist = [256, 1024, 2048];
res5  = zeros(numel(Nlist), 3);
hN    = cell(numel(Nlist), 1);
for k = 1:numel(Nlist)
    hk  = ls_toeplitz(xpad(tr), d_al(tr), Nlist(k), 0);
    ek  = d_al - filter(hk, 1, xpad);
    sk  = erle_stats(xpad, d_al, ek, fs, i_speech);
    stt = erle_stats(xpad, d_al, ek, fs, i_noise);
    res5(k, :) = [sk.erle_act, sk.erle_all, stt.erle_all];
    hN{k} = hk;
end
fprintf('       N | covered (ms) | speech ERLE act. (dB) | speech ERLE all (dB) | training ERLE (dB)\n');
for k = 1:numel(Nlist)
    fprintf('  %6d | %12.1f | %21.2f | %20.2f | %18.2f\n', Nlist(k), 1e3 * Nlist(k) / fs, res5(k, 1), res5(k, 2), res5(k, 3));
end
fprintf('  Measured T60 = %.0f ms: a filter shorter than the tail leaves the tail uncancelled (see Q41).\n', 1e3 * T60);
fprintf('  The usual trade: ERLE rises with N while the estimate gets noisier (Q34, M/N falls) and the cost grows linearly.\n');
fprintf('  (Moving the laptop between training and cancellation needs the real device: repeat B3 after training and report the drop.)\n');

figure('Name', 'B5_model_length', 'Position', [60 60 1000 500]);
subplot(1, 2, 1);
bar(res5(:, 1)); set(gca, 'XTick', 1:numel(Nlist), 'XTickLabel', arrayfun(@num2str, Nlist, 'UniformOutput', false));
grid on; xlabel('N (taps)'); ylabel('ERLE on speech, active frames (dB)'); title('B5: ERLE against model length');
subplot(1, 2, 2);
cols = {'b', 'r', 'k'}; hold on;
for k = 1:numel(Nlist)
    plot((0:Nlist(k)-1)' / fs * 1e3, hN{k}, cols{k});
end
grid on; xlabel('Time (ms)'); ylabel('h-hat[n]');
legend(arrayfun(@(n) sprintf('N = %d', n), Nlist, 'UniformOutput', false), 'Location', 'northeast');
title('Estimates of different length');
savefig_safe(gcf, out_dir, 'B5_model_length');

%% ===================================================================== B5b
fprintf('\n=== B5 (experiments): other conditions, recorded with REC_TAG = loud | moved | room2 | repeat ===\n');
tags = {'loud', 'moved', 'room2', 'repeat'};
rows = {};  chans = {};  ctag = {};
fprintf('  baseline: ERL %.1f dB, ERLE speech %.1f dB (noise ceiling %.1f dB), T60 %.0f ms\n', -20 * log10(norm(h)), st.erle_act, ceil_dB, 1e3 * T60);
for ti = 1:numel(tags)
    ft = fullfile(data_dir, ['bonus_rec_' tags{ti} '.wav']);
    if ~isfile(ft), continue; end
    [rt_raw, fr_t] = audioread(ft);  rt = to_fs(rt_raw(:, 1), fr_t, fs, fp);
    at = align_recording(rt, xplay, fs, margin_ms, DRIFT_COMP, Lx);
    fprintf('  [%s] delay in the windows (samples): %s\n', tags{ti}, num2str(at.dl(:)', '%.1f '));
    fprintf('  [%s] line fit: %+.1f ppm, residual %.2f samples rms, largest deviation %.1f samples%s\n', tags{ti}, at.drift_ppm, at.resid, at.maxdev, ...
        ternary(at.maxdev > 1, '  <- the delay does NOT change linearly (glitches / jumps)', ''));
    ms = {'off', 'linear', 'piecewise'};  er = zeros(1, 3);
    for q = 1:3
        aq = align_recording(rt, xplay, fs, margin_ms, ms{q}, Lx);
        hq = ls_toeplitz(xpad(tr), aq.d_al(tr), N, 0);
        er(q) = erle_act(xpad, aq.d_al, aq.d_al - filter(hq, 1, xpad), fs, i_speech);
    end
    fprintf('  [%s] ERLE on speech with its own estimate, delay handled as: off %.1f dB | linear %.1f dB | piecewise %.1f dB\n', tags{ti}, er);
    [~, qb] = max(er);
    if at.maxdev > 1 || er(qb) > er(1) + 1                                                    % use the best handling of the delay
        at = align_recording(rt, xplay, fs, margin_ms, ms{qb}, Lx);
        fprintf('  [%s] -> using the delay handling "%s"\n', tags{ti}, ms{qb});
    end
    dt = at.d_al;
    h_t   = ls_toeplitz(xpad(tr), dt(tr), N, 0);
    e_new = dt - filter(h_t, 1, xpad);                    % estimate trained on THIS recording
    e_old = dt - filter(h,   1, xpad);                    % baseline estimate, not retrained
    dly_t = model_delay_check(dt, xpad, h_t, fs);
    fprintf('  [%s] alignment check, speech windows against the predicted echo: %s samples%s\n', tags{ti}, num2str(dly_t, '%+.1f '), ...
        ternary(max(abs(dly_t(~isnan(dly_t)))) > 1, '  <- the delay changed during the call', '  (alignment holds)'));
    % how does the baseline estimate relate to the new one? best shift and gain (the alignments of two recordings differ by a few samples)
    mx = 60;  cs = zeros(2 * mx + 1, 1);
    for kk = -mx : mx, cs(kk + mx + 1) = h_t' * shift_taps(h, kk); end
    [~, ik] = max(abs(cs));  ksh = ik - mx - 1;
    hs = shift_taps(h, ksh);  gsh = (h_t' * hs) / (hs' * hs);
    e_rs = dt - filter(gsh * hs, 1, xpad);
    Pn_t  = mean(dt(0.1 * fs + 1 : 0.9 * fs) .^ 2);
    [~, ~, T60_t] = edc_t60(h_t, fs, find(abs(h_t) >= 0.3 * max(abs(h_t)), 1, 'first'));
    r.tag = tags{ti};  r.erl = -20 * log10(norm(h_t));  r.erle_new = erle_act(xpad, dt, e_new, fs, i_speech);
    r.erle_old = erle_act(xpad, dt, e_old, fs, i_speech);  r.ceil = 10 * log10(mean(dt(i_speech) .^ 2) / Pn_t);
    r.mis = mis_dB(h_t, h);  r.erle_tr = erle_act(xpad, dt, e_new, fs, i_noise);  r.T60 = T60_t;
    r.peak = max(abs(rt_raw(:, 1)));  r.drift = at.drift_ppm;  r.ksh = ksh;  r.gdB = 20 * log10(abs(gsh));
    r.erle_rs = erle_act(xpad, dt, e_rs, fs, i_speech);  r.mis_rs = mis_dB(h_t, gsh * hs);  r.mode = at.mode;
    nd = find(abs(h) >= 0.3 * max(abs(h)), 1, 'first');                       % direct sound of the baseline
    rg = {max(nd - 5, 1) : nd + 79, nd + 80 : nd + 319, nd + 320 : N};        % direct + first 5 ms, 5-20 ms, later than 20 ms
    for q = 1:3
        u = h_t(rg{q});  v = h(rg{q});
        r.rho(q) = (u' * v) / sqrt((u' * u) * (v' * v));
        r.lvl(q) = 10 * log10((u' * u) / (v' * v));
    end
    rows{end + 1} = r;  chans{end + 1} = h_t;  ctag{end + 1} = tags{ti}; %#ok<SAGROW>
end
if isempty(rows)
    fprintf('  No extra recordings found. Record them with MODE = ''record'' and REC_TAG = ''loud'' (maximum volume), ''moved'' (laptop moved\n');
    fprintf('  by 30 cm after the baseline) or ''room2'' (another room); the baseline files must exist. Then run the script again.\n');
else
    fprintf('  %-6s | ERL (dB) | ERLE own h | noise ceiling | train ERLE | T60 (ms) | peak | delay handling\n', 'tag');
    for q = 1:numel(rows)
        r = rows{q};
        fprintf('  %-6s | %8.1f | %10.1f | %13.1f | %10.1f | %8.0f | %4.2f | %s\n', r.tag, r.erl, r.erle_new, r.ceil, r.erle_tr, 1e3 * r.T60, r.peak, r.mode);
    end
    fprintf('  Baseline estimate applied to the new recording (Q40):\n');
    fprintf('  %-6s | as it is | misalign. | best shift (samples) | best gain (dB) | shifted + scaled: ERLE | misalign.\n', 'tag');
    for q = 1:numel(rows)
        r = rows{q};
        fprintf('  %-6s | %8.1f | %9.1f | %20d | %14.1f | %22.1f | %9.1f\n', r.tag, r.erle_old, r.mis, r.ksh, r.gdB, r.erle_rs, r.mis_rs);
    end
    fprintf('  Similarity of the new estimate and the baseline estimate by region (correlation coefficient | level change in dB):\n');
    fprintf('  %-6s | direct + 5 ms | 5 - 20 ms     | later than 20 ms\n', 'tag');
    for q = 1:numel(rows)
        r = rows{q};
        fprintf('  %-6s | %5.2f | %+5.1f | %5.2f | %+5.1f | %5.2f | %+5.1f\n', r.tag, r.rho(1), r.lvl(1), r.rho(2), r.lvl(2), r.rho(3), r.lvl(3));
    end
    fprintf('  Reading: a large "shifted + scaled" ERLE with a small misalignment means only the level and the alignment changed (louder, same\n');
    fprintf('  place); a small one means the channel itself changed (laptop moved).\n');
    fprintf('  Reading: ERLE with the own estimate is limited by min(noise ceiling, distortion ceiling); a smaller ERL means more echo per noise.\n');
    fprintf('  ERLE with the baseline estimate shows the loss when the room or the device changes between training and cancellation (Q40).\n');
    fprintf('  A peak near 1 means clipping; a training ERLE far below the noise ceiling at high volume points at loudspeaker non-linearity (Q43).\n');
    figure('Name', 'B5_experiments', 'Position', [60 60 1000 500]);
    subplot(1, 2, 1);
    M5 = [st.erle_act, st.erle_act];  lab = {'baseline'};
    for q = 1:numel(rows), M5(end + 1, :) = [rows{q}.erle_new, rows{q}.erle_old]; lab{end + 1} = rows{q}.tag; end %#ok<AGROW>
    bar(M5); set(gca, 'XTick', 1:numel(lab), 'XTickLabel', lab); grid on; ylabel('ERLE on speech, active frames (dB)');
    legend('own estimate', 'baseline estimate', 'Location', 'best'); title('B5: other conditions');
    subplot(1, 2, 2); hold on; plot((0:N-1)' / fs * 1e3, h, 'k');
    cc_ = {'r', 'b', 'm', 'g'};
    for q = 1:numel(chans), plot((0:N-1)' / fs * 1e3, chans{q}, cc_{q}); end
    grid on; xlabel('Time (ms)'); ylabel('h-hat[n]'); legend([{'baseline'}, ctag], 'Location', 'best');
    title('Estimated channels');
    savefig_safe(gcf, out_dir, 'B5_experiments');
end

%% ===================================================================== B6
fprintf('\n=== B6: NLMS adaptive canceller against the block estimator ===\n');
fileB     = locate_file('ResearcherB.wav', data_dir);
fileRoomB = locate_file('room_B.txt',      data_dir);
hA = chain_h(fileRoom,  Fa, OSR, sos_fs, N);          % room A, ERL 6 dB, discrete-time channel
hB = chain_h(fileRoomB, Fa, OSR, sos_fs, N);          % room B (microphone moved), same scaling rule
mis_dB = @(ht, hs) 10 * log10(sum((ht - hs) .^ 2) / sum(ht .^ 2));

n6   = 10 * fs;  t_ch = 6;  n_ch = t_ch * fs;         % 10 s call
x6   = [0.25 * randn(2 * fs, 1); speech_fs(fileA, 60, 8, Fa, OSR, sos_fs, 0.9)];   % 2 s training noise + 8 s far-end speech
sB6  = speech_fs(fileB, 122, 4, Fa, OSR, sos_fs, 0.2);                             % near-end talker, 4 s
echA = filter(hA, 1, x6);  echB = filter(hB, 1, x6);
v6   = sqrt(mean(echA(1 : 2 * fs) .^ 2) / 1000) * randn(n6, 1);                    % ENR 30 dB in the training burst
hop = 1600;  mu = 0.5;  delta = 1e-3;
hb6   = ls_toeplitz(x6(1 : 2 * fs), echA(1 : 2 * fs) + v6(1 : 2 * fs), N, 0);       % block estimate, first burst only
tic; [e_tmp, ~] = nlms_run(x6, echA + v6, N, mu, delta, Inf, hA, hA, n6 + 1, hop, fs); t_nl = toc; 
lx6 = frame_db(x6, fl);  act6 = lx6 > max(lx6) - 30;                                 % frames with far-end speech
t6f = ((0 : numel(lx6) - 1)' + 0.5) * 0.1;
tsel = @(t) find((1 : floor(n6 / hop))' * hop / fs >= t, 1, 'first');

for scen = 1:2
    if scen == 1                                       % tracking: room A -> room B at 6 s, no near-end talker
        ech = echA;  ech(n_ch + 1 : end) = echB(n_ch + 1 : end);  s6 = zeros(n6, 1);
        nch_use = n_ch;  hB_use = hB;
        fprintf('\n  --- Experiment 1: tracking of a room change at %d s (no near-end talker) ---\n', t_ch);
    else                                               % double talk in a fixed room: near-end voice in 6 - 10 s
        ech = echA;  s6 = [zeros(6 * fs, 1); sB6];
        nch_use = n6 + 1;  hB_use = hA;
        fprintf('\n  --- Experiment 2: double talk in room A (near-end voice 6 - 10 s, %.1f dB below the far-end peak) ---\n', ...
            20 * log10(0.9 / 0.2));
    end
    d6 = ech + s6 + v6;
    e_blk = d6 - filter(hb6, 1, x6);
    [e_nl, mis_nl, tm] = nlms_run(x6, d6, N, mu, delta, Inf, hA, hB_use, nch_use, hop, fs);   % unprotected
    [e_gg, mis_gg]     = nlms_run(x6, d6, N, mu, delta, 0.5, hA, hB_use, nch_use, hop, fs);   % Geigel detector
    mis_blk = zeros(size(tm));
    for k = 1:numel(tm)
        ht = hA;  if tm(k) * fs > nch_use, ht = hB_use; end
        mis_blk(k) = mis_dB(ht, hb6);
    end
    names = {'block (1st burst, frozen)', 'NLMS, no protection    ', 'NLMS + Geigel (0.5)    '};
    ee = {e_blk, e_nl, e_gg};  mm = {mis_blk, mis_nl, mis_gg};
    fprintf('    %s | ERLE 2-6 s | ERLE 6-8 s | ERLE 8-10 s | misalignment (dB) at 2 / 6 / 8 / 10 s\n', repmat(' ', 1, 25));
    for v = 1:3
        fprintf('    %s | %9.1f | %10.1f | %11.1f | %7.1f %7.1f %7.1f %7.1f\n', names{v}, ...
            erle_act(x6, d6, ee{v}, fs, 2 * fs + 1 : 6 * fs), erle_act(x6, d6, ee{v}, fs, 6 * fs + 1 : 8 * fs), ...
            erle_act(x6, d6, ee{v}, fs, 8 * fs + 1 : 10 * fs), mm{v}([tsel(2) tsel(6) tsel(8) end]));
    end
    k20 = find(mis_nl < -20, 1, 'first');
    fprintf('    Speed: unprotected NLMS reaches -20 dB misalignment after %.1f s; the block estimator needs the 2 s burst (%.1f dB at 2 s) and one solve of %.2f s\n', ...
        tm(k20), mis_blk(tsel(2)), t_ls);
    if scen == 1
        for v = 2:3
            erl_f = frame_db(d6, fl) - frame_db(ee{v}, fl);
            pre = mean(erl_f(act6 & t6f > 3 & t6f < t_ch));  t_rec = NaN;
            for tw = t_ch + 0.5 : 0.1 : 10
                ww = act6 & t6f > tw - 0.5 & t6f <= tw;
                if any(ww) && mean(erl_f(ww)) >= pre - 3, t_rec = tw - t_ch;  break; end
            end
            if isnan(t_rec), tr_s = 'not within 4 s'; else, tr_s = sprintf('%.1f s after the change', t_rec); end
            fprintf('    %s: ERLE %.1f dB before the change; back within 3 dB: %s\n', strtrim(names{v}), pre, tr_s);
        end
        fprintf('    The frozen block estimator stays at ERLE %.1f dB (misalignment %.1f dB): it must be retrained with a new burst.\n', ...
            erle_act(x6, d6, e_blk, fs, 8 * fs + 1 : 10 * fs), mis_blk(end));
        mis1 = mm;  erl1 = cellfun(@(q) frame_db(d6, fl) - frame_db(q, fl), ee, 'UniformOutput', false);  tm1 = tm;
    else
        sir = @(q) 10 * log10(mean(s6(6 * fs + 1 : end) .^ 2) / mean((q(6 * fs + 1 : end) - s6(6 * fs + 1 : end)) .^ 2));
        fprintf('    near-end voice / residual echo in e[n] (6-10 s): block %.1f dB | NLMS no protection %.1f dB | NLMS + Geigel %.1f dB\n', ...
            sir(e_blk), sir(e_nl), sir(e_gg));
        fprintf('    misalignment growth caused by the double talk (10 s minus 6 s): block %+.1f dB | no protection %+.1f dB | Geigel %+.1f dB\n', ...
            mis_blk(end) - mis_blk(tsel(6)), mis_nl(end) - mis_nl(tsel(6)), mis_gg(end) - mis_gg(tsel(6)));
        mis2 = mm;  erl2 = cellfun(@(q) frame_db(d6, fl) - frame_db(q, fl), ee, 'UniformOutput', false);  tm2 = tm;
    end
end
fprintf('\n  NLMS: mu = %.1f, delta = %g, Geigel threshold 0.5 on |d| against max|x| over the filter length, 50 ms hangover; runtime %.1f s per run\n', mu, delta, t_nl);
fprintf('  Reading: the near-end voice (peak 0.2) is far below the far-end peak (0.9), so a Geigel detector, which compares |d| with the\n');
fprintf('  largest far-end sample, reacts to the echo itself as much as to the talker: it also freezes the update after a room change\n');
fprintf('  (the unremoved echo looks like double talk) and it slows convergence. A real design adds a better detector (coherence or\n');
fprintf('  cross-correlation) and a release rule.\n');

figure('Name', 'B6_NLMS_vs_block', 'Position', [60 60 1100 750]);
cl_ = {'k', 'b', 'r'};  ln_ = {'block (frozen)', 'NLMS', 'NLMS + Geigel'};
subplot(2, 2, 1); hold on; for v = 1:3, plot(tm1, mis1{v}, cl_{v}); end
plot(t_ch * [1 1], [-60 10], 'g--'); grid on; ylim([-60 10]);
xlabel('Time (s)'); ylabel('Misalignment (dB)'); title('Experiment 1: room change at 6 s'); legend(ln_{:}, 'room change', 'Location', 'best');
subplot(2, 2, 2); hold on; for v = 1:3, plot(tm2, mis2{v}, cl_{v}); end
plot([6 6], [-60 10], 'm--'); grid on; ylim([-60 10]);
xlabel('Time (s)'); ylabel('Misalignment (dB)'); title('Experiment 2: double talk from 6 s'); legend(ln_{:}, 'double talk', 'Location', 'best');
subplot(2, 2, 3); hold on; for v = 1:3, plot(t6f, erl1{v}, cl_{v}); end
grid on; ylim([-10 40]); xlabel('Time (s)'); ylabel('Frame ERLE (dB)'); title('ERLE, experiment 1 (silent frames read 0 dB)');
subplot(2, 2, 4); hold on; for v = 1:3, plot(t6f, erl2{v}, cl_{v}); end
grid on; ylim([-10 40]); xlabel('Time (s)'); ylabel('Frame ERLE (dB)'); title('ERLE, experiment 2 (not meaningful in double talk)');
savefig_safe(gcf, out_dir, 'B6_NLMS_vs_block');

%% ===================================================================== B7
fprintf('\n=== B7: Public-address system (local loop x[n] = g r[n-D], D = 80) ===\n');
D7  = 80;  n7 = 15 * fs;
g7  = 0.5 / max(abs(fft(hA, 2 ^ 16)));                   % 6 dB below 1/max|H|: stable
s7  = speech_fs(fileB, 122, 15, Fa, OSR, sos_fs, 0.3) + 0.003 * randn(n7, 1);   % talker + microphone noise
xo  = 0.25 * randn(4 * fs, 1);  yo = filter(hA, 1, xo);
h_open = ls_toeplitz(xo, yo + sqrt(mean(yo .^ 2) / 1000) * randn(size(yo)), N, 0);
[x7, d7] = closed_loop(zeros(n7, 1), s7, hA, 0, g7, D7, 1, 1);
h_cl  = ls_toeplitz(x7, d7, N, 1e-6);
fprintf('  g = %.3f (1/max|H| = %.3f), M = %d samples, N = %d. Misalignment of the estimate of H:\n', g7, 1 / max(abs(fft(hA, 2 ^ 16))), n7, N);
fprintf('    open-loop noise estimate (reference)                       : %7.1f dB\n', mis_dB(hA, h_open));
fprintf('    closed loop, talker only, plain least squares (D = 80)      : %7.1f dB   <- biased\n', mis_dB(hA, h_cl));
fprintf('  Way 1: make the loop delay long (the talker is not correlated with itself at large lags):\n');
for Dk = [80, 320, 1280, 3200]
    [xk, dk] = closed_loop(zeros(n7, 1), s7, hA, 0, g7, Dk, 1, 1);
    fprintf('    D = %5d samples (%6.1f ms): %7.1f dB\n', Dk, 1e3 * Dk / fs, mis_dB(hA, ls_toeplitz(xk, dk, N, 1e-6)));
end
fprintf('  Way 2: an independent probe w (instrumental variable (W^T X) h = W^T d, unbiased because w is independent of s and v):\n');
Pd_cl = mean(d7 .^ 2);  h_iv = [];  lev_use = 0;
for lev = [-20 -10 0]
    sw = 10 ^ (lev / 20) * sqrt(mean(s7 .^ 2));  w7 = sw * randn(n7, 1);
    [x7p, d7p] = closed_loop(w7, s7, hA, 0, g7, D7, 1, 1);
    hv = iv_estimate(x7p, d7p, w7, N);
    pred = 10 * log10(N * mean(d7p .^ 2) / (n7 * sw ^ 2 * norm(hA) ^ 2));
    fprintf('    probe %4d dB re the talker: IV %7.1f dB (prediction N Pd/(M Pw ||h||^2): %6.1f dB) | plain LS with the probe %7.1f dB\n', ...
        lev, mis_dB(hA, hv), pred, mis_dB(hA, ls_toeplitz(x7p, d7p, N, 1e-6)));
    if lev == lev_use, h_iv = hv; end
end
Aw = lpc_ar(s7, 400);
h_pem = ls_toeplitz(filter(Aw, 1, x7), filter(Aw, 1, d7), N, 1e-6);
fprintf('  Whitening x and d with an order-400 model of the talker (PEM) gives %.1f dB: it helps only a little,\n', mis_dB(hA, h_pem));
fprintf('  because speech is not a stationary AR process (the model is wrong most of the time).\n');
fprintf('  Why the plain estimate is biased: x[n] = g d[n-D] contains the talker s, so the regressor is correlated with the\n');
fprintf('  "noise" s of (2); the LS solution is h + R_x^-1 E{x s}. The correlation is strong at lags near D (pitch period 4 - 10 ms\n');
fprintf('  against D = 5 ms) and the talker is the ONLY excitation in the loop, so it cannot be averaged out by training longer.\n');
fprintf('  The probe fixes the bias but its variance falls only as 1/(M Pw): a probe as loud as the talker is needed for about -17 dB.\n');

figure('Name', 'B7_PA_bias', 'Position', [60 60 1000 600]);
t7 = (0:N-1)' / fs * 1e3;
subplot(2, 1, 1);
plot(t7, hA, 'k'); hold on; plot(t7, h_cl, 'r'); plot(t7, h_iv, 'b'); grid on;
xlabel('Time (ms)'); ylabel('h[n]'); legend('true', 'closed-loop LS (biased)', 'IV, probe 0 dB re talker', 'Location', 'best');
title(sprintf('B7: open loop %.1f dB, closed-loop LS %.1f dB, IV %.1f dB, PEM %.1f dB', ...
    mis_dB(hA, h_open), mis_dB(hA, h_cl), mis_dB(hA, h_iv), mis_dB(hA, h_pem)));
subplot(2, 1, 2);
plot(t7, h_cl - hA, 'r'); hold on; plot(t7, h_pem - hA, 'm'); plot(t7, h_iv - hA, 'b'); grid on;
xlabel('Time (ms)'); ylabel('estimation error'); legend('LS', 'PEM', 'IV', 'Location', 'best');
title('Errors of the closed-loop estimates');
savefig_safe(gcf, out_dir, 'B7_PA_bias');

%% ===================================================================== B8
fprintf('\n=== B8: Real far end: g replaced by g(z) = residual echo path of a second room ===\n');
D8 = 1600;  nfE = 2 ^ 14;
Ms = [-20 -30 -40 -50];
nr = 8;                                                   % random error realisations per cell
marg = zeros(numel(Ms));
for i = 1:numel(Ms)
    for j = 1:numel(Ms)
        acc = zeros(nr, 1);
        for r = 1:nr
            E1 = fft(err_with_misalign(hA, Ms(i)), nfE);  E2 = fft(err_with_misalign(hB, Ms(j)), nfE);
            acc(r) = -20 * log10(max(abs(E1 .* E2)));
        end
        marg(i, j) = mean(acc);
    end
end
fprintf('  Stability margin 20log10(1/max|L|) in dB, L = z^-D (H1-H1hat)(H2-H2hat) (sufficient condition, ignores the phase):\n');
fprintf('    M2 (far end) ->  %s\n', sprintf('%8d', Ms));
for i = 1:numel(Ms), fprintf('    M1 = %4d dB      %s\n', Ms(i), sprintf('%8.1f', marg(i, :))); end
[MI, MJ] = ndgrid(Ms, Ms);
a_fit = mean(marg(:) + MI(:) + MJ(:));
fprintf('  Fit: margin = %.1f - (M1 + M2) dB  (spread of the fit %.2f dB): only the SUM of the two misalignments counts.\n', a_fit, std(marg(:) + MI(:) + MJ(:)));
fprintf('  Breakdown: 20log10(1/(||h1|| ||h2||)) = %.1f dB (the two ERLs) minus %.1f dB for the peak of two noise-like error spectra above their rms.\n', ...
    -20 * log10(norm(hA) * norm(hB)), -20 * log10(norm(hA) * norm(hB)) - a_fit);
fprintf('  Affordable misalignment of the far end for a required margin (and a given M1):\n');
for req = [6 12]
    fprintf('    margin >= %2d dB: ', req);
    for i = 1:numel(Ms), fprintf('M1 = %d -> M2 <= %.0f dB;  ', Ms(i), a_fit - req - Ms(i)); end
    fprintf('\n');
end
% simulation check of three cells: largest far-end gain gamma that keeps the loop stable
chk = [-30 -30; -40 -20; -20 -40];
fprintf('  Simulation check (loop with both cancellers, return filter scaled by gamma until it howls):\n');
fprintf('    M1 (dB) | M2 (dB) | predicted margin (dB) | simulated margin (dB)\n');
sg = 0.003;  Tn = 20 * fs;  u8 = [0.1 * randn(fs / 2, 1); zeros(Tn - fs / 2, 1)];  s8 = sg * randn(Tn, 1);
for c = 1:size(chk, 1)
    e1 = err_with_misalign(hA, chk(c, 1));  e2 = err_with_misalign(hB, chk(c, 2));
    mp = -20 * log10(max(abs(fft(e1, nfE) .* fft(e2, nfE))));
    lo_ = mp - 3;  hi_ = mp + 12;
    while two_unstable(lo_, u8, s8, hA, hA + e1, -e2, D8, fs) && lo_ > mp - 30, lo_ = lo_ - 3; end
    while ~two_unstable(hi_, u8, s8, hA, hA + e1, -e2, D8, fs) && hi_ < mp + 60, hi_ = hi_ + 6; end
    while hi_ - lo_ > 0.5
        mid_ = (lo_ + hi_) / 2;
        if two_unstable(mid_, u8, s8, hA, hA + e1, -e2, D8, fs), hi_ = mid_; else, lo_ = mid_; end
    end
    fprintf('    %7d | %7d | %21.1f | %21.1f\n', chk(c, 1), chk(c, 2), mp, (lo_ + hi_) / 2);
end
fprintf('  The simulated margin is at or above the prediction: the prediction is the safe bound 1/max|L| and ignores the phase condition.\n');
fprintf('  Consequence: two cancellers of -35 dB each give about %.0f dB of margin. Only the sum counts, so a stale estimate on one side (M1 = +3 dB, Q49) needs the other side at M2 <= %.0f dB for a 6 dB margin.\n', a_fit + 70, a_fit - 6 - 3);

figure('Name', 'B8_two_sided_margin', 'Position', [60 60 800 500]);
imagesc(Ms, Ms, marg); axis xy; colorbar; set(gca, 'XTick', fliplr(Ms), 'YTick', fliplr(Ms));
xlabel('M_2 far end (dB)'); ylabel('M_1 near end (dB)');
title('B8: stability margin (dB) of the loop through two cancellers');
for i = 1:numel(Ms), for j = 1:numel(Ms), text(Ms(j), Ms(i), sprintf('%.0f', marg(i, j)), 'HorizontalAlignment', 'center', 'Color', 'w'); end, end
savefig_safe(gcf, out_dir, 'B8_two_sided_margin');

%% ===================================================================== B9
fprintf('\n=== B9: Real-time operation on frames of 10 ms ===\n');
Bf = round(0.010 * fs);  nF = floor(Lx / Bf);  Lr = nF * Bf;
xr = xpad(1 : Lr);  dr = d_al(1 : Lr);
e_ref = dr - filter(h, 1, xr);
% (a) direct form with filter state carried from frame to frame
zst = [];  e_dir = zeros(Lr, 1);  t_dir = zeros(nF, 1);
for k = 1:nF
    ix = (k - 1) * Bf + (1 : Bf);
    tic; [yk, zst] = filter(h, 1, xr(ix), zst); ek = dr(ix) - yk; t_dir(k) = toc;
    e_dir(ix) = ek;
end
% (b) uniformly partitioned overlap-save in the frequency domain
[e_fft, t_fft] = partitioned_fir_frames(xr, dr, h, Bf);
fprintf('  Frame = %d samples (%.0f ms), N = %d taps, %d frames\n', Bf, 1e3 * Bf / fs, N, nF);
fprintf('  Frame-by-frame result against the batch result: direct %.1f dB, partitioned FFT %.1f dB (numerical precision, floor -300 dB)\n', ...
    max(20 * log10(norm(e_dir - e_ref) / norm(e_ref)), -300), max(20 * log10(norm(e_fft - e_ref) / norm(e_ref)), -300));
fprintf('  Time per 10 ms frame (this computer): direct mean %.3f ms, max %.3f ms | FFT mean %.3f ms, max %.3f ms\n', ...
    1e3 * mean(t_dir), 1e3 * max(t_dir), 1e3 * mean(t_fft), 1e3 * max(t_fft));
fprintf('  CPU load (mean frame time / 10 ms): direct %.2f %%, FFT %.2f %%; worst frame %.1f %% / %.1f %% of the budget\n', ...
    100 * mean(t_dir) / 0.010, 100 * mean(t_fft) / 0.010, 100 * max(t_dir) / 0.010, 100 * max(t_fft) / 0.010);
P8 = ceil(N / Bf);
fprintf('  Cost: direct %d MAC/sample = %.1f M MAC/s; partitioned FFT about %d complex products + 2 FFTs of %d points per frame\n', ...
    N, N * fs / 1e6, P8 * (Bf + 1), 2 * Bf);
fprintf('  Latency added by the frame processing: %.0f ms (one frame must be complete before e[n] is output) + device buffers\n', 1e3 * Bf / fs);
fprintf('  Real-time requirements: process every frame in < 10 ms, no allocation or disk access in the loop, keep the bulk delay\n');
fprintf('  compensation (B1) as a delay line on the reference, and update h only between frames.\n');

LIVE_RT = false;                                          % set true on a laptop with the DSP System Toolbox
if LIVE_RT
    rt_live(h, xplay, fs, Bf, Dr, aud_dir);
end

%% ------------------------------------------------------------ audio + results
sc_wav = 0.9 / max(abs([xpad; d_al; e]));
audiowrite(fullfile(aud_dir, 'bonus_farend.wav'),         sc_wav * xpad, fs);
audiowrite(fullfile(aud_dir, 'bonus_microphone.wav'),     sc_wav * d_al, fs);
audiowrite(fullfile(aud_dir, 'bonus_canceller_out.wav'),  sc_wav * e,    fs);
save(fullfile(out_dir, 'bonus_results.mat'), 'h', 'Dtot', 'Dr', 'margin', 'T60', 'flo', 'fhi', ...
    'gpred', 'gcrit', 'f_howl', 'st', 'res5', 'Nlist', 'src', 'mis1', 'mis2', 'marg', 'a_fit');
fprintf('\nSaved audio to %s and results to %s.\n', aud_dir, out_dir);

%% ========================================================================
%  LOCAL FUNCTIONS (Bonus only: shared models come from functions/)
%  ========================================================================
function p = locate_file(name, data_dir)
    if isfile(fullfile(data_dir, name)), p = fullfile(data_dir, name);
    elseif isfile(name), p = name;
    else, error('bonus: cannot find %s (looked in %s and the current folder).', name, data_dir);
    end
end

function x = build_test_signal(fs, Fa, OSR, sos, fileA)
    % 1 s silence, 3 s white noise (peak 0.3), 1 s silence, 10 s speech (peak 0.3)
    w = randn(3 * fs, 1);  w = 0.3 * w / max(abs(w));
    x = [zeros(fs, 1); w; zeros(fs, 1); speech_fs(fileA, 60, 10, Fa, OSR, sos, 0.3)];
end

function y = my_upsample_bandlimited(x, L)
    x = x(:);  Nx = numel(x);
    xz = zeros(L * Nx, 1);  xz(1:L:end) = x;
    half_len = 64 * L;
    n_idx = (-half_len : half_len)';
    fc    = 0.95 / L;
    hid   = fc * sinc(fc * n_idx);
    win   = kaiser(numel(n_idx), 8.0);
    hf    = L * (hid .* win) / sum(hid .* win);
    yy    = fftfilt(hf, [xz; zeros(half_len, 1)]);
    y     = yy(half_len + 1 : half_len + L * Nx);
end

function y = to_fs(x, fr, fs, fp)
    % bring a recording at fr (integer multiple of fs) to fs with the project ADC model
    if fr == fs, y = x(:); return; end
    K = fr / fs;  assert(abs(K - round(K)) < 1e-9, 'Recording rate must be fs or an integer multiple of fs');
    sos = design_lowpass('ellip', fp, fs - fp, fr);
    y = adc_model(x(:), round(K), sos, Inf, 1);
end

function record_laptop(xplay, fs, fp, dev_rate, play_file, rec_file)
    K = dev_rate / fs;  assert(abs(K - round(K)) < 1e-9, 'dev_rate must be an integer multiple of fs');
    if K == 1
        xdev = xplay;
    else
        sosd = design_lowpass('ellip', fp, fs - fp, dev_rate);
        xdev = dac_model(xplay, round(K), sosd, Inf, 1);
    end
    fprintf('Recording: audio enhancements off? volume fixed? room quiet? Starting in 3 s ...\n');
    pause(3);
    r = audiorecorder(dev_rate, 16, 1);
    record(r);  pause(1);                         % start the recording first
    pl = audioplayer(xdev, dev_rate);
    playblocking(pl);
    pause(1.0);  stop(r);                         % about 1 s after the end of the playback
    rec = getaudiodata(r, 'double');
    if ~exist(fileparts(play_file), 'dir'), mkdir(fileparts(play_file)); end
    if ~isfile(play_file), audiowrite(play_file, xplay, fs); end
    audiowrite(rec_file, rec, dev_rate);
    fprintf('Saved %s and %s\n', play_file, rec_file);
end

function rec = simulate_laptop(xplay, Fa, OSR, sos, fileRoom, lap, fs)
    % x -> speaker non-linearity -> DAC (16 bit, hold, filter) -> room -> + noise -> ADC (16 bit) -> + bulk delay
    R  = load(fileRoom);  hc = accumarray(round(R(:, 1) * Fa) + 1, R(:, 2));
    imp = [1; zeros(1023, 1)];
    hh  = adc_model(conv(dac_model(imp, OSR, sos, Inf, 1), hc), OSR, sos, Inf, 1);
    hc  = hc * 10 ^ (-6 / 20) / norm(hh);                    % echo return loss 6 dB
    xp  = [xplay; zeros(fs, 1)];
    xn  = tanh(lap.beta * xp) / lap.beta;
    xc  = dac_model(xn, OSR, sos, 16, 1);
    mc  = fftfilt(hc, xc) + lap.sigma_v * randn(size(xc));
    d   = adc_model(mc, OSR, sos, 16, 1);
    pre = adc_model(lap.sigma_v * randn(lap.Db * OSR, 1), OSR, sos, 16, 1);
    rec = [pre; d];
    if lap.drift_ppm ~= 0, rec = warp_linear(rec, -lap.drift_ppm * 1e-6, 0, numel(rec)); end   % clock mismatch
end

function h = ls_toeplitz(x, d, N, lambda)
    % least squares in the (zero-padded) autocorrelation form: R h = p with R Toeplitz.
    % Same estimate as (7)/(8) up to edge effects, without the M x N data matrix.
    x = x(:);  d = d(:);  M = numel(x);
    nf = 2 ^ nextpow2(2 * M);
    X = fft(x, nf);  Dd = fft(d, nf);
    r = real(ifft(abs(X) .^ 2));      r = r(1:N) / M;
    p = real(ifft(Dd .* conj(X)));    p = p(1:N) / M;
    R = toeplitz(r);
    h = (R + lambda * r(1) * eye(N)) \ p;
end

function [t_ms, edc, T60, fit_idx] = edc_t60(h, fs, n_dir)
    h2 = h(:) .^ 2;  Nn = numel(h2);
    fl_ = mean(h2(round(0.85 * Nn) : end));                    % noise floor of the estimate
    sm  = filter(ones(32, 1) / 32, 1, h2);
    last = find(sm(n_dir : end) > 4 * fl_, 1, 'last');
    if isempty(last), last = Nn - n_dir + 1; end
    n_end = min(Nn, n_dir + last - 1);
    e2  = max(h2(n_dir : n_end) - fl_, 0);
    edc = flipud(cumsum(flipud(e2)));
    edc = 10 * log10(edc / edc(1) + 1e-12);
    t_ms = (0 : numel(edc) - 1)' / fs * 1e3;
    fit_idx = find(edc <= -5 & edc >= -25);
    if numel(fit_idx) < 10
        lo = 0.8 * min(edc(1 : max(1, end - 5)));
        fit_idx = find(edc <= -5 & edc >= lo);
    end
    if numel(fit_idx) < 3, fit_idx = (1 : numel(edc))'; end
    pf  = polyfit(t_ms(fit_idx) / 1e3, edc(fit_idx), 1);
    T60 = -60 / pf(1);
end

function [flo, fhi, f, Hdb, Hs] = usable_band(h, fs)
    nfft = 8192;  H = fft(h, nfft);  H = H(1 : nfft/2 + 1);
    f = (0 : nfft/2)' * fs / nfft;
    Hdb = 20 * log10(abs(H) + 1e-12);
    Hs  = 10 * log10(conv(abs(H) .^ 2, ones(101, 1) / 101, 'same') + 1e-12);
    [Hpk, k0] = max(Hs(f >= 100));  k0 = k0 + find(f >= 100, 1) - 1;       % peak of the smoothed response
    thr = Hpk - 10;                                                           % band within 10 dB of the peak
    klo = k0;  while klo > 1 && Hs(klo - 1) >= thr, klo = klo - 1; end
    khi = k0;  while khi < numel(f) && Hs(khi + 1) >= thr, khi = khi + 1; end
    flo = f(klo);  fhi = f(khi);
end

function s = erle_stats(x, d, e, fs, idx)
    idx = idx(:);
    s.erle_all = 10 * log10(mean(d(idx) .^ 2) / mean(e(idx) .^ 2));
    fl = round(0.02 * fs);  nfr = floor(numel(idx) / fl);
    ii = reshape(idx(1 : nfr * fl), fl, nfr);
    px = mean(x(ii) .^ 2, 1);  pd = mean(d(ii) .^ 2, 1);  pe = mean(e(ii) .^ 2, 1);
    act = px >= max(px) * 1e-3;                               % within 30 dB of the loudest frame
    s.erle_act = 10 * log10(sum(pd(act)) / sum(pe(act)));
end

function a = erle_act(x, d, e, fs, idx)
    s_ = erle_stats(x, d, e, fs, idx);  a = s_.erle_act;
end

function v = frame_db(x, fl)
    x = x(:);  nfr = floor(numel(x) / fl);
    v = 10 * log10(mean(reshape(x(1 : nfr * fl), fl, nfr) .^ 2, 1)' + 1e-12);
end

function [f, P] = psd_avg(x, fs, nfft)
    x = x(:);  w = 0.5 - 0.5 * cos(2 * pi * (0 : nfft - 1)' / nfft);
    hop = nfft / 2;  nfr = floor((numel(x) - nfft) / hop) + 1;  P = zeros(nfft/2 + 1, 1);
    for k = 1:nfr
        X = abs(fft(x((k - 1) * hop + (1 : nfft)) .* w)) .^ 2;
        P = P + X(1 : nfft/2 + 1);
    end
    P = P / nfr / sum(w .^ 2);  f = (0 : nfft/2)' * fs / nfft;
end

function [x, d, e] = run_loop(g, u, s, h, D, sos_guard)
    if isempty(sos_guard)
        [x, d, e] = closed_loop(u, s, h, 0, g, D, 1, 1);
    else
        [x, d, e] = closed_loop(u, s, h, 0, g, D, sos_guard, []);
    end
end

function tf = is_howling(e, s, fs)
    lev = 10 * log10(mean(e(end - fs + 1 : end) .^ 2) + 1e-12);
    ref = 10 * log10(mean(s .^ 2) + 1e-12);
    tf  = lev > ref + 20;
end

function tf = loop_unstable(g, u, s, h, D, sos_guard, fs)
    [~, ~, e] = run_loop(g, u, s, h, D, sos_guard);
    tf = is_howling(e, s, fs);
end

function f0 = tone_freq(x, fs)
    x = x(:);  Nf = numel(x);  nfft = 2 ^ nextpow2(8 * Nf);
    w = 0.5 - 0.5 * cos(2 * pi * (0 : Nf - 1)' / Nf);
    X = abs(fft(x .* w, nfft)) .^ 2;  X = X(1 : nfft/2 + 1);
    [~, k] = max(X);  f0 = (k - 1) * fs / nfft;
end

function [t_det, f_det] = first_detection(e, fs)
    fl = round(0.1 * fs);  nfr = floor(numel(e) / fl);
    st = [];  t_det = NaN;  f_det = NaN;
    for k = 1:nfr
        [hw, f0, st] = howl_detect(e((k - 1) * fl + (1 : fl)), st, fs);
        if hw, t_det = k * 0.1;  f_det = f0;  return; end
    end
end

function n = count_detections(e, fs)
    fl = round(0.1 * fs);  nfr = floor(numel(e) / fl);
    st = [];  n = 0;
    for k = 1:nfr
        [hw, ~, st] = howl_detect(e((k - 1) * fl + (1 : fl)), st, fs);
        n = n + hw;
    end
end

function x = speech_fs(file, t0, dur, Fa, OSR, sos, peak)
    % dur seconds of a recording starting at t0, brought to fs = Fa/OSR with the project ADC model, scaled to the given peak
    [xa, fr] = audioread(file);  xa = xa(:, 1);
    L = Fa / fr;  assert(abs(L - round(L)) < 1e-9, 'Fa must be an integer multiple of the recording rate');
    fs = Fa / OSR;
    up = my_upsample_bandlimited(xa(round(t0 * fr) + 1 : round((t0 + dur) * fr)), round(L));
    x  = adc_model(up, OSR, sos, Inf, 1);
    x  = peak * x(1 : round(dur * fs)) / max(abs(x));
end

function h = chain_h(fileRoom, Fa, OSR, sos, N)
    % discrete-time channel DAC -> room -> ADC of a room file, scaled to an echo return loss of 6 dB
    R  = load(fileRoom);  hc = accumarray(round(R(:, 1) * Fa) + 1, R(:, 2));
    hh = adc_model(conv(dac_model([1; zeros(N - 1, 1)], OSR, sos, Inf, 1), hc), OSR, sos, Inf, 1);
    hh = hh(1 : N);
    h  = hh * 10 ^ (-6 / 20) / norm(hh);
end

function [e, mis, tm] = nlms_run(x, d, N, mu, delta, thr, hA, hB, nch, hop, fs)
    % NLMS: h(n+1) = h(n) + mu e(n) x(n) / (delta + ||x(n)||^2); updates frozen by a Geigel detector (thr = Inf: none)
    M = numel(x);  hh = zeros(N, 1);  e = zeros(M, 1);
    xp = [zeros(N - 1, 1); x(:)];
    K = floor(M / hop);  mis = zeros(K, 1);  tm = (1 : K)' * hop / fs;
    cnt = 0;  hang = round(0.05 * fs);  k = 0;
    for n = 1:M
        xb = xp(n + N - 1 : -1 : n);
        e(n) = d(n) - hh' * xb;
        if abs(d(n)) > thr * max(abs(xb)), cnt = hang; end
        if cnt > 0
            cnt = cnt - 1;
        else
            hh = hh + mu * e(n) * xb / (delta + xb' * xb);
        end
        if mod(n, hop) == 0
            k = k + 1;  ht = hA;  if n > nch, ht = hB; end
            mis(k) = 10 * log10(sum((ht - hh) .^ 2) / sum(ht .^ 2));
        end
    end
end

function a = lpc_ar(x, p)
    % prediction-error filter A(z) = 1 - sum c_k z^-k of order p (autocorrelation method)
    x = x(:);  M = numel(x);  nf = 2 ^ nextpow2(2 * M);
    r = real(ifft(abs(fft(x, nf)) .^ 2));  r = r(1 : p + 1) / M;
    a = [1; -(toeplitz(r(1 : p)) \ r(2 : p + 1))];
end

function c = xcorr_fft(a, b, L)
    % c(m) = sum_n a[n] b[n-m] for m = -L ... L (length 2L+1, lag 0 at index L+1)
    a = a(:);  b = b(:);  nf = 2 ^ nextpow2(numel(a) + L + 1);
    C = real(ifft(fft(a, nf) .* conj(fft(b, nf))));
    c = [C(nf - L + 1 : nf); C(1 : L + 1)];
end

function h = iv_estimate(x, d, w, N)
    % instrumental-variable estimate: (W^T X) h = W^T d with the independent probe w as instrument
    M = numel(x);
    c = xcorr_fft(x, w, N - 1) / M;                   % c(m) = E{x[n] w[n-m]}
    b = xcorr_fft(d, w, N - 1) / M;
    A = toeplitz(c(N : 2 * N - 1), c(N : -1 : 1));    % A(i,j) = c(i-j)
    h = A \ b(N : 2 * N - 1);
end

function er = err_with_misalign(h, M_dB)
    % white error vector with ||er||^2 / ||h||^2 = 10^(M/10) (estimation errors are noise-like, Q34)
    er = randn(size(h));  er = er / norm(er) * norm(h) * 10 ^ (M_dB / 20);
end

function [x, e] = two_loop(u, s, h1, hh1, gres, D)
    % near end: x -> h1 -> d = h1*x + s, e = d - hh1*x;  far end returns r = gres * e after D samples (blocks of D)
    nb = floor(numel(u) / D);  x = zeros(nb * D, 1);  e = x;
    zh = [];  zhh = [];  zr = [];  rprev = zeros(D, 1);
    for k = 1:nb
        ix = (k - 1) * D + (1 : D);
        xk = min(max(u(ix) + rprev, -1), 1);
        [yk, zh]   = filter(h1,  1, xk, zh);
        [yhk, zhh] = filter(hh1, 1, xk, zhh);
        dk = min(max(yk + s(ix), -1), 1);
        ek = dk - yhk;
        [rprev, zr] = filter(gres, 1, ek, zr);
        x(ix) = xk;  e(ix) = ek;
    end
end

function tf = two_unstable(gam_dB, u, s, h1, hh1, gres, D, fs)
    [~, e] = two_loop(u, s, h1, hh1, 10 ^ (gam_dB / 20) * gres, D);
    tf = is_howling(e, s(1 : numel(e)), fs);
end

function [e, t_frame] = partitioned_fir_frames(x, d, h, B)
    % uniformly partitioned overlap-save: frames of B samples, filter of N taps split into P partitions of B
    N = numel(h);  P = ceil(N / B);  nF = floor(numel(x) / B);
    hp = [h(:); zeros(P * B - N, 1)];
    H  = zeros(2 * B, P);
    for p = 1:P, H(:, p) = fft(hp((p - 1) * B + (1 : B)), 2 * B); end
    FDL = zeros(2 * B, P);  xprev = zeros(B, 1);
    e = zeros(nF * B, 1);  t_frame = zeros(nF, 1);
    for k = 1:nF
        ix = (k - 1) * B + (1 : B);
        tic;
        xf = x(ix);
        FDL = [fft([xprev; xf]), FDL(:, 1 : P - 1)];
        y = real(ifft(sum(H .* FDL, 2)));
        e(ix) = d(ix) - y(B + 1 : 2 * B);
        xprev = xf;
        t_frame(k) = toc;
    end
end

function rt_live(h, xplay, fs, B, Dr, aud_dir)
    % OPTIONAL live run on the sound card (DSP System Toolbox): plays the far-end signal frame by frame, reads the
    % microphone, delays the reference by the bulk delay Dr and cancels with the fixed estimate h.
    try
        rd = audioDeviceReader('SampleRate', fs, 'SamplesPerFrame', B, 'NumChannels', 1);
        wr = audioDeviceWriter('SampleRate', fs);
    catch err
        warning('Live mode needs audioDeviceReader/audioDeviceWriter (DSP System Toolbox): %s', err.message);
        return;
    end
    nF = floor(numel(xplay) / B);  hist = zeros(Dr + B, 1);  z = [];
    xl = zeros(nF * B, 1);  dl = xl;  el = xl;  tl = zeros(nF, 1);
    for k = 1:nF
        ix = (k - 1) * B + (1 : B);
        tic;
        wr(xplay(ix));  dk = double(rd());
        hist = [hist(B + 1 : end); xplay(ix)];                      % reference = x delayed by Dr samples
        [yk, z] = filter(h, 1, hist(1 : B), z);
        el(ix) = dk - yk;  dl(ix) = dk;  xl(ix) = xplay(ix);  tl(k) = toc;
    end
    release(rd); release(wr);
    fprintf('  Live run: worst frame %.2f ms of 10 ms; ERLE on the whole run %.1f dB\n', 1e3 * max(tl), ...
        10 * log10(sum(dl .^ 2) / sum(el .^ 2)));
    audiowrite(fullfile(aud_dir, 'bonus_live_canceller_out.wav'), 0.9 * el / max(abs(el)), fs);
end

function [lag, c, q] = lag_est_frac(rec, seg, thr, lo, hi)
    % like lag_est, but restricted to lags lo ... hi (samples, optional) and refined to a fraction of a sample (parabola through |c|)
    rec = rec(:);  seg = seg(:);
    M = numel(rec);  L = numel(seg);  nf = 2 ^ nextpow2(M + L);
    c = real(ifft(fft(rec, nf) .* conj(fft(seg, nf))));
    c = c(1 : M - L + 1);
    a = abs(c);
    if nargin < 4, lo = 0;  hi = numel(c) - 1; end
    lo = max(lo, 1);  hi = min(hi, numel(c) - 2);
    rg = (lo + 1 : hi + 1)';
    k  = rg(find(a(rg) >= thr * max(a(rg)), 1, 'first'));
    k0 = max(k - 3, 2);  [~, j] = max(a(k0 : min(k + 3, numel(a) - 1)));  k = k0 + j - 1;   % local maximum
    d  = a(k - 1) - 2 * a(k) + a(k + 1);
    if d < 0, dl = 0.5 * (a(k - 1) - a(k + 1)) / d; else, dl = 0; end
    lag = k - 1 + dl;
    q = a(k) / median(a(max(1, k - 150) : min(numel(a), k + 150)));      % peak against its neighbourhood
end

function y = warp_linear(x, b, n_ref, Lout)
    % y(n) = x(n + b (n - n_ref)): constant clock mismatch
    y = warp_tau(x, b * ((1 : Lout)' - n_ref), Lout);
end

function y = warp_tau(x, tau, Lout)
    % y(n) = x(n + tau(n)), n = 1 ... Lout, by windowed-sinc interpolation (own code, no resample/interp);
    % tau is taken as constant inside blocks of 64 samples
    P = 16;  beta = 8;  B = 64;  x = x(:);  tau = tau(:);
    off = P + 2048 + ceil(max(abs(tau)));
    xp = [zeros(off, 1); x; zeros(off + Lout, 1)];
    y = zeros(Lout, 1);
    m = (-P + 1 : P)';
    for n0 = 1 : B : Lout
        idx = (n0 : min(n0 + B - 1, Lout))';
        tk = mean(tau(idx));  ti = floor(tk);  fr = tk - ti;
        u = m - fr;
        kern = sinc(u) .* besseli(0, beta * sqrt(max(1 - (u / P) .^ 2, 0))) / besseli(0, beta);
        s0 = idx(1) + ti - (P - 1) + off;
        seg = xp(s0 : s0 + numel(idx) + 2 * P - 2);
        y(idx) = conv(seg, flipud(kern), 'valid');
    end
end

function yq = lin_interp(xp, yp, xq)
    % own piecewise-linear interpolation (held constant outside the nodes)
    xp = xp(:);  yp = yp(:);  yq = zeros(size(xq));
    for k = 1:numel(xq)
        if xq(k) <= xp(1), yq(k) = yp(1);
        elseif xq(k) >= xp(end), yq(k) = yp(end);
        else
            j = find(xp <= xq(k), 1, 'last');
            yq(k) = yp(j) + (yp(j + 1) - yp(j)) * (xq(k) - xp(j)) / (xp(j + 1) - xp(j));
        end
    end
end

function a = align_recording(rec, xplay, fs, margin_ms, mode, Lx)
    % bulk delay (cross-correlation with the noise segment), delay in short windows, then mode = 'off' | 'linear' | 'piecewise' | 'auto'
    % (auto: a line if the slip over the call exceeds 2 samples, otherwise nothing)
    if islogical(mode) || isnumeric(mode), if mode, mode = 'auto'; else, mode = 'off'; end, end
    rec = rec(:);  xplay = xplay(:);
    [lag_n, cc] = lag_est_frac(rec, xplay(fs + 1 : 4 * fs), 0.5);
    a.cc = cc;  a.lag_n = lag_n;  a.Dtot = lag_n - fs;
    a.margin = round(margin_ms * 1e-3 * fs);
    a.Dr = max(floor(a.Dtot) - a.margin, 0);
    % stage 1: delay in 1 s windows of the noise burst (sharp peaks) -> line; stage 2: 2 s windows of the speech, searched only
    % a few samples around that line (weaker peaks), then a refit through all accepted windows
    Pref = mean(xplay(5 * fs + 1 : 15 * fs) .^ 2);
    cent = [];  dl = [];
    for st0 = [1 2 3] * fs
        seg = xplay(st0 + 1 : st0 + fs);
        lo = round(st0 + a.Dtot - 150);  hi = round(st0 + a.Dtot + 150);
        [lg, ~, q] = lag_est_frac(rec, seg, 1.0, lo, hi);
        if q > 6, dl(end + 1) = lg - st0;  cent(end + 1) = st0 + fs / 2; end %#ok<AGROW>
    end
    b1 = 0;  c1 = a.Dtot;
    if numel(dl) >= 2, pf1 = polyfit(cent(:), dl(:), 1);  b1 = pf1(1);  c1 = pf1(2); end
    for st0 = [5 7 9 11 13] * fs
        seg = xplay(st0 + 1 : st0 + 2 * fs);
        if mean(seg .^ 2) < 1e-4 * Pref, continue; end                           % silent window
        pred = c1 + b1 * (st0 + fs);
        [lg, ~, q] = lag_est_frac(rec, seg, 1.0, round(st0 + pred - 8), round(st0 + pred + 8));
        if q > 5 && abs(lg - st0 - pred) <= 3, dl(end + 1) = lg - st0;  cent(end + 1) = st0 + fs; end %#ok<AGROW>   % a peak at the edge of the search range is not a peak
    end
    a.dl = dl(:);  a.cent = cent(:);  a.drift_ppm = 0;  a.resid = 0;  a.maxdev = 0;  b = 0;  pf = [0 0];
    if numel(dl) >= 3
        pf = polyfit(cent(:), dl(:), 1);  b = pf(1);
        dev = polyval(pf, cent(:)) - dl(:);
        a.drift_ppm = 1e6 * b;  a.resid = sqrt(mean(dev .^ 2));  a.maxdev = max(abs(dev));
    end
    pad = 256;
    d_int = zeros(Lx + pad, 1);
    tmp = rec(a.Dr + 1 : min(numel(rec), a.Dr + Lx + pad));
    d_int(1 : numel(tmp)) = tmp;
    a.slip = abs(b) * Lx;                                   % total slip over the call (samples)
    if strcmp(mode, 'auto'), if a.slip > 2, mode = 'linear'; else, mode = 'off'; end, end
    if strcmp(mode, 'piecewise') && numel(dl) < 3, mode = 'off'; end
    if strcmp(mode, 'linear') && b == 0, mode = 'off'; end
    a.comp = ~strcmp(mode, 'off');  a.mode = mode;
    switch mode
        case 'linear'
            a.d_al = warp_linear(d_int, b, 2.5 * fs, Lx);
        case 'piecewise'
            [cs, ic] = sort(cent(:));  ds = dl(:);  ds = ds(ic);
            dn = lin_interp(cs, ds, (1 : Lx)');                    % delay (samples) at every sample of the call
            a.d_al = warp_tau(d_int, dn - lin_interp(cs, ds, 2.5 * fs), Lx);
        otherwise
            a.d_al = d_int(1 : Lx);
    end
end

function dly = model_delay_check(d, x, h, fs)
    % delay (samples) of each 2 s speech window of d relative to the echo predicted by the model h: 0 means the alignment of the
    % training burst still holds; the predicted echo has the same spectrum as d, so unlike a correlation with x there is no bias
    yh = filter(h, 1, x);  L = 10;
    starts = (5 : 2 : 13) * fs;  dly = nan(1, numel(starts));
    Pr = mean(yh(5 * fs + 1 : 15 * fs) .^ 2);
    for w = 1:numel(starts)
        ix = starts(w) + 1 : starts(w) + 2 * fs;
        if mean(yh(ix) .^ 2) < 1e-4 * Pr, continue; end
        c = abs(xcorr_fft(d(ix), yh(ix), L));
        [~, k] = max(c);  k = min(max(k, 2), numel(c) - 1);
        den = c(k - 1) - 2 * c(k) + c(k + 1);  fr = 0;
        if den < 0, fr = 0.5 * (c(k - 1) - c(k + 1)) / den; end
        dly(w) = k - 1 - L + fr;
    end
end

function hs = shift_taps(h, k)
    % h delayed by k samples (k < 0: advanced), same length
    N = numel(h);
    if k >= 0, hs = [zeros(k, 1); h(1 : N - k)]; else, hs = [h(1 - k : N); zeros(-k, 1)]; end
end

function out = ternary(c, a, b)
    if c, out = a; else, out = b; end
end

function savefig_safe(fig, out_dir, name)
    f = fullfile(out_dir, [name '.png']);
    try
        if exist('exportgraphics', 'file') && isgraphics(fig)
            exportgraphics(fig, f, 'Resolution', 200);
        else
            print(fig, f, '-dpng', '-r150');
        end
        fprintf('Saved: %s.png\n', name);
    catch err
        warning('Could not save %s: %s', name, err.message);
    end
end
