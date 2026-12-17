%% Phase 6: The closed loop - howling and its control (Q44 - Q54)
% Digital Echo Canceller for a Hands-Free Sound System
% Requires: phase3_calibrated.mat, phase4_results.mat (h_hat, xA_16k, a_full_16k, s_full_16k),
%           closed_loop.m, notch_filter.m, howl_detect.m, ls_channel.m, adc_model.m
%
% Assumptions (state them in the report):
%  - The loop runs at fs = 16 kHz with the equivalent channels h_A, h_B of Phase 3
%    (DAC + room + ADC), the baseline canceller h_hat of Phase 4 (N = 1024) and D = 1600.
%  - s[n] (ADC output when the far end is silent) is the microphone noise of Phase 3
%    (sigma_v on the fine grid) passed through the near-end ADC model, plus near-end speech.
%  - "Unstable" in the simulations means: e[n] grows > 10 dB above block 1, or x[n] saturates.
clear; close all; clc;
if exist('functions', 'dir'), addpath('functions'); end

load('phase3_calibrated.mat');                       % Fa, fs, h_A, h_B, sigma_v, P_base
load('phase4_results.mat', 'h_hat', 'xA_16k', 'a_full_16k', 's_full_16k');
N   = 1024;   D = 1600;   OSR = P_base.OSR;
h_A = h_A(:);  h_B = h_B(:);  h_hat = h_hat(:);

nfft = 2^16;
f    = (0:nfft/2)' * fs / nfft;
om   = 2*pi*f / fs;
HA   = fft(h_A,   nfft);  HA = HA(1:nfft/2+1);
HB   = fft(h_B,   nfft);  HB = HB(1:nfft/2+1);
Hh   = fft(h_hat, nfft);  Hh = Hh(1:nfft/2+1);

% Microphone noise at the ADC output (fine grid -> near-end ADC), reused by all simulations
rng(60);
s_noise  = adc_model(sigma_v * randn(30*Fa, 1), OSR, P_base.aa, P_base.BA, P_base.GA);
Pv       = mean(s_noise.^2);
noise_dB = 10 * log10(Pv);
fprintf('Microphone noise at the ADC output: %.2f dBFS\n', noise_dB);

%% ========================================================================
%  Q44: Loop analysis (derivation in the report) + numerical check of E(z)
%  ========================================================================
fprintf('\n=== Q44: check of E(z) with a sinusoid in a stable loop ===\n');
f1  = 1000;  w1 = 2*pi*f1/fs;  n1 = 10*fs;  nn = (0:n1-1)';
u1  = 0.01 * cos(w1 * nn);
H1  = exp(-1j*w1*(0:numel(h_A)-1))   * h_A;          % H(e^jw1)
Hh1 = exp(-1j*w1*(0:numel(h_hat)-1)) * h_hat;        % Hhat(e^jw1)
g_pred0 = 1 / max(abs(HA));                          % loop gain 1 at the highest peak
cases44 = {'no canceller, g = 0.5/max|H|', 0,     0.5 * g_pred0; ...
           'canceller, g = 10',            h_hat, 10};
for q = 1:2
    hh_q = cases44{q, 2};  g_q = cases44{q, 3};
    [~, ~, e1] = closed_loop(u1, zeros(n1, 1), h_A, hh_q, g_q, D, 1, 1);
    ii = (n1 - 4*fs + 1 : n1)';
    A_meas = 2 * mean(e1(ii) .* exp(-1j * w1 * (ii - 1)));
    if q == 1, Hd = H1; else, Hd = H1 - Hh1; end
    L1 = g_q * exp(-1j*w1*D) * Hd;
    A_pred = 0.01 * Hd / (1 - L1);
    fprintf('  %-30s |E| measured %.4e, predicted %.4e (error %.3f dB), |L(f1)| = %.4f\n', ...
        cases44{q, 1}, abs(A_meas), abs(A_pred), 20*log10(abs(A_meas)/abs(A_pred)), abs(L1));
end

%% ========================================================================
%  Q45: Frequency response of the room, highest peak, predicted g_crit and howling frequency
%  ========================================================================
fprintf('\n=== Q45: |H(e^jw)| of the baseline room ===\n');
A = abs(HA);
[Amax, im] = max(A);
f_pk = f(im);
lvl_rms  = 10*log10(mean(A.^2));                     % = 10 log10 ||h||^2 = -ERL
lvl_logm = mean(20*log10(A));
fprintf('  highest peak: %.2f dB at %.1f Hz (|H| = %.3f)\n', 20*log10(Amax), f_pk, Amax);
fprintf('  mean level: %.2f dB (rms of |H|), %.2f dB (average of the dB values)\n', lvl_rms, lvl_logm);
fprintf('  peak above the rms level: %.2f dB, above the average dB level: %.2f dB\n', ...
    20*log10(Amax) - lvl_rms, 20*log10(Amax) - lvl_logm);

loc = find(A(2:end-1) > A(1:end-2) & A(2:end-1) >= A(3:end)) + 1;
[~, ord] = sort(A(loc), 'descend');
fprintf('  five highest local maxima (Hz, dB): ');
for q = 1:5, fprintf('(%.0f, %.2f) ', f(loc(ord(q))), 20*log10(A(loc(ord(q))))); end
fprintf('\n');

lo_i = im;  while A(lo_i-1) >= Amax/sqrt(2), lo_i = lo_i - 1; end
hi_i = im;  while A(hi_i+1) >= Amax/sqrt(2), hi_i = hi_i + 1; end
bw3 = f(hi_i) - f(lo_i);
ph  = unwrap(angle(HA));
tg  = -(ph(im+1) - ph(im-1)) / (om(im+1) - om(im-1));
fprintf('  3 dB width of the peak: %.1f Hz; group delay there: %.0f samples (%.1f ms)\n', bw3, tg, 1000*tg/fs);
fprintf('  phase-condition spacing fs/(D+tg) = %.2f Hz -> %.1f phase-matched frequencies inside the peak\n', ...
    fs/(D+tg), bw3/(fs/(D+tg)));
fprintf('  PREDICTION: g_crit = 1/max|H| = %.4f (%.2f dB re 1), howling at %.1f Hz\n', ...
    g_pred0, 20*log10(g_pred0), f_pk);

gcrit0 = find_gcrit(h_A, 0, D, fs, s_noise, [], g_pred0);
fprintf('  simulated g_crit (no canceller): %.4f (%.2f dB re 1/max|H|)\n', gcrit0, 20*log10(gcrit0/g_pred0));

figure('Name', 'Q45: |H| of the baseline room', 'Position', [60 60 950 430]);
plot(f, 20*log10(A), 'b'); hold on; grid on;
yline(lvl_rms, 'k--', 'rms level');
plot(f_pk, 20*log10(Amax), 'ro', 'MarkerSize', 8, 'LineWidth', 1.5);
text(f_pk + 100, 20*log10(Amax), sprintf('highest peak %.2f dB at %.0f Hz', 20*log10(Amax), f_pk));
xlabel('Frequency (Hz)'); ylabel('|H(e^{j\omega})| (dB)'); xlim([0 fs/2]);
title('Q45: frequency response of h[n] (room A, no canceller)');

%% ========================================================================
%  Q46: Loop without canceller and guard: levels, howling frequency, growth rate
%  ========================================================================
fprintf('\n=== Q46: Loop without canceller / guard ===\n');
win = fs/2;  best = -1;  b0 = 1;
for b = 1 : fs/10 : numel(xA_16k) - win + 1
    en = sum(xA_16k(b:b+win-1).^2);
    if en > best, best = en; b0 = b; end
end
T46 = 10 * fs;
u46 = zeros(T46, 1);  u46(1:win) = xA_16k(b0 : b0+win-1);

rel46 = [-6 -1 1 6];
figure('Name', 'Q46: level of d[n]', 'Position', [60 60 950 450]); hold on; grid on;
tF46 = ((1:T46/D)' - 0.5) * D / fs;
for q = 1:numel(rel46)
    g46 = gcrit0 * 10^(rel46(q)/20);
    [~, d46] = closed_loop(u46, s_noise(1:T46), h_A, 0, g46, D, 1, 1);
    L46 = frame_level(d46, D);
    plot(tF46, L46, 'LineWidth', 1.2, 'DisplayName', sprintf('g_{crit} %+d dB', rel46(q)));
    seg = d46(end - 2*fs + 1 : end) .* (0.5 - 0.5*cos(2*pi*(0:2*fs-1)'/(2*fs)));
    S = abs(fft(seg, 2^18));  [~, kk] = max(S(1:2^17));
    fprintf('  g = g_crit %+d dB: level in the last second %.1f dB, strongest tone %.1f Hz\n', ...
        rel46(q), mean(L46(end-9:end)), (kk-1) * fs / 2^18);
end
xlabel('Time (s)'); ylabel('Level of d[n] (dB, 100 ms frames)'); legend('Location', 'best');
title('Q46: no canceller, no guard (0.5 s of speech, then silence)');
fprintf('  Compare with Q23 (Phase 2): g_crit = %.4f (%.2f dB), tone at %.1f Hz\n', gcrit0, 20*log10(gcrit0), f_pk);

fprintf('  Growth rate starting from noise:\n');
fprintf('  %8s | %12s | %12s | %20s\n', 'g/g_crit', 'measured', 'simple 20log(g|H|) fs/D', 'with group delay: fs/(D+tg)');
for gdb = [1 3 6]
    g46 = gcrit0 * 10^(gdb/20);
    [~, dg] = closed_loop(zeros(T46, 1), s_noise(1:T46), h_A, 0, g46, D, 1, 1);
    Lg  = frame_level(dg, D);
    sel = find(Lg > noise_dB + 8 & Lg < -12);
    if numel(sel) >= 3
        pfit = polyfit((sel - 0.5) * D / fs, Lg(sel), 1);  rate = pfit(1);
    else
        rate = NaN;
    end
    gl = 20*log10(g46 * Amax);
    fprintf('  %+6d dB | %8.1f dB/s | %17.1f dB/s | %20.1f dB/s\n', gdb, rate, gl*fs/D, gl*fs/(D+tg));
end
fprintf(['  The measured rate is below the simple prediction: the howl grows at the pole closest to the unit circle,\n' ...
         '  not exactly at the peak, and the group delay of the resonance adds to the loop delay D.\n']);

%% ========================================================================
%  Q47: Toy loop h = [0 0.7 0 -0.5 0.3], D = 8
%  ========================================================================
fprintf('\n=== Q47: Toy loop ===\n');
h_toy = [0 0.7 0 -0.5 0.3]';   D_toy = 8;   L_toy = numel(h_toy);
pol   = @(g) [1, zeros(1, D_toy-1), -g * h_toy'];
rad   = @(g) max(abs(roots(pol(g))));

lo = 0.01;  hi = 5;
for it = 1:60
    mid = (lo + hi)/2;
    if rad(mid) > 1, hi = mid; else, lo = mid; end
end
gc_poles = (lo + hi)/2;

wg  = linspace(0, pi, 200001)';
Hw  = exp(-1j * wg * (0:L_toy-1)) * h_toy;
L1  = Hw .* exp(-1j * wg * D_toy);
imL = imag(L1);  reL = real(L1);
cand = zeros(0, 2);
for q = find(imL(1:end-1) .* imL(2:end) <= 0)'
    den = imL(q) - imL(q+1);
    if den == 0, tt = 0; else, tt = imL(q) / den; end
    rr = reL(q) + tt * (reL(q+1) - reL(q));
    ww = wg(q)  + tt * (wg(q+1)  - wg(q));
    if rr > 0, cand(end+1, :) = [1/rr, ww]; end %#ok<SAGROW>
end
cand = sortrows(cand);
gc_freq = cand(1, 1);  w_crit = cand(1, 2);

zc = roots(pol(gc_poles));  [~, ic] = max(abs(zc));
fprintf('  g_crit from the poles: %.4f | from the frequency response (phase condition arg L = 0): %.4f\n', gc_poles, gc_freq);
fprintf('  1/max|H| = %.4f (lower bound: ignores the phase condition)\n', 1/max(abs(Hw)));
fprintf('  critical pole angle %.4f rad = howling frequency %.4f of fs (frequency response: %.4f rad)\n', ...
    abs(angle(zc(ic))), abs(angle(zc(ic)))/(2*pi), w_crit);

figure('Name', 'Q47: closed-loop poles of the toy loop', 'Position', [60 60 1050 380]);
th = linspace(0, 2*pi, 400);
for q = 1:3
    fac = [0.6 1 1.4];  gq = fac(q) * gc_poles;  zq = roots(pol(gq));
    subplot(1, 3, q);
    plot(cos(th), sin(th), 'k:'); hold on; grid on; axis equal;
    plot(real(zq), imag(zq), 'rx', 'MarkerSize', 8, 'LineWidth', 1.5);
    xlim([-1.3 1.3]); ylim([-1.3 1.3]); xlabel('Re z'); ylabel('Im z');
    title(sprintf('g = %.1f g_{crit}: max|z| = %.4f', fac(q), max(abs(zq))));
end

for fac = [1.4 0.6]
    gq = fac * gc_poles;
    uq = zeros(400, 1);  uq(1) = 1e-6;
    [~, dq] = closed_loop(uq, zeros(400, 1), h_toy, 0, gq, D_toy, 1, 1);
    env = max(abs(reshape(dq, D_toy, [])), [], 1)';
    kb  = (1:numel(env))';
    ok  = kb > 8 & env > 1e-12 & env < 0.1;
    pfit = polyfit(kb(ok), 20*log10(env(ok)), 1);
    fprintf('  g = %.1f g_crit: simulated growth %.4f dB/sample | poles: 20log10 max|z| = %.4f dB/sample\n', ...
        fac, pfit(1)/D_toy, 20*log10(rad(gq)));
end

%% ========================================================================
%  Q48: Gain margin with the canceller
%  ========================================================================
fprintf('\n=== Q48: Stability margin with the canceller ===\n');
Hd = HA - Hh;
gc_c_pred = 1 / max(abs(Hd));
fprintf('  max|H| = %.3f, max|H - Hhat| = %.5f -> max stable gain rises from %.3f to %.1f: %.1f dB\n', ...
    max(abs(HA)), max(abs(Hd)), g_pred0, gc_c_pred, 20*log10(gc_c_pred/g_pred0));
mis_base = calc_misalignment(h_A, h_hat);
fprintf('  misalignment of the baseline estimate: %.2f dB\n', mis_base);

figure('Name', 'Q48: |H| and |H - Hhat|', 'Position', [60 60 950 430]);
plot(f, 20*log10(abs(HA)), 'b'); hold on; grid on;
plot(f, 20*log10(abs(Hd) + eps), 'r');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)'); xlim([0 fs/2]);
legend('|H|', '|H - H_{hat}|', 'Location', 'best');
title('Q48: room response and error of the estimate');

gc_c = find_gcrit(h_A, h_hat, D, fs, s_noise, [], gc_c_pred);
fprintf('  simulated g_crit with the canceller: %.1f (margin %.1f dB over the loop without canceller)\n', ...
    gc_c, 20*log10(gc_c/gcrit0));
T48 = 12 * fs;
tests48 = {'no canceller, g = 1', 0, 1; 'canceller, g = 1', h_hat, 1; 'canceller, g = 10', h_hat, 10; ...
           'canceller, g_crit - 1.5 dB', h_hat, gc_c*10^(-1.5/20); 'canceller, g_crit + 1.5 dB', h_hat, gc_c*10^(1.5/20)};
for q = 1:size(tests48, 1)
    tf = is_unstable_run(zeros(T48, 1), s_noise(1:T48), h_A, tests48{q, 2}, tests48{q, 3}, D, []);
    fprintf('  %-30s -> %s\n', tests48{q, 1}, ternary(tf, 'HOWLS', 'stable'));
end

fprintf('  %8s | %14s | %18s | %18s\n', 'M/N', 'misalign. (dB)', 'margin gain (dB)', 'predicted: -misal.');
for ratio = [2 8 32]
    rng(480 + ratio);
    Mk = ratio * N;
    xk = 0.25 * randn(Mk, 1);
    yk = filter(h_A, 1, xk);
    dk = yk + sqrt(mean(yk.^2) / 10^(30/10)) * randn(Mk, 1);
    hk = ls_channel(xk, dk, N, 0);
    Hk = fft(hk, nfft);  Hk = Hk(1:nfft/2+1);
    mk = calc_misalignment(h_A, hk);
    gain_k = 20*log10(max(abs(HA)) / max(abs(HA - Hk)));
    fprintf('  %8d | %14.2f | %18.2f | %18.2f\n', ratio, mk, gain_k, -mk);
end
fprintf('  The error spectrum is noise-like, like |H|, so both have similar peak-to-rms ratios: margin gain = -misalignment.\n');

%% ========================================================================
%  Q49: Stale estimate after the room change
%  ========================================================================
fprintf('\n=== Q49: Room B with the estimate of room A ===\n');
Hdb = HB - Hh;
[mB, iB]   = max(abs(HB));
[mBd, iBd] = max(abs(Hdb));
fprintf('  max|H_B| = %.3f (%.1f Hz) | max|H_B - Hhat_A| = %.3f (%.1f Hz)\n', mB, f(iB), mBd, f(iBd));
fprintf('  g_crit without canceller %.3f, with stale canceller %.3f -> the stale estimate is %.1f dB WORSE than none\n', ...
    1/mB, 1/mBd, 20*log10(mBd/mB));
Lmin = min(numel(h_A), numel(h_B));
fprintf('  correlation of h_A and h_B: %.3f -> |H_B - Hhat_A|^2 ~ |H_B|^2 + |H_A|^2 (power adds)\n', ...
    (h_A(1:Lmin)' * h_B(1:Lmin)) / (norm(h_A) * norm(h_B)));
Ab = abs(Hdb);  locb = find(Ab(2:end-1) > Ab(1:end-2) & Ab(2:end-1) >= Ab(3:end)) + 1;
[~, o2] = sort(Ab(locb), 'descend');
fprintf('  highest peaks of |H_B - Hhat_A| (Hz): %s\n', mat2str(round(f(locb(o2(1:5)))', 0)));

T49 = 12 * fs;  n_sw49 = 4 * fs;
u49 = xA_16k(1:T49);
opt49 = struct('h2', h_B, 'n_sw', n_sw49);
[x49, d49, e49] = closed_loop(u49, s_noise(1:T49), h_A, h_hat, 1, D, 1, 1, opt49);
L49 = frame_level(e49, D);
nbk = numel(L49);  st = []; k_det = NaN; f_det = NaN;
for k = 1:nbk
    [hw, f0, st] = howl_detect(e49((k-1)*D+1 : k*D), st, fs);
    if hw && k > n_sw49/D && isnan(k_det), k_det = k; f_det = f0; end
end
k_sat = find((1:nbk)' > n_sw49/D & L49 > -20, 1);
seg = e49(end - 2*fs + 1 : end) .* (0.5 - 0.5*cos(2*pi*(0:2*fs-1)'/(2*fs)));
S = abs(fft(seg, 2^18));  [~, kk] = max(S(1:2^17));
fprintf('  room changes at t = %.1f s; howl detected at %.1f s (%.1f Hz); level above -20 dBFS from %.1f s; final tone %.1f Hz\n', ...
    n_sw49/fs, k_det*D/fs, f_det, k_sat*D/fs, (kk-1)*fs/2^18);
fprintf('  clipped samples of x: %d (%.2f s)\n', sum(abs(x49) >= 1), sum(abs(x49) >= 1)/fs);

figure('Name', 'Q49: stale estimate', 'Position', [60 60 1000 640]);
subplot(2,1,1);
plot(f, 20*log10(abs(HB)), 'b'); hold on; grid on;
plot(f, 20*log10(abs(Hdb)), 'r');
xlabel('Frequency (Hz)'); ylabel('Magnitude (dB)'); xlim([0 fs/2]);
legend('|H_B|', '|H_B - H_{hat,A}|'); title('Q49: room B with the old estimate');
subplot(2,1,2);
plot(((1:nbk)' - 0.5) * D / fs, L49, 'k'); grid on; xline(n_sw49/fs, 'r--', 'room change');
xlabel('Time (s)'); ylabel('Level of e[n] (dB)'); title('Q49: call with g = 1, room changes at 4 s');

%% ========================================================================
%  Q50: Notch filter
%  ========================================================================
fprintf('\n=== Q50: Notch filter, f0 = 1 kHz ===\n');
for rr = [0.90 0.98]
    [bq, aq] = notch_filter(1000, rr, fs);
    [Hn, fn] = freqz(bq, aq, 2^16, fs);
    An = abs(Hn);  i0 = find(fn >= 1000, 1);
    li = i0;  while An(li-1) < 1/sqrt(2), li = li - 1; end
    ri = i0;  while An(ri+1) < 1/sqrt(2), ri = ri + 1; end
    bw_meas = fn(ri) - fn(li);
    fprintf('  r = %.2f: -3 dB bandwidth measured %.1f Hz, formula (1-r) fs/pi = %.1f Hz; gain at 0 Hz %.4f, at fs/2 %.4f\n', ...
        rr, bw_meas, (1 - rr) * fs / pi, abs(polyval(bq, 1)/polyval(aq, 1)), abs(polyval(bq, -1)/polyval(aq, -1)));

    figure('Name', sprintf('Q50: notch r = %.2f', rr), 'Position', [60 60 1100 380]);
    subplot(1, 3, 1);
    plot(cos(th), sin(th), 'k:'); hold on; grid on; axis equal;
    plot(real(roots(bq)), imag(roots(bq)), 'bo', 'MarkerSize', 8, 'LineWidth', 1.5);
    plot(real(roots(aq)), imag(roots(aq)), 'rx', 'MarkerSize', 8, 'LineWidth', 1.5);
    xlabel('Re z'); ylabel('Im z'); title(sprintf('Poles and zeros, r = %.2f', rr));
    subplot(1, 3, 2);
    plot(fn, 20*log10(An + eps)); grid on; ylim([-40 5]);
    xlabel('Frequency (Hz)'); ylabel('|H| (dB)'); title('Magnitude response');
    subplot(1, 3, 3);
    stem(0:199, filter(bq, aq, [1; zeros(199, 1)]), 'filled', 'MarkerSize', 3); grid on;
    xlabel('n'); ylabel('h[n]'); title('Impulse response');

    y_sp = filter(bq, aq, xA_16k);
    fprintf('          speech energy removed by this notch: %.3f %% (ringing time constant 1/(1-r) = %.0f samples = %.1f ms)\n', ...
        100*(1 - sum(y_sp.^2)/sum(xA_16k.^2)), 1/(1-rr), 1000/((1-rr)*fs));
end
[bq, aq] = notch_filter(1000, 1.02, fs);
hq = filter(bq, aq, [1; zeros(299, 1)]);
fprintf('  r = 1.02 (> 1): poles outside the unit circle, |h[299]| = %.1f (grows like r^n) -> unstable\n', abs(hq(end)));

%% ========================================================================
%  Q51: Notches placed at the strongest remaining loop mode (no canceller)
%  ========================================================================
fprintf('\n=== Q51: Maximum stable gain against the number of notches ===\n');
r51  = 0.995;    nmax = 8;
GH   = HA;  sos51 = zeros(0, 6);  f_notch = zeros(nmax, 1);
gmax_pred = zeros(nmax+1, 1);   gmax_pred(1) = 1 / max(abs(GH));
zi = exp(-1j * om);
for q = 1:nmax
    [~, ip] = max(abs(GH));  f_notch(q) = f(ip);
    [bq, aq] = notch_filter(f_notch(q), r51, fs);
    sos51 = [sos51; bq(:)', aq(:)']; %#ok<AGROW>
    Gq = (bq(1) + bq(2)*zi + bq(3)*zi.^2) ./ (aq(1) + aq(2)*zi + aq(3)*zi.^2);
    GH = GH .* Gq;
    gmax_pred(q+1) = 1 / max(abs(GH));
end
gmax_sim = zeros(nmax+1, 1);
for q = 0:nmax
    if q == 0, sos_q = []; else, sos_q = sos51(1:q, :); end
    gmax_sim(q+1) = find_gcrit(h_A, 0, D, fs, s_noise, sos_q, gmax_pred(q+1));
end
g_test = gcrit0 * 10^(2/20);
fprintf('  notch frequencies (Hz): %s\n', mat2str(round(f_notch', 0)));
fprintf('  %9s | %24s | %24s | %s\n', 'notches', 'max stable gain, pred (dB)', 'simulated (dB re g_crit)', 'loop at g_crit + 2 dB');
for q = 0:nmax
    if q == 0, sos_q = []; else, sos_q = sos51(1:q, :); end
    tf = is_unstable_run(zeros(12*fs, 1), s_noise(1:12*fs), h_A, 0, g_test, D, sos_q);
    fprintf('  %9d | %24.2f | %24.2f | %s\n', q, 20*log10(gmax_pred(q+1)/gcrit0), ...
        20*log10(gmax_sim(q+1)/gcrit0), ternary(tf, 'howls', 'stable'));
end
figure('Name', 'Q51: gain margin vs notches', 'Position', [100 100 800 420]);
plot(0:nmax, 20*log10(gmax_pred/gcrit0), 'bo--', 'LineWidth', 1.3); hold on; grid on;
plot(0:nmax, 20*log10(gmax_sim/gcrit0), 'rs-', 'LineWidth', 1.3);
yline(2, 'k:', '2 dB above g_{crit}');
xlabel('Number of notches'); ylabel('Maximum stable gain (dB re g_{crit} without notch)');
legend('1/max|G H| (prediction)', 'simulation', 'Location', 'northwest');
title(sprintf('Q51: notches of r = %.3f at the strongest remaining mode', r51));

%% ========================================================================
%  Q52: Howling detector - features, thresholds, false alarms, delays
%  ========================================================================
fprintf('\n=== Q52: Howling detector ===\n');
n_tot = floor(min([numel(a_full_16k), numel(s_full_16k), 120*fs]) / D) * D;
ua  = a_full_16k(1:n_tot);
sa  = s_full_16k(1:n_tot);
sa2 = circshift(sa, round(37*fs));
fprintf('  test material per scenario: %.1f s of conversation\n', n_tot/fs);

scen = {'canceller, g = 1, speakers take turns',      h_A, h_hat, 1,                      sa; ...
        'canceller, g = 1, double talk',              h_A, h_hat, 1,                      sa2; ...
        'no canceller, g = g_crit - 6 dB',            h_A, 0,     gcrit0*10^(-6/20),      sa; ...
        'no canceller, g = g_crit - 3 dB, double talk', h_A, 0,   gcrit0*10^(-3/20),      sa2; ...
        'no canceller, g = g_crit - 1.5 dB (stress)', h_A, 0,     gcrit0*10^(-1.5/20),    sa};
nsc = size(scen, 1);
diag_ok = struct('C', [], 'run', [], 'slope', [], 'r2', [], 'howl', false(0,1), 'sig', false(0,1));
fa_frames = zeros(nsc, 1);  fa_events = zeros(nsc, 1);
for q = 1:nsc
    [~, ~, e_q] = closed_loop(ua, scen{q, 5}, scen{q, 2}, scen{q, 3}, scen{q, 4}, D, 1, 1);
    nbq = n_tot / D;  st = [];  hw_q = false(nbq, 1);
    for k = 1:nbq
        fr = e_q((k-1)*D+1 : k*D);
        [hw_q(k), ~, st] = howl_detect(fr, st, fs);
        dg = st.diag;
        diag_ok.C(end+1, 1)     = dg.C;      diag_ok.run(end+1, 1)  = dg.run;
        diag_ok.slope(end+1, 1) = dg.slope;  diag_ok.r2(end+1, 1)   = dg.r2;
        diag_ok.howl(end+1, 1)  = hw_q(k);   diag_ok.sig(end+1, 1)  = mean(fr.^2) > 3 * Pv;
    end
    fa_frames(q) = sum(hw_q);
    fa_events(q) = sum(diff([false; hw_q]) == 1);
    fprintf('  %-46s false alarms: %d frames, %d events\n', scen{q, 1}, fa_frames(q), fa_events(q));
end
fprintf('  TOTAL false alarms over %.0f s of howling-free conversation: %d frames, %d events\n', ...
    nsc * n_tot / fs, sum(fa_frames), sum(fa_events));

cfg52 = {'room A, no canceller',      h_A, 0; ...
         'room B, no canceller',      h_B, 0; ...
         'room A, canceller',         h_A, h_hat; ...
         'room B, stale canceller',   h_B, h_hat};
gdb_list = [1.5 3 6];
T52 = 16 * fs;  nb52 = T52 / D;  t_on = 4;
dg_h = struct('C', [], 'run', [], 'slope', [], 'r2', []);
delay_list = [];  n_det = 0;  n_on = 0;
fprintf('  %-26s %7s | %9s | %9s | %12s | %s\n', 'onset', 'g/g_crit', 'f_det(Hz)', 'f_pred(Hz)', 'delay (s)', 'x at full scale before detection (s)');
for ic = 1:size(cfg52, 1)
    hq = cfg52{ic, 2};  hhq = cfg52{ic, 3};
    if any(hhq ~= 0), Hq = fft(hq, nfft) - fft(hhq, nfft); else, Hq = fft(hq, nfft); end
    Hq = Hq(1:nfft/2+1);  [mq, iq] = max(abs(Hq));
    gc_q = find_gcrit(hq, hhq, D, fs, s_noise, [], 1/mq);
    for gdb = gdb_list
        n_on = n_on + 1;
        gv = [gc_q * 10^(-6/20) * ones(t_on*fs/D, 1); gc_q * 10^(gdb/20) * ones(nb52 - t_on*fs/D, 1)];
        uq = zeros(T52, 1);  sp = 1 + 2*fs;  uq(sp : sp + fs/2 - 1) = xA_16k(b0 : b0 + fs/2 - 1);
        [x_q, ~, e_q] = closed_loop(uq, s_noise(1:T52), hq, hhq, gv, D, 1, 1);
        st = [];  k_det = NaN;  f_d = NaN;
        for k = 1:nb52
            [hw, f0, st] = howl_detect(e_q((k-1)*D+1 : k*D), st, fs);
            dg = st.diag;
            if k > t_on*fs/D
                dg_h.C(end+1, 1) = dg.C;  dg_h.run(end+1, 1) = dg.run;
                dg_h.slope(end+1, 1) = dg.slope;  dg_h.r2(end+1, 1) = dg.r2;
            end
            if hw && k > t_on*fs/D && isnan(k_det), k_det = k; f_d = f0; end
        end
        if ~isnan(k_det)
            n_det = n_det + 1;
            dly = k_det * D / fs - t_on;  delay_list(end+1) = dly; %#ok<SAGROW>
            xfs = sum(abs(x_q(1 : k_det*D)) >= 1) / fs;
        else
            dly = NaN;  xfs = NaN;
        end
        fprintf('  %-26s %+5.1f dB | %9.1f | %9.1f | %12.2f | %.2f\n', cfg52{ic, 1}, gdb, f_d, f(iq), dly, xfs);
    end
end
fprintf('  detected %d of %d howling onsets; delay after the loop gain exceeds g_crit: median %.2f s, max %.2f s\n', ...
    n_det, n_on, median(delay_list), max(delay_list));

pct = @(v, p) pctl(v(~isnan(v)), p);
cls = {'noise-only frames',            ~diag_ok.sig; ...
       'speech / echo frames (no howl)', diag_ok.sig};
fprintf('  Features (concentration C = power within +-30 Hz of the strongest peak / in-band power):\n');
fprintf('  %-34s %8s | %6s %6s %6s %6s %6s | %12s\n', 'class', 'frames', 'p50', 'p90', 'p99', 'p99.9', 'max', 'C>=0.45 / run>=4');
for q = 1:2
    m = cls{q, 2};  v = diag_ok.C(m);
    fprintf('  %-34s %8d | %6.2f %6.2f %6.2f %6.2f %6.2f | %6d / %d\n', cls{q, 1}, sum(m), ...
        pct(v, 50), pct(v, 90), pct(v, 99), pct(v, 99.9), max(v), sum(v >= 0.45), sum(diag_ok.run(m) >= 4));
end
v = dg_h.C;
fprintf('  %-34s %8d | %6.2f %6.2f %6.2f %6.2f %6.2f | %6d / %d\n', 'howling (all frames after onset)', numel(v), ...
    pct(v, 50), pct(v, 90), pct(v, 99), pct(v, 99.9), max(v), sum(v >= 0.45), sum(dg_h.run >= 4));
ok4 = diag_ok.run >= 4;
fprintf('  Growth stage on frames with a tonal run of >= 4 frames at a fixed frequency:\n');
fprintf('    non-howling frames: %d with run >= 4, of which slope >= 0.5 dB/frame and R^2 >= 0.9: %d\n', ...
    sum(ok4), sum(ok4 & diag_ok.slope >= 0.5 & diag_ok.r2 >= 0.9));
h4 = dg_h.run >= 4;
fprintf('    howling frames   : %d with run >= 4, of which slope >= 0.5 dB/frame and R^2 >= 0.9: %d\n', ...
    sum(h4), sum(h4 & dg_h.slope >= 0.5 & dg_h.r2 >= 0.9));

%% ========================================================================
%  Q53: Complete system, 16 s call with g = 1, four reactions
%  ========================================================================
fprintf('\n=== Q53: Complete call with four reactions ===\n');
cfg53 = struct('fs', fs, 'D', D, 'N', N, 'g', 1, 'T', 16, 't_change', 8, 'train_blocks', 20, 'r_notch', 0.98);
fe53 = xA_16k(1 : 14*fs);
u53  = [zeros(2*fs, 1); fe53];
win = 2*fs;  best = -1;  b2 = 1;
for b = 1 : fs/2 : numel(s_full_16k) - win + 1
    en = sum(s_full_16k(b:b+win-1).^2);
    if en > best, best = en; b2 = b; end
end
s53 = s_noise(1 : 16*fs);
s53(6*fs+1 : 8*fs) = s_full_16k(b2 : b2 + win - 1);
rng(61);  nz53 = 0.25 * randn(16*fs, 1);

reactions = {'none', 'notch', 'loss', 'retrain'};
labels53  = {'no reaction', 'notch at detected f_0', '12 dB loss in the send path', 'mute, retrain 2 s, resume'};
res53 = cell(4, 1);  met53 = cell(4, 1);
for q = 1:4
    res53{q} = complete_call(u53, s53, nz53, h_A, h_B, reactions{q}, cfg53);
    met53{q} = call_metrics(res53{q}, cfg53, reactions{q});
end

fprintf('  %-30s | %5s | %12s | %10s | %10s | %9s | %s\n', 'reaction', 'FA', 'x full scale', 'ERLE pre', 'ERLE post', 'resume', 'verdict');
for q = 1:4
    m = met53{q};
    fprintf('  %-30s | %5d | %9.2f s | %7.1f dB | %7.1f dB | %7.1f s | %s\n', labels53{q}, m.fa, m.fullscale, ...
        m.erle_pre, m.erle_post, m.t_resume, m.verdict);
end
for q = 1:4
    m = met53{q};
    fprintf('  %-30s : spec 1 %s, spec 2 %s, spec 3 %s; first detection after the change at %.2f s\n', labels53{q}, ...
        ternary(m.ok1, 'ok', 'FAIL'), ternary(m.ok2, 'ok', 'FAIL'), ternary(m.ok3, 'ok', 'FAIL'), m.t_detect);
end

figure('Name', 'Q53: level of e[n] for four reactions', 'Position', [60 60 1000 800]);
for q = 1:4
    subplot(4, 1, q);
    Le = frame_level(res53{q}.e, D);
    plot(((1:numel(Le))' - 0.5) * D / fs, Le, 'k'); hold on; grid on;
    xline(8, 'r--');
    if ~isempty(res53{q}.events), xline(res53{q}.events(1, 1) * D / fs, 'm:'); end
    if ~isnan(res53{q}.resume_blk), xline((res53{q}.resume_blk - 1) * D / fs, 'g-'); end
    ylabel('e (dB)'); ylim([-60 10]); title(labels53{q});
    if q == 4, xlabel('Time (s)'); end
end
sgtitle('Q53: level of e[n] (red: room change, magenta: first detection after training, green: resume)');

%% ========================================================================
%  Q54: Restoring the canceller without a training burst (NLMS during far-end speech)
%  ========================================================================
fprintf('\n=== Q54: NLMS adaptation instead of a retraining burst ===\n');
x54 = [nz53(1 : 2*fs); fe53];
yA = filter(h_A, 1, x54);  yB = filter(h_B, 1, x54);
d54 = min(max([yA(1 : 8*fs); yB(8*fs+1 : end)] + s53, -1), 1);
h0  = ls_channel(x54(1 : 2*fs), d54(1 : 2*fs), N, 0);
e_fr = d54 - filter(h0, 1, x54);
mu = 0.5;  delta = 1e-2;  geigel = 0.5;
[e_nl, hsnap] = nlms_run(x54, d54, N, mu, delta, h0, 2*fs + 1, geigel, fs/2);
t_snap = (1:size(hsnap, 2)) * 0.5;
mis_t  = zeros(size(t_snap));
for q = 1:numel(t_snap)
    if t_snap(q) <= 8, ht = h_A; else, ht = h_B; end
    mis_t(q) = calc_misalignment(ht, hsnap(:, q));
end
W = fs/2;  tw = (1 : fs/10 : numel(x54) - W + 1);
erle_fr = zeros(size(tw));  erle_nl = zeros(size(tw));
for q = 1:numel(tw)
    ii = tw(q) : tw(q) + W - 1;
    erle_fr(q) = 10*log10(sum(d54(ii).^2) / sum(e_fr(ii).^2));
    erle_nl(q) = 10*log10(sum(d54(ii).^2) / sum(e_nl(ii).^2));
end
t_end = (tw + W - 1) / fs;
single = ~(t_end > 6 & t_end - 0.5 < 8) & t_end > 3;
pre = 10*log10(sum(d54(3*fs+1 : 6*fs).^2) / sum(e_nl(3*fs+1 : 6*fs).^2));
post = single & t_end - 0.5 >= 8;
k_rec = find(post & erle_nl >= pre - 3, 1);
fprintf('  ERLE before the change (3-6 s): %.1f dB (NLMS), frozen canceller after the change: %.1f dB\n', ...
    pre, mean(erle_fr(post & t_end > 9 & t_end < 12)));
if ~isempty(k_rec)
    fprintf('  NLMS (mu = %.1f, Geigel threshold %.1f): ERLE back within 3 dB of the pre-change value %.1f s after the change\n', ...
        mu, geigel, t_end(k_rec) - 8);
else
    fprintf('  NLMS (mu = %.1f): ERLE did not return to within 3 dB of the pre-change value in this run\n', mu);
end
fprintf('  final misalignment against room B: %.1f dB (frozen: %.1f dB)\n', mis_t(end), ...
    calc_misalignment(h_B, h0));

figure('Name', 'Q54: NLMS tracking', 'Position', [60 60 1000 600]);
subplot(2,1,1);
plot(t_end(single), erle_fr(single), 'r', 'LineWidth', 1.2); hold on; grid on;
plot(t_end(single), erle_nl(single), 'b', 'LineWidth', 1.2);
xline(8, 'k--', 'room change'); xlabel('Time (s)'); ylabel('ERLE (dB, 0.5 s windows)');
legend('frozen canceller (Q40)', 'NLMS, adapting during far-end speech', 'Location', 'best');
title('Q54: ERLE in far-end single talk');
subplot(2,1,2);
plot(t_snap, mis_t, 'b', 'LineWidth', 1.2); grid on; xline(8, 'k--');
xlabel('Time (s)'); ylabel('Misalignment (dB)'); title('Misalignment of the NLMS filter');

%% ========================================================================
%  Save results
%  ========================================================================
save('phase6_results.mat', 'gcrit0', 'gc_c', 'f_pk', 'gmax_pred', 'gmax_sim', ...
     'f_notch', 'res53', 'met53', 'erle_fr', 'erle_nl', 'mis_t', 't_snap');
fprintf('\nSaved phase6_results.mat.\n');
%% Save all figures to the report folder
outDir = 'D:\signal_project\Signals_project_report\phase_6';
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
%  LOCAL FUNCTIONS (Phase 6 only — shared models come from repo functions/)
%  ========================================================================
function out = ternary(c, a, b)
    if c, out = a; else, out = b; end
end

function M_dB = calc_misalignment(h_true, h_hat)
    L  = max(numel(h_true), numel(h_hat));
    h1 = [h_true(:); zeros(L - numel(h_true), 1)];
    h2 = [h_hat(:);  zeros(L - numel(h_hat),  1)];
    M_dB = 10 * log10(sum((h1 - h2).^2) / sum(h1.^2));
end

function L = frame_level(z, Lf)
    nF = floor(numel(z) / Lf);
    L  = 10 * log10(mean(reshape(z(1:nF*Lf).^2, Lf, nF), 1)' + 1e-12);
end

function tf = is_unstable(x, e, Lf)
    L  = frame_level(e, Lf);
    tf = (mean(L(end-19:end)) - L(1) > 10) || (mean(abs(x(end-20*Lf+1:end)) >= 0.99) > 0.1);
end

function tf = is_unstable_run(u, s, h, hhat, g, D, sos)
    if isempty(sos)
        [xx, ~, ee] = closed_loop(u, s, h, hhat, g, D, 1, 1);
    else
        [xx, ~, ee] = closed_loop(u, s, h, hhat, g, D, sos, []);
    end
    tf = is_unstable(xx, ee, D);
end

function gc = find_gcrit(h, hhat, D, fs, sn, sos, g_pred)
    n = 12 * fs;  u = zeros(n, 1);  s = 1e-3 * sn(1:n);
    f_un = @(gdb) is_unstable_run(u, s, h, hhat, g_pred * 10^(gdb/20), D, sos);
    lo = -6;  hi = 6;
    while ~f_un(hi), hi = hi + 6; if hi > 60, error('find_gcrit: no instability found'); end, end
    while  f_un(lo), lo = lo - 6; if lo < -60, error('find_gcrit: no stable gain found'); end, end
    while hi - lo > 0.1
        mid = (lo + hi) / 2;
        if f_un(mid), hi = mid; else, lo = mid; end
    end
    gc = g_pred * 10^(((lo + hi)/2) / 20);
end

function p = pctl(v, q)
    v = sort(v(:));
    if isempty(v), p = NaN; return; end
    p = v(max(1, min(numel(v), ceil(q/100 * numel(v)))));
end

function h = ls_channel_hist(x, d, i0, i1, N, lambda)
    assert(i0 >= N, 'ls_channel_hist: need N-1 samples of history before i0');
    X  = toeplitz(x(i0:i1), x(i0:-1:i0-N+1));
    dw = d(i0:i1);
    if lambda > 0
        h = [X; sqrt(lambda) * eye(N)] \ [dw; zeros(N, 1)];
    else
        h = X \ dw;
    end
end

function [rb, zq] = guard_step(sos, zq, eb)
    rb = eb;
    for q = 1:size(sos, 1)
        [rb, zq(:, q)] = filter(sos(q, 1:3), sos(q, 4:6), rb, zq(:, q));
    end
end

function out = complete_call(u, s, nz, hA, hB, reaction, cfg)
    fs = cfg.fs;  D = cfg.D;  N = cfg.N;  g = cfg.g;
    n  = cfg.T * fs;  nbk = n / D;
    x = zeros(n, 1);  d = zeros(n, 1);  e = zeros(n, 1);  r = zeros(n, 1);
    hcur = hA;  Lh = numel(hA);
    hhat = zeros(N, 1);
    mode = 1;  cnt = 0;
    det_state = [];
    sos = zeros(0, 6);  zq = zeros(2, 0);  loss = 1;
    events = zeros(0, 2);  resume_blk = NaN;  retrain_blk = NaN;
    live = false(nbk, 1);

    for k = 1:nbk
        idx = (k-1)*D + 1 : k*D;
        if idx(1) - 1 == cfg.t_change * fs, hcur = hB; end
        live(k) = (mode == 2 || mode == 4);

        if mode == 1 || mode == 3
            xb = min(max(nz(idx), -1), 1);
        else
            if k == 1, rprev = zeros(D, 1); else, rprev = r(idx - D); end
            xb = min(max(u(idx) + g * rprev, -1), 1);
        end
        x(idx) = xb;

        a0  = max(1, idx(1) - Lh + 1);
        seg = x(a0 : idx(end));
        yb  = conv(seg, hcur);   yb = yb(idx(1) - a0 + 1 : idx(1) - a0 + D);
        yh  = conv(seg, hhat);   yh = yh(idx(1) - a0 + 1 : idx(1) - a0 + D);
        db  = min(max(yb + s(idx), -1), 1);
        eb  = db - yh;
        d(idx) = db;  e(idx) = eb;

        if mode == 2 || mode == 4
            [rb, zq] = guard_step(sos, zq, eb);
            r(idx) = loss * rb;
            [howl, f0, det_state] = howl_detect(eb, det_state, fs);
            if howl
                events(end+1, :) = [k, f0]; %#ok<AGROW>
                switch reaction
                    case 'notch'
                        [bq, aq] = notch_filter(f0, cfg.r_notch, fs);
                        sos = [sos; bq(:)', aq(:)']; %#ok<AGROW>
                        zq  = [zq, zeros(2, 1)];
                        det_state = [];
                    case 'loss'
                        if loss == 1, loss = 10^(-12/20); det_state = []; end
                    case 'retrain'
                        if mode == 2
                            mode = 3;  cnt = 0;  retrain_blk = k + 1;
                            r(idx) = 0;  det_state = [];
                        end
                end
            end
        end

        if mode == 1
            cnt = cnt + 1;
            if cnt == cfg.train_blocks
                nt = cfg.train_blocks * D;
                hhat = ls_channel(x(1:nt), d(1:nt), N, 0);
                mode = 2;
            end
        elseif mode == 3 && k >= retrain_blk
            cnt = cnt + 1;
            if cnt == cfg.train_blocks
                i0 = (retrain_blk - 1) * D + 1 + N;  i1 = k * D;
                hhat = ls_channel_hist(x, d, i0, i1, N, 0);
                mode = 4;  resume_blk = k + 1;  det_state = [];
                zq = zeros(2, size(sos, 1));
            end
        end
    end
    out = struct('x', x, 'd', d, 'e', e, 'r', r, 'events', events, 'resume_blk', resume_blk, ...
                 'retrain_blk', retrain_blk, 'live', live);
end

function m = call_metrics(out, cfg, reaction)
    D = cfg.D;  fs = cfg.fs;  nbk = cfg.T * fs / D;  kc = cfg.t_change * fs / D;
    Pd = zeros(nbk, 1);  Pe = zeros(nbk, 1);
    for k = 1:nbk
        ii = (k-1)*D + 1 : k*D;
        Pd(k) = sum(out.d(ii).^2);  Pe(k) = sum(out.e(ii).^2);
    end
    blk_pre = (3*fs/D + 1) : (6*fs/D);
    m.erle_pre = 10 * log10(sum(Pd(blk_pre)) / sum(Pe(blk_pre)));

    if strcmp(reaction, 'retrain') && ~isnan(out.resume_blk)
        blk_post  = out.resume_blk : min(nbk, out.resume_blk + 19);
        m.t_resume = (out.resume_blk - 1) * D / fs - cfg.t_change;
    else
        blk_post  = kc + 11 : kc + 30;
        m.t_resume = NaN;
    end
    m.erle_post = 10 * log10(sum(Pd(blk_post)) / sum(Pe(blk_post)));

    ev = out.events;
    m.fa = sum(ev(:, 1) <= kc);
    after = ev(ev(:, 1) > kc, 1);
    if isempty(after), m.t_detect = NaN; else, m.t_detect = after(1) * D / fs - cfg.t_change; end
    m.fullscale = sum(abs(out.x) >= 1) / fs;

    m.ok1 = (m.fa == 0);
    m.ok2 = (m.fullscale < 0.5);
    if strcmp(reaction, 'retrain')
        m.ok3 = ~isnan(m.t_resume) && m.t_resume <= 3 && m.erle_post >= m.erle_pre - 3;
    else
        m.ok3 = m.erle_post >= m.erle_pre - 3;
    end
    if m.ok1 && m.ok2 && m.ok3, m.verdict = 'PASS'; else, m.verdict = 'FAIL'; end
end

function [e, hsnap] = nlms_run(x, d, N, mu, delta, h0, n_start, geigel, snap)
    n = numel(x);
    hn = h0(:);  xbuf = zeros(N, 1);  e = zeros(n, 1);
    en = 0;  nsnap = floor(n / snap);  hsnap = zeros(N, nsnap);
    for k = 1:n
        xold = xbuf(end);
        xbuf = [x(k); xbuf(1:end-1)];
        en   = en + x(k)^2 - xold^2;
        y    = hn' * xbuf;
        e(k) = d(k) - y;
        if k >= n_start && en > 1e-3 && abs(d(k)) < geigel * max(abs(xbuf))
            hn = hn + mu * e(k) * xbuf / (delta + en);
        end
        if mod(k, snap) == 0, hsnap(:, k/snap) = hn; end
    end
end
