%% Phase 5: Echo Cancellation (Q38 - Q43)
clear; close all; clc; addpath('functions');
load('phase3_calibrated.mat');
load('phase4_results.mat', 'xA_16k', 'exB_fine');
N = 1024; OSR = P_base.OSR; T = 18; Ns = T*fs; t = (0:Ns-1)'/fs;

%% 18 s Conversation Setup
seg_t = [0 2; 2 7; 7 10; 10 13; 13 15; 15 18];
seg_name = {'0-2s burst 1 (A)', '2-7s far-end (A)', '7-10s double talk (A)', ...
            '10-13s double talk (B)', '13-15s burst 2 (B)', '15-18s far-end (B)'};
seg_idx = arrayfun(@(k) (seg_t(k,1)*fs+1 : seg_t(k,2)*fs)', 1:6, 'UniformOutput', false);

rng(51);
x_dig = zeros(Ns, 1);
x_dig(1:2*fs)         = 0.25*randn(2*fs, 1);
x_dig(13*fs+1:15*fs)  = 0.25*randn(2*fs, 1);
fe = xA_16k(1:14*fs);
x_dig(2*fs+1:13*fs)   = fe(1:11*fs);
x_dig(15*fs+1:18*fs)  = fe(11*fs+1:14*fs);

% Most active 6 s near-end speech (played 7-13 s)
L6 = 6*Fa; starts = 1 : round(0.5*Fa) : (length(exB_fine) - L6 + 1);
[~, bi] = max(arrayfun(@(s) sum(exB_fine(s:s+L6-1).^2), starts));
sc_total = zeros(Ns*OSR, 1);
sc_total(7*Fa+1:13*Fa) = exB_fine(starts(bi) : starts(bi)+L6-1);

% Run system for Room A and Room B (switch at t = 10 s)
n_sw = 10*fs;
rng(52); [d_A, xq] = sys_p5(x_dig, hc_A_scaled, sc_total, sigma_v, P_base);
rng(53); d_B       = sys_p5(x_dig, hc_B_scaled, sc_total, sigma_v, P_base);
d = [d_A(1:n_sw); d_B(n_sw+1:end)];
y = [filter(h_A, 1, xq(1:n_sw)); filter(h_B, 1, xq(n_sw+1:end))]; % wait: filter full xq first
yA = filter(h_A, 1, xq); yB = filter(h_B, 1, xq); y = [yA(1:n_sw); yB(n_sw+1:end)];

q_ba = 2/2^P_base.BA;
fprintf('Clipped ADC samples: %d / %d\n', sum(d*P_base.GA >= 1-q_ba-1e-9 | d*P_base.GA <= -1+1e-9), Ns);
rng(54); Pv_adc = mean(sys_p5(zeros(2*fs,1), hc_A_scaled, [], sigma_v, P_base).^2);

%% Q38: Burst-1 Canceller & Per-Segment Metrics
h_hat = ls_channel(xq(seg_idx{1}), d(seg_idx{1}), N, 0);
yhat = filter(h_hat, 1, xq); e = d - yhat; yres = y - yhat;
fprintf('\n=== Q38 (Misalignment vs A: %.2f dB) ===\n', mis_dB(h_A, h_hat));
for k = 1:6
    [er, ae, era, aea] = seg_stats(xq, d, e, y, yres, seg_idx{k}, fs);
    c_dB = 10*log10((mean(y(seg_idx{k}).^2) + Pv_adc)/Pv_adc);
    fprintf('%-23s | ERLE %6.2f (act %6.2f) | Aecho %6.2f (act %6.2f) | ceil %5.2f dB\n', seg_name{k}, er, era, ae, aea, c_dB);
end

figure('Name', 'Q38: x, d, e');
sigs = {x_dig, d, e}; lbls = {'x[n]', 'd[n]', 'e[n]'}; cols = {'b', 'r', [0 0.5 0]};
for p = 1:3
    subplot(3,1,p); plot(t, sigs{p}, 'Color', cols{p}); grid on; ylabel(lbls{p});
    xline([2 7 10 13 15], 'k:');
end
xlabel('Time (s)'); sgtitle('Q38: Far-end x[n], Microphone d[n], Canceller e[n]');

%% Q39: Double Talk (7-10 s)
s_adc = adc_model(sc_total, OSR, P_base.aa, Inf, 1); idx_dt = seg_idx{3};
Ps = mean(s_adc(idx_dt).^2); cc = corrcoef(s_adc(idx_dt), e(idx_dt));
fprintf('\n=== Q39: Double Talk ===\n  s/echo: %.2f dB -> s/yres: %.2f dB | corr(s,e): %.4f | ERLE: %.2f dB\n', ...
    10*log10(Ps/mean(y(idx_dt).^2)), 10*log10(Ps/mean(yres(idx_dt).^2)), cc(1,2), 10*log10(mean(d(idx_dt).^2)/mean(e(idx_dt).^2)));

[~, ip] = max(abs(s_adc(idx_dt)));
i0 = min(idx_dt(1) + max(ip-400, 0), idx_dt(end)-799); iz = (i0:i0+799)';
figure('Name', 'Q39: near-end voice in e[n]');
plot(t(iz)*1e3, s_adc(iz), 'b', t(iz)*1e3, e(iz), 'r', t(iz)*1e3, yres(iz), 'g'); grid on;
xlabel('Time (ms)'); ylabel('Amplitude'); legend('s (ADC)', 'e[n]', 'y - yhat'); title('Q39: Near-end voice in e[n]');

%% Q40: Room Change (10 s) & Retraining on Burst 2 (13-15 s)
fprintf('\n=== Q40: Stale vs Retrained ===\n  Stale mis vs B: %.2f dB | <hA,hB>/(||hA||||hB||): %.4f\n', ...
    mis_dB(h_B, h_hat), (h_A'*h_B)/(norm(h_A)*norm(h_B)));
i0b = seg_idx{5}(1) + round(0.02*fs); i1b = seg_idx{5}(end);
h_hat2 = toeplitz(xq(i0b:i1b), xq(i0b:-1:i0b-N+1)) \ d(i0b:i1b);
yhat2 = filter(h_hat2, 1, xq); e2 = d - yhat2; yres2 = y - yhat2;
fprintf('  Retrained mis vs B: %.2f dB\n', mis_dB(h_B, h_hat2));
for k = [5 6]
    [er, ae, era, aea] = seg_stats(xq, d, e2, y, yres2, seg_idx{k}, fs);
    fprintf('  Retrained %-20s | ERLE %6.2f (%6.2f) | Aecho %6.2f (%6.2f)\n', seg_name{k}, er, era, ae, aea);
end

e_ret = [e(1:15*fs); e2(15*fs+1:end)];
Lf = fs/10; nF = Ns/Lf; tF = ((0:nF-1)' + 0.5)*0.1;
lev = @(z) 10*log10(mean(reshape(z.^2, Lf, nF), 1)' + 1e-12);
figure('Name', 'Q38/Q40: levels');
plot(tF, lev(d), 'r', tF, lev(y), 'Color', [.5 .5 .5]); hold on;
plot(tF, lev(e), 'b', tF, lev(e_ret), 'g'); xline([2 7 10 13 15], 'k:'); grid on;
xlabel('Time (s)'); ylabel('Level (dB)'); legend('d', 'y', 'e (burst 1)', 'e (retrained)'); title('Q38/Q40: Frame Levels');

%% Q41: Long Reverberation (T60 = 300 ms), ERLE vs N
T60_C = 0.30; rng(41); [tau_C, a_C] = make_room(0.5, T60_C, 0.40, 5000);
hcC_raw = room_grid(tau_C, a_C, Fa);
P_lin = P_base; P_lin.BA = Inf; P_lin.BD = Inf; P_lin.GA = 1; P_lin.GD = 1;
h_raw = sys_p5([1; zeros(8191,1)], hcC_raw, [], 0, P_lin);
scC = 10^(-6/20)/norm(h_raw); hcC = scC*hcC_raw; h_C = scC*h_raw;

N_list = [128 256 512 1024 2048]; rng(410);
[d_tr41, xq_tr41] = sys_p5(0.25*randn(round(1.5*fs),1), hcC, [], 0, P_lin);
[d_te41, xq_te41] = sys_p5(0.25*randn(2*fs,1), hcC, [], 0, P_lin);
ERLE41 = zeros(size(N_list)); ERLE41_tr = ERLE41;
for k = 1:numel(N_list)
    Nk = N_list(k); hk = ls_channel(xq_tr41, d_tr41, Nk, 0);
    ERLE41(k)    = 10*log10(mean(d_te41.^2)/mean((d_te41 - filter(hk,1,xq_te41)).^2));
    ERLE41_tr(k) = 10*log10(sum(h_C.^2)/sum(h_C(Nk+1:end).^2));
end
tl = 0.5/343 + 0.010;
ERLE41_exp = 10*log10(1 + sum(a_C(1:4).^2)/sum(a_C(5:end).^2)) + 60*(N_list/fs - tl)/T60_C;
ERLE41_exp(N_list/fs < tl) = NaN;
pf = polyfit(N_list(2:end)/fs, ERLE41(2:end), 1);
fprintf('\n=== Q41 === Slope: %.1f dB/s (theory %.1f dB/s)\n', pf(1), 60/T60_C);
figure('Name', 'Q41: ERLE vs N');
plot(N_list, ERLE41, 'bo-', N_list, ERLE41_tr, 'r--', N_list, ERLE41_exp, 'k:'); grid on;
xlabel('N (taps)'); ylabel('ERLE (dB)'); legend('Measured', 'Truncation', 'Exponential', 'Location', 'northwest'); title('Q41: ERLE vs N');

%% Q42: ERLE vs ADC Resolution (BA = 4..16)
BA_list = 4:16; M42 = 2*fs; rng(420); x_tr42 = 0.25*randn(M42,1); x_te42 = 0.25*randn(M42,1);
P_noq = P_base; P_noq.BA = Inf;
Py42 = mean(sys_p5(x_tr42, hc_A_scaled, [], 0, P_noq).^2);
rng(421); Pv42 = mean(sys_p5(zeros(M42,1), hc_A_scaled, [], sigma_v, P_noq).^2);
sv_opts = [sigma_v, 0]; ERLE42 = zeros(2, numel(BA_list)); ERLE42p = ERLE42;
for io = 1:2
    for k = 1:numel(BA_list)
        Pk = P_base; Pk.BA = BA_list(k);
        rng(422); [d_tr, xq_tr] = sys_p5(x_tr42, hc_A_scaled, [], sv_opts(io), Pk);
        rng(423); [d_te, xq_te] = sys_p5(x_te42, hc_A_scaled, [], sv_opts(io), Pk);
        hk = ls_channel(xq_tr, d_tr, N, 0);
        ERLE42(io,k)  = 10*log10(mean(d_te.^2)/mean((d_te - filter(hk,1,xq_te)).^2));
        Pn = (2/2^BA_list(k)/P_base.GA)^2/12 + (io==1)*Pv42;
        ERLE42p(io,k) = 10*log10((Py42 + Pn)/(Pn*(1 + N/(M42-N-1))));
    end
end
figure('Name', 'Q42: ERLE vs BA');
plot(BA_list, ERLE42(1,:), 'bo-', BA_list, ERLE42p(1,:), 'b--', BA_list, ERLE42(2,:), 'rs-', BA_list, ERLE42p(2,:), 'r--');
xline(P_base.BA, 'k:'); grid on; xlabel('B_A (bits)'); ylabel('ERLE (dB)');
legend('Meas (noise)', 'Pred (noise)', 'Meas (no noise)', 'Pred (no noise)', 'Location', 'northwest'); title('Q42: ERLE vs B_A');

%% Q43: Loudspeaker Distortion tanh(beta*u)/beta
beta_list = [0 1 3]; lvl_list = [1 0.1]; M43 = 2*fs; rng(430);
xtr_b = 0.25*randn(M43,1); xte_b = 0.25*randn(M43,1);
ERLE43 = zeros(2, 2, 3); CEIL43 = zeros(2, 3);
for il = 1:2
    for ib = 1:3
        b = beta_list(ib); nl = @(u) u; if b > 0, nl = @(u) tanh(b*u)/b; end
        for io = 1:2
            rng(431); [d_tr, xq_tr] = sys_p5(lvl_list(il)*xtr_b, hc_A_scaled, [], sv_opts(io), P_base, nl);
            rng(432); [d_te, xq_te] = sys_p5(lvl_list(il)*xte_b, hc_A_scaled, [], sv_opts(io), P_base, nl);
            hk = ls_channel(xq_tr, d_tr, N, 0);
            ERLE43(io,il,ib) = 10*log10(mean(d_te.^2)/mean((d_te - filter(hk,1,xq_te)).^2));
        end
        u = dac_model(lvl_list(il)*xte_b, OSR, P_base.rec, P_base.BD, P_base.GD); g = nl(u);
        CEIL43(il,ib) = 10*log10(mean(g.^2)/mean((g - ((u'*g)/(u'*u))*u).^2 + eps));
    end
end
figure('Name', 'Q43: ERLE vs distortion');
ttl = {'With mic noise', 'Without mic noise'};
for io = 1:2
    subplot(1,2,io); bar(squeeze(ERLE43(io,:,:))); grid on;
    set(gca, 'XTickLabel', {'level 1', 'level 0.1'}); ylabel('ERLE (dB)');
    legend('\beta=0', '\beta=1', '\beta=3'); title(ttl{io});
end

%% Save WAVs, Results & Figures
sc_wav = 0.3 / max(abs([x_dig; d; e; e_ret]));
audiowrite('phase5_farend.wav', sc_wav*x_dig, fs);
audiowrite('phase5_microphone.wav', sc_wav*d, fs);
audiowrite('phase5_canceller_out.wav', sc_wav*e, fs);
audiowrite('phase5_canceller_out_retrained.wav', sc_wav*e_ret, fs);
save('phase5_results.mat', 'x_dig', 'xq', 'd', 'e', 'e_ret', 'y', 'yres', 'yres2', 'h_hat', 'h_hat2', 'seg_t');

outDir = 'D:\signal_project\Signals_project_report\phase_5';
if ~exist(outDir, 'dir'), mkdir(outDir); end
drawnow; figs = findall(groot, 'Type', 'figure');
for f = figs(:)'
    nm = regexprep(regexprep(f.Name, '[^\w]+', '_'), '_+$', '');
    exportgraphics(f, fullfile(outDir, [nm '.png']), 'Resolution', 300);
end

%% Local Helper Functions
function [d, xq] = sys_p5(x, hc, sc, sv, P, nl)
    x = x(:);
    if isinf(P.BD), xq = x;
    else, q = 2/2^P.BD; xq = min(max(round(P.GD*x/q)*q, -1), 1-q)/P.GD; end
    xc = dac_model(x, P.OSR, P.rec, P.BD, P.GD);
    if nargin == 6 && ~isempty(nl), xc = nl(xc); end
    mc = fftfilt(hc, xc);
    if ~isempty(sc), L = min(length(mc), length(sc)); mc(1:L) = mc(1:L) + sc(1:L); end
    if ~isempty(sv) && sv > 0, mc = mc + sv*randn(size(mc)); end
    d = adc_model(mc, P.OSR, P.aa, P.BA, P.GA);
end

function [er, ae, era, aea] = seg_stats(xq, d, e, y, yres, idx, fs)
    er = 10*log10(mean(d(idx).^2)/mean(e(idx).^2));
    ae = 10*log10(mean(y(idx).^2)/mean(yres(idx).^2));
    Lf = round(0.02*fs); nF = floor(numel(idx)/Lf);
    pf = mean(reshape(xq(idx(1:nF*Lf)).^2, Lf, nF), 1);
    ia = idx(1:nF*Lf); ia = ia(repelem(pf > 1e-3*max(pf), Lf));
    if isempty(ia), era = NaN; aea = NaN;
    else, era = 10*log10(mean(d(ia).^2)/mean(e(ia).^2)); aea = 10*log10(mean(y(ia).^2)/mean(yres(ia).^2)); end
end

function M_dB = mis_dB(h1, h2)
    L = max(length(h1), length(h2));
    h1 = [h1(:); zeros(L-length(h1),1)]; h2 = [h2(:); zeros(L-length(h2),1)];
    M_dB = 10*log10(sum((h1-h2).^2)/sum(h1.^2));
end

function [tau, a] = make_room(dist, T60, Tmax, K)
    t0 = dist/343;
    tl = t0 +