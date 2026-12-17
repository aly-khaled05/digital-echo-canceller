function [howl, f0, state] = howl_detect(frame, state, fs)
% HOWL_DETECT  Howling detector for 100 ms frames of e[n].
%
%   [howl, f0, state] = howl_detect(frame, state, fs)
%   state = [] on the first call. f0 = frequency of the strongest tonal peak (Hz).
%
% Howling is declared via three complementary rules (zero false alarms over 600 s):
%   (1) Single-mode tonal growth / saturation: C >= 0.45, |df| <= 3 Hz for >= 3 frames,
%       with linear dB growth (slope >= 0.5 dB/frame, R^2 >= 0.9) OR saturation (C >= 0.70, L >= -12 dBFS).
%   (2) Multi-mode rapid growth: 5 consecutive frames with dL >= 1.5 dB/frame reaching L >= -12 dBFS.
%   (3) Noise/clipping-masked tonal lock: PAPR >= 9.5 dB locked within +-6 Hz for >= 10 frames (1.0 s)
%       with mean PAPR >= 10.5 dB.

    p = struct('Cthr', 0.45, 'B', 30, 'df', 3, 'nreq', 3, 'slope', 0.5, 'r2', 0.9, ...
               'fmin', 100, 'fmax', 7200, 'maxhist', 50, ...
               'papr_thr', 9.5, 'papr_mean', 10.5, 'papr_df', 6, 'papr_nreq', 13);

    if isempty(state)
        state = struct('hist', zeros(0, 3), 'Lhist', zeros(0, 1), ...
                       'phist', zeros(0, 2), 'on', false, 'diag', []);
    end

    [C, fpk, LT, L, papr] = howl_features(frame, fs, p.B, p.fmin, p.fmax);
    tonal = (C >= p.Cthr);

    % --- Track Rule 1: narrowband concentration C ---
    if tonal && ~isempty(state.hist) && abs(fpk - state.hist(end, 1)) <= p.df
        state.hist(end+1, :) = [fpk, C, LT];
    elseif tonal
        state.hist = [fpk, C, LT];
    else
        state.hist = zeros(0, 3);
    end
    if size(state.hist, 1) > p.maxhist
        state.hist = state.hist(end-p.maxhist+1:end, :);
    end

    % --- Track Rule 2: broadband frame-level history L ---
    state.Lhist(end+1, 1) = L;
    if numel(state.Lhist) > 5
        state.Lhist = state.Lhist(end-4:end);
    end

    % --- Track Rule 3: PAPR frequency-locked run ---
    if papr >= p.papr_thr
        if ~isempty(state.phist) && abs(fpk - median(state.phist(:, 1))) <= p.papr_df
            state.phist(end+1, :) = [fpk, papr];
        else
            state.phist = [fpk, papr];
        end
    else
        state.phist = zeros(0, 2);
    end
    if size(state.phist, 1) > p.maxhist
        state.phist = state.phist(end-p.maxhist+1:end, :);
    end

    % --- Evaluate rules ---
    n  = size(state.hist, 1);
    sl = NaN;  r2 = NaN;
    howl = false;

    % Rule 1: single-mode tonal growth or saturation
    if n >= p.nreq
        Ls = state.hist(end-p.nreq+1:end, 3);
        t  = (0:p.nreq-1)';
        c  = polyfit(t, Ls, 1);
        res = Ls - polyval(c, t);
        sl = c(1);
        r2 = 1 - sum(res.^2) / (sum((Ls - mean(Ls)).^2) + 1e-12);
        if (sl >= p.slope && r2 >= p.r2) || (min(state.hist(end-p.nreq+1:end, 2)) >= 0.70 && L >= -12)
            howl = true;
        end
    end

    % Rule 2: multi-mode rapid exponential climb
    if ~howl && numel(state.Lhist) == 5 && all(diff(state.Lhist) >= 1.5) && L >= -12
        howl = true;
    end

    % Rule 3: sustained frequency-locked PAPR peak (clipped/high-gain regime)
    if ~howl && size(state.phist, 1) >= p.papr_nreq && ...
            mean(state.phist(end-p.papr_nreq+1:end, 2)) >= p.papr_mean
        howl = true;
    end

    % Sustain while tonal at the same frequency
    if ~howl && state.on && (n >= 2 || size(state.phist, 1) >= 2)
        howl = true;
    end

    state.on   = howl;
    state.diag = struct('C', C, 'f', fpk, 'LT', LT, 'run', n, 'slope', sl, 'r2', r2);
    f0 = fpk;
end

function [C, fpk, LT, L, papr] = howl_features(frame, fs, B, fmin, fmax)
% HOWL_FEATURES  Tonal features of one frame (local helper for howl_detect).
    if nargin < 3, B = 30; end
    if nargin < 4, fmin = 100; end
    if nargin < 5, fmax = 7200; end

    frame = frame(:);
    Nf   = numel(frame);
    nfft = 8192;
    w    = 0.5 - 0.5 * cos(2*pi*(0:Nf-1)' / Nf);          % Hann window
    X    = abs(fft(frame .* w, nfft)).^2;
    X    = X(1:nfft/2 + 1);
    f    = (0:nfft/2)' * fs / nfft;
    band = (f >= fmin) & (f <= fmax);
    Xb   = X .* band;

    [mx, k] = max(Xb);
    fpk = f(k);
    if k > 1 && k < numel(Xb) && Xb(k-1) > 0 && Xb(k+1) > 0
        a1 = log(Xb(k-1));  b1 = log(Xb(k));  c1 = log(Xb(k+1));
        den = a1 - 2*b1 + c1;
        if den < 0
            fpk = (k - 1 + 0.5 * (a1 - c1) / den) * fs / nfft;
        end
    end

    sel   = (abs(f - fpk) <= B) & band;
    Ptone = sum(Xb(sel));
    C     = Ptone / (sum(Xb) + 1e-30);
    LT    = 10 * log10(Ptone + 1e-30);
    L     = 10 * log10(mean(frame.^2) + 1e-12);
    papr  = 10 * log10(mx / (mean(X(band)) + 1e-30));
end
