function [howl, f0, state] = howl_detect(frame, state, fs)
% HOWL_DETECT  Howling detector for frames of 100 ms of e[n].
%
%   [howl, f0, state] = howl_detect(frame, state, fs)
%   state = [] on the first call. f0 = frequency of the strongest tonal peak (Hz).
%
% A frame is TONAL if the power within +-30 Hz of its strongest peak (300 Hz - 7.2 kHz)
% is at least C >= 0.45 of the in-band power. Howling is declared when
%   (1) the last 4 frames are tonal,
%   (2) their peak frequency stays within 3 Hz from frame to frame, and
%   (3) the tone level grows linearly in dB: slope >= 0.5 dB per frame, R^2 >= 0.9.
% Once declared, howling is kept while the frames stay tonal at the same frequency.

    p = struct('Cthr', 0.45, 'B', 30, 'df', 3, 'nreq', 4, 'slope', 0.5, 'r2', 0.9, ...
               'fmin', 300, 'fmax', 7200, 'maxhist', 50);

    if isempty(state)
        state = struct('hist', zeros(0, 3), 'on', false, 'diag', []);
    end

    [C, fpk, LT] = howl_features(frame, fs, p.B, p.fmin, p.fmax);
    tonal = (C >= p.Cthr);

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

    n  = size(state.hist, 1);
    sl = NaN;  r2 = NaN;
    howl = false;
    if n >= p.nreq
        Ls = state.hist(end-p.nreq+1:end, 3);
        t  = (0:p.nreq-1)';
        c  = polyfit(t, Ls, 1);
        res = Ls - polyval(c, t);
        sl = c(1);
        r2 = 1 - sum(res.^2) / (sum((Ls - mean(Ls)).^2) + 1e-12);
        if sl >= p.slope && r2 >= p.r2
            howl = true;
        end
    end
    if ~howl && state.on && n >= 2          % sustain while tonal at the same frequency
        howl = true;
    end

    state.on   = howl;
    state.diag = struct('C', C, 'f', fpk, 'LT', LT, 'run', n, 'slope', sl, 'r2', r2);
    f0 = fpk;
end

function [C, fpk, LT, L] = howl_features(frame, fs, B, fmin, fmax)
% HOWL_FEATURES  Tonal features of one frame (local helper for howl_detect).
    if nargin < 3, B = 30; end
    if nargin < 4, fmin = 300; end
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

    [~, k] = max(Xb);
    fpk = f(k);
    if k > 1 && k < numel(Xb) && Xb(k-1) > 0 && Xb(k+1) > 0
        a1 = log(Xb(k-1));  b1 = log(Xb(k));  c1 = log(Xb(k+1));
        den = a1 - 2*b1 + c1;
        if den < 0
            fpk = (k - 1 + 0.5 * (a1 - c1) / den) * fs / nfft;
        end
    end

    sel = (abs(f - fpk) <= B) & band;
    Ptone = sum(Xb(sel));
    C  = Ptone / (sum(Xb) + 1e-30);
    LT = 10 * log10(Ptone + 1e-30);
    L  = 10 * log10(mean(frame.^2) + 1e-12);
end
