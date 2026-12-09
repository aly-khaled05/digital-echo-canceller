function [x, d, e, r] = closed_loop(u, s, h, hhat, g, D, bn, an, opt)
% CLOSED_LOOP  Two-way hands-free call at rate fs (project Figure 7, equation (9)).
%
%   x[n] = u[n] + g r[n-D]      (loudspeaker signal, clipped to +-1)
%   d[n] = (h*x)[n] + s[n]      (microphone signal, clipped to +-1)
%   e[n] = d[n] - (hhat*x)[n]   (canceller output)
%   r[n] = (guard * e)[n]       (signal sent to the far end)
%
%   u     far-end talker (column vector)
%   s     ADC output when the far end is silent (near-end talker + noise), same length
%   h     echo channel;  hhat canceller taps (hhat = 0: no canceller)
%   g     return gain: scalar, or a vector with one value per block of D samples
%   D     round-trip delay in samples
%   bn,an guard filter b/a (default 1/1 = no guard).  If an = [] then bn is an
%         L x 6 matrix of second-order sections [b0 b1 b2 1 a1 a2].
%   opt   optional struct:  opt.h2    second channel (room change),
%                           opt.n_sw  sample at which h2 takes over (rounded to a block start)
%
% x[n] depends on r only D samples back, so the loop is run in blocks of D samples and
% the filter memories are carried from block to block. When the room changes, the new
% channel acts on the whole past of x (the filter state is rebuilt from the history).

    u = u(:);  s = s(:);  n = numel(u);
    if numel(s) ~= n, error('closed_loop: u and s must have the same length'); end
    if nargin < 7 || isempty(bn), bn = 1; end
    if nargin < 8, an = 1; end
    if nargin < 9 || isempty(opt), opt = struct(); end
    use_sos = isempty(an) && size(bn, 2) == 6;

    h = h(:);  hhat = hhat(:);
    use_c = any(hhat ~= 0);

    x = zeros(n, 1);  d = zeros(n, 1);  e = zeros(n, 1);  r = zeros(n, 1);

    zh = zeros(numel(h) - 1, 1);                 % channel memory
    if use_c, zc = zeros(numel(hhat) - 1, 1); end % canceller memory
    if use_sos
        zq = zeros(2, size(bn, 1));              % one state per section
    else
        zg = zeros(max(numel(bn), numel(an)) - 1, 1);
    end

    nblk = ceil(n / D);
    if isfield(opt, 'h2') && ~isempty(opt.h2)
        k_sw = round(opt.n_sw / D) + 1;          % first block of the new room
        h2 = opt.h2(:);
    else
        k_sw = Inf;
    end
    hcur = h;

    for k = 1:nblk
        idx = (k-1)*D + 1 : min(k*D, n);
        len = numel(idx);

        if k == k_sw                              % room change: rebuild the state from the past of x
            hcur = h2;
            Lh = numel(hcur);
            if Lh > 1
                hist = zeros(Lh - 1, 1);
                m = min(Lh - 1, idx(1) - 1);
                if m > 0, hist(1:m) = x(idx(1)-1 : -1 : idx(1)-m); end
                zh = filtic(hcur, 1, [], hist);
            else
                zh = zeros(0, 1);
            end
        end

        gk = g(min(k, numel(g)));
        if k == 1
            prev = zeros(len, 1);
        else
            prev = r(idx(1)-D : idx(1)-1);
            prev = prev(1:len);
        end
        xb = min(max(u(idx) + gk * prev, -1), 1);           % DAC saturates
        [yb, zh] = filter(hcur, 1, xb, zh);
        db = min(max(yb + s(idx), -1), 1);                  % ADC saturates
        if use_c
            [yh, zc] = filter(hhat, 1, xb, zc);
            eb = db - yh;
        else
            eb = db;
        end

        if use_sos
            rb = eb;
            for q = 1:size(bn, 1)
                [rb, zq(:, q)] = filter(bn(q, 1:3), bn(q, 4:6), rb, zq(:, q));
            end
        else
            [rb, zg] = filter(bn, an, eb, zg);
        end

        x(idx) = xb;  d(idx) = db;  e(idx) = eb;  r(idx) = rb;
    end
end
