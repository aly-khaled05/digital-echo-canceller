function G = agc_gain(w, p)
% AGC_GAIN Compute static Automatic Gain Control (AGC) factor for clipping fraction p.
%   G = agc_gain(w, p)
%   Inputs:
%     w - Reference signal vector
%     p - Target fraction of samples allowed to clip (0 <= p < 1)

    w_abs = sort(abs(w(:)), 'ascend');
    K = length(w_abs);
    idx = ceil((1 - p) * K);
    idx = max(1, min(K, idx));
    G = 1 / w_abs(idx);
end
