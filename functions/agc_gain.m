function G = agc_gain(w, p)
% AGC_GAIN Computes a static gain G so only fraction p of samples in w clip.
% Inputs:  w - calibration/reference signal vector, p - allowed clip fraction
% Output:  G - static gain factor applied before quantizing

    w_abs = sort(abs(w(:)), 'ascend');             % Force column, strip signs (abs), sort smallest -> largest
    K = length(w_abs);                             % Total number of samples
    idx = ceil((1 - p) * K);                       % Index of largest safe (unclipped) sample
    idx = max(1, min(K, idx));                     % Safety guard: clamp idx inside valid MATLAB bounds [1, K]
    G = 1 / w_abs(idx);                            % Choose G so G * w_abs(idx) = 1 (full scale)
end
