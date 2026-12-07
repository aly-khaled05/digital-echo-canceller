function [xc, xs, xq] = dac_model(x, OSR, rec, B, G)
% DAC_MODEL Simulate digital-to-analog converter (quantization, ZOH, reconstruction filter).
%   [xc, xs, xq] = dac_model(x, OSR, rec, B, G)
%   Inputs:
%     x   - Discrete-time input samples at rate fs
%     OSR - Oversampling ratio (Fa / fs)
%     rec - Lx6 SOS matrix for reconstruction filter (or [] for none)
%     B   - Quantizer bit depth (or Inf for unquantized)
%     G   - Static AGC gain before quantizer (divided out after)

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
