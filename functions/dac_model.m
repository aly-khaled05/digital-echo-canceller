function [xc, xs, xq] = dac_model(x, OSR, rec, B, G)
% DAC_MODEL Simulates a DAC: Quantization -> Zero-Order Hold -> Reconstruction Filter.
% Inputs:  x - digital signal (fs), OSR - Fa/fs, rec - SOS matrix (or []), B - bits (or Inf), G - AGC gain
% Outputs: xc - smoothed analog output (Fa), xs - ZOH staircase (Fa), xq - quantized digital signal (fs)

    x = x(:);                          % Force input to be a column vector

    if isinf(B)                        % Infinite precision mode (skip quantization)
        xq = x;                        % No rounding, no clipping
    else
        q  = 2 / (2^B);                % Step size: total range [-1, 1] has width 2 over 2^B levels
        y  = G * x;                    % Boost signal by G to fill the [-1, 1 - q] quantizer range
        yq = round(y / q) * q;         % Snap each sample to the nearest multiple of q
        yq = min(max(yq, -1), 1 - q);  % Clip out-of-range values to valid B-bit limits [-1, 1 - q]
        xq = yq / G;                   % Divide G back out to restore original scale (gainless)
    end

    xs = repelem(xq, OSR);             % Zero-Order Hold: repeat each sample OSR times (upsample fs -> Fa)

    if isempty(rec)                    % Check if no reconstruction filter was passed
        xc = xs;                       % No filter: keep the raw staircase signal
    else
        xc = sosfilt(rec, xs);         % Smooth the staircase using the Lx6 SOS biquad matrix rec
    end
end
