function d = adc_model(mc, OSR, aa, B, G)
% ADC_MODEL Simulates an ADC: Anti-Aliasing Filter -> Sampling -> Quantization.
% Inputs:  mc - analog signal (Fa), OSR - Fa/fs, aa - SOS matrix (or []), B - bits (or Inf), G - AGC gain
% Output:  d  - digital output signal at rate fs

    mc = mc(:);                        % Force input to be a column vector

    if isempty(aa)                     % Check if no anti-aliasing filter was passed
        yf = mc;                       % No filter: pass signal through unchanged
    else
        yf = sosfilt(aa, mc);          % Filter mc using the Lx6 SOS biquad matrix aa
    end

    ys = yf(1 : OSR : end);            % Sample: keep 1 every OSR points (downsample Fa -> fs)

    if isinf(B)                        % Infinite precision mode (skip quantization)
        d = ys;                        % No rounding, no clipping
    else
        q  = 2 / (2^B);                % Step size: total range [-1, 1] has width 2 over 2^B levels
        y  = G * ys;                   % Boost signal by G to fill the [-1, 1 - q] quantizer range
        yq = round(y / q) * q;         % Snap each sample to the nearest multiple of q
        yq = min(max(yq, -1), 1 - q);  % Clip out-of-range values to valid B-bit limits [-1, 1 - q]
        d  = yq / G;                   % Divide G back out to restore original scale (gainless)
    end
end
