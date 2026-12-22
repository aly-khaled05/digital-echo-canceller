function d = adc_model(mc, OSR, aa, B, G)
% ADC_MODEL Simulates an ADC: Anti-Aliasing Filter -> Sampling -> Quantization.
%
% Inputs:
%   mc  - Fine-grid "analog" microphone signal at rate Fa
%   OSR - Oversampling ratio (Fa / fs), i.e., step size when sampling
%   aa  - Lx6 SOS matrix for the anti-aliasing filter (pass [] for no filter)
%   B   - Number of quantizer bits (pass Inf to skip quantization)
%   G   - Static AGC gain applied before quantizing and divided out after
%
% Output:
%   d   - Digital output signal at rate fs

    % Force input to be a column vector for consistent output shape
    mc = mc(:);

    % --- Step 1: Anti-Aliasing Filter (must happen BEFORE sampling) ---
    if isempty(aa)
        yf = mc;                    % No filter provided: pass signal through unchanged
    else
        yf = sosfilt(aa, mc);       % Filter mc using the SOS biquad sections in aa
    end

    % --- Step 2: Sampling (Downsample from Fa to fs) ---
    ys = yf(1 : OSR : end);         % Keep 1 sample every OSR points (1, 1+OSR, ...)

    % --- Step 3: Gainless Uniform Quantizer ---
    if isinf(B)
        d = ys;                     % Infinite precision: no rounding, no clipping
    else
        % Step size q: total range from -1 to +1 has width 2, split into 2^B levels
        q = 2 / (2^B);

        % Boost signal amplitude by G so it fills the [-1, 1 - q] quantizer range
        y = G * ys;

        % Snap each value to the nearest multiple of q
        yq = round(y / q) * q;

        % Clip any out-of-range values to fit inside the valid B-bit limits [-1, 1 - q]
        yq = min(max(yq, -1), 1 - q);

        % Divide G back out to restore the original loudness (gainless converter)
        d = yq / G;
    end
end
