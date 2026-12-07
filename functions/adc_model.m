function d = adc_model(mc, OSR, aa, B, G)
% ADC_MODEL Simulate analog-to-digital converter (anti-aliasing, sampling, quantization).
%   d = adc_model(mc, OSR, aa, B, G)
%   Inputs:
%     mc  - Fine-grid microphone signal at rate Fa
%     OSR - Oversampling ratio (Fa / fs)
%     aa  - Lx6 SOS matrix for anti-aliasing filter (or [] for none)
%     B   - Quantizer bit depth (or Inf for unquantized)
%     G   - Static AGC gain before quantizer (divided out after)

    mc = mc(:);
    if isempty(aa)
        yf = mc;
    else
        yf = sosfilt(aa, mc);
    end
    ys = yf(1 : OSR : end);
    if isinf(B)
        d = ys;
    else
        q  = 2 / (2^B);
        y  = G * ys;
        yq = round(y / q) * q;
        yq = min(max(yq, -1), 1 - q);
        d  = yq / G;
    end
end
