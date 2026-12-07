function d = sound_system(x, hc, sc, sigma_v, P)
% SOUND_SYSTEM Simulate the complete mixed-signal near-end acoustic echo path.
%   d = sound_system(x, hc, sc, sigma_v, P)
%   Chain: x[n] -> DAC (BD, GD, P.rec) -> room hc -> + sc + v_c(t) -> ADC (BA, GA, P.aa) -> d[n]

    x = x(:);
    [xc, ~] = dac_model(x, P.OSR, P.rec, P.BD, P.GD);
    mc = fftfilt(hc, xc);

    if ~isempty(sc)
        L = min(length(mc), length(sc));
        mc(1:L) = mc(1:L) + sc(1:L);
    end

    if ~isempty(sigma_v) && sigma_v > 0
        mc = mc + sigma_v * randn(size(mc));
    end

    d = adc_model(mc, P.OSR, P.aa, P.BA, P.GA);
end
