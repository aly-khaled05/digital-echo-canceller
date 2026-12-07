function [sos, n] = design_lowpass(type, fp, fst, Fa)
% DESIGN_LOWPASS Design minimum-order analog low-pass filter on fine grid Fa in SOS form.
%   [sos, n] = design_lowpass(type, fp, fst, Fa)
%   Uses project specs: Rp = 1 dB passband ripple, Rs = 40 dB stopband attenuation.

    Rp = 1;  % Passband ripple (dB)
    Rs = 40; % Stopband attenuation (dB)
    Wp = fp  / (Fa / 2);
    Ws = fst / (Fa / 2);
    switch lower(type)
        case 'butter'
            [n, Wn]   = buttord(Wp, Ws, Rp, Rs);
            [z, p, k] = butter(n, Wn, 'low');
        case 'ellip'
            [n, ~]    = ellipord(Wp, Ws, Rp, Rs);
            [z, p, k] = ellip(n, Rp, Rs, Wp, 'low');
        otherwise
            error('Unknown filter type "%s". Use ''butter'' or ''ellip''.', type);
    end
    sos = zp2sos(z, p, k);
end
