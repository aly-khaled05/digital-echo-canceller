function [sos, n] = design_lowpass(type, fp, fst, Fa)
% DESIGN_LOWPASS Design minimum-order low-pass filter on fine grid Fa in SOS form.
% Inputs:  type - 'butter' or 'ellip', fp - passband edge (Hz), fst - stopband edge (Hz), Fa - grid rate (Hz)
% Outputs: sos - Lx6 Second-Order Sections matrix (for sosfilt), n - minimum filter order

    Rp = 1;                                    % Max allowed passband ripple (dB)
    Rs = 40;                                   % Min required stopband attenuation (dB)
    Wp = fp  / (Fa / 2);                       % Normalize passband edge to Nyquist (Fa/2 -> 1)
    Ws = fst / (Fa / 2);                       % Normalize stopband edge to Nyquist (Fa/2 -> 1)

    switch lower(type)                         % Accept 'butter'/'BUTTER' or 'ellip'/'ELLIP'
        case 'butter'
            [n, Wn]   = buttord(Wp, Ws, Rp, Rs);       % Min order n and -3 dB cutoff Wn
            [z, p, k] = butter(n, Wn, 'low');          % Design low-pass Butterworth in zero-pole-gain form
        case 'ellip'
            [n, ~]    = ellipord(Wp, Ws, Rp, Rs);      % Min order n (~ ignores returned edge)
            [z, p, k] = ellip(n, Rp, Rs, Wp, 'low');   % Design low-pass Elliptic using passband edge Wp
        otherwise
            error('Unknown filter type "%s". Use ''butter'' or ''ellip''.', type); % Stop on invalid type
    end

    sos = zp2sos(z, p, k);                     % Convert to Lx6 SOS matrix for numerical stability in sosfilt
end
