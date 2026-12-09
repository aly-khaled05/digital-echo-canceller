function [b, a] = notch_filter(f0, r, fs)
% NOTCH_FILTER  Second-order notch by pole-zero placement (project Figure 8).
%
%   zeros on the unit circle at exp(+-j w0), poles at r exp(+-j w0), w0 = 2 pi f0 / fs
%
%             1 - 2 cos(w0) z^-1 + z^-2
%   H(z) = k --------------------------------------
%             1 - 2 r cos(w0) z^-1 + r^2 z^-2
%
%   k makes the gain exactly 1 at the point of the unit circle farthest from the notch
%   (angle w0 + pi), so the gain is 1 far from f0. Poles are stable for 0 < r < 1.
%   -3 dB bandwidth: about 2 (1 - r) rad/sample, i.e. (1 - r) fs / pi Hz for r close to 1.

    if f0 <= 0 || f0 >= fs/2
        error('notch_filter: f0 must lie between 0 and fs/2');
    end
    w0 = 2*pi*f0/fs;
    c  = cos(w0);
    b0 = [1, -2*c, 1];
    a  = [1, -2*r*c, r^2];

    z0 = -exp(1j*w0);                          % point of the unit circle farthest from the notch
    k  = abs(polyval(a, z0) / polyval(b0, z0));
    b  = k * b0;
end
