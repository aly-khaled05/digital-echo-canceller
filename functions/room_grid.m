function hc = room_grid(tau, a, Fa)
% ROOM_GRID Map continuous-time acoustic path delays and gains onto fine grid Fa.
%   hc = room_grid(tau, a, Fa)
%   Places gain a(i) at 1-based grid index round(tau(i) * Fa) + 1.

    hc = accumarray(round(tau(:) * Fa) + 1, a(:));
end
