function h_hat = ls_channel(x, d, N, lambda)
    % LS_CHANNEL  (Regularised) least-squares FIR channel estimator.
    %   h_hat = ls_channel(x, d, N, lambda)
    %   lambda = 0 (default): h = pinv(X)*d          -> project eq. (7)
    %   lambda > 0          : h = (X'X + lambda I)\X'd -> project eq. (8)
    %
    % Both are solved by QR (backslash on X), not by forming X'X, because
    % X'X squares the condition number (important when x is speech).
    % The regularised case uses the equivalent augmented system
    %   min || [X; sqrt(lambda) I] h - [d; 0] ||^2   (same minimiser as (8)).

    if nargin < 4 || isempty(lambda), lambda = 0; end

    x = x(:);
    d = d(:);
    assert(length(x) == length(d), ...
        'ls_channel: x and d must have the same length (%d vs %d).', length(x), length(d));
    if length(x) < N
        warning('ls_channel:underdetermined', ...
            'M = %d < N = %d: the system is underdetermined.', length(x), N);
    end

    % M x N data matrix, lower-triangular at the top (no input before n = 0)
    X = toeplitz(x, [x(1); zeros(N - 1, 1)]);

    if lambda > 0
        h_hat = [X; sqrt(lambda) * eye(N)] \ [d; zeros(N, 1)];
    else
        h_hat = X \ d;
    end
end
