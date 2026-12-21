
function lp = qw_logpdf(x,q,beta,eta)
% QW_LOGPDF
% Log-density q-Weibull.
% Consistent with the original qw_nll.m.

if ~(isscalar(q) && isscalar(beta) && isscalar(eta) && ...
        isfinite(q) && isfinite(beta) && isfinite(eta) && ...
        q < 2 && beta > 0 && eta > 0)

    error('Parameter q-Weibull tidak valid.');

end

x = double(x);

lp = -inf(size(x));

lp(isnan(x)) = NaN;

% Positive finite observations
ix = isfinite(x) & x > 0;

if any(ix(:))

    [~,tmp] = qw_nll(x(ix),[q,beta,eta]);

    lp(ix) = tmp;

end

% Boundary x = 0
ix0 = (x == 0);

if any(ix0(:))

    if beta < 1

        lp(ix0) = Inf;

    elseif beta == 1

        lp(ix0) = log(2-q)-log(eta);

    else

        lp(ix0) = -Inf;

    end

end

end
