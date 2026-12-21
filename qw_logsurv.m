
function ls = qw_logsurv(x,q,beta,eta)
% QW_LOGSURV
% Log survival function of the q-Weibull distribution.
% Consistent with the density defined in qw_nll.m.
%
% S(x) = P(X > x)

if ~(isscalar(q) && isscalar(beta) && isscalar(eta) && ...
     isfinite(q) && isfinite(beta) && isfinite(eta) && ...
     q < 2 && beta > 0 && eta > 0)

    error('Parameter q-Weibull tidak valid.');

end

x = double(x);

ls = nan(size(x));

% For x < 0, survival probability equals 1.
ls(x < 0) = 0;

% At x = 0.
ls(x == 0) = 0;

% At positive infinity.
ls(isinf(x) & x > 0) = -Inf;

ix = isfinite(x) & x > 0;

if any(ix(:))

    xv = x(ix);

    logz = beta .* (log(xv)-log(eta));

    if q < 1

        % Finite-support q-Weibull
        logA = log1p(-q) + logz;

        tmp = -inf(size(xv));

        feasible = logA < 0;

        if any(feasible)

            logBase = log1p(-exp(logA(feasible)));

            tmp(feasible) = ...
                ((2-q)/(1-q)) .* logBase;

        end

    elseif q == 1

        % Weibull limit
        z = exp(logz);

        tmp = -z;

    else

        % Heavy-tailed q-Weibull
        logA = log(q-1) + logz;

        logBase = max(logA,0) + ...
                  log1p(exp(-abs(logA)));

        tmp = -((2-q)/(q-1)) .* logBase;

    end

    ls(ix) = tmp;

end

end
