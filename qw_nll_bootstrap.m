function [nll, logpdf] = qw_nll_bootstrap(y, theta)
%QW_NLL_BOOTSTRAP Negative log-likelihood q-Weibull (Xu et al., 2017).
%   [NLL, LOGPDF] = QW_NLL(Y, THETA), with THETA = [q, beta, eta].
%   Y must contain strictly positive, finite observations.
%
%   The implementation uses a log-domain expression to reduce overflow and
%   underflow. For q < 1, every observation must be strictly inside the
%   finite support: 1 - (1-q)*(y/eta)^beta > 0.

penalty = 1e100;
y = double(y(:));
theta = double(theta(:).');
logpdf = -inf(size(y));
nll = penalty;

if numel(theta) ~= 3 || any(~isfinite(theta))
    return;
end
q = theta(1);
beta = theta(2);
eta = theta(3);

if ~(q < 2 && beta > 0 && eta > 0)
    return;
end
if isempty(y) || any(~isfinite(y)) || any(y <= 0)
    return;
end

logy = log(y);
logeta = log(eta);
logz = beta .* (logy - logeta);

if q == 1
    % Weibull limit of the q-Weibull density.
    z = exp(logz);
    bad = ~isfinite(z);
    lp = log(beta) - logeta + (beta - 1) .* (logy - logeta) - z;
    lp(bad) = -inf;
else
    if q < 1
        % log(1 - (1-q)*z), evaluated stably in the log domain.
        logA = log1p(-q) + logz;
        feasible = logA < 0;
        lp = -inf(size(y));
        if any(feasible)
            logBase = log1p(-exp(logA(feasible)));
            lp(feasible) = log(2-q) + log(beta) - logeta + ...
                (beta-1).*(logy(feasible)-logeta) + logBase./(1-q);
        end
    else
        % log(1 + (q-1)*z) using log(1+exp(a)) stably.
        logA = log(q-1) + logz;
        logBase = max(logA,0) + log1p(exp(-abs(logA)));
        lp = log(2-q) + log(beta) - logeta + ...
            (beta-1).*(logy-logeta) + logBase./(1-q);
    end
end

logpdf = lp;
if any(~isfinite(logpdf))
    nll = penalty;
    return;
end

nll = -sum(logpdf);
if ~isfinite(nll)
    nll = penalty;
end
end
