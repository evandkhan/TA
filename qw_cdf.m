
function F = qw_cdf(x,q,beta,eta)
% QW_CDF
% Cumulative distribution function q-Weibull.
% Derived consistently from qw_logsurv.

logS = qw_logsurv(x,q,beta,eta);

% Numerically stable calculation of 1-S(x)
F = -expm1(logS);

% Numerical protection
F = min(max(F,0),1);

% Preserve NaN inputs
F(isnan(logS)) = NaN;

end
