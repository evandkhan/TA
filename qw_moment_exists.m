function [tf,tau] = qw_moment_exists(r,q,beta)
%QW_MOMENT_EXISTS Existence of ordinary/partial q-Weibull moment of order r.
% For q<=1 all positive moments exist. For q>1, require r<tau.
if ~(isscalar(r) && isfinite(r) && r >= 0)
    error('r harus skalar dan tidak negatif.');
end
if ~(isscalar(q) && isfinite(q) && q < 2 && ...
        isscalar(beta) && isfinite(beta) && beta > 0)
    error('Parameter q dan beta tidak valid.');
end
if q <= 1
    tau = Inf;
    tf = true;
else
    tau = beta*(2-q)/(q-1);
    tf = (r < tau);
end
end
