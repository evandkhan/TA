function f = qw_pdf(x, q, beta, eta)
%QW_PDF Probability density of the q-Weibull distribution.
%   F = QW_PDF(X,Q,BETA,ETA) follows Xu et al. (2017):
%   f(x)=(2-q)*(beta/eta)*(x/eta)^(beta-1)
%        *[1-(1-q)*(x/eta)^beta]^(1/(1-q)), x>=0.
%   At q=1 the Weibull limit is used. For q<1, the density is zero
%   outside the finite support.

if ~(isscalar(q) && isscalar(beta) && isscalar(eta) && ...
        isfinite(q) && isfinite(beta) && isfinite(eta) && ...
        q < 2 && beta > 0 && eta > 0)
    error('Parameter harus memenuhi q < 2, beta > 0, dan eta > 0.');
end

x = double(x);
f = zeros(size(x));

% Negative arguments are outside the support.
f(x < 0) = 0;
f(isnan(x)) = NaN;

% Boundary value at x=0, interpreted by the right-hand limit.
ix0 = (x == 0);
if any(ix0(:))
    if beta < 1
        f(ix0) = Inf;
    elseif beta == 1
        f(ix0) = (2-q)/eta;
    else
        f(ix0) = 0;
    end
end

ix = isfinite(x) & x > 0;
if any(ix(:))
    xv = x(ix);
    [~, lp] = qw_nll(xv, [q, beta, eta]);
    % qw_nll returns -Inf for points outside q<1 support.
    fv = exp(lp);
    fv(~isfinite(lp) & lp < 0) = 0;
    f(ix) = fv;
end

% Infinite x has zero density for q>1 and is outside the support for q<1.
f(isinf(x) & x > 0) = 0;
end
