
function v = qw_var(p,q,beta,eta)
% QW_VAR
% Analytical quantile of q-Weibull distribution.

if ~(isscalar(q) && isscalar(beta) && isscalar(eta) && ...
        isfinite(q) && isfinite(beta) && isfinite(eta) && ...
        q<2 && beta>0 && eta>0)

    error('Parameter q-Weibull tidak valid.');

end

p=double(p);

if any(~isfinite(p(:))) || ...
        any(p(:)<0 | p(:)>=1)

    error('p harus memenuhi 0 <= p < 1.');

end

if q==1

    z=-log1p(-p);

else

    a=((1-q)/(2-q)).*log1p(-p);

    z=-expm1(a)./(1-q);

end

z=max(z,0);

v=eta.*z.^(1/beta);

end
