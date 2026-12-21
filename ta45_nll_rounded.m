function nll = ta45_nll_rounded(xRupiah,theta)
%TA45_NLL_ROUNDED Interval likelihood for amounts recorded to nearest Rupiah.
% P(observed integer k) = S((k-0.5)/1e6)-S((k+0.5)/1e6).
% This is a sensitivity analysis to the continuous-density likelihood.
x=double(xRupiah(:)); theta=double(theta(:).'); penalty=1e100;
if numel(theta)~=3 || any(~isfinite(theta)) || any(~isfinite(x)) || any(x<=0)
 nll=penalty; return;
end
q=theta(1); beta=theta(2); eta=theta(3);
if ~(q<2 && beta>0 && eta>0), nll=penalty; return; end
lo=max(0,(x-.5)/1e6); hi=(x+.5)/1e6;
lsLo=qw_logsurv(lo,q,beta,eta); lsHi=qw_logsurv(hi,q,beta,eta);
logMass=-Inf(size(x));
valid=isfinite(lsLo) & (isfinite(lsHi) | (isinf(lsHi) & lsHi<0));
% If upper edge is beyond a finite q<1 support, the upper survival is zero.
upperZero=isfinite(lsLo) & isinf(lsHi) & lsHi<0;
logMass(upperZero)=lsLo(upperZero);
ix=valid & isfinite(lsHi);
d=lsHi(ix)-lsLo(ix);
d=min(d,0);
logMass(ix)=lsLo(ix)+log(-expm1(d));
if any(~isfinite(logMass))
 nll=penalty; return;
end
nll=-sum(logMass);
if ~isfinite(nll), nll=penalty; end
end
