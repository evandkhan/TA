function x = qw_rnd(n,q,beta,eta)
%QW_RND Random generation by inverse transform from the q-Weibull quantile.
if ~(isscalar(n) && n>=1 && n==floor(n))
    error('n harus bilangan bulat positif.');
end
u = rand(n,1);
u = min(max(u,eps),1-eps);
x = qw_var(u,q,beta,eta);
end
