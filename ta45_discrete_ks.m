function D = ta45_discrete_ks(y,theta)
%TA45_DISCRETE_KS KS discrepancy for integer-Rupiah observations.
y=double(y(:)); n=numel(y); xRp=round(y*1e6);
[xu,~,g]=unique(xRp); cnt=accumarray(g,1);
empLeq=cumsum(cnt)/n; empLess=(cumsum(cnt)-cnt)/n;
Flo=qw_cdf(max(0,(xu-.5)/1e6),theta(1),theta(2),theta(3));
Fhi=qw_cdf((xu+.5)/1e6,theta(1),theta(2),theta(3));
D=max([max(empLeq-Fhi),max(Flo-empLess)]);
end
