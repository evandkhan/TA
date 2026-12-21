function G = ta45_goodness_stats(y,theta)
%TA45_GOODNESS_STATS Descriptive goodness-of-fit statistics.
% KS_continuous and AD_continuous are descriptive only; no asymptotic p-values.
% KS_discrete_Rp accounts for integer-Rupiah recording by half-Rupiah bins.
y=double(y(:)); n=numel(y); ys=sort(y);
F=qw_cdf(ys,theta(1),theta(2),theta(3)); F=min(max(F,eps),1-eps);
i=(1:n)'; Dplus=max(i/n-F); Dminus=max(F-(i-1)/n); KScont=max(Dplus,Dminus);
AD=-n-mean((2*i-1).*(log(F)+log(1-F(end:-1:1))));
% Discrete KS for values recorded in integer Rupiah.
xRp=round(y*1e6); [xu,~,g]=unique(xRp); cnt=accumarray(g,1);
empLeq=cumsum(cnt)/n; empLess=(cumsum(cnt)-cnt)/n;
Flo=qw_cdf(max(0,(xu-.5)/1e6),theta(1),theta(2),theta(3));
Fhi=qw_cdf((xu+.5)/1e6,theta(1),theta(2),theta(3));
DplusD=max(empLeq-Fhi); DminusD=max(Flo-empLess); KSdisc=max(DplusD,DminusD);
G=table(KScont,Dplus,Dminus,AD,KSdisc,DplusD,DminusD,numel(xu),n-numel(xu), ...
 'VariableNames',{'KS_Continuous_Deskriptif','KS_Dplus','KS_Dminus','AD_Continuous_Deskriptif', ...
 'KS_Discrete_Rupiah','KS_Discrete_Dplus','KS_Discrete_Dminus','Unique','RepeatedBeyondUnique'});
end
