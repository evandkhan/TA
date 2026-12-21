function H = ta45_hill_table(y,kValues,theta)
%TA45_HILL_TABLE Hill estimates as a descriptive tail diagnostic only.
% For survival tail S(x)~x^(-tau), Hill estimates xi=1/tau.
y=sort(double(y(:)),'ascend'); n=numel(y);
if nargin<2 || isempty(kValues), kValues=[50 100 200 500 1000]; end
if nargin<3, theta=[NaN NaN NaN]; end
kValues=kValues(:); kValues=kValues(kValues>=2 & kValues<n);
K=numel(kValues); k=kValues; threshold=zeros(K,1); xi=zeros(K,1); tauHill=zeros(K,1);
for j=1:K
 kk=k(j); u=y(n-kk);
 threshold(j)=u;
 xi(j)=mean(log(y(n-kk+1:n))-log(u));
 tauHill(j)=1/xi(j);
end
if numel(theta)==3 && theta(1)>1
 tauModel=theta(2)*(2-theta(1))/(theta(1)-1);
else
 tauModel=Inf;
end
ModelTailIndex=repmat(tauModel,K,1);
H=table(k,threshold,xi,tauHill,ModelTailIndex, ...
 'VariableNames',{'k','Threshold_juta','Hill_xi','Hill_tau','qWeibull_tau'});
end
