function [fits,T] = ta45_fit_four_models(y,thetaWarm,opts)
%TA45_FIT_FOUR_MODELS Fit q-Weibull and its three nested comparison models.
if nargin<2, thetaWarm=[]; end
if nargin<3, opts=struct(); end
if ~isfield(opts,'nStartsQW'), opts.nStartsQW=10; end
if ~isfield(opts,'nStartsOther'), opts.nStartsOther=8; end
fits=struct();
fitOpts=struct('maxFunEvals',50000,'maxIter',15000,'tolX',1e-9,'tolFun',1e-8,'likelihood','continuous');
if isfield(opts,'likelihood'), fitOpts.likelihood=opts.likelihood; end
fitOpts.nStarts=opts.nStartsQW;
fprintf('\n[1/4] MLE q-Weibull ...\n');
fits.qweibull=ta45_fit_one_model(y,'qweibull',[],fitOpts);
fitOpts.nStarts=opts.nStartsOther;
fprintf('[2/4] MLE q-exponential (beta=1) ...\n');
fits.qexp=ta45_fit_one_model(y,'qexp',[],fitOpts);
fprintf('[3/4] MLE Weibull (q=1) ...\n');
fits.weibull=ta45_fit_one_model(y,'weibull',[],fitOpts);
fprintf('[4/4] MLE exponential (q=1,beta=1) ...\n');
fits.exponential=ta45_fit_one_model(y,'exponential',[],fitOpts);

names={'q-Weibull';'q-eksponensial';'Weibull';'Eksponensial'};
keys={'qweibull','qexp','weibull','exponential'};
q=zeros(4,1); beta=q; eta=q; nll=q; k=q; aic=q; bic=q; exitflag=q; nfe=q;
for j=1:4
 f=fits.(keys{j}); q(j)=f.q; beta(j)=f.beta; eta(j)=f.eta; nll(j)=f.NLL;
 k(j)=f.k; aic(j)=f.AIC; bic(j)=f.BIC; exitflag(j)=f.exitflag; nfe(j)=f.funcCount;
end
T=table(names,q,beta,eta,nll,k,aic,bic,exitflag,nfe, ...
 'VariableNames',{'Model','q','beta','eta_juta','NLL','JumlahParameter','AIC','BIC','Exitflag','FunctionCount'});
[~,ord]=sort(T.AIC); T=T(ord,:);
end
