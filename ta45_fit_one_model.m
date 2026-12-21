function fit = ta45_fit_one_model(y,model,startTheta,opts)
%TA45_FIT_ONE_MODEL Bounded MLE using fminsearch; no Optimization Toolbox.
% likelihood='continuous' (default) or 'rounded' (integer-Rupiah interval likelihood).
if nargin<3, startTheta=[]; end
if nargin<4, opts=struct(); end
if ~isfield(opts,'nStarts'), opts.nStarts=8; end
if ~isfield(opts,'maxFunEvals'), opts.maxFunEvals=40000; end
if ~isfield(opts,'maxIter'), opts.maxIter=12000; end
if ~isfield(opts,'tolX'), opts.tolX=1e-9; end
if ~isfield(opts,'tolFun'), opts.tolFun=1e-8; end
if ~isfield(opts,'likelihood'), opts.likelihood='continuous'; end
likelihood=lower(char(opts.likelihood));
if ~any(strcmp(likelihood,{'continuous','rounded'})), error('likelihood harus continuous atau rounded.'); end

y=double(y(:)); n=numel(y);
if isempty(y)||any(~isfinite(y))||any(y<=0), error('y harus positif dan berhingga.'); end
model=lower(char(model));
loEta=max(min(y)*1e-3,1e-8); hiEta=max(y)*10;
qBounds=[-10,1.999]; betaBounds=[.1,60]; etaBounds=[loEta,hiEta];
if isfield(opts,'qBounds'), qBounds=opts.qBounds; end
if isfield(opts,'betaBounds'), betaBounds=opts.betaBounds; end
if isfield(opts,'etaBounds'), etaBounds=opts.etaBounds; end

switch model
 case 'qweibull'
  lb=[qBounds(1),betaBounds(1),etaBounds(1)]; ub=[qBounds(2),betaBounds(2),etaBounds(2)]; k=3;
  starts=local_qw_starts(y,startTheta,opts.nStarts);
 case 'qexp'
  lb=[qBounds(1),etaBounds(1)]; ub=[qBounds(2),etaBounds(2)]; k=2;
  starts=local_qe_starts(y,startTheta,opts.nStarts);
 case 'weibull'
  lb=[betaBounds(1),etaBounds(1)]; ub=[betaBounds(2),etaBounds(2)]; k=2;
  starts=local_w_starts(y,startTheta,opts.nStarts);
 case 'exponential'
  k=1;
  if strcmp(likelihood,'continuous')
   eta=mean(y); theta=[1,1,eta];
   nll=n*log(eta)+sum(y)/eta;
   fit=make_fit(model,theta,nll,k,n,1,0,1,likelihood); return;
  else
   lb=etaBounds(1); ub=etaBounds(2); starts=mean(y);
  end
 otherwise
  error('Model tidak dikenal: %s',model);
end

optim=optimset('Display','off','MaxFunEvals',opts.maxFunEvals,'MaxIter',opts.maxIter, ...
    'TolX',opts.tolX,'TolFun',opts.tolFun);

best=Inf;
bestTheta=[];
bestExit=-1;
bestCount=NaN;
bestStart=NaN;

startRows=nan(size(starts,1),5);

% Menyimpan parameter akhir setiap titik awal
startParamRows=nan(size(starts,1),numel(lb));

for s=1:size(starts,1)

    th0=starts(s,:);

    th0=min(max(th0,lb+1e-8.*(ub-lb)), ...
        ub-1e-8.*(ub-lb));

    z0=local_encode(th0,lb,ub);

    obj=@(z)local_objective(z,y,model,lb,ub,likelihood);

    f0=obj(z0);

    [z,fval,ef,out]=fminsearch(obj,z0,optim);

    th=local_decode(z,lb,ub);

    % Simpan parameter akhir setiap start
    startParamRows(s,:)=th;

    if isfinite(fval) && fval<1e99 && fval<best

        best=fval;
        bestTheta=th;
        bestExit=ef;
        bestCount=out.funcCount;
        bestStart=s;

    end

    startRows(s,:)=[s,f0,fval,ef,out.funcCount];

end

if isempty(bestTheta) || best>=1e99
    error('MLE %s (%s) gagal menemukan solusi feasible.',model,likelihood);
end
switch model
 case 'qweibull', theta=bestTheta;
 case 'qexp', theta=[bestTheta(1),1,bestTheta(2)];
 case 'weibull', theta=[1,bestTheta(1),bestTheta(2)];
 case 'exponential', theta=[1,1,bestTheta(1)];
end
nll=local_nll(y,theta,likelihood);
fit=make_fit(model,theta,nll,k,n,bestExit,bestCount,bestStart,likelihood);
fit.startDiagnostics=startRows;
fit.startInitialTheta=starts;
fit.startParameterDiagnostics=startParamRows;
end

function fit=make_fit(model,theta,nll,k,n,exitflag,funcCount,bestStart,likelihood)
fit=struct('model',model,'theta',theta,'q',theta(1),'beta',theta(2),'eta',theta(3), ...
 'NLL',nll,'AIC',2*k+2*nll,'BIC',k*log(n)+2*nll,'k',k, ...
 'exitflag',exitflag,'funcCount',funcCount,'bestStart',bestStart,'likelihood',likelihood);
end
function nll=local_nll(y,theta,likelihood)
if strcmp(likelihood,'rounded'), nll=ta45_nll_rounded(round(y*1e6),theta); else, nll=qw_nll(y,theta); end
end
function f=local_objective(z,y,model,lb,ub,likelihood)
th=local_decode(z,lb,ub);
switch model
 case 'qweibull', theta=th;
 case 'qexp', theta=[th(1),1,th(2)];
 case 'weibull', theta=[1,th(1),th(2)];
 case 'exponential', theta=[1,1,th(1)];
 otherwise, error('model invalid');
end
f=local_nll(y,theta,likelihood);
if ~isfinite(f), f=1e100; end
end
function z=local_encode(th,lb,ub)
u=(th-lb)./(ub-lb); u=min(max(u,1e-8),1-1e-8); z=log(u./(1-u));
end
function th=local_decode(z,lb,ub)
u=zeros(size(z)); ix=z>=0; u(ix)=1./(1+exp(-z(ix))); ez=exp(z(~ix)); u(~ix)=ez./(1+ez);
th=lb+(ub-lb).*u;
end

function S=local_qw_starts(y,w,nS)

% Titik awal dasar berbasis data
defaultStarts=[
    1.5,2,median(y);
    1.25,1.5,median(y);
    1.5,4,median(y);
    1.8,1.5,mean(y);
    1.95,1,mean(y);
    1.05,3,mean(y);
    .8,3,2*max(y);
    .5,4,2*max(y);
    0,2,2*max(y);
    -1,2,2*max(y)
    ];

% Menerima titik awal khusus dari pengguna
if isempty(w)

    S=defaultStarts;

else

    W=double(w);

    if isvector(W) && numel(W)==3
        W=reshape(W,1,3);
    end

    if size(W,2)~=3 || any(~isfinite(W(:)))
        error('Start q-Weibull harus berupa matriks m x 3.');
    end

    S=[W;defaultStarts];

end

% Batasi jumlah titik awal sesuai pengaturan
nS=max(1,round(nS));

S=S(1:min(size(S,1),nS),:);

end

function S=local_qe_starts(y,w,nS)
if ~isempty(w)&&numel(w)==3, base=[w(1),w(3)]; else, base=[1.5,mean(y)]; end
S=[base;1.2,median(y);1.8,mean(y);1.95,mean(y);.8,2*max(y);.5,2*max(y);0,2*max(y);-1,2*max(y)];
S=S(1:min(size(S,1),max(nS,1)),:);
end
function S=local_w_starts(y,w,nS)
if ~isempty(w)&&numel(w)==3, base=[w(2),w(3)]; else, base=[2,mean(y)]; end
betas=[base(1);.5;1;1.5;2;3;4;6;10];
S=zeros(numel(betas),2); S(1,:) = base;
for j=2:numel(betas)
 b=betas(j); e=mean(y.^b)^(1/b); S(j,:)=[b,e];
end
S=S(1:min(size(S,1),max(nS,1)),:);
end
