function TA45_BOOTSTRAP_V2(mode,B,root)
% TA45 bootstrap q-Weibull, v2.1. Self-contained, source-derived.
% TA45_BOOTSTRAP_V2('pilot')          : 30 P + 30 NP replicates
% TA45_BOOTSTRAP_V2('full',2000)      : extend SAME series to 2000 each
% TA45_BOOTSTRAP_V2('retry',2000)     : retry failed records, same samples
% Run only one instance. No original project file is changed.
% IID claim bootstrap; clustered/dependent claims require a different design.
% Risk definitions follow supplied ta45_risk_table, NOT yet verified against Bab III.
if nargin<1, mode='pilot'; end
if nargin<2, if strcmpi(mode,'pilot'), B=30; else, B=2000; end, end
if nargin<3, root='/MATLAB Drive/PAKET_ANALISIS_FINAL_RITL_MATLAB'; end
mode=validatestring(mode,{'pilot','full','retry'});
validateattributes(B,{'numeric'},{'scalar','integer','>=',2,'<=',100000});
oldrng=rng; cleanup=onCleanup(@()rng(oldrng)); %#ok<NASGU>
D=fullfile(root,'output','TA45_BOOTSTRAP_V2_1');
if ~isfolder(D), mkdir(D); end
W=load(fullfile(root,'output','TA45_MASTER_WORKSPACE.mat'),'y');
A=load(fullfile(root,'output','TA45_TAHAP_LANJUT_01','TA45_TAHAP_LANJUT_01.mat'),'fitQ60');
y=double(W.y(:)); theta=A.fitQ60.theta(:)';
assert(numel(y)==23616 && all(isfinite(y)) && all(y>0),'Data y tidak sesuai.');
assert(abs(qw_nll(y,theta)-A.fitQ60.NLL)<1e-5,'Data/satuan/source berbeda dari Tahap 01.');
cfg=struct('version','2.1','alphas',[.90 .95 .975 .99 .995], ...
 'rates',[0 .05 .10 .20],'refAlpha',.95,'seed',271115,'nStarts',10, ...
 'maxFunEvals',40000,'maxIter',12000,'tolX',1e-9,'tolFun',1e-8, ...
 'likelihood','continuous','nllAgreement',1e-5,'roundRupiah',true);
% Exact source, data and configuration matching prevents mixed checkpoints.
source=fileread([mfilename('fullpath') '.m']);
meta=struct('cfg',cfg,'theta',theta,'y',y,'source',source);
metaFile=fullfile(D,'METADATA.mat');
if isfile(metaFile)
 M=load(metaFile,'meta');
 assert(isequaln(M.meta,meta),'Checkpoint berbeda. Gunakan folder baru; jangan campur hasil.');
else
 b_save(metaFile,struct('meta',meta));
end
% Numerical formula checks also executed in the user's MATLAB before bootstrap.
ta45_selftest(D);
assert(isinf(b_quantile([1 Inf Inf],.975)),'Inf percentile self-test failed.');
assert(b_quantile([1 2 3],.5)==2,'Quantile self-test failed.');
ref=b_core(theta,cfg.refAlpha);
assert(all(isfinite(ref)) && ref(3)>0,'Kalibrasi loading tidak berhingga.');
a=cfg.rates*ref(2)/ref(3); bb=cfg.rates*ref(2)/ref(4);
cal=table(cfg.rates(:)*100,a(:),bb(:),'VariableNames',{'TargetPercent','a_per_juta','b_dimensionless'});
writetable(cal,fullfile(D,'LOADING.csv'));
[point,names]=b_metrics(theta,cfg,a,bb);
writetable(array2table(point,'VariableNames',names),fullfile(D,'POINT_ESTIMATE.csv'));
observed=b_gof(y,theta);
fprintf('\nTA45 V2.1: %s, B=%d PER METHOD; n=%d\n',mode,B,numel(y));
fprintf('Output: %s\n',D);
methods={'P','NP'};
for m=1:2
 method=methods{m}; md=fullfile(D,method);
 if ~isfolder(md), mkdir(md); end
 records=cell(B,1);
 for i=1:B
  path=fullfile(md,sprintf('rep_%06d.mat',i));
  if isfile(path)
   old=load(path,'rec');
   assert(old.rec.index==i && strcmp(old.rec.method,method),'Record mismatch.');
   if old.rec.ok || ~strcmp(mode,'retry'), records{i}=old.rec; continue; end
  end
  timer=tic;
  rec=struct('index',i,'method',method,'seed',cfg.seed+1000000*m+i, ...
    'ok',false,'message','','theta',nan(1,3),'NLL',NaN, ...
    'values',nan(size(point)),'gof',[NaN NaN],'nearBest',0, ...
    'boundary',false,'seconds',NaN,'audit',{{}},'zeroRounded',0);
  try
   rng(rec.seed,'twister');
   if strcmp(method,'P')
    ys=qw_rnd(numel(y),theta(1),theta(2),theta(3));
    if cfg.roundRupiah
     ys=round(ys*1e6)/1e6;
     rec.zeroRounded=sum(ys==0);
     assert(rec.zeroRounded==0,'Simulated zero after rounding; observation model needs review.');
    end
   else
    ys=y(randi(numel(y),numel(y),1));
   end
   [f,rec.audit,rec.nearBest,rec.boundary]=b_fit(ys,theta,cfg);
   rec.theta=f.theta; rec.NLL=f.NLL;
   rec.values=b_metrics(f.theta,cfg,a,bb);
   rec.gof=b_gof(ys,f.theta);
   assert(~any(isnan(rec.values)) && all(isfinite(rec.gof)),'Numerical result invalid.');
   rec.ok=true;
  catch ME
   rec.message=getReport(ME,'basic','hyperlinks','off');
  end
  rec.seconds=toc(timer);
  % Commit only complete record. Interrupted work repeats this same seed.
  b_save(path,struct('rec',rec));
  records{i}=rec;
  fprintf('%s %d/%d | valid=%d | %.1fs | %s\n',method,i,B,rec.ok,rec.seconds,rec.message);
  if mod(i,10)==0, b_summary(records(1:i),names,point,md,observed,method); end
 end
 b_summary(records,names,point,md,observed,method);
 secs=cellfun(@(r)r.seconds,records);
 fprintf('%s mean %.2fs/rep; projected 2000: %.2f h; remaining to 2000: %.2f h\n', ...
   method,mean(secs),2000*mean(secs)/3600,max(0,2000-B)*mean(secs)/3600);
end
fprintf('\nSELESAI. Pilot bukan CI final. Periksa STATUS dan DIAGNOSTICS kedua metode.\n');
fprintf('Resume: panggil kembali dengan mode dan B yang sama. Jangan jalankan dua instance.\n');
end

function [f,audit,near,boundary]=b_fit(y,t,c)
% Several distinct starts, followed by rescue only if acceptance fails.
starts=[t; t+[.015 0 0]; t+[-.015 0 0]; ...
 t.*[1 .85 1.15]; t.*[1 1.15 .85]; ...
 1.25 1.5 median(y); 1.8 1.5 mean(y); 1.95 1 mean(y); ...
 .8 3 2*max(y); -.5 4 2*max(y)];
opts=c; audit={}; accepted=false;
for pass=1:2
 opts.nStarts=size(starts,1);
 if pass==2, opts.maxFunEvals=2*c.maxFunEvals; opts.maxIter=2*c.maxIter; end
 raw=ta45_fit_one_model(y,'qweibull',starts,opts);
 d=raw.startDiagnostics; pars=raw.startParameterDiagnostics;
 audit{pass}=struct('initial',raw.startInitialTheta,'diagnostics',d,'parameters',pars); %#ok<AGROW>
 good=d(:,4)>0 & isfinite(d(:,3)) & d(:,3)<1e99;
 if any(good)
  ids=find(good); [best,k]=min(d(ids,3)); winner=ids(k);
  near=sum(good & abs(d(:,3)-best)<=c.nllAgreement);
  lowerUnconverged=any(~good & d(:,3)<best-c.nllAgreement);
  accepted=near>=2 && ~lowerUnconverged;
  f=struct('theta',pars(winner,:),'NLL',best);
  if accepted, break; end
 end
 starts=[raw.theta; pars; starts]; %#ok<AGROW>
end
assert(accepted,'MLE tidak lolos: perlu >=2 start konvergen pada NLL terbaik dan tidak ada solusi nonkonvergen lebih baik.');
assert(abs(qw_nll(y,f.theta)-f.NLL)<1e-5,'NLL validation failed.');
lb=[-10 .1 max(min(y)*1e-3,1e-8)]; ub=[1.999 60 10*max(y)];
u=(f.theta-lb)./(ub-lb); boundary=any(u<1e-6 | u>1-1e-6);
end

function r=b_core(t,p)
q=t(1); beta=t(2); eta=t(3);
v=qw_var(p,q,beta,eta);
assert(isfinite(v),'VaR overflow.');
if ~qw_moment_exists(1,q,beta), r=[v Inf Inf Inf]; return; end
tce=qw_partial_moment(1,v,q,beta,eta)/(1-p);
assert(isfinite(tce) && tce>=v,'Finite-moment TCE failed numerically.');
if ~qw_moment_exists(2,q,beta), r=[v tce Inf Inf]; return; end
m2=qw_partial_moment(2,v,q,beta,eta)/(1-p);
assert(isfinite(m2),'Finite second moment overflow.');
tv=m2-tce^2;
assert(tv>=-1e-8*max(1,tce^2),'TV negative beyond roundoff tolerance.');
tv=max(0,tv); r=[v tce tv sqrt(tv)];
end

function [v,names]=b_metrics(t,c,a,bb)
[ok1,tau]=qw_moment_exists(1,t(1),t(2)); ok2=qw_moment_exists(2,t(1),t(2));
margin=(2*t(2)+2)/(t(2)+2)-t(1);
v=[t tau double(ok1) double(ok2) margin];
names={'q','beta','eta_juta','tau','Moment1Finite','Moment2Finite','Moment2Margin'};
for j=1:numel(c.alphas)
 p=c.alphas(j); tag=strrep(sprintf('%.1f',100*p),'.','p');
 r=b_core(t,p); v=[v r]; %#ok<AGROW>
 names=[names strcat({'VaR_','TCE_','TV_','TSD_'},tag)]; %#ok<AGROW>
 for k=1:numel(c.rates)
  if a(k)==0, tvp=r(2); tsdp=r(2); else, tvp=r(2)+a(k)*r(3); tsdp=r(2)+bb(k)*r(4); end
  v=[v tvp tsdp]; %#ok<AGROW>
  names=[names {sprintf('TVP_%s_L%d',tag,round(100*c.rates(k))), ...
      sprintf('TSDP_%s_L%d',tag,round(100*c.rates(k)))}]; %#ok<AGROW>
 end
end
end

function z=b_gof(y,t)
% KS uses rounded-Rupiah CDF. AD is a continuous-CDF discrepancy SCORE;
% its null simulation repeats rounding and refitting, not textbook AD tables.
y=sort(y(:)); n=numel(y);
ks=ta45_discrete_ks(y,t);
ls=qw_logsurv(y,t(1),t(2),t(3));
lf=log(-expm1(ls));
ad=-n-sum(((2*(1:n)'-1)/n).*(lf+flipud(ls)));
z=[ks ad];
end

function q=b_quantile(x,p)
% Inverse empirical CDF (type 1), intentionally no Inf-Inf interpolation.
x=sort(x(:)); assert(~isempty(x) && ~any(isnan(x)),'Invalid percentile input.');
q=x(max(1,ceil(p*numel(x))));
end

function b_summary(records,names,point,D,obs,method)
N=numel(records); ok=cellfun(@(r)r.ok,records); nv=sum(ok); nf=N-nv;
X=nan(N,numel(names)); G=nan(N,2); flags=false(N,1); secs=zeros(N,1); msg=cell(N,1); near=zeros(N,1);
for i=1:N
 r=records{i}; X(i,:)=r.values; G(i,:)=r.gof; flags(i)=r.boundary; secs(i)=r.seconds; msg{i}=r.message; near(i)=r.nearBest;
end
T=array2table(X,'VariableNames',names); T.Replicate=(1:N)'; T.Valid=ok;
writetable(T,fullfile(D,'REPLICATES.csv'));
Diag=table((1:N)',ok,flags,near,secs,msg,'VariableNames',{'Replicate','Valid','NearNumericalBoundary','ConvergedNearBest','Seconds','Message'});
writetable(Diag,fullfile(D,'DIAGNOSTICS.csv'));
S=table(N,nv,nf,sum(flags & ok),'VariableNames',{'Attempted','Valid','Failed','BoundaryValid'});
if nv>0
 S.Moment2DivergentFraction=mean(X(ok,6)==0);
 S.Moment2DivergentMCSE=sqrt(S.Moment2DivergentFraction*(1-S.Moment2DivergentFraction)/nv);
else
 S.Moment2DivergentFraction=NaN; S.Moment2DivergentMCSE=NaN;
end
writetable(S,fullfile(D,'STATUS.csv'));
rows={};
if nv>0
 for j=1:numel(names)
  x=X(ok,j); lo=b_quantile(x,.025); hi=b_quantile(x,.975);
  % No means/SDs of mixtures containing infinity. Report finite fraction.
  rows(end+1,:)={names{j},point(j),nv,nf,sum(isinf(x)), ...
   b_quantile(x,.5),lo,hi,nf==0}; %#ok<AGROW>
 end
 C=cell2table(rows,'VariableNames',{'Metric','Point','Valid','Failed','InfiniteCount','Median','Percentile95Lower','Percentile95Upper','NoFailedReplicates'});
 writetable(C,fullfile(D,'INTERVALS.csv'));
 % Prefix sensitivity is Monte Carlo stability evidence, not a proof of coverage.
 sizes=unique([min(nv,30) floor(nv/2) nv]); sizes=sizes(sizes>0); stab={};
 for k=sizes
  Z=X(ok,:); Z=Z(1:k,:);
  for j=1:numel(names)
   stab(end+1,:)={k,names{j},b_quantile(Z(:,j),.025),b_quantile(Z(:,j),.975)}; %#ok<AGROW>
  end
 end
 writetable(cell2table(stab,'VariableNames',{'ValidPrefix','Metric','Lower','Upper'}),fullfile(D,'MC_STABILITY.csv'));
end
if strcmp(method,'P')
 rows={}; labels={'KS_RoundedRp','AD_ContinuousScore_RoundedCalibration'};
 for j=1:2
  k=sum(G(ok,j)>=obs(j));
  % Failed fits remain in denominator for worst-case bounds.
  lower=(1+k)/(N+1); upper=(1+k+nf)/(N+1); p=NaN; se=NaN;
  if nf==0, p=lower; se=sqrt(p*(1-p)/N); end
  rows(end+1,:)={labels{j},obs(j),N,nv,nf,p,lower,upper,se}; %#ok<AGROW>
 end
 writetable(cell2table(rows,'VariableNames',{'Statistic','Observed','Attempted','Valid','Failed','PvalueIfNoFailures','PvalueLowerBound','PvalueUpperBound','ApproxMCSE'}),fullfile(D,'GOF.csv'));
end
end

function b_save(path,payload)
% Keep prior record until a fully written temporary MAT is available.
tmp=[path '.pending.mat']; save(tmp,'-struct','payload','-v7');
[ok,msg]=movefile(tmp,path,'f'); assert(ok,'%s',msg);
end

% ---- Supplied TA45 helper: 016_ta45_fit_one_model.m ----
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


% ---- Supplied TA45 helper: 001_qw_cdf.m ----
function F = qw_cdf(y,q,beta,eta)
%QW_CDF q-Weibull CDF, computed stably from log survival.
ls = qw_logsurv(y,q,beta,eta);
F = -expm1(ls);
F(isnan(y)) = NaN;
F(y < 0) = 0;
F(isinf(y) & y > 0) = 1;
F = min(max(F,0),1);
end


% ---- Supplied TA45 helper: 002_qw_logpdf.m ----
function lp = qw_logpdf(y,q,beta,eta)
%QW_LOGPDF Log-density of the q-Weibull model used in Bab II.
% This function is deliberately separate from qw_nll for independent tests.

if ~(isscalar(q) && isscalar(beta) && isscalar(eta) && ...
        isfinite(q) && isfinite(beta) && isfinite(eta) && ...
        q < 2 && beta > 0 && eta > 0)
    error('Parameter harus memenuhi q<2, beta>0, eta>0.');
end

y = double(y);
lp = -Inf(size(y));
lp(isnan(y)) = NaN;
ix = isfinite(y) & y > 0;
if any(ix(:))
    ly = log(y(ix)) - log(eta);
    logz = beta .* ly;
    if q == 1
        z = exp(logz);
        val = log(beta) - log(eta) + (beta-1).*ly - z;
        val(~isfinite(z)) = -Inf;
    elseif q < 1
        logA = log1p(-q) + logz;
        val = -Inf(size(logA));
        ok = logA < 0;
        if any(ok)
            logBase = log(-expm1(logA(ok)));
            val(ok) = log(2-q) + log(beta) - log(eta) + ...
                (beta-1).*ly(ok) + logBase./(1-q);
        end
    else
        logA = log(q-1) + logz;
        logOnePlusA = max(logA,0) + log1p(exp(-abs(logA)));
        val = log(2-q) + log(beta) - log(eta) + ...
            (beta-1).*ly + logOnePlusA./(1-q);
    end
    lp(ix) = val;
end

% Right-hand limit at y=0.
ix0 = (y == 0);
if any(ix0(:))
    if beta < 1
        lp(ix0) = Inf;
    elseif beta == 1
        lp(ix0) = log(2-q) - log(eta);
    else
        lp(ix0) = -Inf;
    end
end
end


% ---- Supplied TA45 helper: 003_qw_logsurv.m ----
function ls = qw_logsurv(y,q,beta,eta)
%QW_LOGSURV Log survival of the q-Weibull distribution in the thesis.
% Parameterization: S(y)=[1-(1-q)(y/eta)^beta]^((2-q)/(1-q)).
% Valid for q<2, beta>0, eta>0; y is in the same units as eta.

validate_qw_parameters(q,beta,eta);
y = double(y);
ls = nan(size(y));
ls(y < 0) = 0;                 % S(y)=1 for y<0
ls(y == 0) = 0;
ls(isinf(y) & y > 0) = -Inf;
ix = isfinite(y) & y > 0;
if ~any(ix(:)), return; end
ly = log(y(ix)) - log(eta);
logz = beta .* ly;

if q == 1
    z = exp(logz);
    val = -z;
    val(~isfinite(z)) = -Inf;
elseif q < 1
    logA = log1p(-q) + logz;
    val = -Inf(size(logA));
    ok = logA < 0;
    if any(ok)
        logOneMinusA = log(-expm1(logA(ok)));
        val(ok) = ((2-q)/(1-q)) .* logOneMinusA;
    end
else
    logA = log(q-1) + logz;
    logOnePlusA = local_log1pexp(logA);
    val = -((2-q)/(q-1)) .* logOnePlusA;
end
ls(ix) = val;
end

function z = local_log1pexp(x)
z = max(x,0) + log1p(exp(-abs(x)));
end

function validate_qw_parameters(q,beta,eta)
if ~(isscalar(q) && isscalar(beta) && isscalar(eta) && ...
        isfinite(q) && isfinite(beta) && isfinite(eta) && ...
        q < 2 && beta > 0 && eta > 0)
    error('Parameter harus memenuhi q<2, beta>0, eta>0.');
end
end


% ---- Supplied TA45 helper: 004_qw_moment_exists.m ----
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


% ---- Supplied TA45 helper: 005_qw_nll.m ----
function [nll,lp] = qw_nll(y,theta)
%QW_NLL Negative log-likelihood for q-Weibull theta=[q,beta,eta].
penalty = 1e100;
y = double(y(:));
theta = double(theta(:).');
nll = penalty;
lp = -Inf(size(y));
if numel(theta) ~= 3 || any(~isfinite(theta)), return; end
q=theta(1); beta=theta(2); eta=theta(3);
if ~(q<2 && beta>0 && eta>0) || isempty(y) || any(~isfinite(y)) || any(y<=0)
    return;
end
lp = qw_logpdf(y,q,beta,eta);
if any(~isfinite(lp))
    nll = penalty;
    return;
end
nll = -sum(lp);
if ~isfinite(nll), nll=penalty; end
end


% ---- Supplied TA45 helper: 006_qw_partial_moment.m ----
function M = qw_partial_moment(r,v,q,beta,eta)
%QW_PARTIAL_MOMENT Closed-form tail partial moment M_r(v)=int_v^y+ y^r f(y)dy.
% Uses the upper incomplete Beta tail via MATLAB's regularized betainc.
% For q>1, returns Inf if r >= beta*(2-q)/(q-1).
if ~(isscalar(r) && isfinite(r) && r >= 0)
    error('r harus skalar dan tidak negatif.');
end
if ~(isscalar(v) && isfinite(v) && v >= 0)
    error('v harus skalar, berhingga, dan tidak negatif.');
end
if ~(isscalar(q) && isfinite(q) && q < 2 && ...
        isscalar(beta) && isfinite(beta) && beta > 0 && ...
        isscalar(eta) && isfinite(eta) && eta > 0)
    error('Parameter harus memenuhi q<2, beta>0, eta>0.');
end
if v == 0 && r == 0
    M = 1;
    return;
end

if q < 1
    yUpper = eta*(1-q)^(-1/beta);
    if v >= yUpper
        M = 0;
        return;
    end
    a = 1 + r/beta;
    b = (2-q)/(1-q);
    z = (1-q)*(v/eta)^beta;
    % B(a,b)*(1-I_z(a,b)) = B(a,b)*I_(1-z)(b,a)
    regUpper = betainc(max(0,min(1,1-z)),b,a);
    if regUpper == 0
        M = 0;
    else
        logM = log(2-q) + r*log(eta) - (1+r/beta)*log(1-q) + ...
            betaln(a,b) + log(regUpper);
        M = exp(logM);
    end
elseif q == 1
    a = 1 + r/beta;
    z = (v/eta)^beta;
    regUpper = gammainc(z,a,'upper');
    if regUpper == 0
        M = 0;
    else
        M = exp(r*log(eta) + gammaln(a) + log(regUpper));
    end
else
    a = 1 + r/beta;
    b = 1/(q-1) - 1 - r/beta;
    if b <= 0
        M = Inf;
        return;
    end
    logu = log(q-1) + beta*(log(max(v,realmin))-log(eta));
    % log(1-w) where w=u/(1+u), evaluated stably.
    logOneMinusW = -max(logu,0) - log1p(exp(-abs(logu)));
    oneMinusW = exp(logOneMinusW);
    regUpper = betainc(oneMinusW,b,a);
    if regUpper == 0
        M = 0;
    else
        logM = log(2-q) + r*log(eta) - (1+r/beta)*log(q-1) + ...
            betaln(a,b) + log(regUpper);
        M = exp(logM);
    end
end
end


% ---- Supplied TA45 helper: 007_qw_pdf.m ----
function f = qw_pdf(y,q,beta,eta)
%QW_PDF q-Weibull density; see qw_logpdf.m.
lp = qw_logpdf(y,q,beta,eta);
f = exp(lp);
f(isnan(y)) = NaN;
f(y < 0) = 0;
f(isinf(y) & y > 0) = 0;
end


% ---- Supplied TA45 helper: 008_qw_rnd.m ----
function x = qw_rnd(n,q,beta,eta)
%QW_RND Random generation by inverse transform from the q-Weibull quantile.
if ~(isscalar(n) && n>=1 && n==floor(n))
    error('n harus bilangan bulat positif.');
end
u = rand(n,1);
u = min(max(u,eps),1-eps);
x = qw_var(u,q,beta,eta);
end


% ---- Supplied TA45 helper: 009_qw_var.m ----
function v = qw_var(p,q,beta,eta)
%QW_VAR Quantile/VaR of q-Weibull for confidence p in (0,1).
if any(~isfinite(p(:))) || any(p(:) <= 0) || any(p(:) >= 1)
    error('p harus berada pada interval terbuka (0,1).');
end
if ~(isscalar(q) && isscalar(beta) && isscalar(eta) && ...
        isfinite(q) && isfinite(beta) && isfinite(eta) && ...
        q < 2 && beta > 0 && eta > 0)
    error('Parameter harus memenuhi q<2, beta>0, eta>0.');
end
logS = log1p(-double(p));
if q == 1
    z = -logS;
elseif q < 1
    z = -expm1(logS.*(1-q)./(2-q))./(1-q);
else
    z = expm1(logS.*(1-q)./(2-q))./(q-1);
end
v = eta .* z.^(1/beta);
end


% ---- Supplied TA45 helper: 011_ta45_discrete_ks.m ----
function D = ta45_discrete_ks(y,theta)
%TA45_DISCRETE_KS KS discrepancy for integer-Rupiah observations.
y=double(y(:)); n=numel(y); xRp=round(y*1e6);
[xu,~,g]=unique(xRp); cnt=accumarray(g,1);
empLeq=cumsum(cnt)/n; empLess=(cumsum(cnt)-cnt)/n;
Flo=qw_cdf(max(0,(xu-.5)/1e6),theta(1),theta(2),theta(3));
Fhi=qw_cdf((xu+.5)/1e6,theta(1),theta(2),theta(3));
D=max([max(empLeq-Fhi),max(Flo-empLess)]);
end


% ---- Supplied TA45 helper: 022_ta45_nll_rounded.m ----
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


% ---- Supplied TA45 helper: 027_ta45_selftest.m ----
function T = ta45_selftest(outDir)
%TA45_SELFTEST Independent numerical checks for q<1, q=1, and q>1.
if nargin<1, outDir=pwd; end
cases=[0.60,2.3,3.0; 1.00,2.3,3.0; 1.65625580776678,4.05998719307764,2.73349097112152];
labels={'q<1 finite support','q=1 Weibull limit','1<q<2 heavy tail'};
rows={};
for j=1:size(cases,1)
 q=cases(j,1); beta=cases(j,2); eta=cases(j,3);
 if q<1, upper=eta*(1-q)^(-1/beta); else, upper=Inf; end
 intPDF=integral(@(x)qw_pdf(x,q,beta,eta),0,upper,'RelTol',2e-8,'AbsTol',2e-10);
 grid=[0,eta*.25,eta,eta*3,eta*10,Inf];
 F=qw_cdf(grid,q,beta,eta); S=exp(qw_logsurv(grid,q,beta,eta));
 cdfErr=max(abs(F+S-1));
 p=[.5,.9,.99]; v=qw_var(p,q,beta,eta);
 qErr=max(abs(qw_cdf(v,q,beta,eta)-p));
 v0=eta; m0=qw_partial_moment(0,v0,q,beta,eta); s0=exp(qw_logsurv(v0,q,beta,eta));
 m0Err=abs(m0-s0);
 mErr=zeros(1,2);
 for r=1:2
  mc=qw_partial_moment(r,v0,q,beta,eta);
  mn=local_numeric_tail_moment(r,v0,q,beta,eta);
  mErr(r)=abs(mc-mn)/max(1,abs(mn));
 end
 rows(end+1,:)={labels{j},q,beta,eta,intPDF,abs(intPDF-1),cdfErr,qErr,m0Err,mErr(1),mErr(2)}; %#ok<AGROW>
end
% Explicit existence-boundary test: finite first moment but infinite second.
q=1.70; beta=3.5; eta=2.0;
[m1ok,tau]=qw_moment_exists(1,q,beta); [m2ok,~]=qw_moment_exists(2,q,beta);
assert(m1ok && ~m2ok && tau>1 && tau<2,'Uji batas momen gagal.');
T=cell2table(rows,'VariableNames',{'Case','q','beta','eta','PDFIntegral','PDFIntegralAbsError', ...
 'CDFSurvivalError','QuantileInversionError','M0SurvivalError','M1RelativeError','M2RelativeError'});
if any(T.PDFIntegralAbsError>2e-6) || any(T.CDFSurvivalError>1e-10) || ...
        any(T.QuantileInversionError>1e-9) || any(T.M0SurvivalError>1e-8) || ...
        any(T.M1RelativeError>2e-6) || any(T.M2RelativeError>2e-6)
    error('Self-test q-Weibull tidak lulus. Periksa tabel self-test.');
end
if ~isfolder(outDir), mkdir(outDir); end
writetable(T,fullfile(outDir,'TA45_SELFTEST_FORMULA.csv'));
fprintf('\nSELF-TEST q-WEIBULL LULUS. Uji momen batas: tau=%.8f; M1 hingga=%d; M2 hingga=%d.\n',tau,m1ok,m2ok);
end
function val=local_numeric_tail_moment(r,v,q,beta,eta)
if q<1
 z=(1-q)*(v/eta)^beta; a=1+r/beta;
 c=(2-q)*eta^r*(1-q)^(-1-r/beta);
 val=c*integral(@(t)t.^(a-1).*(1-t).^(1/(1-q)),z,1,'RelTol',2e-8,'AbsTol',2e-10);
elseif q==1
 z=(v/eta)^beta; a=1+r/beta;
 val=eta^r*integral(@(t)t.^(a-1).*exp(-t),z,Inf,'RelTol',2e-8,'AbsTol',2e-10);
else
 z=(q-1)*(v/eta)^beta; w=z/(1+z); a=1+r/beta; b=1/(q-1)-1-r/beta;
 if b<=0, val=Inf; return; end
 c=(2-q)*eta^r*(q-1)^(-1-r/beta);
 % Endpoint-regularizing substitution s=(1-t)^b avoids an integrable
 % singularity at t=1 when 0<b<1.
 smax=(1-w)^b;
 val=(c/b)*integral(@(s)(1-s.^(1/b)).^(a-1),0,smax,'RelTol',2e-8,'AbsTol',2e-10);
end
end

