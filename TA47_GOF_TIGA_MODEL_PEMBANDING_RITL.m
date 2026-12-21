function TA47_GOF_TIGA_MODEL_PEMBANDING_RITL(mode,B,root)
% TA47_GOF_TIGA_MODEL_PEMBANDING_RITL
% Bootstrap goodness-of-fit for q-exponential, Weibull, and exponential
% on the SAME RITL sample (n=23,616) used in Subsections 4.5-4.6.
%
% The q-Weibull row is imported from the already completed Subsection 4.6
% output: output/TA45_BOOTSTRAP_V2_1/P/GOF.csv.
%
% First run (pilot):
%   TA47_GOF_TIGA_MODEL_PEMBANDING_RITL('pilot',100)
% Full run after checking pilot:
%   TA47_GOF_TIGA_MODEL_PEMBANDING_RITL('full',10000)
%
% Run ONE MATLAB instance only. Existing valid replicate files are reused;
% failed/missing replicates are retried on the next call with the same seed.
% MLE is continuous-density MLE. Parametric bootstrap samples are rounded
% to the nearest Rupiah before refitting, matching the rounding convention
% in Subsection 4.6. KS is a discrete-Rupiah statistic; AD is a continuous
% CDF discrepancy score calibrated by the same bootstrap/refit procedure.

if nargin < 1 || isempty(mode), mode = 'pilot'; end
if nargin < 2 || isempty(B)
    if strcmpi(mode,'pilot'), B = 100; else, B = 10000; end
end
if nargin < 3 || isempty(root)
    root = '/MATLAB Drive/PAKET_ANALISIS_FINAL_RITL_MATLAB';
end
mode = validatestring(mode,{'pilot','full'});
validateattributes(B,{'numeric'},{'scalar','integer','>=',20,'<=',10000});

oldRng = rng;
cleanupRng = onCleanup(@() rng(oldRng)); %#ok<NASGU>

workspaceFile = fullfile(root,'output','TA45_MASTER_WORKSPACE.mat');
assert(isfile(workspaceFile), ...
    'Workspace tidak ditemukan: %s. Periksa nilai root.',workspaceFile);
W = load(workspaceFile,'y');
y = double(W.y(:));
assert(numel(y)==23616 && all(isfinite(y)) && all(y>0), ...
    'Data harus berupa 23.616 klaim RITL positif dan berhingga.');

outRoot = fullfile(root,'output','TA47_GOF_TIGA_MODEL_RITL');
if ~isfolder(outRoot), mkdir(outRoot); end

cfg = struct();
cfg.version = '1.0';
cfg.n = numel(y);
cfg.seedBase = 271215;
cfg.nStarts = 8;
cfg.maxFunEvals = 40000;
cfg.maxIter = 12000;
cfg.tolX = 1e-9;
cfg.tolFun = 1e-8;
cfg.nllAgreement = 1e-5;
cfg.roundRupiah = true;
cfg.rupiahPerJuta = 1e6;
cfg.bootstrap = 'parametric';
cfg.likelihood = 'continuous';

% Baseline starting values copied from the current RITL MLE table.
% Each comparison model is re-estimated from the same RITL observations.
base.qexp = [1.080771,1,4.569595];
base.weibull = [1,1.145176,5.880480];
base.exponential = [1,1,mean(y)];
models = {'qexp','weibull','exponential'};
labels = {'q-eksponensial','Weibull','Eksponensial'};

% Load and independently validate the q-Weibull baseline already used in
% Subsection 4.6, so the output fit table contains all four nested models.
qwMat = fullfile(root,'output','TA45_TAHAP_LANJUT_01','TA45_TAHAP_LANJUT_01.mat');
assert(isfile(qwMat),'File fit q-Weibull tidak ditemukan: %s',qwMat);
Q = load(qwMat,'fitQ60');
thetaQW = double(Q.fitQ60.theta(:)');
nllQW = qw_nll_local(y,thetaQW);
assert(abs(nllQW-Q.fitQ60.NLL)<1e-5, ...
    'NLL q-Weibull tidak cocok dengan workspace TA45; periksa data/satuan.');
% Pastikan hasil GOF q-Weibull berasal dari sampel dan parameter TA45 yang sama.
ta45MetaFile = fullfile(root,'output','TA45_BOOTSTRAP_V2_1','METADATA.mat');
assert(isfile(ta45MetaFile),'Metadata TA45 tidak ditemukan: %s',ta45MetaFile);
M45 = load(ta45MetaFile,'meta');
assert(isfield(M45,'meta') && isfield(M45.meta,'y') && isfield(M45.meta,'theta'), ...
    'Struktur metadata TA45 tidak lengkap.');
y45 = double(M45.meta.y(:)); t45 = double(M45.meta.theta(:)');
assert(numel(y45)==numel(y) && max(abs(y45-y))<1e-12, ...
    'Sampel TA45 tidak identik dengan sampel yang akan diuji.');
assert(numel(t45)==3 && max(abs(t45-thetaQW))<1e-10, ...
    'Parameter q-Weibull TA45 tidak cocok dengan fitQ60.');
fitQW = struct('model','qweibull','theta',thetaQW,'NLL',nllQW, ...
    'AIC',2*3+2*nllQW,'BIC',3*log(numel(y))+2*nllQW,'exitflag',NaN);

% Fit the three comparison models and save exact fitted parameters.
fitObs = struct();
fitRows = cell(numel(models)+1,8);
fitRows(1,:) = {'q-Weibull',thetaQW(1),thetaQW(2),thetaQW(3), ...
    fitQW.NLL,fitQW.AIC,fitQW.BIC,fitQW.exitflag};
for m = 1:numel(models)
    model = models{m};
    f = fit_model(y,model,base.(model),cfg);
    fitObs.(model) = f;
    fitRows(m+1,:) = {labels{m},f.theta(1),f.theta(2),f.theta(3), ...
        f.NLL,f.AIC,f.BIC,f.exitflag};
end
fitTable = cell2table(fitRows,'VariableNames', ...
    {'Model','q_hat','beta_hat','eta_juta','NLL','AIC','BIC','Exitflag'});
writetable(fitTable,fullfile(outRoot,'MODEL_FITS.csv'));

% Checkpoint metadata: do not mix results from a different sample/configuration.
sourceText = fileread([mfilename('fullpath') '.m']);
meta = struct('cfg',cfg,'y',y,'thetaQW',thetaQW,'nllQW',nllQW, ...
    'base',base,'fitObs',fitObs,'source',sourceText);
metaPath = fullfile(outRoot,'METADATA.mat');
if isfile(metaPath)
    oldMeta = load(metaPath,'meta');
    assert(isequaln(oldMeta.meta,meta), ...
        'Metadata berbeda. Jangan campur checkpoint; gunakan folder output baru.');
else
    save(metaPath,'meta','-v7');
end

% Read the already completed q-Weibull bootstrap GOF result.
qwFile = fullfile(root,'output','TA45_BOOTSTRAP_V2_1','P','GOF.csv');
qwTable = table();
qwRepTable = table();
qwRepFile = fullfile(root,'output','TA45_BOOTSTRAP_V2_1','P','REPLICATES.csv');
if isfile(qwFile)
    qwTable = readtable(qwFile);
end
if isfile(qwRepFile)
    qwRepTable = readtable(qwRepFile);
end
if ~isempty(qwTable)
    obsQWCheck = gof_statistics(y,thetaQW);
    for jj=1:height(qwTable)
        statCheck = string(qwTable.Statistic(jj));
        if contains(statCheck,'KS')
            expectedObs = obsQWCheck.KS;
        else
            expectedObs = obsQWCheck.AD;
        end
        assert(abs(expectedObs-qwTable.Observed(jj))<1e-8, ...
            'Statistik GOF q-Weibull tidak cocok dengan data/parameter TA45.');
    end
end
if isempty(qwTable)
    warning(['Hasil q-Weibull dari Subbab 4.6 tidak ditemukan pada %s. ' ...
        'Ringkasan gabungan akan memuat tiga model pembanding saja.'],qwFile);
end

summaryRows = {};
for m = 1:numel(models)
    model = models{m};
    modelDir = fullfile(outRoot,model);
    if ~isfolder(modelDir), mkdir(modelDir); end
    obs = gof_statistics(y,fitObs.(model).theta);
    statNames = {'KS_RoundedRp','AD_ContinuousScore_RoundedCalibration'};
    statCols = {'KS','AD'};
    T = nan(B,2);
    valid = false(B,1);
    seconds = nan(B,1);
    messages = repmat({''},B,1);

    fprintf('\nMODEL %s | %s | n=%d | B=%d\n',model,mode,numel(y),B);
    fprintf('Parameter observed: q=%.10f beta=%.10f eta=%.10f\n', ...
        fitObs.(model).theta(1),fitObs.(model).theta(2),fitObs.(model).theta(3));
    fprintf('NLL=%.10f | AIC=%.10f | BIC=%.10f\n', ...
        fitObs.(model).NLL,fitObs.(model).AIC,fitObs.(model).BIC);

    for b = 1:B
        repPath = fullfile(modelDir,sprintf('rep_%06d.mat',b));
        if isfile(repPath)
            oldRec = load(repPath,'rec');
            if isfield(oldRec,'rec') && oldRec.rec.ok
                rec = oldRec.rec;
                T(b,:) = rec.stat;
                valid(b) = true;
                seconds(b) = rec.seconds;
                continue;
            end
        end

        rec = struct('index',b,'model',model,'seed',cfg.seedBase+100000*m+b, ...
            'ok',false,'stat',[NaN NaN],'theta',[NaN NaN NaN], ...
            'NLL',NaN,'seconds',NaN,'message','');
        timer = tic;
        try
            rng(rec.seed,'twister');
            ys = qw_random(numel(y),fitObs.(model).theta);
            if cfg.roundRupiah
                ys = round(ys*cfg.rupiahPerJuta)/cfg.rupiahPerJuta;
            end
            assert(all(isfinite(ys)) && all(ys>0), ...
                'Simulated data contain nonpositive/nonfinite values after rounding.');
            fb = fit_model(ys,model,fitObs.(model).theta,cfg);
            rec.theta = fb.theta;
            rec.NLL = fb.NLL;
            rec.stat = gof_statistics(ys,fb.theta);
            assert(all(isfinite(rec.stat)),'Nonfinite GOF statistic.');
            rec.ok = true;
        catch ME
            rec.message = getReport(ME,'basic','hyperlinks','off');
        end
        rec.seconds = toc(timer);
        atomic_save(repPath,rec);
        T(b,:) = rec.stat;
        valid(b) = rec.ok;
        seconds(b) = rec.seconds;
        messages{b} = rec.message;
        if mod(b,10)==0 || b==B
            fprintf('%s %d/%d | valid=%d | %.2fs\n',model,b,B,rec.ok,rec.seconds);
        end
    end

    % Re-read all records so skipped checkpoint rows are included consistently.
    for b = 1:B
        repPath = fullfile(modelDir,sprintf('rep_%06d.mat',b));
        if isfile(repPath)
            rr = load(repPath,'rec');
            if rr.rec.ok
                T(b,:) = rr.rec.stat;
                valid(b) = true;
                seconds(b) = rr.rec.seconds;
            else
                valid(b) = false;
            end
        end
    end

    nValid = sum(valid);
    nFailed = B-nValid;
    for j = 1:2
        vals = T(valid,j);
        if isempty(vals)
            q95=NaN; q99=NaN; mx=NaN; nExceed=NaN; pBoot=NaN;
        else
            q95 = empirical_quantile(vals,.95);
            q99 = empirical_quantile(vals,.99);
            mx = max(vals);
            nExceed = sum(vals>=obs(j));
            if nFailed==0
                pBoot = (1+nExceed)/(B+1);
            else
                pBoot = NaN; % Never silently discard failed replicates.
            end
        end
        if isnan(pBoot)
            decision = 'Belum dapat diputuskan: replikasi gagal';
        elseif pBoot < .05
            decision = 'Tolak H0 pada alpha 0,05';
        else
            decision = 'Tidak menolak H0 pada alpha 0,05';
        end
        summaryRows(end+1,:) = {labels{m},statNames{j},obs(j),q95,q99,mx, ...
            nExceed,B,nValid,nFailed,pBoot,decision}; %#ok<AGROW>
    end

    % Replicate-level CSV and diagnostic CSV.
    Rep = table((1:B)',T(:,1),T(:,2),valid,seconds,messages, ...
        'VariableNames',{'Replicate','KS','AD','Valid','Seconds','Message'});
    writetable(Rep,fullfile(modelDir,'GOF_REPLICATES.csv'));
    Status = table(B,nValid,nFailed,mean(seconds(isfinite(seconds))), ...
        'VariableNames',{'Attempted','Valid','Failed','MeanSeconds'});
    writetable(Status,fullfile(modelDir,'STATUS.csv'));

    if nFailed==0
        fprintf('SELESAI %s: semua %d replikasi valid.\n',model,B);
    else
        fprintf('PERHATIAN %s: %d replikasi gagal. Jalankan ulang untuk retry.\n',model,nFailed);
    end
end

% Add the already completed q-Weibull test from Subsection 4.6.
if ~isempty(qwTable)
    for j = 1:height(qwTable)
        stat = string(qwTable.Statistic(j));
        p = qwTable.PvalueIfNoFailures(j);
        nAttempt = qwTable.Attempted(j);
        nValid = qwTable.Valid(j);
        nFailed = qwTable.Failed(j);
        if contains(stat,'KS'), statName='KS_RoundedRp'; else, statName='AD_ContinuousScore_RoundedCalibration'; end
        obsVal = qwTable.Observed(j);
        nExceed = NaN; q95=NaN; q99=NaN; mx=NaN;
        if ~isempty(qwRepTable) && nFailed==0
            if contains(stat,'KS'), vals=qwRepTable.GOF1; else, vals=qwRepTable.GOF2; end
            if ismember('Valid',qwRepTable.Properties.VariableNames)
                vals=vals(logical(qwRepTable.Valid));
            end
            vals=vals(isfinite(vals));
            if numel(vals)==nAttempt
                nExceed=sum(vals>=obsVal);
                q95=empirical_quantile(vals,.95);
                q99=empirical_quantile(vals,.99);
                mx=max(vals);
                p=(1+nExceed)/(nAttempt+1);
            end
        elseif isfinite(p) && nFailed==0
            nExceed=max(0,round(p*(nAttempt+1)-1));
        end
        if ~isfinite(p)
            decision='Belum dapat diputuskan';
        elseif p < .05
            decision='Tolak H0 pada alpha 0,05';
        else
            decision='Tidak menolak H0 pada alpha 0,05';
        end
        summaryRows(end+1,:) = {'q-Weibull',statName,obsVal,q95,q99,mx, ...
            nExceed,nAttempt,nValid,nFailed,p,decision}; %#ok<AGROW>
    end
end

Summary = cell2table(summaryRows,'VariableNames', ...
    {'Model','Statistic','Observed','Bootstrap95','Bootstrap99','BootstrapMax', ...
     'Exceedances','Attempted','Valid','Failed','PvalueBootstrap','Decision'});
writetable(Summary,fullfile(outRoot,'GOF_SUMMARY_FOUR_MODELS.csv'));

fprintf('\n===== OUTPUT UTAMA =====\n');
fprintf('%s\n',outRoot);
fprintf('MODEL_FITS.csv\nGOF_SUMMARY_FOUR_MODELS.csv\n');
fprintf('Setiap folder model berisi GOF_REPLICATES.csv dan STATUS.csv.\n');
fprintf('Selesai. Jangan menafsirkan p-value model dengan replikasi gagal.\n');
end

% -------------------------------------------------------------------------
function f = fit_model(y,model,theta0,cfg)
y = double(y(:));
loEta = max(min(y)*1e-3,1e-8);
hiEta = max(y)*10;

if strcmp(model,'exponential')
    eta = mean(y);
    theta = [1,1,eta];
    nll = qw_nll_local(y,theta);
    f = make_fit_local(model,theta,nll,1,numel(y),1);
    return;
end

switch model
    case 'qexp'
        lb = [-10,loEta]; ub = [1.999,hiEta];
        if isempty(theta0), theta0=[1.080771,1,4.569595]; end
        starts = [theta0(1),theta0(3); ...
            1.2,median(y); 1.5,mean(y); 1.8,mean(y); 1.95,mean(y); ...
            .8,2*max(y); .5,2*max(y); 0,2*max(y)];
        k = 2;
    case 'weibull'
        lb = [.1,loEta]; ub = [60,hiEta];
        if isempty(theta0), theta0=[1,1.145176,5.880480]; end
        bvals = [theta0(2),.5,1,1.5,2,3,4,6];
        starts = zeros(numel(bvals),2);
        for i=1:numel(bvals)
            b = bvals(i);
            eta0 = mean(y.^b)^(1/b);
            starts(i,:) = [b,eta0];
        end
        starts(1,:) = [theta0(2),theta0(3)];
        k = 2;
    otherwise
        error('Model tidak dikenal: %s',model);
end

optim = optimset('Display','off','MaxFunEvals',cfg.maxFunEvals, ...
    'MaxIter',cfg.maxIter,'TolX',cfg.tolX,'TolFun',cfg.tolFun);
ns = size(starts,1);
vals = inf(ns,1); exits = -ones(ns,1); pars = nan(ns,size(starts,2));
for s=1:ns
    x0 = min(max(starts(s,:),lb+1e-8.*(ub-lb)),ub-1e-8.*(ub-lb));
    z0 = encode_local(x0,lb,ub);
    obj = @(z) objective_model(z,y,model,lb,ub);
    [z,fval,ef] = fminsearch(obj,z0,optim);
    pars(s,:) = decode_local(z,lb,ub);
    vals(s) = fval;
    exits(s) = ef;
end

[best,idx] = min(vals);
assert(isfinite(best) && best<1e99,'Semua titik awal MLE gagal.');
good = exits>0 & isfinite(vals) & vals<1e99;
near = sum(good & abs(vals-best)<=cfg.nllAgreement);
lowerUnconverged = any(~good & vals<best-cfg.nllAgreement);
assert(near>=2 && ~lowerUnconverged, ...
    'MLE belum lolos audit: perlu >=2 start konvergen dekat NLL terbaik.');

switch model
    case 'qexp', theta=[pars(idx,1),1,pars(idx,2)];
    case 'weibull', theta=[1,pars(idx,1),pars(idx,2)];
end
nll = qw_nll_local(y,theta);
assert(abs(nll-best)<1e-5,'Validasi NLL hasil optimasi gagal.');
f = make_fit_local(model,theta,nll,k,numel(y),exits(idx));
end

function f = make_fit_local(model,theta,nll,k,n,exitflag)
f = struct('model',model,'theta',theta,'NLL',nll, ...
    'AIC',2*k+2*nll,'BIC',k*log(n)+2*nll,'exitflag',exitflag);
end

function val = objective_model(z,y,model,lb,ub)
x = decode_local(z,lb,ub);
switch model
    case 'qexp', theta=[x(1),1,x(2)];
    case 'weibull', theta=[1,x(1),x(2)];
    otherwise, error('Model tidak dikenal.');
end
val = qw_nll_local(y,theta);
if ~isfinite(val), val=1e100; end
end

function z = encode_local(x,lb,ub)
u = (x-lb)./(ub-lb);
u = min(max(u,1e-8),1-1e-8);
z = log(u./(1-u));
end

function x = decode_local(z,lb,ub)
u = zeros(size(z));
ix = z>=0;
u(ix) = 1./(1+exp(-z(ix)));
ez = exp(z(~ix));
u(~ix) = ez./(1+ez);
x = lb+(ub-lb).*u;
end

function nll = qw_nll_local(y,theta)
lp = qw_logpdf_local(y,theta);
if any(~isfinite(lp)), nll=1e100; else, nll=-sum(lp); end
if ~isfinite(nll), nll=1e100; end
end

function lp = qw_logpdf_local(y,theta)
q=theta(1); beta=theta(2); eta=theta(3);
if ~(q<2 && beta>0 && eta>0), lp=-Inf(size(y)); return; end
ly=log(y./eta);
if abs(q-1)<1e-10
    z=exp(beta.*ly);
    lp=log(beta)-log(eta)+(beta-1).*ly-z;
elseif q<1
    logA=log1p(-q)+beta.*ly;
    lp=-Inf(size(y)); ok=logA<0;
    lp(ok)=log(2-q)+log(beta)-log(eta)+(beta-1).*ly(ok) ...
        +log(-expm1(logA(ok)))./(1-q);
else
    logA=log(q-1)+beta.*ly;
    logOnePlus=max(logA,0)+log1p(exp(-abs(logA)));
    lp=log(2-q)+log(beta)-log(eta)+(beta-1).*ly+logOnePlus./(1-q);
end
end

function ls = qw_logsurv_local(y,theta)
q=theta(1); beta=theta(2); eta=theta(3);
ls=zeros(size(y));
ix = y>0 & isfinite(y);
if any(ix)
    ly=log(y(ix)./eta);
    if abs(q-1)<1e-10
        z=exp(beta.*ly); val=-z;
    elseif q<1
        logA=log1p(-q)+beta.*ly;
        val=-Inf(size(logA)); ok=logA<0;
        val(ok)=((2-q)/(1-q)).*log(-expm1(logA(ok)));
    else
        logA=log(q-1)+beta.*ly;
        logOnePlus=max(logA,0)+log1p(exp(-abs(logA)));
        val=-((2-q)/(q-1)).*logOnePlus;
    end
    ls(ix)=val;
end
ls(isinf(y)&y>0)=-Inf;
end

function F = qw_cdf_local(y,theta)
ls=qw_logsurv_local(y,theta);
F=-expm1(ls);
F(y<0)=0;
F(isinf(y)&y>0)=1;
F=min(max(F,0),1);
end

function x = qw_random(n,theta)
u = rand(n,1);
u = min(max(u,eps),1-eps);
x = qw_quantile_local(u,theta);
end

function x = qw_quantile_local(p,theta)
q=theta(1); beta=theta(2); eta=theta(3);
logS=log1p(-p);
if abs(q-1)<1e-10
    z=-logS;
elseif q<1
    z=-expm1(logS.*(1-q)./(2-q))./(1-q);
else
    z=expm1(logS.*(1-q)./(2-q))./(q-1);
end
x=eta.*z.^(1/beta);
end

function stat = gof_statistics(y,theta)
y=double(y(:)); ys=sort(y); n=numel(ys);
% Discrete KS for amounts recorded to nearest Rupiah.
xRp=round(ys*1e6);
[xu,~,g]=unique(xRp);
cnt=accumarray(g,1);
empLeq=cumsum(cnt)/n;
empLess=(cumsum(cnt)-cnt)/n;
Flo=qw_cdf_local(max(0,(xu-.5)/1e6),theta);
Fhi=qw_cdf_local((xu+.5)/1e6,theta);
ks=max([max(empLeq-Fhi),max(Flo-empLess)]);
% AD continuous-CDF discrepancy score; bootstrap repeats rounding/refitting.
ls=qw_logsurv_local(ys,theta);
logF=log(-expm1(ls));
logF(ls==-Inf)=0;
w=((2*(1:n)'-1)/n);
ad=-n-sum(w.*(logF+flipud(ls)));
stat=[ks,ad];
end

function q = empirical_quantile(x,p)
x=sort(x(:));
assert(~isempty(x) && all(isfinite(x)),'Quantile membutuhkan data finite.');
q=x(max(1,min(numel(x),ceil(p*numel(x)))));
end

function atomic_save(path,rec)
tmp=[path '.pending.mat'];
save(tmp,'rec','-v7');
[ok,msg]=movefile(tmp,path,'f');
assert(ok,'%s',msg);
end
