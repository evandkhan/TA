function TA_44_baseline_MLE_RITL()
%TA_44_BASELINE_MLE_RITL Multi-start MLE baseline for RITL q-Weibull.
% Uses fminsearch only; no Optimization Toolbox is required.
% Data column: klaim_juta_rupiah (million Rupiah).

clc;
dataFile = 'DATA_RITL_ANALISIS_TANPA_ID.csv';
if exist(dataFile,'file') ~= 2
    dataFile = fullfile('data',dataFile);
end
if exist(dataFile,'file') ~= 2
    error('CSV RITL tidak ditemukan. Letakkan di folder utama atau subfolder data.');
end

T = readtable(dataFile);
if ~ismember('klaim_juta_rupiah',T.Properties.VariableNames)
    error('Kolom klaim_juta_rupiah tidak ditemukan.');
end
y = double(T.klaim_juta_rupiah(:));
if isempty(y) || any(~isfinite(y)) || any(y <= 0)
    error('Data harus seluruhnya positif dan berhingga; tidak ada penghapusan otomatis.');
end
if numel(y) ~= 23616
    error('Jumlah data tidak sesuai Bab 3: diharapkan 23616, ditemukan %d.',numel(y));
end

% Expanded bounds for sensitivity audit; beta and eta are optimized on log scales.
qBounds = [-10, 1.999];
betaBounds = [0.1, 60];
etaBounds = [max(1e-8,1e-3*min(y)), 10*max(y)];

% Eight deterministic starts, all q>1 to avoid invalid finite-support starts.
starts = [ ...
    1.20, 1.0, 2.00; ...
    1.35, 2.0, 2.50; ...
    1.50, 3.0, 3.00; ...
    1.65, 4.0, 2.70; ...
    1.75, 5.0, 4.00; ...
    1.85, 8.0, 1.50; ...
    1.90,10.0, 2.80; ...
    1.30, 6.0, 5.00];

lb = [qBounds(1), log(betaBounds(1)), log(etaBounds(1))];
ub = [qBounds(2), log(betaBounds(2)), log(etaBounds(2))];

opt = optimset('Display','off','MaxIter',20000,'MaxFunEvals',100000, ...
               'TolX',1e-9,'TolFun',1e-8);

nStart = size(starts,1);
rows = nan(nStart,10);
fprintf('\n=== MLE BASELINE q-WEIBULL | RITL ===\n');
fprintf('n=%d | unique=%d | median=%.6f | max=%.6f juta rupiah\n', ...
    numel(y),numel(unique(y)),median(y),max(y));
fprintf('Bounds: q=[%.3f, %.3f], beta=[%.3f, %.3f]\n', ...
    qBounds(1),qBounds(2),betaBounds(1),betaBounds(2));

for k = 1:nStart
    theta0 = starts(k,:);
    z0 = encode_theta(theta0,lb,ub);
    objective = @(z) bounded_objective(z,y,lb,ub);
    [zHat,fval,exitflag,output] = fminsearch(objective,z0,opt);
    thetaHat = decode_theta(zHat,lb,ub);
    qHat = thetaHat(1);
    betaHat = thetaHat(2);
    etaHat = thetaHat(3);
    nllCheck = qw_nll(y,thetaHat);
    rows(k,:) = [k,theta0(1),theta0(2),theta0(3), ...
        qHat,betaHat,etaHat,nllCheck,exitflag,output.funcCount];
    fprintf('Start %d/%d: NLL=%.12f | q=%.9f | beta=%.9f | eta=%.9f | exit=%d\n', ...
        k,nStart,nllCheck,qHat,betaHat,etaHat,exitflag);
end

MultiStart = array2table(rows,'VariableNames', ...
    {'Start','q0','beta0','eta0','q_MLE','beta_MLE','eta_MLE_juta', ...
     'NLL','Exitflag','FunctionCount'});
MultiStart = sortrows(MultiStart,'NLL','ascend');

valid = isfinite(MultiStart.NLL) & MultiStart.NLL < 1e99;
if ~any(valid)
    error('Tidak ada start MLE yang menghasilkan solusi finite.');
end
M = MultiStart(valid,:);
[bestNLL,ib] = min(M.NLL);
bestRow = M(ib,:);
n = numel(y);
qHat = bestRow.q_MLE;
betaHat = bestRow.beta_MLE;
etaHat = bestRow.eta_MLE_juta;
q1star = (2*betaHat+1)/(betaHat+1);
q2star = (2*betaHat+2)/(betaHat+2);
m1finite = (qHat <= 1) || (qHat < q1star);
m2finite = (qHat <= 1) || (qHat < q2star);

Best = table(qHat,betaHat,etaHat,bestNLL, ...
    2*3+2*bestNLL,3*log(n)+2*bestNLL,n,numel(unique(y)), ...
    q1star,q2star,m1finite,m2finite, ...
    'VariableNames',{'q_MLE','beta_MLE','eta_MLE_juta','NLL_MLE', ...
    'AIC_MLE','BIC_MLE','n','n_unique','q1star','q2star', ...
    'Momen1Hingga','Momen2Hingga'});

outDir = 'HASIL_TA44_RITL_MLE';
if exist(outDir,'dir') ~= 7, mkdir(outDir); end
writetable(MultiStart,fullfile(outDir,'MLE_baseline_RITL_multistart.csv'));
writetable(Best,fullfile(outDir,'MLE_baseline_RITL.csv'));
save(fullfile(outDir,'MLE_baseline_RITL.mat'),'Best','MultiStart','y', ...
    'qBounds','betaBounds','etaBounds','starts');

fprintf('\n=== MLE BASELINE TERBAIK | RITL ===\n');
disp(Best);
fprintf('Exitflag = 1: %d dari %d start valid\n',sum(M.Exitflag==1),height(M));
fprintf('Hasil tersimpan di folder %s\n',outDir);
fprintf('Catatan: periksa apakah solusi berada jauh dari batas numerik.\n');
end

function f = bounded_objective(z,y,lb,ub)
theta = decode_theta(z,lb,ub);
f = qw_nll(y,theta);
if ~isfinite(f), f = 1e100; end
end

function theta = decode_theta(z,lb,ub)
u = sigmoid_stable(z(:)');
v = lb + (ub-lb).*u;
theta = [v(1),exp(v(2)),exp(v(3))];
end

function z = encode_theta(theta,lb,ub)
v = [theta(1),log(theta(2)),log(theta(3))];
u = (v-lb)./(ub-lb);
u = min(max(u,1e-8),1-1e-8);
z = log(u./(1-u));
end

function s = sigmoid_stable(z)
s = zeros(size(z));
ix = z >= 0;
s(ix) = 1./(1+exp(-z(ix)));
ez = exp(z(~ix));
s(~ix) = ez./(1+ez);
end
