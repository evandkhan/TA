%% SENSITIVITAS BATAS OPTIMASI MLE q-WEIBULL
% Memeriksa apakah solusi q-Weibull dipengaruhi batas parameter numerik.
clearvars; clc;
root=fileparts(mfilename('fullpath')); addpath(genpath(fullfile(root,'matlab')));
S=load(fullfile(root,'output','TA45_MASTER_WORKSPACE.mat'));
base=S.fits.qweibull.theta;
y=S.y;
opts=struct('nStarts',8,'maxFunEvals',60000,'maxIter',18000,'tolX',1e-9,'tolFun',1e-8,'likelihood','continuous');

% Batas yang dipakai pada baseline terdahulu.
opts.qBounds=[-10,1.999]; opts.betaBounds=[.1,60];
opts.etaBounds=[max(min(y)*1e-3,1e-8),10*max(y)];
FitBase=ta45_fit_one_model(y,'qweibull',base,opts);

% Batas lebih lebar sebagai pemeriksaan sensitivitas, bukan spesifikasi baru.
opts.qBounds=[-25,1.9999]; opts.betaBounds=[.05,100];
opts.etaBounds=[max(min(y)*1e-4,1e-9),50*max(y)];
FitWide=ta45_fit_one_model(y,'qweibull',base,opts);

T=table(FitBase.q,FitWide.q,FitWide.q-FitBase.q, ...
 FitBase.beta,FitWide.beta,FitWide.beta-FitBase.beta, ...
 FitBase.eta,FitWide.eta,FitWide.eta-FitBase.eta, ...
 FitBase.NLL,FitWide.NLL,FitWide.NLL-FitBase.NLL, ...
 'VariableNames',{'q_Base','q_Wide','Delta_q','beta_Base','beta_Wide','Delta_beta', ...
 'eta_Base','eta_Wide','Delta_eta','NLL_Base','NLL_Wide','DeltaNLL'});
writetable(T,fullfile(root,'output','TA45_SENSITIVITAS_BATAS_MLE.csv'));
disp(T);
