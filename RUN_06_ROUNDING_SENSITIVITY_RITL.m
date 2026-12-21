%% SENSITIVITAS LIKELIHOOD KONTINU VS INTERVAL PEMBULATAN RUPIAH
% Jalankan setelah TA45_MASTER_RITL.m selesai.
% Asumsi alternatif: nominal integer Rupiah adalah pembulatan latent severity
% kontinu ke Rupiah terdekat. Ini sensitivitas, bukan penggantian model utama.
clearvars; clc;
root=fileparts(mfilename('fullpath')); addpath(genpath(fullfile(root,'matlab')));
S=load(fullfile(root,'output','TA45_MASTER_WORKSPACE.mat'));
fitOpts=struct('nStartsQW',8,'nStartsOther',6,'likelihood','rounded');
[fitsRounded,TableRounded]=ta45_fit_four_models(S.y,S.fits.qweibull.theta,fitOpts);
writetable(TableRounded,fullfile(root,'output','TA45_MLE_INTERVAL_RUPIAH.csv'));
[RiskRounded,PremiumRounded,LoadingRounded]=ta45_risk_table(fitsRounded,[.90 .95 .99],[0 .05 .10 .20],.95);
writetable(RiskRounded,fullfile(root,'output','TA45_RISIKO_INTERVAL_RUPIAH.csv'));
writetable(PremiumRounded,fullfile(root,'output','TA45_PREMIUM_INTERVAL_RUPIAH.csv'));
writetable(LoadingRounded,fullfile(root,'output','TA45_LOADING_INTERVAL_RUPIAH.csv'));

keys={'qweibull','qexp','weibull','exponential'};
labels={'q-Weibull';'q-eksponensial';'Weibull';'Eksponensial'};
rows={};
for j=1:4
 a=S.fits.(keys{j}); b=fitsRounded.(keys{j});
 rows(end+1,:)={labels{j},a.q,b.q,b.q-a.q,a.beta,b.beta,b.beta-a.beta, ...
  a.eta,b.eta,b.eta-a.eta}; %#ok<AGROW>
end
Compare=cell2table(rows,'VariableNames',{'Model','q_Continuous','q_Rounded','Delta_q', ...
 'beta_Continuous','beta_Rounded','Delta_beta','eta_Continuous','eta_Rounded','Delta_eta'});
writetable(Compare,fullfile(root,'output','TA45_SENSITIVITAS_PEMBULATAN_PARAMETER.csv'));
disp(TableRounded); disp(Compare);
save(fullfile(root,'output','TA45_ROUNDING_SENSITIVITY.mat'),'fitsRounded','TableRounded','RiskRounded','PremiumRounded','LoadingRounded','Compare');
