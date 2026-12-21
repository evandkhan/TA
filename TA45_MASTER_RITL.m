%% MASTER ANALISIS EMPIRIS q-WEIBULL RITL
% Jalankan file ini dari MATLAB Editor setelah ZIP diekstrak.
% Script ini TIDAK menjalankan ulang 400 replikasi AHABC.
clearvars; clc; close all;
projectRoot=fileparts(mfilename('fullpath'));
addpath(genpath(fullfile(projectRoot,'matlab')));
dataDir=fullfile(projectRoot,'data'); outDir=fullfile(projectRoot,'output');
if ~isfolder(outDir), mkdir(outDir); end

dataFile=fullfile(dataDir,'DATA_RITL_ANALISIS_TANPA_ID.csv');
runFile=fullfile(dataDir,'TA44_AUDIT_PER_400_RUN.csv');
modelFile=fullfile(dataDir,'TA44_MODEL_FINAL_RITL.csv');

fprintf('\n====================================================\n');
fprintf('MASTER ANALISIS EMPIRIS q-WEIBULL | RITL\n');
fprintf('Klaim bruto; satuan juta rupiah; tanpa threshold u\n');
fprintf('====================================================\n');

%% 1. Validasi data
[y,Tdata,DataSummary]=ta45_load_data(dataFile,23616);
writetable(DataSummary,fullfile(outDir,'TA45_AUDIT_DATA_RITL.csv'));
disp(DataSummary);

%% 2. Validasi formula pada tiga rezim q
SelfTest=ta45_selftest(outDir);
disp(SelfTest);

%% 3. Audit 400 replikasi yang SUDAH ADA (tidak menjalankan AHABC)
thetaWarm=[];
if isfile(modelFile)
 M=readtable(modelFile,'VariableNamingRule','preserve');
 assert(height(M)==1,'TA44_MODEL_FINAL_RITL.csv harus satu baris.');
 thetaWarm=[M.q(1),M.beta(1),M.eta_juta(1)];
end
if isfile(runFile)
 [Audit400,Stats400]=ta45_audit_400run(runFile,outDir,thetaWarm);
 fprintf('\n=== AUDIT 400 RUN YANG SUDAH ADA ===\n'); disp(Audit400); disp(Stats400);
end

keys={'qweibull','qexp','weibull','exponential'};
modelNames={'q-Weibull';'q-eksponensial';'Weibull';'Eksponensial'};

%% 4. Estimasi MLE empat model dengan optimizer independen multi-start
% Hasil ini adalah pemeriksaan independen, bukan pengulangan AHABC 400 run.
fitOpts=struct('nStartsQW',10,'nStartsOther',8);
% MLE menggunakan inisialisasi berbasis data.
[fits,FitTable]=ta45_fit_four_models(y,[],fitOpts);
writetable(FitTable,fullfile(outDir,'TA45_MLE_PERBANDINGAN_EMPAT_MODEL.csv'));
if isfile(modelFile)
 M0=readtable(modelFile,'VariableNamingRule','preserve');
 OldAHABC=table(M0.q(1),M0.beta(1),M0.eta_juta(1),M0.NLL(1), ...
  fits.qweibull.q,fits.qweibull.beta,fits.qweibull.eta,fits.qweibull.NLL, ...
  fits.qweibull.NLL-M0.NLL(1), ...
  'VariableNames',{'q_AHABC400','beta_AHABC400','eta_AHABC400','NLL_AHABC400', ...
  'q_MLE_Independent','beta_MLE_Independent','eta_MLE_Independent','NLL_MLE_Independent','DeltaNLL_IndependentMinusAHABC'});
 writetable(OldAHABC,fullfile(outDir,'TA45_AHABC_VS_MLE_INDEPENDEN.csv'));
 if fits.qweibull.NLL > M0.NLL(1)+1e-7
  warning('MLE independen belum menyamai NLL AHABC. Periksa TA45_AHABC_VS_MLE_INDEPENDEN.csv dan sensitivitas batas.');
 end
 disp(OldAHABC);
end
save(fullfile(outDir,'TA45_FIT_EMPAT_MODEL.mat'),'fits','FitTable','y','DataSummary');
for j=1:numel(keys)
 f=fits.(keys{j});
 if isfield(f,'startDiagnostics') && ~isempty(f.startDiagnostics)
  D=array2table(f.startDiagnostics,'VariableNames',{'Start','NLL_Initial','NLL_Final','Exitflag','FunctionCount'});
  writetable(D,fullfile(outDir,['TA45_MLE_START_DIAGNOSTIC_' keys{j} '.csv']));
 end
end
fprintf('\n=== PERBANDINGAN MLE EMPAT MODEL ===\n'); disp(FitTable);

%% 5. Goodness-of-fit deskriptif; tanpa p-value KS standar
Grows=cell(4,1);
for j=1:4
 Grows{j}=ta45_goodness_stats(y,fits.(keys{j}).theta);
end
% Export complete model-specific GOF table in long format.
rows={};
for j=1:4
 g=Grows{j}; rows(end+1,:)={modelNames{j},g.KS_Continuous_Deskriptif,g.AD_Continuous_Deskriptif, ...
   g.KS_Discrete_Rupiah,g.Unique,g.RepeatedBeyondUnique}; %#ok<AGROW>
end
GofAll=cell2table(rows,'VariableNames',{'Model','KS_Continuous_Deskriptif','AD_Continuous_Deskriptif', ...
 'KS_Discrete_Rupiah','Unique','RepeatedBeyondUnique'});
writetable(GofAll,fullfile(outDir,'TA45_GOODNESS_OF_FIT_DESKRIPTIF.csv'));
disp(GofAll);

%% 6. Ukuran risiko dan loading yang dikalibrasi pada q-Weibull alpha=95%
[Risk,Premium,LoadingCalibration]=ta45_risk_table(fits,[.90 .95 .99],[0 .05 .10 .20],.95);
writetable(Risk,fullfile(outDir,'TA45_RISIKO_EMPAT_MODEL.csv'));
writetable(Premium,fullfile(outDir,'TA45_TVP_TSDP_EMPAT_MODEL.csv'));
writetable(LoadingCalibration,fullfile(outDir,'TA45_KALIBRASI_LOADING_QWEIBULL.csv'));
% Empirical tail benchmark: exact fractional top-tail mean and empirical VaR.
TailRows={};
for p=[.90 .95 .99]
 empVaR=ta45_empirical_quantile(y,p); empTCE=ta45_empirical_top_tail_mean(y,p);
 for j=1:4
  f=fits.(keys{j}); v=qw_var(p,f.q,f.beta,f.eta);
  [ok1,~]=qw_moment_exists(1,f.q,f.beta);
  if ok1, tce=qw_partial_moment(1,v,f.q,f.beta,f.eta)/(1-p); else, tce=Inf; end
  TailRows(end+1,:)={modelNames{j},p,empVaR,empTCE,v,tce,tce-empTCE}; %#ok<AGROW>
 end
end
TailBenchmark=cell2table(TailRows,'VariableNames',{'Model','Confidence','EmpiricalVaR_juta','EmpiricalTopTailMean_juta', ...
 'ModelVaR_juta','ModelTCE_juta','ModelTCEminusEmpirical_juta'});
writetable(TailBenchmark,fullfile(outDir,'TA45_TCE_EMPIRIS_VS_PARAMETRIK.csv'));
fprintf('\n=== KALIBRASI LOADING BERSAMA DARI q-WEIBULL PADA 95%% ===\n'); disp(LoadingCalibration);
fprintf('\n=== UKURAN RISIKO EMPAT MODEL ===\n'); disp(Risk);

%% 7. Hill diagnostic; descriptive only, threshold sensitivity must be discussed
Hill=ta45_hill_table(y,[50 100 200 500 1000],fits.qweibull.theta);
writetable(Hill,fullfile(outDir,'TA45_DIAGNOSTIK_HILL.csv'));
disp(Hill);

%% 8. Diagnostic plots
 ta45_plot_diagnostics(y,fits,outDir);

%% 9. Save complete workspace and report completion
save(fullfile(outDir,'TA45_MASTER_WORKSPACE.mat'),'y','Tdata','DataSummary', ...
 'SelfTest','fits','FitTable','GofAll','Risk','Premium','LoadingCalibration','TailBenchmark','Hill');
fprintf('\n====================================================\n');
fprintf('TAHAP INTI SELESAI.\n');
fprintf('Output tersimpan di: %s\n',outDir);
fprintf('Tidak ada 400-run AHABC yang diulang.\n');
fprintf('Bootstrap GOF dan bootstrap parameter dijalankan terpisah.\n');
fprintf('====================================================\n');
