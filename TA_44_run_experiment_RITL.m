function TA_44_run_experiment_RITL(mode, nRunsOverride)
%TA_44_RUN_EXPERIMENT_RITL Run/resume AHABC q-Weibull experiments for RITL.
%
% Commands:
%   TA_44_run_experiment_RITL('PILOT')
%   TA_44_run_experiment_RITL('FINAL')
%   TA_44_run_experiment_RITL('FINAL',30)  % diagnostic only
%
% FINAL defaults to 400 independent replications, as stated in Bab III.
% Resume is controlled by a validated MAT checkpoint. The CSV is an export.

if nargin < 1 || isempty(mode), mode = 'PILOT'; end
if nargin < 2, nRunsOverride = []; end
mode = upper(char(mode));
if ~any(strcmp(mode,{'PILOT','FINAL'}))
    error('Mode must be PILOT or FINAL.');
end

% Locate the modeling CSV.
dataFile = 'DATA_RITL_ANALISIS_TANPA_ID.csv';
if ~isfile(dataFile), dataFile = fullfile('data',dataFile); end
if ~isfile(dataFile)
    error('DATA_RITL_ANALISIS_TANPA_ID.csv was not found in the current folder or data/.');
end

T = readtable(dataFile);
required = {'klaim_rupiah','klaim_juta_rupiah'};
if ~all(ismember(required,T.Properties.VariableNames))
    error('Required columns are missing. Found: %s', ...
        strjoin(T.Properties.VariableNames,', '));
end

xRupiah = double(T.klaim_rupiah(:));
y = double(T.klaim_juta_rupiah(:));
if numel(y) ~= 23616
    error('Expected exactly 23616 RITL rows; found %d.',numel(y));
end
if any(~isfinite(xRupiah)) || any(~isfinite(y)) || ...
        any(xRupiah <= 0) || any(y <= 0)
    error('Data contain nonfinite or nonpositive claims. No automatic deletion is allowed.');
end
unitError = max(abs(xRupiah/1e6-y));
if unitError > 1e-10
    error('Rupiah-to-million-Rupiah consistency check failed: %.15g',unitError);
end

fprintf('\n=== AHABC q-Weibull | RITL | MODE %s ===\n',mode);
fprintf('n=%d | unique=%d | median=%.6f | mean=%.6f | max=%.6f million Rupiah\n', ...
    numel(y),numel(unique(y)),median(y),mean(y),max(y));
fprintf('Invalid rows removed: 0 | maximum unit conversion error: %.3g\n',unitError);

% Algorithm settings. Keep these fixed during one experiment series.
opts = struct();
opts.FoodNumber = 50;
opts.limit = 150;                 % unsuccessful trials per food source
opts.C = 1;
opts.maxBestTrial = 1000;          % consecutive cycles without meaningful progress
opts.bestTol = 1e-14;              % relative meaningful-improvement tolerance
opts.alphaNM = 1;
opts.gammaNM = 2;
opts.rhoNM = 0.5;                  % conventional positive contraction coefficient
opts.deltaNM = 0.5;
opts.maxInitAttempts = 500000;
opts.qBounds = [-10,1.999];
opts.betaBounds = [0.1,60];
opts.etaBounds = [max(min(y)*1e-3,1e-8),10*max(y)];
opts.codeVersion = 'RITL_AHABC_REVISION_V4_1';

switch mode
    case 'PILOT'
        nRuns = 3;
        opts.maxFE = 20000;
        opts.maxCycle = 5000;
        outDir = 'HASIL_TA44_RITL_PILOT_V3';
    case 'FINAL'
        nRuns = 400;
        opts.maxFE = 200000;
        opts.maxCycle = 50000;
        outDir = 'HASIL_TA44_RITL_FINAL_400RUN_V4';
end

if ~isempty(nRunsOverride)
    if ~isscalar(nRunsOverride) || nRunsOverride < 1 || ...
            nRunsOverride ~= floor(nRunsOverride)
        error('nRunsOverride must be a positive integer.');
    end
    nRuns = nRunsOverride;
    outDir = sprintf('HASIL_TA44_RITL_%s_%dRUN_V4',mode,nRuns);
end

if ~isfolder(outDir), mkdir(outDir); end
seed0 = 20261120;
seeds = (seed0 + (0:nRuns-1))';
progressFile = fullfile(outDir,'AHABC_progress.csv');
checkpointFile = fullfile(outDir,'AHABC_checkpoint.mat');
bestTraceFile = fullfile(outDir,'AHABC_best_trace.mat');

codePaths = {which('TA_44_run_experiment_RITL'), which('AHABC_qW_one_run'), ...
    which('qw_nll'), which('qw_pdf')};
if any(cellfun(@isempty,codePaths))
    error('One or more active MATLAB functions cannot be located. Check addpath.');
end
codeSignatures = cellfun(@fileSignature,codePaths,'UniformOutput',false);

% Initialize the progress table.
progress = table();
progress.Seed = seeds;
progress.q = nan(nRuns,1);
progress.beta = nan(nRuns,1);
progress.eta_juta = nan(nRuns,1);
progress.NLL = nan(nRuns,1);
progress.AIC = nan(nRuns,1);
progress.BIC = nan(nRuns,1);
progress.q1star = nan(nRuns,1);
progress.q2star = nan(nRuns,1);
progress.NFE = nan(nRuns,1);
progress.NFE_ABC = nan(nRuns,1);
progress.NFE_NM = nan(nRuns,1);
progress.Nscout = nan(nRuns,1);
progress.Cycles = nan(nRuns,1);
progress.Elapsed_sec = nan(nRuns,1);
progress.Momen1Hingga = false(nRuns,1);
progress.Momen2Hingga = false(nRuns,1);
progress.Status = repmat("PENDING",nRuns,1);
progress.ErrorMessage = strings(nRuns,1);

% A checkpoint is the authoritative resume source. Validate all key inputs.
if isfile(checkpointFile)
    S = load(checkpointFile,'checkpoint');
    if ~isfield(S,'checkpoint')
        error('Checkpoint file is malformed. Preserve it and use a new output folder.');
    end
    checkpoint = S.checkpoint;
    mustMatch = isfield(checkpoint,'mode') && strcmp(checkpoint.mode,mode) && ...
        isfield(checkpoint,'nRuns') && checkpoint.nRuns == nRuns && ...
        isfield(checkpoint,'seeds') && isequal(checkpoint.seeds,seeds) && ...
        isfield(checkpoint,'opts') && isequaln(checkpoint.opts,opts) && ...
        isfield(checkpoint,'progress') && ...
        isfield(checkpoint,'y') && isequaln(checkpoint.y,y) && ...
        isfield(checkpoint,'codeVersion') && strcmp(checkpoint.codeVersion,opts.codeVersion) && ...
        isfield(checkpoint,'codePaths') && isequal(checkpoint.codePaths,codePaths) && ...
        isfield(checkpoint,'codeSignatures') && isequaln(checkpoint.codeSignatures,codeSignatures);
    if ~mustMatch
        error(['Existing checkpoint does not match current data, seeds, mode, ', ...
            'or algorithm settings. Do not mix experiments; use a new output folder.']);
    end
    progress = checkpoint.progress;
    if ~isequal(progress.Seed,seeds)
        error('Checkpoint seed sequence is inconsistent.');
    end
    fprintf('Validated checkpoint found. Completed valid runs: %d/%d.\n', ...
        sum(isfinite(progress.NLL)),nRuns);
    atomicWriteTable(progress,progressFile);
    if isfield(checkpoint,'bestOut') && ~isempty(checkpoint.bestOut)
        out = checkpoint.bestOut; %#ok<NASGU>
        atomicSaveBestTrace(bestTraceFile,out,opts,y);
    end
else
    if isfile(progressFile) || isfile(bestTraceFile)
        error(['Progress/trace files exist without a matching checkpoint. ', ...
            'Preserve the folder and start this revised code in a new output folder.']);
    end
    checkpoint = struct();
    checkpoint.mode = mode;
    checkpoint.nRuns = nRuns;
    checkpoint.seeds = seeds;
    checkpoint.opts = opts;
    checkpoint.y = y;
    checkpoint.codeVersion = opts.codeVersion;
    checkpoint.codePaths = codePaths;
    checkpoint.codeSignatures = codeSignatures;
    checkpoint.progress = progress;
    checkpoint.bestOut = [];
    atomicSaveCheckpoint(checkpointFile,checkpoint);
    atomicWriteTable(progress,progressFile);
end

for r = 1:nRuns
    if isfinite(progress.NLL(r)) && progress.NLL(r) < 1e99 && ...
            progress.Status(r) ~= "ERROR"
        fprintf('Run %d/%d, seed %d already completed; skipped.\n',r,nRuns,seeds(r));
        continue;
    end

    fprintf('\nReplication %d/%d | seed=%d\n',r,nRuns,seeds(r));
    t0 = tic;
    try
        out = AHABC_qW_one_run(y,seeds(r),opts);
        elapsed = toc(t0);
        if ~isfinite(out.NLL) || out.NLL >= 1e99 || ...
                ~(out.q < 2 && out.beta > 0 && out.eta_juta > 0)
            error('Run returned an invalid objective or parameter vector.');
        end

        previousValidNLL = progress.NLL(isfinite(progress.NLL));
        isNewBest = isempty(previousValidNLL) || out.NLL < min(previousValidNLL);

        progress.q(r) = out.q;
        progress.beta(r) = out.beta;
        progress.eta_juta(r) = out.eta_juta;
        progress.NLL(r) = out.NLL;
        progress.AIC(r) = 2*out.NLL + 2*3;
        progress.BIC(r) = 2*out.NLL + 3*log(numel(y));
        progress.q1star(r) = (2*out.beta+1)/(out.beta+1);
        progress.q2star(r) = (2*out.beta+2)/(out.beta+2);
        progress.NFE(r) = out.NFE;
        progress.NFE_ABC(r) = out.NFE_ABC;
        progress.NFE_NM(r) = out.NFE_NM;
        progress.Nscout(r) = out.Nscout;
        progress.Cycles(r) = out.cycles;
        progress.Elapsed_sec(r) = elapsed;
        progress.Momen1Hingga(r) = (out.q <= 1) || (out.q < progress.q1star(r));
        progress.Momen2Hingga(r) = (out.q <= 1) || (out.q < progress.q2star(r));
        progress.Status(r) = string(out.status);
        progress.ErrorMessage(r) = "";

        if isNewBest
            checkpoint.bestOut = out;
        end
        fprintf('NLL=%.12f | q=%.9f | beta=%.9f | eta=%.9f | FE=%d | NM-FE=%d | %s\n', ...
            out.NLL,out.q,out.beta,out.eta_juta,out.NFE,out.NFE_NM,out.status);
    catch ME
        elapsed = toc(t0);
        progress.q(r) = NaN;
        progress.beta(r) = NaN;
        progress.eta_juta(r) = NaN;
        progress.NLL(r) = NaN;
        progress.AIC(r) = NaN;
        progress.BIC(r) = NaN;
        progress.q1star(r) = NaN;
        progress.q2star(r) = NaN;
        progress.NFE(r) = NaN;
        progress.NFE_ABC(r) = NaN;
        progress.NFE_NM(r) = NaN;
        progress.Nscout(r) = NaN;
        progress.Cycles(r) = NaN;
        progress.Momen1Hingga(r) = false;
        progress.Momen2Hingga(r) = false;
        progress.Elapsed_sec(r) = elapsed;
        progress.Status(r) = "ERROR";
        progress.ErrorMessage(r) = string(ME.message);
        fprintf(2,'ERROR seed %d: %s\n',seeds(r),ME.message);
    end

    checkpoint.progress = progress;
    atomicSaveCheckpoint(checkpointFile,checkpoint);
    atomicWriteTable(progress,progressFile);
    if exist('isNewBest','var') && isNewBest && ~isempty(checkpoint.bestOut)
        atomicSaveBestTrace(bestTraceFile,checkpoint.bestOut,opts,y);
    end
    clear isNewBest
end

ok = isfinite(progress.NLL) & progress.NLL < 1e99 & ...
    progress.Status ~= "ERROR" & progress.q < 2 & progress.beta > 0 & progress.eta_juta > 0;
results = progress(ok,:);
if isempty(results)
    error('No valid replication was completed. Inspect AHABC_progress.csv.');
end

[bestNLL,ibest] = min(results.NLL);
bestRow = results(ibest,:);
writetable(results,fullfile(outDir,'AHABC_replikasi_berhasil.csv'));

summary = table(nRuns,height(results),sum(progress.Status=="ERROR"), ...
    min(results.NLL),median(results.NLL),mean(results.NLL),std(results.NLL), ...
    min(results.q),median(results.q),mean(results.q),std(results.q),max(results.q), ...
    min(results.beta),median(results.beta),mean(results.beta),std(results.beta),max(results.beta), ...
    min(results.eta_juta),median(results.eta_juta),mean(results.eta_juta), ...
    std(results.eta_juta),max(results.eta_juta), ...
    median(results.NFE),max(results.NFE),median(results.NFE_NM), ...
    sum(progress.Status=="maxFE"),sum(progress.Status=="maxBestTrial"), ...
    sum(progress.Status=="maxCycle"), ...
    'VariableNames',{'JumlahRunDirencanakan','JumlahRunBerhasil','JumlahRunError', ...
    'NLL_Min','NLL_Median','NLL_RataRata','NLL_SD', ...
    'q_Min','q_Median','q_RataRata','q_SD','q_Maks', ...
    'beta_Min','beta_Median','beta_RataRata','beta_SD','beta_Maks', ...
    'eta_Min','eta_Median','eta_RataRata','eta_SD','eta_Maks', ...
    'NFE_Median','NFE_Maks','NFE_NM_Median', ...
    'StopMaxFE','StopMaxBestTrial','StopMaxCycle'});
writetable(summary,fullfile(outDir,'AHABC_ringkasan.csv'));

best = table(bestRow.Seed,bestRow.q,bestRow.beta,bestRow.eta_juta, ...
    bestRow.NLL,bestRow.AIC,bestRow.BIC,bestRow.q1star,bestRow.q2star, ...
    bestRow.Momen1Hingga,bestRow.Momen2Hingga, ...
    'VariableNames',{'SeedTerbaik','q_AHABC','beta_AHABC','eta_AHABC', ...
    'NLL_AHABC','AIC_AHABC','BIC_AHABC','q1star','q2star', ...
    'Momen1Hingga','Momen2Hingga'});
writetable(best,fullfile(outDir,'AHABC_model_terbaik.csv'));

AHABCParameter = table(bestRow.q,bestRow.beta,bestRow.eta_juta,bestNLL, ...
    bestRow.Seed,bestRow.NFE,bestRow.Status, ...
    'VariableNames',{'q','beta','eta_juta','NLL_AHABC','SeedTerbaik','NFE','Status'});
writetable(AHABCParameter,fullfile(outDir,'TA45_parameter_AHABC_RITL.csv'));

% Save the exact run configuration for thesis reproducibility.
config = table(string(mode),nRuns,seed0,opts.FoodNumber,opts.limit,opts.C, ...
    opts.maxFE,opts.maxCycle,opts.maxBestTrial,opts.bestTol, ...
    opts.alphaNM,opts.gammaNM,opts.rhoNM,opts.deltaNM, ...
    opts.qBounds(1),opts.qBounds(2),opts.betaBounds(1),opts.betaBounds(2), ...
    opts.etaBounds(1),opts.etaBounds(2),string(opts.codeVersion), ...
    'VariableNames',{'Mode','JumlahReplikasi','SeedAwal','FoodNumber','limit','C', ...
    'MaxFE_per_run','MaxCycle','MaxBestTrial','BestTolRelatif', ...
    'AlphaNM','GammaNM','RhoNM','DeltaNM','qLB','qUB','betaLB','betaUB', ...
    'etaLB_juta','etaUB_juta','CodeVersion'});
writetable(config,fullfile(outDir,'AHABC_konfigurasi.csv'));

% Compare with the independent MLE baseline if it is present.
baselineFile = fullfile('HASIL_TA44_RITL_MLE','MLE_baseline_RITL.csv');
if isfile(baselineFile)
    B = readtable(baselineFile);
    if ismember('NLL_MLE',B.Properties.VariableNames)
        nllMLE = double(B.NLL_MLE(1));
        comparison = table(nllMLE,bestNLL,nllMLE-bestNLL, ...
            100*(nllMLE-bestNLL)/max(abs(nllMLE),eps), ...
            'VariableNames',{'NLL_MLE_Baseline','NLL_AHABC_Terbaik', ...
            'DeltaNLL_MLEMinusAHABC','PerbaikanRelatifPersen'});
        writetable(comparison,fullfile(outDir,'AHABC_perbandingan_MLE.csv'));
    end
end

% Export the best run's trace.
if ~isempty(checkpoint.bestOut)
    tr = checkpoint.bestOut.trace;
    traceNames = {'NFE','NLL_GlobalTerbaik','q','beta','eta_juta', ...
        'Nscout_Kumulatif','Iterasi','NS_Diminta','NFE_NM_Kumulatif', ...
        'NFE_NM_Siklus','NLL_TerbaikPopulasi'};
    traceTable = array2table(tr,'VariableNames',traceNames);
    writetable(traceTable,fullfile(outDir,'AHABC_trace_run_terbaik.csv'));

    fig = figure('Visible','off');
    plot(tr(:,1),tr(:,2),'LineWidth',1.4);
    xlabel('Evaluasi fungsi objektif (NFE)');
    ylabel('NLL global terbaik kumulatif');
    title('Konvergensi AHABC q-Weibull - RITL');
    grid on; box on;
    saveas(fig,fullfile(outDir,'AHABC_konvergensi.png'));
    close(fig);
end

fig = figure('Visible','off');
histogram(results.NLL,30);
xlabel('Negatif log-likelihood'); ylabel('Frekuensi');
title('Sebaran NLL replikasi AHABC - RITL'); grid on; box on;
saveas(fig,fullfile(outDir,'AHABC_histogram_NLL.png'));
close(fig);

save(fullfile(outDir,'AHABC_hasil.mat'),'results','summary','best', ...
    'progress','opts','y','mode','nRuns','checkpoint');

isComplete = height(results) == nRuns && ...
    all(progress.Status ~= "ERROR") && all(progress.Status ~= "PENDING");
fprintf('\n=== RINGKASAN MODE %s ===\n',mode);
fprintf('Replikasi valid: %d/%d | error: %d\n',height(results),nRuns,sum(progress.Status=="ERROR"));
fprintf('NLL terbaik: %.12f | q2star-q: %.12g\n',bestNLL,bestRow.q2star-bestRow.q);
fprintf('Status maxFE: %d | maxBestTrial: %d | maxCycle: %d\n', ...
    sum(progress.Status=="maxFE"),sum(progress.Status=="maxBestTrial"), ...
    sum(progress.Status=="maxCycle"));
if any(progress.Status=="maxFE")
    fprintf('CATATAN: maxFE berarti anggaran evaluasi habis, bukan bukti konvergensi.\n');
end
if isComplete
    fprintf('STATUS: SELURUH REPLIKASI SELESAI.\n');
else
    fprintf('STATUS: BELUM LENGKAP. Jalankan perintah yang sama untuk resume setelah memperbaiki error.\n');
end
fprintf('Output folder: %s\n',outDir);
end

function atomicSaveCheckpoint(fileName,checkpoint)
tmpName = [fileName '.tmp'];
save(tmpName,'checkpoint','-v7');
[ok,msg] = movefile(tmpName,fileName,'f');
if ~ok, error('Could not update checkpoint: %s',msg); end
end

function atomicWriteTable(T,fileName)
tmpName = [fileName '.tmp.csv'];
writetable(T,tmpName);
[ok,msg] = movefile(tmpName,fileName,'f');
if ~ok, error('Could not update progress CSV: %s',msg); end
end

function atomicSaveBestTrace(fileName,out,opts,y)
tmpName = [fileName '.tmp'];
save(tmpName,'out','opts','y','-v7');
[ok,msg] = movefile(tmpName,fileName,'f');
if ~ok, error('Could not update best trace: %s',msg); end
end

function sig = fileSignature(fileName)
% Lightweight deterministic source signature to prevent unsafe resume.
txt = fileread(fileName);
v = double(txt(:));
if isempty(v)
    sig = [0,0,0];
else
    idx = (1:numel(v))';
    sig = [numel(v),sum(v),sum(v.*mod(idx,65521))];
end
end
