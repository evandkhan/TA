function TA44_RITL_CHECK_TRACE(outDir)
%TA44_RITL_CHECK_TRACE Inspect the best-run AHABC trace without changing files.
if nargin < 1 || isempty(outDir)
    outDir = 'HASIL_TA44_RITL_FINAL_400RUN_V4';
end
traceFile = fullfile(outDir,'AHABC_trace_run_terbaik.csv');
progressFile = fullfile(outDir,'AHABC_progress.csv');
if ~isfile(traceFile), error('Trace file not found: %s',traceFile); end
if ~isfile(progressFile), error('Progress file not found: %s',progressFile); end

T = readtable(traceFile);
P = readtable(progressFile,'TextType','string');
required = {'NFE','NLL_GlobalTerbaik','Nscout_Kumulatif','Iterasi', ...
    'NS_Diminta','NFE_NM_Kumulatif','NFE_NM_Siklus'};
if ~all(ismember(required,T.Properties.VariableNames))
    error('Trace columns do not match the revised V4 schema.');
end

nll = double(T.NLL_GlobalTerbaik(:));
nfe = double(T.NFE(:));
if numel(nll) < 2 || any(~isfinite(nll)) || any(~isfinite(nfe))
    error('Trace contains too few or nonfinite rows.');
end

% A global-best trace must be nonincreasing, apart from roundoff tolerance.
tol = 1e-10*(1+max(abs(nll)));
increases = sum(diff(nll) > tol);
last = max(1,numel(nll)-9):numel(nll);
lastRange = max(nll(last))-min(nll(last));

% Last checkpoint with a material decrease, using a documented diagnostic tolerance.
materialTol = 1e-12*(1+abs(nll(1)));
changes = find(diff(nll) < -materialTol);
if isempty(changes)
    plateauIndex = 1;
else
    plateauIndex = changes(end)+1;
end
plateauNFE = nfe(plateauIndex);
postPlateauFE = nfe(end)-plateauNFE;

fprintf('\n=== AHABC TRACE DIAGNOSTIC ===\n');
fprintf('Trace checkpoints             : %d\n',height(T));
fprintf('NFE first / last              : %.0f / %.0f\n',nfe(1),nfe(end));
fprintf('Global-best NLL first / last  : %.12f / %.12f\n',nll(1),nll(end));
fprintf('Material plateau index        : %d\n',plateauIndex);
fprintf('Material plateau NFE          : %.0f\n',plateauNFE);
fprintf('FE after material plateau     : %.0f\n',postPlateauFE);
fprintf('Range of last 10 NLL values   : %.12g\n',lastRange);
fprintf('Increases above tolerance     : %d\n',increases);
fprintf('Cumulative scout count        : %.0f\n',T.Nscout_Kumulatif(end));
fprintf('Cumulative NM evaluations     : %.0f\n',T.NFE_NM_Kumulatif(end));
fprintf('Largest requested NS          : %.0f\n',max(T.NS_Diminta));

if increases > 0
    fprintf('WARNING: global-best trace is not monotone. Review implementation.\n');
else
    fprintf('Trace monotonicity check      : PASS\n');
end

if ismember('Status',P.Properties.VariableNames)
    fprintf('\nRun statuses:\n');
    [statusNames,~,statusIndex] = unique(P.Status);
    statusCounts = accumarray(statusIndex,1);
    disp(table(statusNames,statusCounts, ...
        'VariableNames',{'Status','Jumlah'}));
    if any(P.Status=="maxFE")
        fprintf('WARNING: maxFE means the evaluation budget was exhausted; it is not convergence proof.\n');
    end
end
end
