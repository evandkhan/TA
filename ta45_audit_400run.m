function [S,Tstats] = ta45_audit_400run(file,outDir,thetaMLE)
%TA45_AUDIT_400RUN Audit existing 400 runs; does not launch/repeat AHABC.
if ~isfile(file)
 warning('File audit 400-run tidak ditemukan: %s',file); S=table(); Tstats=table(); return;
end
P=readtable(file,'VariableNamingRule','preserve');
req={'Seed','q','beta','eta_juta','NLL','NFE','Cycles','Status'};
if ~all(ismember(req,P.Properties.VariableNames))
 error('Kolom wajib pada audit 400-run tidak lengkap.');
end
valid=isfinite(P.NLL)&isfinite(P.q)&isfinite(P.beta)&isfinite(P.eta_juta);
status=string(P.Status);
S=table(height(P),sum(valid),sum(~valid),numel(unique(P.Seed)), ...
 sum(status=="maxFE"),sum(status=="maxBestTrial"),sum(status=="maxCycle"), ...
 median(P.Cycles,'omitnan'),max(P.NFE), ...
 'VariableNames',{'Rows','ValidRuns','InvalidRuns','UniqueSeeds','StopMaxFE','StopMaxBestTrial','StopMaxCycle','MedianCycles','MaximumNFE'});
vars={'q','beta','eta_juta','NLL','NFE','Cycles'}; rows={};
for j=1:numel(vars)
 x=double(P.(vars{j})); mu=mean(x,'omitnan'); sd=std(x,'omitnan');
 cv=NaN; if any(strcmp(vars{j},{'q','beta','eta_juta'})), cv=100*sd/abs(mu); end
 rows(end+1,:)={vars{j},mu,median(x,'omitnan'),sd,min(x),max(x),max(x)-min(x),cv}; %#ok<AGROW>
end
Tstats=cell2table(rows,'VariableNames',{'Parameter','Mean','Median','SD','Minimum','Maximum','Range','CV_percent'});
if ~isfolder(outDir), mkdir(outDir); end
writetable(S,fullfile(outDir,'TA45_AUDIT_400RUN_RINGKASAN.csv'));
writetable(Tstats,fullfile(outDir,'TA45_AUDIT_400RUN_STATISTIK.csv'));
if nargin>=3 && numel(thetaMLE)==3
 bestNLL=min(P.NLL);
 comp=table(bestNLL,thetaMLE(1),thetaMLE(2),thetaMLE(3), ...
   median(P.q),median(P.beta),median(P.eta_juta),max(abs(P.NLL-bestNLL)), ...
   'VariableNames',{'BestNLL_400Run','q_AHABCfinal','beta_AHABCfinal','eta_AHABCfinal', ...
   'MedianQ','MedianBeta','MedianEta','MaxDeltaNLLFromBest'});
 writetable(comp,fullfile(outDir,'TA45_AUDIT_400RUN_VS_FINAL.csv'));
end
end
