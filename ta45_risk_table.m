function [R,L,C] = ta45_risk_table(fits,alphas,loadPct,refAlpha)
%TA45_RISK_TABLE Risk metrics for four models with common loading coefficients.
% Common a,b are calibrated on q-Weibull at refAlpha, then held fixed across
% all models and confidence levels to make model comparisons coherent.
if nargin<2, alphas=[.90 .95 .99]; end
if nargin<3, loadPct=[0 .05 .10 .20]; end
if nargin<4, refAlpha=.95; end
keys={'qweibull','qexp','weibull','exponential'};
modelNames={'q-Weibull','q-eksponensial','Weibull','Eksponensial'};

% Calibrate common loadings using the fitted q-Weibull at the reference level.
f0=fits.qweibull; q0=f0.q; b0=f0.beta; e0=f0.eta;
v0=qw_var(refAlpha,q0,b0,e0);
[m1ok0,~]=qw_moment_exists(1,q0,b0); [m2ok0,~]=qw_moment_exists(2,q0,b0);
if ~m1ok0 || ~m2ok0
    error('q-Weibull tidak memiliki momen yang diperlukan untuk kalibrasi loading.');
end
tce0=qw_partial_moment(1,v0,q0,b0,e0)/(1-refAlpha);
m20=qw_partial_moment(2,v0,q0,b0,e0);
tv0=m20/(1-refAlpha)-tce0^2;
if ~(isfinite(tv0) && tv0>0), error('TV q-Weibull pada confidence referensi harus positif dan hingga.'); end
tsd0=sqrt(tv0);

calRows={};
for r=loadPct
    if r==0, a=0; bb=0; else, a=r*tce0/tv0; bb=r*tce0/tsd0; end
    calRows(end+1,:)={100*r,refAlpha,tce0,tv0,tsd0,a,bb}; %#ok<AGROW>
end
C=cell2table(calRows,'VariableNames',{'TargetTambahanPersen','ReferenceConfidence','TCE_qW_ref','TV_qW_ref','TSD_qW_ref','a_per_juta','b_tanpa_satuan'});

rows={}; lrows={};
for m=1:4
 f=fits.(keys{m}); q=f.q; beta=f.beta; eta=f.eta;
 [m1ok,~]=qw_moment_exists(1,q,beta); [m2ok,tau]=qw_moment_exists(2,q,beta);
 for p=alphas
  v=qw_var(p,q,beta,eta);
  if m1ok, m1=qw_partial_moment(1,v,q,beta,eta); tce=m1/(1-p); else, m1=Inf; tce=Inf; end
  if m2ok && isfinite(tce)
   m2=qw_partial_moment(2,v,q,beta,eta); tv=m2/(1-p)-tce^2;
   tol=1e-8*max(1,tce^2);
   if tv<0 && abs(tv)<=tol, tv=0; end
   if tv<0, error('TV negatif di luar toleransi: model %s alpha %.3f.',modelNames{m},p); end
   tsd=sqrt(tv);
  else
   m2=Inf; tv=Inf; tsd=Inf;
  end
  rows(end+1,:)={modelNames{m},p,v,m1,m2,tce,tv,tsd,tau,m1ok,m2ok}; %#ok<AGROW>
  for j=1:numel(loadPct)
   r=loadPct(j); a=C.a_per_juta(j); bb=C.b_tanpa_satuan(j);
   if a==0, tvp=tce; elseif isfinite(tv), tvp=tce+a*tv; else, tvp=Inf; end
   if bb==0, tsdp=tce; elseif isfinite(tsd), tsdp=tce+bb*tsd; else, tsdp=Inf; end
   lrows(end+1,:)={modelNames{m},p,100*r,refAlpha,a,bb,tce,tv,tsd,tvp,tsdp}; %#ok<AGROW>
  end
 end
end
R=cell2table(rows,'VariableNames',{'Model','Confidence','VaR_juta','M1_juta','M2_juta2','TCE_juta','TV_juta2','TSD_juta','TailIndex_tau','Momen1Hingga','Momen2Hingga'});
L=cell2table(lrows,'VariableNames',{'Model','Confidence','TargetTambahanPersen_qW_ref','ReferenceConfidence','a_per_juta','b_tanpa_satuan','TCE_juta','TV_juta2','TSD_juta','TVP_juta','TSDP_juta'});
end
