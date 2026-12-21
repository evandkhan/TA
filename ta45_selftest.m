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
