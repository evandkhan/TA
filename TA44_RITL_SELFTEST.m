function TA44_RITL_SELFTEST()
%TA44_RITL_SELFTEST Numerical checks before any AHABC experiment.
% This script does not run AHABC and does not modify prior result folders.

clc;
fprintf('\n==============================================\n');
fprintf('SELF-TEST NUMERIK q-WEIBULL | RITL\n');
fprintf('==============================================\n');

file = 'DATA_RITL_ANALISIS_TANPA_ID.csv';
if ~isfile(file), file = fullfile('data',file); end
if ~isfile(file), error('RITL modeling CSV not found.'); end
T = readtable(file);
if ~all(ismember({'klaim_rupiah','klaim_juta_rupiah'},T.Properties.VariableNames))
    error('Required RITL columns are missing.');
end
x = double(T.klaim_rupiah(:));
y = double(T.klaim_juta_rupiah(:));
assert(numel(y)==23616,'Expected 23616 RITL observations.');
assert(all(isfinite(x)) && all(x>0),'Rupiah data invalid.');
assert(all(isfinite(y)) && all(y>0),'Million-Rupiah data invalid.');
unitErr = max(abs(x/1e6-y));
assert(unitErr <= 1e-10,'Unit conversion mismatch.');

% Previously reported independent RITL MLE baseline, used as a regression check.
theta = [1.6562558,4.059987,2.733491];
nll = qw_nll(y,theta);
assert(isfinite(nll) && nll < 1e99,'NLL at the RITL baseline is invalid.');
assert(abs(nll-54335.955041349) < 1e-5, ...
    'NLL differs from the previously reported RITL baseline by more than 1e-5.');

% PDF integral over (0,infinity), using x=eta*t/(1-t).
pdfIntegral = integral(@(t) pdfTransform(t,theta(1),theta(2),theta(3)), ...
    0,1,'AbsTol',1e-9,'RelTol',1e-8);
assert(abs(pdfIntegral-1) < 1e-6, ...
    'Numerical PDF integral is outside the 1e-6 tolerance.');

% The density should approach the Weibull limit continuously near q=1.
xGrid = logspace(-2,2,100) .* theta(3);
fAt1 = qw_pdf(xGrid,1,theta(2),theta(3));
fBelow = qw_pdf(xGrid,1-1e-9,theta(2),theta(3));
fAbove = qw_pdf(xGrid,1+1e-9,theta(2),theta(3));
errBelow = max(abs(fBelow-fAt1)./max(fAt1,1e-12));
errAbove = max(abs(fAbove-fAt1)./max(fAt1,1e-12));
assert(errBelow < 1e-6 && errAbove < 1e-6, ...
    'q-Weibull density is not sufficiently continuous near q=1.');

% For q<1, density must be zero beyond its finite support.
qTest = 0.8;
betaTest = 2.0;
etaTest = 2.0;
yPlus = etaTest*(1-qTest)^(-1/betaTest);
fOutside = qw_pdf(1.01*yPlus,qTest,betaTest,etaTest);
assert(fOutside==0,'PDF must be zero outside the q<1 support.');

% Log-likelihood and PDF implementation must agree on observed data.
[~,logpdf] = qw_nll(y,theta);
assert(all(isfinite(logpdf)),'Log-PDF contains nonfinite values at the baseline.');
nllFromLogPdf = -sum(logpdf);
assert(abs(nll-nllFromLogPdf) < 1e-9,'NLL and returned log-PDF are inconsistent.');

fprintf('Observations                 : %d\n',numel(y));
fprintf('Maximum unit conversion error: %.3g\n',unitErr);
fprintf('Baseline NLL                 : %.12f\n',nll);
fprintf('PDF integral                 : %.12f\n',pdfIntegral);
fprintf('Continuity error below q=1   : %.3g\n',errBelow);
fprintf('Continuity error above q=1   : %.3g\n',errAbove);
fprintf('q<1 finite-support test      : PASS\n');
fprintf('\nSTATUS: ALL NUMERICAL SELF-TESTS PASSED.\n');
end

function g = pdfTransform(t,q,beta,eta)
t = min(max(t,0),1-eps);
x = eta.*t./(1-t);
jac = eta./(1-t).^2;
f = qw_pdf(x,q,beta,eta);
g = f.*jac;
g(~isfinite(g)) = 0;
end
