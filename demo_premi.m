function hasil = demo_premi()
%DEMO_PREMI Menghitung tabel premi dari taksiran yang tersimpan, tanpa data.
% Contoh dari akar repositori: addpath('matlab'); T = demo_premi();
% Tidak menjalankan optimisasi atau bootstrap.
awal = path;
pulihkan = onCleanup(@() path(awal)); %#ok<NASGU>
addpath(fullfile(fileparts(mfilename('fullpath')), 'inti'));
% Dari fitQ60.theta, satuan eta juta rupiah.
theta = [1.656255765622232, 4.059986939391, 2.733491167875798];
p = [.90; .95; .975; .99; .995];
r = .10;
q = theta(1); beta = theta(2); eta = theta(3);
assert(qw_moment_exists(2,q,beta), 'Kalibrasi memerlukan momen kedua.');
v = qw_var(p,q,beta,eta);
assert(max(abs(qw_cdf(v,q,beta,eta)-p)) < 1e-10, 'Invers CDF tidak cocok.');
M1 = zeros(size(p));
M2 = zeros(size(p));
for i = 1:numel(p)
    M1(i) = qw_partial_moment(1,v(i),q,beta,eta);
    M2(i) = qw_partial_moment(2,v(i),q,beta,eta);
end
TCE = M1./(1-p);
TV = M2./(1-p) - TCE.^2;
assert(all(TCE >= v & TV > 0 & isfinite(TV)), 'TCE atau TV tidak sah.');
TSD = sqrt(TV);

% Satu kalibrasi pada 95 persen. Koefisien tetap untuk seluruh baris.
k = p == .95;
a = r*TCE(k)/TV(k);
b = r*TCE(k)/TSD(k);
tambahanTV = a*TV;
tambahanTSD = b*TSD;
TVP = TCE + tambahanTV;
TSDP = TCE + tambahanTSD;
hasil = table(p,v,M1,M2,TCE,TV,TSD,tambahanTV,tambahanTSD,TVP,TSDP, ...
    'VariableNames',{'p','VaR','M1','M2','TCE','TV','TSD','aTV','bTSD','TVP','TSDP'});

% Acuan dari POINT_ESTIMATE.csv versi 2.1, disimpan tanpa pembulatan tampilan.
target = [18.11010428035,18.5801027017591; 25.750895047777,25.750895047777; ...
    36.9272996253999,35.677712832277; 60.5409679465798,54.8954852143362; ...
    89.5470007390259,76.0489442921376];
err = abs([TVP,TSDP]-target);
assert(max(err(:)) < 1e-7, 'Periksa satuan dan parameter terhadap arsip.');
assert(abs(TVP(k) - 1.1*TCE(k)) < 1e-9 && abs(TVP(k)-TSDP(k)) < 1e-9);
fprintf('Satuan juta rupiah per kunjungan. M2 dan TV dalam (juta rupiah)^2.\n');
fprintf('a = %.12f per juta rupiah, b = %.12f\n', a, b);
disp(hasil);
fprintf('p = 0,99. TVP %.9f, TSDP %.9f, selisih %.9f juta rupiah.\n', ...
    TVP(4), TSDP(4), TVP(4)-TSDP(4));
end
