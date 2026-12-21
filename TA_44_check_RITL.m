function TA_44_check_RITL()
%TA_44_CHECK_RITL Audit the two-column RITL modeling CSV before estimation.
% Expected: 23,616 positive finite RITL claim amounts, in million Rupiah.

dataFile = 'DATA_RITL_ANALISIS_TANPA_ID.csv';
if exist(dataFile,'file') ~= 2
    dataFile = fullfile('data',dataFile);
end
if exist(dataFile,'file') ~= 2
    error('DATA_RITL_ANALISIS_TANPA_ID.csv tidak ditemukan.');
end

T = readtable(dataFile);
required = {'klaim_rupiah','klaim_juta_rupiah'};
if ~all(ismember(required,T.Properties.VariableNames))
    error('Kolom wajib tidak lengkap. Ditemukan: %s', ...
        strjoin(T.Properties.VariableNames,', '));
end

x = double(T.klaim_rupiah(:));
y = double(T.klaim_juta_rupiah(:));

if numel(y) ~= 23616
    error('Jumlah observasi harus 23616; ditemukan %d.',numel(y));
end
if any(~isfinite(x)) || any(~isfinite(y)) || any(x <= 0) || any(y <= 0)
    error('Ditemukan klaim tidak finite atau tidak positif. Jangan lanjutkan.');
end

unitError = max(abs(x/1e6-y));
if unitError > 1e-10
    error('Konversi rupiah ke juta rupiah tidak konsisten: %.12g',unitError);
end

fprintf('\n=== AUDIT CSV MODELING RITL ===\n');
fprintf('Jumlah observasi      : %d\n',numel(y));
fprintf('Nilai unik             : %d\n',numel(unique(y)));
fprintf('Minimum (juta rupiah)  : %.8f\n',min(y));
fprintf('Median (juta rupiah)   : %.8f\n',median(y));
fprintf('Rata-rata (juta rupiah): %.8f\n',mean(y));
fprintf('SD sampel              : %.8f\n',std(y,0));
fprintf('P95                    : %.8f\n',quantile_linear(y,0.95));
fprintf('P99                    : %.8f\n',quantile_linear(y,0.99));
fprintf('P99.5                  : %.8f\n',quantile_linear(y,0.995));
fprintf('Maksimum               : %.8f\n',max(y));
fprintf('Galat konversi maksimum: %.12g\n',unitError);
fprintf('STATUS: LULUS - CSV RITL siap untuk MLE/AHABC.\n\n');
end

function qv = quantile_linear(x,p)
% Linear sample quantile (type 7), implemented without Statistics Toolbox.
x = sort(double(x(:)));
n = numel(x);
h = 1 + (n-1)*p;
lo = floor(h);
hi = ceil(h);
w = h-lo;
qv = x(lo) + w*(x(hi)-x(lo));
end
