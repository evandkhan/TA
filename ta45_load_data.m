function [y,T,summary] = ta45_load_data(dataFile,expectedN)
%TA45_LOAD_DATA Strictly validate the de-identified RITL modeling file.
if nargin<2, expectedN=23616; end
if ~isfile(dataFile), error('File data tidak ditemukan: %s',dataFile); end
T = readtable(dataFile,'VariableNamingRule','preserve');
need={'klaim_rupiah','klaim_juta_rupiah'};
if ~all(ismember(need,T.Properties.VariableNames))
    error('Kolom wajib tidak lengkap. Kolom tersedia: %s',strjoin(T.Properties.VariableNames,', '));
end
x=double(T.klaim_rupiah(:)); y=double(T.klaim_juta_rupiah(:));
if numel(y)~=expectedN
    error('Jumlah observasi %d, sedangkan target Bab III adalah %d. Tidak ada baris yang dihapus otomatis.',numel(y),expectedN);
end
if any(~isfinite(x)) || any(~isfinite(y)) || any(x<=0) || any(y<=0)
    error('Ada klaim missing/nonfinite/nonpositive. Periksa sumber; tidak dihapus otomatis.');
end
unitErr=max(abs(x/1e6-y));
if unitErr>1e-10
    error('Konversi rupiah ke juta rupiah tidak konsisten. Galat maksimum %.16g.',unitErr);
end
n=numel(y); ys=sort(y); probs=[.5 .9 .95 .99 .995]; qv=zeros(size(probs));
for j=1:numel(probs), qv(j)=local_quantile(ys,probs(j)); end
nUnique=numel(unique(y)); repeated=n-nUnique; repeatPct=100*repeated/n;
summary=table(n,nUnique,repeated,repeatPct,min(y),qv(1),mean(y),std(y,0),qv(2),qv(3),qv(4),qv(5),max(y),unitErr, ...
    'VariableNames',{'N','Unique','RepeatedBeyondUnique','RepeatedPercent','Minimum_juta','Median_juta','Mean_juta','SDsample_juta','P90_juta','P95_juta','P99_juta','P995_juta','Maximum_juta','MaxUnitError'});
end
function q=local_quantile(x,p)
n=numel(x); h=1+(n-1)*p; lo=floor(h); hi=ceil(h);
if lo==hi, q=x(lo); else, q=x(lo)+(h-lo)*(x(hi)-x(lo)); end
end
