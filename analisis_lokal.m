function analisis_lokal(tahap,folderKerja)
%ANALISIS_LOKAL Peluncur baru. Seluruh data dan keluaran disimpan di luar repo.
% Contoh: analisis_lokal('cek',folderKerja). Lihat docs/MATLAB.md.
% folderKerja berisi DATA_RITL_ANALISIS_TANPA_ID.csv. Hanya untuk data berizin.
pilihan = {'cek','fit60','pilot400','ahabc400','cek100','b100', ...
    'pilotv21','pnp10000','ulang10000','auditgof','pembanding'};
assert(any(strcmp(tahap,pilihan)),'Nama tahap tidak dikenal. Baca docs/MATLAB.md.');
tahap = char(tahap);
asal = pwd;
jalur = path;
acak = rng;
pulihkan = onCleanup(@() kembali(asal,jalur,acak)); %#ok<NASGU>
sumber = fileparts(mfilename('fullpath'));
repo = fileparts(sumber);
assert(isfolder(folderKerja),'Folder kerja tidak ditemukan.');
cd(folderKerja);
root = pwd;
assert(~strcmpi(root,repo) && ~startsWith([root filesep],[repo filesep], ...
    'IgnoreCase',true),'Gunakan folder privat di luar repositori.');
for bagian = {'inti','ahabc400','b100_v12','bootstrap_v21','pembanding'}
    lokasi = fullfile(sumber,bagian{1});
    addpath(lokasi,'-begin');
    berkas = dir(fullfile(lokasi,'*.m'));
    for i = 1:numel(berkas)
        [~,fungsi] = fileparts(berkas(i).name);
        assert(strcmpi(which(fungsi),fullfile(lokasi,berkas(i).name)), ...
            'Ada benturan nama fungsi %s. Periksa which -all.',fungsi);
    end
end
fileInput = fullfile(root,'DATA_RITL_ANALISIS_TANPA_ID.csv');
[y,T,S] = ta45_load_data(fileInput,23616);
assert(width(T)==2 && isnumeric(T.klaim_rupiah) && isnumeric(T.klaim_juta_rupiah), ...
    'CSV harus memuat tepat dua kolom numerik tanpa ID.');
assert(all(T.klaim_rupiah == round(T.klaim_rupiah)), 'Nilai rupiah harus bulat.');
% Uji kesesuaian dengan sampel acuan. NLL saja tidak menjamin urutan baris.
thetaArsip = [1.656255765622232,4.059986939391,2.733491167875798];
assert(abs(qw_nll(y,thetaArsip)-54335.955041349094)<1e-5, ...
    'NLL berbeda dari arsip. Periksa data dan skala.');
disp(S);
D = fullfile(root,'output');
if ~isfolder(D), mkdir(D); end
switch tahap
    case 'cek'
        TA44_RITL_SELFTEST();
        ta45_selftest(D);
    case 'fit60'
        rekonstruksi(y,sumber,D,S);
    case 'pilot400'
        TA_44_run_experiment_RITL('PILOT');
    case 'ahabc400'
        TA_44_run_experiment_RITL('FINAL');
        TA44_RITL_CHECK_TRACE();
        P = fullfile(root,'HASIL_TA44_RITL_FINAL_400RUN_V4','AHABC_progress.csv');
        [R,~] = ta45_audit_400run(P,D,[]);
        disp(R);
        assert(R.ValidRuns==400 && R.UniqueSeeds==400, 'Audit 400 run belum lengkap.');
    case 'cek100'
        TA45_PARAMETRIC_BOOTSTRAP_AHABC_RITL(1);
    case 'b100'
        TA45_PARAMETRIC_BOOTSTRAP_AHABC_RITL(100);
    otherwise
        % Bootstrap v2.1 dan pembanding memakai fit60, terpisah dari AHABC.
        A = fullfile(D,'TA45_MASTER_WORKSPACE.mat');
        B = fullfile(D,'TA45_TAHAP_LANJUT_01','TA45_TAHAP_LANJUT_01.mat');
        assert(isfile(A) && isfile(B),'Jalankan fit60 di folder ini terlebih dahulu.');
        W = load(A,'y');
        assert(isequal(W.y,y),'Data atau urutan baris sudah berubah.');
        switch tahap
            case 'pilotv21'
                assert(~isfile(fullfile(D,'TA45_BOOTSTRAP_V2_1','P','rep_000031.mat')), ...
                    'Seri telah melewati tahap pilot. Gunakan pnp10000.');
                TA45_BOOTSTRAP_V2('pilot',30,root);
            case 'pnp10000'
                TA45_BOOTSTRAP_V2('full',10000,root);
            case 'ulang10000'
                TA45_BOOTSTRAP_V2('retry',10000,root);
            case 'auditgof'
                audit_gof(fullfile(D,'TA45_BOOTSTRAP_V2_1'));
            case 'pembanding'
                % Eksperimen tambahan. Nama TA47 pada file berasal dari paket lama.
                status = readtable(fullfile(D,'TA45_BOOTSTRAP_V2_1','P','STATUS.csv'));
                assert(status.Valid==10000,'Perlu hasil P lengkap untuk pembanding.');
                TA47_GOF_TIGA_MODEL_PEMBANDING_RITL('pilot',100,root);
        end
end
end

function rekonstruksi(y,sumber,D,S)
% Peluncur historis 60 titik tidak tersedia. S60 berasal dari objek tersimpan.
A = fullfile(D,'TA45_TAHAP_LANJUT_01');
assert(~isfile(fullfile(D,'TA45_MASTER_WORKSPACE.mat')) && ...
    ~isfile(fullfile(A,'TA45_TAHAP_LANJUT_01.mat')) && ...
    ~isfolder(fullfile(D,'TA45_BOOTSTRAP_V2_1')), ...
    'Sudah ada keluaran estimasi atau bootstrap. Gunakan folder kerja baru.');
if ~isfolder(A), mkdir(A); end
ta45_selftest(D);
writetable(S,fullfile(D,'TA45_AUDIT_DATA_RITL.csv'));
[fits,FitTable] = ta45_fit_four_models(y,[],struct('nStartsQW',10,'nStartsOther',8));
writetable(FitTable,fullfile(D,'TA45_MLE_PERBANDINGAN_EMPAT_MODEL.csv'));
S60 = readmatrix(fullfile(sumber,'titik_awal_60.csv'));
assert(isequal(size(S60),[60,3]) && all(isfinite(S60(:))));
% Pengaturan rekonstruksi mengikuti ta45_fit_four_models. Pengaturan peluncur
% historis tidak diarsipkan bersama titik awal.
opts = struct('nStarts',60,'likelihood','continuous','maxFunEvals',50000, ...
    'maxIter',15000,'tolX',1e-9,'tolFun',1e-8);
fitQ60 = ta45_fit_one_model(y,'qweibull',S60,opts);
assert(isequal(fitQ60.startInitialTheta,S60));
d = fitQ60.startDiagnostics;
delta = d(:,3)-fitQ60.NLL;
audit = array2table([d(:,1),S60,fitQ60.startParameterDiagnostics,d(:,2:5),delta], ...
    'VariableNames',{'Start','q0','beta0','eta0','qFinal','betaFinal','etaFinal', ...
    'NLL_Initial','NLL_Final','Exitflag','FunctionCount','DeltaNLL'});
writetable(audit,fullfile(A,'REKONSTRUKSI_60START.csv'));
ok = d(:,4)>0 & isfinite(d(:,3)) & d(:,3)<1e99;
fprintf('Konvergen %d/60, selisih NLL <= 1e-5 pada %d titik konvergen.\n', ...
    sum(ok),sum(ok & abs(delta)<=1e-5));
assert(fitQ60.exitflag>0 && sum(ok & abs(delta)<=1e-5)>=2 && ...
    abs(fitQ60.NLL-54335.955041349094)<1e-5, ...
    'Periksa hasil rekonstruksi 60 titik sebelum memakai taksiran.');
% Hitung ulang seluruh tabel risiko dengan fitQ60 untuk q-Weibull.
model = fits;
model.qweibull = fitQ60;
p = [.90 .95 .975 .99 .995];
[R,L,C] = ta45_risk_table(model,p,[0 .05 .10 .20],.95);
writetable(R,fullfile(A,'RISIKO_FIT60.csv'));
writetable(L,fullfile(A,'PREMI_FIT60.csv'));
writetable(C,fullfile(A,'KALIBRASI_FIT60.csv'));
ta45_plot_diagnostics(y,model,A);
writetable(ta45_hill_table(y,[50 100 200 500 1000],fitQ60.theta), ...
    fullfile(A,'HILL_FIT60.csv'));
E = tabel_ekor(y,p,fitQ60);
writetable(E,fullfile(A,'EKOR_DATA_MODEL.csv'));
disp(E);
% Subset struktur keluaran yang dibutuhkan v2.1. File pertama memuat klaim.
save(fullfile(D,'TA45_MASTER_WORKSPACE.mat'),'y','fits','FitTable');
save(fullfile(A,'TA45_TAHAP_LANJUT_01.mat'),'fitQ60','S60','opts');
end

function E = tabel_ekor(y,p,f)
n = numel(y);
nilai = nan(numel(p),15);
for j = 1:numel(p)
    a = p(j);
    v = qw_var(a,f.q,f.beta,f.eta);
    emp = ta45_empirical_quantile(y,a);
    m = ta45_empirical_top_tail_mean(y,a);
    tv = ta45_empirical_top_tail_mean(y.^2,a)-m^2;
    atasModel = y(y>v);
    atasEmpiris = y(y>emp);
    nilai(j,:) = [a,(1-a)*n,emp,m,tv,sqrt(tv),v,numel(atasModel), ...
        numel(atasModel)/n,mean(atasModel),sum(atasModel)/sum(y), ...
        (1-a)*n*m/sum(y),numel(atasEmpiris),mean(atasEmpiris),sum(y==emp)];
end
E = array2table(nilai,'VariableNames',{'p','MassaEkor','VaREmpiris', ...
    'RerataEkorEmpiris','TVEmpiris','TSDEmpiris','VaRModel', ...
    'JumlahDiAtasVaRModel','ProporsiDiAtasVaRModel','RerataDiAtasVaRModel', ...
    'PorsiNominalDiAtasVaRModel','PorsiNominalEkorEmpiris', ...
    'JumlahDiAtasKuantilData','RerataDiAtasKuantilData','JumlahPadaKuantilData'});
end

function kembali(asal,jalur,acak)
cd(asal);
path(jalur);
rng(acak);
end

function audit_gof(base)
% Ekspor ulang statistik uji yang tersimpan dalam rec.gof, tanpa estimasi.
G = readtable(fullfile(base,'P','GOF.csv'));
assert(height(G)==2 && contains(string(G.Statistic(1)),'KS') && ...
    contains(string(G.Statistic(2)),'AD'),'Urutan statistik GOF berubah.');
for j = 1:2
    metode = {'P','NP'};
    label = metode{j};
    F = fullfile(base,label);
    status = readtable(fullfile(F,'STATUS.csv'));
    n = status.Attempted;
    assert(n==10000 && status.Valid==n && status.Failed==0, ...
        'Perlu 10.000 replikasi lengkap untuk setiap metode.');
    statistik = zeros(n,2);
    for i=1:n
        A = load(fullfile(F,sprintf('rep_%06d.mat',i)),'rec');
        r = A.rec;
        assert(r.ok && strcmp(r.method,label) && r.index==i && ...
            r.seed==271115+1000000*j+i && all(isfinite(r.gof)), ...
            'Status, metode, indeks, seed, atau statistik tidak sesuai.');
        statistik(i,:) = r.gof(:)';
    end
    D = table((1:n)',statistik(:,1),statistik(:,2), ...
        'VariableNames',{'Replicate','KS','AD'});
    writetable(D,fullfile(base,[label '_GOF_REKONSTRUKSI.csv']));
    k = sum(statistik>=G.Observed(:)',1);
    fprintf('%s. Jumlah statistik >= observasi untuk KS dan AD = %d dan %d.\n', ...
        label, k(1), k(2));
    if j==1
        nilaiP = (1+k)/(n+1);
        assert(max(abs(nilaiP-G.PvalueIfNoFailures(:)'))<1e-10, ...
            'Nilai p berbeda dengan GOF.csv.');
        fprintf('Nilai p Monte Carlo untuk KS dan AD = %.9g dan %.9g.\n',nilaiP);
    else
        fprintf('Proporsi deskriptif NP untuk KS dan AD = %.5f dan %.5f.\n',k/n);
    end
end
end
