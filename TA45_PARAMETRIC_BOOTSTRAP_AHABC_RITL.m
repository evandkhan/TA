function TA45_PARAMETRIC_BOOTSTRAP_AHABC_RITL(B)
% TA45_PARAMETRIC_BOOTSTRAP_AHABC_RITL
% Parametric bootstrap q-Weibull untuk data pembayaran klaim RITL.
%
% Tujuan:
%   1) Membentuk B sampel buatan berukuran sama dengan data RITL asli.
%   2) Setiap sampel dibangkitkan dari PARAMETER AWAL YANG SAMA,
%      yaitu estimasi q-Weibull terbaik dari data asli.
%   3) Setiap sampel diestimasi ulang menggunakan AHABC-MLE.
%   4) Menghitung bootstrap SE dan percentile CI untuk q, beta, eta.
%   5) Memeriksa proporsi replikasi yang memenuhi syarat momen kedua.
%   6) Menghitung distribusi bootstrap TVP/TSDP pada p=0.99 dengan
%      koefisien loading 10% yang DITAHAN TETAP.
%
% Pemakaian:
%   TA45_PARAMETRIC_BOOTSTRAP_AHABC_RITL(5)    % uji awal 5 replikasi
%   TA45_PARAMETRIC_BOOTSTRAP_AHABC_RITL(100)  % eksperimen yang diminta dosen
%
% Penting:
%   Ini adalah PARAMETRIC BOOTSTRAP standar. Semua sampel bootstrap
%   dibangkitkan secara independen dari theta0 yang sama. Jangan memakai
%   theta bootstrap replikasi sebelumnya sebagai parameter pembangkit
%   untuk replikasi berikutnya.
%
% Sumber algoritma:
%   AHABC_qW_one_run_bootstrap.m dan qw_nll_bootstrap.m adalah salinan terisolasi dari source MATLAB yang diaudit
%   untuk eksperimen 400 seed pada data RITL.
%
% Catatan komputasi:
%   Pengaturan AHABC dipertahankan sama dengan eksperimen utama:
%   FoodNumber=50, limit=150, MaxFE=200000, MaxCycle=50000.
%   Eksperimen 400 run sebelumnya memerlukan sekitar 5.61 jam.
%   Dengan rerata 50.47 detik/run, 100 bootstrap diperkirakan sekitar
%   1.4 jam. Estimasi aktual bergantung pada MATLAB Online dan data.

if nargin < 1 || isempty(B)
    B = 100;
end
if ~isscalar(B) || B < 1 || B ~= floor(B)
    error('B harus berupa bilangan bulat positif.');
end

root = pwd;
[yOriginal, sourceData] = local_load_original_data(root);
n = numel(yOriginal);

if n ~= 23616
    error('Jumlah data RITL harus 23616; ditemukan %d.', n);
end
if any(~isfinite(yOriginal)) || any(yOriginal <= 0)
    error('Data RITL harus seluruhnya finite dan positif.');
end

% Estimasi terbaik dari 400 replikasi AHABC pada data asli.
% Seed terbaik = 20261268; NLL = 54335.9550413487.
% Gunakan satu estimasi titik ini sebagai parameter pembangkit.
theta0 = [1.65625580776678, 4.05998719307764, 2.73349097112152];
q0 = theta0(1);
beta0 = theta0(2);
eta0 = theta0(3);

q1star0 = (2*beta0 + 1)/(beta0 + 1);
q2star0 = (2*beta0 + 2)/(beta0 + 2);

if ~(q0 < 2 && beta0 > 0 && eta0 > 0)
    error('Parameter awal q-Weibull tidak valid.');
end
if q0 > 1 && ~(q0 < q2star0)
    error('Parameter awal tidak memenuhi syarat momen kedua.');
end

% Pastikan source AHABC dan fungsi likelihood yang benar aktif.
requiredFunctions = {'AHABC_qW_one_run_bootstrap','qw_nll_bootstrap'};
for k = 1:numel(requiredFunctions)
    resolvedFile = which(requiredFunctions{k});
    if isempty(resolvedFile)
        error(['Fungsi %s tidak ditemukan. Letakkan file .m pendamping ', ...
               'dalam folder kerja atau tambahkan foldernya ke MATLAB path.'], ...
               requiredFunctions{k});
    end
    fprintf('Fungsi terdeteksi: %s -> %s\n', requiredFunctions{k}, resolvedFile);
end

% Validasi bahwa kedua helper benar-benar dikenali sebagai function,
% bukan script yang kebetulan memiliki nama sama.
try
    nAHABC = nargin(str2func('AHABC_qW_one_run_bootstrap'));
    nNLL = nargin(str2func('qw_nll_bootstrap'));
catch ME
    error('BOOTSTRAP:FunctionDispatch', ...
        'Helper AHABC/NLL tidak dapat dipanggil sebagai function: %s', ME.message);
end
if nAHABC ~= 3 || nNLL ~= 2
    error('BOOTSTRAP:FunctionSignature', ...
        'Signature helper tidak sesuai. AHABC nargin=%d (harus 3), NLL nargin=%d (harus 2).', ...
        nAHABC, nNLL);
end
fprintf('Preflight helper lulus: AHABC nargin=%d; NLL nargin=%d.\n', nAHABC, nNLL);

% Pengaturan AHABC sama dengan eksperimen 400 seed pada data asli.
optsBase = struct();
optsBase.FoodNumber = 50;
optsBase.limit = 150;
optsBase.C = 1;
optsBase.maxFE = 200000;
optsBase.maxBestTrial = 1000;
optsBase.maxCycle = 50000;
optsBase.qBounds = [-10, 1.999];
optsBase.betaBounds = [0.1, 60];
optsBase.alphaNM = 1;
optsBase.gammaNM = 2;
optsBase.rhoNM = 0.5;
optsBase.deltaNM = 0.5;
optsBase.bestTol = 1e-14;
optsBase.maxInitAttempts = 500000;

% Seed pembangkitan data dan seed optimisasi dibuat terpisah.
seedData0 = 20270000;
seedOpt0 = 20271000;

% Skenario risiko untuk melihat dampak ketidakpastian parameter.
pRisk = 0.99;

% Koefisien loading 10% dari kalibrasi model asli pada p0=0.95.
% Dipertahankan tetap agar interval premi mengukur ketidakpastian
% parameter distribusi, bukan perubahan ulang asumsi loading.
a10 = 0.001149668033;       % per juta rupiah
b10 = 0.051878339312;       % tanpa satuan

codeVersion = 'PARAMETRIC_BOOTSTRAP_AHABC_RITL_V1_2';

% Folder output terpisah untuk setiap nilai B.
outDir = fullfile(root, sprintf('HASIL_BOOTSTRAP_PARAMETRIK_AHABC_RITL_B%03d_V12', B));
if ~isfolder(outDir)
    mkdir(outDir);
end

checkpointFile = fullfile(outDir, 'bootstrap_checkpoint.mat');
resultsFile = fullfile(outDir, 'bootstrap_hasil_setiap_replikasi.csv');

config = struct();
config.B = B;
config.n = n;
config.theta0 = theta0;
config.seedData0 = seedData0;
config.seedOpt0 = seedOpt0;
config.optsBase = optsBase;
config.pRisk = pRisk;
config.a10 = a10;
config.b10 = b10;
config.codeVersion = codeVersion;
config.sourceData = sourceData;

% Inisialisasi tabel hasil.
results = local_empty_results(B);
firstSample = [];

% Checkpoint dapat dipakai untuk melanjutkan pekerjaan bila MATLAB Online
% terputus. Jangan mengubah B/parameter/pengaturan di tengah eksperimen.
if isfile(checkpointFile)
    S = load(checkpointFile, 'checkpoint');
    if ~isfield(S, 'checkpoint')
        error('Checkpoint tidak valid. Gunakan folder output baru.');
    end
    checkpoint = S.checkpoint;
    if ~isequaln(checkpoint.config, config) || ...
            ~isequaln(checkpoint.yOriginal, yOriginal)
        error(['Checkpoint tidak cocok dengan data atau konfigurasi saat ini. ', ...
               'Jangan mencampur eksperimen; gunakan folder output baru.']);
    end
    results = checkpoint.results;
    firstSample = checkpoint.firstSample;
    fprintf('Checkpoint ditemukan. Replikasi selesai: %d/%d.\n', ...
        sum(results.Completed), B);
else
    if isfile(resultsFile)
        error(['File hasil sudah ada tetapi checkpoint tidak ditemukan. ', ...
               'Pindahkan file lama atau gunakan folder output baru.']);
    end
    checkpoint = struct();
    checkpoint.config = config;
    checkpoint.yOriginal = yOriginal;
    checkpoint.results = results;
    checkpoint.firstSample = firstSample;
    save(checkpointFile, 'checkpoint', '-v7.3');
end

fprintf('\n====================================================\n');
fprintf('PARAMETRIC BOOTSTRAP AHABC q-WEIBULL | RITL\n');
fprintf('N = %d | B = %d | p risiko = %.3f\n', n, B, pRisk);
fprintf('theta0: q=%.12f | beta=%.12f | eta=%.12f juta\n', ...
    q0, beta0, eta0);
fprintf('q1* = %.9f | q2* = %.9f\n', q1star0, q2star0);
fprintf('Data sumber: %s\n', sourceData);
fprintf('Output: %s\n', outDir);
fprintf('====================================================\n');

for b = 1:B
    if results.Completed(b)
        fprintf('Bootstrap %d/%d sudah selesai; dilewati.\n', b, B);
        continue;
    end

    seedData = seedData0 + b - 1;
    seedOpt = seedOpt0 + b - 1;
    fprintf('\nBootstrap %d/%d | seed data=%d | seed AHABC=%d\n', ...
        b, B, seedData, seedOpt);

    t0 = tic;
    try
        % LANGKAH 1: bangkitkan sampel baru dari theta0 yang tetap.
        rng(seedData, 'twister');
        yBoot = local_qweibull_random(n, theta0);

        if b == 1 || isempty(firstSample)
            firstSample = yBoot;
        end

        % LANGKAH 2: AHABC diulang pada sampel buatan.
        optsB = optsBase;
        optsB.etaBounds = [max(min(yBoot)*1e-3, 1e-8), 10*max(yBoot)];

        out = AHABC_qW_one_run_bootstrap(yBoot, seedOpt, optsB);
        elapsed = toc(t0);

        if ~isfinite(out.NLL) || out.NLL >= 1e99 || ...
                ~(out.q < 2 && out.beta > 0 && out.eta_juta > 0)
            error('AHABC mengembalikan parameter atau NLL tidak valid.');
        end

        qHat = out.q;
        betaHat = out.beta;
        etaHat = out.eta_juta;
        q1star = (2*betaHat + 1)/(betaHat + 1);
        q2star = (2*betaHat + 2)/(betaHat + 2);

        moment1Exists = (qHat <= 1) || (qHat < q1star);
        moment2Exists = (qHat <= 1) || (qHat < q2star);

        % LANGKAH 3: hitung risiko dan premi pada p=0.99.
        risk = local_risk_measures([qHat,betaHat,etaHat], pRisk, a10, b10);

        % Statistik sampel buatan untuk dokumentasi.
        qSample = local_quantile(yBoot, [0.50 0.90 0.95 0.99 0.999]);

        results.SeedData(b) = seedData;
        results.SeedAHABC(b) = seedOpt;
        results.SampleMean(b) = mean(yBoot);
        results.SampleMedian(b) = qSample(1);
        results.SampleP90(b) = qSample(2);
        results.SampleP95(b) = qSample(3);
        results.SampleP99(b) = qSample(4);
        results.SampleP999(b) = qSample(5);
        results.SampleMax(b) = max(yBoot);

        results.q(b) = qHat;
        results.beta(b) = betaHat;
        results.eta_juta(b) = etaHat;
        results.NLL(b) = out.NLL;
        results.NFE(b) = out.NFE;
        results.NFE_ABC(b) = out.NFE_ABC;
        results.NFE_NM(b) = out.NFE_NM;
        results.Nscout(b) = out.Nscout;
        results.Cycles(b) = out.cycles;
        results.Elapsed_sec(b) = elapsed;
        results.q1star(b) = q1star;
        results.q2star(b) = q2star;
        results.Momen1Hingga(b) = moment1Exists;
        results.Momen2Hingga(b) = moment2Exists;

        results.VaR99(b) = risk.VaR;
        results.TCE99(b) = risk.TCE;
        results.TV99(b) = risk.TV;
        results.TSD99(b) = risk.TSD;
        results.TVP99(b) = risk.TVP;
        results.TSDP99(b) = risk.TSDP;

        results.Status(b) = string(out.status);
        results.RiskStatus(b) = string(risk.Status);
        results.ErrorMessage(b) = "";
        results.Completed(b) = true;

        fprintf(['NLL=%.10f | q=%.9f | beta=%.9f | eta=%.9f | ', ...
                 'q2*=%.9f | %s | %.1f detik\n'], ...
                 out.NLL, qHat, betaHat, etaHat, q2star, out.status, elapsed);

    catch ME
        elapsed = toc(t0);

        % Kesalahan dispatch helper adalah kesalahan instalasi kode,
        % bukan kegagalan satu sampel bootstrap. Hentikan segera agar
        % tidak mengulang 100 pesan error yang sama.
        if contains(ME.message, 'Execution of script') && ...
                contains(ME.message, 'as a function is not supported')
            error('BOOTSTRAP:AHABCIsScript', ...
                ['MATLAB mengenali helper AHABC sebagai script, bukan function. ', ...
                 'Periksa file AHABC_qW_one_run_bootstrap.m. Detail: %s'], ME.message);
        end

        results.SeedData(b) = seedData;
        results.SeedAHABC(b) = seedOpt;
        results.Elapsed_sec(b) = elapsed;
        results.Status(b) = "ERROR";
        results.RiskStatus(b) = "NOT_CALCULATED";
        results.ErrorMessage(b) = string(ME.message);
        results.Completed(b) = false;
        fprintf(2, 'ERROR bootstrap %d: %s\n', b, ME.message);
    end

    % Simpan checkpoint dan CSV setelah setiap replikasi.
    checkpoint.results = results;
    checkpoint.firstSample = firstSample;
    checkpoint.updatedAt = datetime('now');
    save(checkpointFile, 'checkpoint', '-v7.3');
    writetable(results, resultsFile);
end

% Ringkasan hanya dibuat dari replikasi yang memiliki estimasi valid.
valid = results.Completed & isfinite(results.q) & ...
        isfinite(results.beta) & isfinite(results.eta_juta);

if sum(valid) < 20
    warning('Replikasi valid kurang dari 20. Interval bootstrap belum layak diinterpretasikan.');
end

paramSummary = local_parameter_summary(results, valid, theta0);
riskOriginal = local_risk_measures(theta0, pRisk, a10, b10);
riskSummary = local_risk_summary(results, valid, riskOriginal);

writetable(paramSummary, fullfile(outDir, 'bootstrap_ringkasan_parameter.csv'));
writetable(riskSummary, fullfile(outDir, 'bootstrap_ringkasan_risiko_p99.csv'));

qValues = results.q(valid);
q2Values = results.q2star(valid);
qSensitivity = table( ...
    local_percentile(qValues,2.5), local_percentile(qValues,97.5), ...
    local_percentile(q2Values,2.5), local_percentile(q2Values,97.5), ...
    q2star0, sum(results.Momen2Hingga(valid))/max(sum(valid),1), ...
    'VariableNames', {'q_CI95_Bawah','q_CI95_Atas', ...
    'q2star_CI95_Bawah','q2star_CI95_Atas','q2star_DataAsli', ...
    'ProporsiBootstrap_Momen2Hingga'});
writetable(qSensitivity, fullfile(outDir, 'bootstrap_rentang_q_untuk_sensitivitas.csv'));

sampleQuantiles = results(:, {'Replication','SeedData','SampleMean', ...
    'SampleMedian','SampleP90','SampleP95','SampleP99','SampleP999','SampleMax'});
writetable(sampleQuantiles, fullfile(outDir, 'bootstrap_ringkasan_sampel_buatan.csv'));

if ~isempty(firstSample)
    Tfirst = table(firstSample(:), 'VariableNames', {'Y_juta_rupiah'});
    writetable(Tfirst, fullfile(outDir, 'contoh_sampel_buatan_replikasi_001.csv'));
end

% Ringkasan batas keberadaan momen kedua.
nValid = sum(valid);
nM2 = sum(results.Momen2Hingga(valid));
momentSummary = table(nValid, nM2, nValid-nM2, nM2/max(nValid,1), ...
    q2star0, 'VariableNames', {'ReplikasiValid','MomenKeduaHingga', ...
    'MomenKeduaTidakHingga','ProporsiMomenKeduaHingga','q2starDataAsli'});
writetable(momentSummary, fullfile(outDir, 'bootstrap_pemeriksaan_momen.csv'));

% Grafik parameter, batas momen, premi, dan data sintetis.
local_make_figures(results, valid, theta0, paramSummary, ...
    riskOriginal, yOriginal, firstSample, outDir);

% Laporan teks ringkas.
local_write_report(outDir, B, n, theta0, q1star0, q2star0, ...
    results, valid, paramSummary, riskSummary, sourceData, optsBase);

fprintf('\n====================================================\n');
fprintf('BOOTSTRAP SELESAI / CHECKPOINT TERSIMPAN\n');
fprintf('Valid: %d/%d | Error: %d\n', sum(valid), B, B-sum(valid));
fprintf('Status maxFE: %d\n', sum(results.Status(valid)=="maxFE"));
fprintf('Replikasi dengan momen kedua hingga: %d/%d\n', nM2, nValid);
fprintf('Hasil tersimpan di: %s\n', outDir);
fprintf('====================================================\n');

end


% =====================================================================
% LOCAL FUNCTION: inisialisasi tabel hasil
% =====================================================================
function T = local_empty_results(B)
T = table();
T.Replication = (1:B)';

numericNames = { ...
    'SeedData','SeedAHABC','SampleMean','SampleMedian','SampleP90', ...
    'SampleP95','SampleP99','SampleP999','SampleMax', ...
    'q','beta','eta_juta','NLL','NFE','NFE_ABC','NFE_NM', ...
    'Nscout','Cycles','Elapsed_sec','q1star','q2star', ...
    'VaR99','TCE99','TV99','TSD99','TVP99','TSDP99'};

for k = 1:numel(numericNames)
    T.(numericNames{k}) = nan(B,1);
end

T.Momen1Hingga = false(B,1);
T.Momen2Hingga = false(B,1);
T.Completed = false(B,1);
T.Status = strings(B,1);
T.RiskStatus = strings(B,1);
T.ErrorMessage = strings(B,1);
end


% =====================================================================
% LOCAL FUNCTION: membaca data RITL
% =====================================================================
function [y, source] = local_load_original_data(root)
% Loader robust: CSV yang tidak sesuai skema dilewati, bukan langsung
% menghentikan program. Workbook FKRTL menjadi fallback utama.

root = char(root);
parentRoot = fileparts(root);
if isempty(parentRoot)
    parentRoot = root;
end

searchDirs = {root, parentRoot, fullfile(root,'data'), fullfile(parentRoot,'data')};
searchDirs = unique(searchDirs, 'stable');

csvNames = {'DATA_RITL_ANALISIS_TANPA_ID.csv'};
xlsxNames = {'TB2024_fkrtl.xlsx','TB2024_fkrtl (1).xlsx','TB2024_fkrtl(1).xlsx'};
csvFailure = '';

% -------------------------------------------------------------
% 1. Coba CSV hanya jika skema kolomnya dikenali dan jumlah
%    observasinya tepat 23.616 serta seluruh nilainya positif.
% -------------------------------------------------------------
for d = 1:numel(searchDirs)
    for k = 1:numel(csvNames)
        candidate = fullfile(searchDirs{d}, csvNames{k});
        if ~isfile(candidate)
            continue;
        end

        try
            T = readtable(candidate);
            vn = lower(strtrim(string(T.Properties.VariableNames)));
            vn = regexprep(vn, '[^a-z0-9]+', '_');
            vn = regexprep(vn, '_+', '_');
            vn = regexprep(vn, '^_+|_+$', '');

            idxMillion = find(vn == "klaim_juta_rupiah", 1);
            idxRupiah = find(vn == "klaim_rupiah", 1);
            idxService = find(vn == "fkl10", 1);
            idxFkl48 = find(vn == "fkl48", 1);

            if ~isempty(idxMillion)
                yCandidate = local_to_numeric(T{:,idxMillion});
            elseif ~isempty(idxRupiah)
                yCandidate = local_to_numeric(T{:,idxRupiah}) / 1e6;
            elseif ~isempty(idxService) && ~isempty(idxFkl48)
                service = upper(strtrim(string(T{:,idxService})));
                mask = service == "RITL";
                rupiah = local_to_numeric(T{mask,idxFkl48});
                yCandidate = rupiah / 1e6;
            else
                csvFailure = sprintf(['CSV %s ditemukan, tetapi kolomnya tidak dikenali. ', ...
                    'Kolom yang terbaca: %s'], candidate, ...
                    strjoin(cellstr(string(T.Properties.VariableNames)), ', '));
                warning('%s CSV ini dilewati; program akan mencari workbook FKRTL.', csvFailure);
                continue;
            end

            yCandidate = yCandidate(:);
            if numel(yCandidate) ~= 23616 || ...
                    any(~isfinite(yCandidate)) || any(yCandidate <= 0)
                csvFailure = sprintf(['CSV %s memiliki %d baris hasil seleksi; ', ...
                    'diharapkan 23616 nilai positif dan finite.'], ...
                    candidate, numel(yCandidate));
                warning('%s CSV ini dilewati; program akan mencari workbook FKRTL.', csvFailure);
                continue;
            end

            y = yCandidate;
            source = candidate;
            fprintf('Data RITL berhasil dibaca dari CSV: %s\n', source);
            return;

        catch ME
            csvFailure = sprintf('CSV %s gagal dibaca: %s', candidate, ME.message);
            warning('%s Program akan mencoba workbook FKRTL.', csvFailure);
        end
    end
end

% -------------------------------------------------------------
% 2. Fallback ke workbook asli. Cari folder kerja dan satu tingkat
%    di atasnya karena file .m biasanya berada di subfolder paket.
% -------------------------------------------------------------
for d = 1:numel(searchDirs)
    for k = 1:numel(xlsxNames)
        candidate = fullfile(searchDirs{d}, xlsxNames{k});
        if ~isfile(candidate)
            continue;
        end

        try
            T = readtable(candidate, 'Sheet', 'Sheet1');
            vn = lower(strtrim(string(T.Properties.VariableNames)));
            vn = regexprep(vn, '[^a-z0-9]+', '_');
            vn = regexprep(vn, '_+', '_');
            vn = regexprep(vn, '^_+|_+$', '');

            idxService = find(vn == "fkl10", 1);
            idxFkl48 = find(vn == "fkl48", 1);
            if isempty(idxService) || isempty(idxFkl48)
                error('Workbook tidak memiliki kolom FKL10 dan FKL48 pada Sheet1.');
            end

            service = upper(strtrim(string(T{:,idxService})));
            mask = service == "RITL";
            rupiah = local_to_numeric(T{mask,idxFkl48});
            yCandidate = rupiah(:) / 1e6;

            if numel(yCandidate) ~= 23616 || ...
                    any(~isfinite(yCandidate)) || any(yCandidate <= 0)
                error(['Hasil seleksi RITL berjumlah %d. Diharapkan tepat ', ...
                    '23616 nilai pembayaran positif dan finite.'], numel(yCandidate));
            end

            y = yCandidate;
            source = candidate;
            fprintf('Data RITL berhasil dibaca dari workbook FKRTL: %s\n', source);
            fprintf('Filter FKL10 = RITL; FKL48 dikonversi ke juta rupiah.\n');
            return;

        catch ME
            warning('Workbook %s tidak dapat digunakan: %s', candidate, ME.message);
        end
    end
end

% -------------------------------------------------------------
% 3. Jika tidak ditemukan otomatis, minta pengguna memilih file.
% -------------------------------------------------------------
[f,p] = uigetfile({'*.xlsx;*.xls;*.csv','Data RITL (Excel/CSV)'}, ...
    'Pilih TB2024_fkrtl.xlsx atau CSV RITL yang memiliki kolom klaim_juta_rupiah');
if isequal(f,0)
    error(['Data RITL tidak ditemukan. Letakkan TB2024_fkrtl.xlsx di ', ...
        'MATLAB Drive atau pilih file melalui dialog. ', csvFailure]);
end
fileFound = fullfile(p,f);
[~,~,ext] = fileparts(fileFound);

if strcmpi(ext,'.csv')
    T = readtable(fileFound);
    vn = lower(strtrim(string(T.Properties.VariableNames)));
    vn = regexprep(vn, '[^a-z0-9]+', '_');
    vn = regexprep(vn, '_+', '_');
    vn = regexprep(vn, '^_+|_+$', '');

    idxMillion = find(vn == "klaim_juta_rupiah", 1);
    idxRupiah = find(vn == "klaim_rupiah", 1);
    idxService = find(vn == "fkl10", 1);
    idxFkl48 = find(vn == "fkl48", 1);

    if ~isempty(idxMillion)
        y = local_to_numeric(T{:,idxMillion});
    elseif ~isempty(idxRupiah)
        y = local_to_numeric(T{:,idxRupiah})/1e6;
    elseif ~isempty(idxService) && ~isempty(idxFkl48)
        service = upper(strtrim(string(T{:,idxService})));
        mask = service == "RITL";
        y = local_to_numeric(T{mask,idxFkl48})/1e6;
    else
        error(['CSV pilihan tidak memiliki kolom klaim_juta_rupiah, ', ...
            'klaim_rupiah, atau pasangan FKL10 dan FKL48. Kolom terbaca: %s'], ...
            strjoin(cellstr(string(T.Properties.VariableNames)), ', '));
    end
else
    T = readtable(fileFound, 'Sheet', 'Sheet1');
    vn = lower(strtrim(string(T.Properties.VariableNames)));
    vn = regexprep(vn, '[^a-z0-9]+', '_');
    vn = regexprep(vn, '_+', '_');
    vn = regexprep(vn, '^_+|_+$', '');
    idxService = find(vn == "fkl10", 1);
    idxFkl48 = find(vn == "fkl48", 1);
    if isempty(idxService) || isempty(idxFkl48)
        error('Workbook pilihan harus memiliki kolom FKL10 dan FKL48 pada Sheet1.');
    end
    service = upper(strtrim(string(T{:,idxService})));
    mask = service == "RITL";
    y = local_to_numeric(T{mask,idxFkl48})/1e6;
end

source = fileFound;
y = y(:);
if numel(y) ~= 23616 || any(~isfinite(y)) || any(y <= 0)
    error(['File pilihan menghasilkan %d observasi. Diperlukan tepat ', ...
        '23616 nilai RITL yang positif dan finite.'], numel(y));
end
fprintf('Data RITL berhasil dibaca dari: %s\n', source);
end

% =====================================================================
% LOCAL FUNCTION: konversi kolom numerik
% =====================================================================
function x = local_to_numeric(v)
if isnumeric(v)
    x = double(v);
else
    s = strtrim(string(v));
    s = replace(s, ",", ".");
    x = str2double(s);
end
x = double(x(:));
end


% =====================================================================
% LOCAL FUNCTION: inverse transform q-Weibull
% =====================================================================
function y = local_qweibull_random(n, theta)
q = theta(1);
beta = theta(2);
eta = theta(3);

if ~(q < 2 && beta > 0 && eta > 0)
    error('Parameter pembangkit q-Weibull tidak valid.');
end

u = rand(n,1);
u = min(max(u, eps), 1-eps);

if abs(q-1) < 1e-10
    z = -log1p(-u);
else
    % Invers CDF:
    % z = [1-(1-u)^((1-q)/(2-q))]/(1-q)
    % expm1 digunakan agar stabil ketika q mendekati 1.
    z = -expm1(((1-q)/(2-q)).*log1p(-u))./(1-q);
end

if any(~isfinite(z)) || any(z <= 0)
    error('Inverse transform menghasilkan nilai tidak valid.');
end

y = eta .* z.^(1/beta);

if any(~isfinite(y)) || any(y <= 0)
    error('Sampel buatan mengandung nilai tidak finite atau tidak positif.');
end
end


% =====================================================================
% LOCAL FUNCTION: kuantil interpolasi tipe 7
% =====================================================================
function qv = local_quantile(x, probs)
x = sort(double(x(:)));
n = numel(x);
qv = nan(size(probs));

for k = 1:numel(probs)
    p = probs(k);
    h = 1 + (n-1)*p;
    lo = floor(h);
    hi = ceil(h);
    if lo == hi
        qv(k) = x(lo);
    else
        qv(k) = x(lo) + (h-lo)*(x(hi)-x(lo));
    end
end
end


% =====================================================================
% LOCAL FUNCTION: VaR, TCE, TV, TSD, TVP, TSDP
% =====================================================================
function R = local_risk_measures(theta, p, a, b)
q = theta(1);
beta = theta(2);
eta = theta(3);

R = struct('VaR',NaN,'TCE',NaN,'TV',NaN,'TSD',NaN, ...
           'TVP',NaN,'TSDP',NaN,'Status','OK');

v = local_qw_var(p,q,beta,eta);
R.VaR = v;

q1star = (2*beta+1)/(beta+1);
q2star = (2*beta+2)/(beta+2);

moment1Exists = (q <= 1) || (q < q1star);
moment2Exists = (q <= 1) || (q < q2star);

if ~moment1Exists
    R.TCE = Inf;
    R.TV = Inf;
    R.TSD = Inf;
    R.TVP = Inf;
    R.TSDP = Inf;
    R.Status = 'MOMEN_PERTAMA_DIVERGEN';
    return;
end

M1 = local_qw_upper_partial_moment(1,v,q,beta,eta);
R.TCE = M1/(1-p);

if ~moment2Exists
    R.TV = Inf;
    R.TSD = Inf;
    R.TVP = Inf;
    R.TSDP = Inf;
    R.Status = 'MOMEN_KEDUA_DIVERGEN';
    return;
end

M2 = local_qw_upper_partial_moment(2,v,q,beta,eta);
tv = M2/(1-p) - R.TCE^2;

tol = 1e-10*max(1,abs(M2/(1-p)));
if tv < 0 && abs(tv) <= tol
    tv = 0;
elseif tv < 0
    error('Tail variance negatif di luar toleransi numerik.');
end

R.TV = tv;
R.TSD = sqrt(tv);
R.TVP = R.TCE + a*R.TV;
R.TSDP = R.TCE + b*R.TSD;
end


% =====================================================================
% LOCAL FUNCTION: inverse CDF / VaR q-Weibull
% =====================================================================
function v = local_qw_var(p,q,beta,eta)
if ~(isscalar(p) && p >= 0 && p < 1)
    error('p harus berada pada [0,1).');
end

if abs(q-1) < 1e-10
    z = -log1p(-p);
else
    z = -expm1(((1-q)/(2-q))*log1p(-p))/(1-q);
end
z = max(z,0);
v = eta*z^(1/beta);
end


% =====================================================================
% LOCAL FUNCTION: closed-form upper partial moment
% =====================================================================
function M = local_qw_upper_partial_moment(r,v,q,beta,eta)
if ~ismember(r,[0 1 2])
    error('Orde momen harus 0, 1, atau 2.');
end

if q >= 2 || beta <= 0 || eta <= 0 || v < 0
    error('Input momen parsial tidak valid.');
end

a = r/beta;

if q > 1
    k = (2-q)/(q-1);
    if k <= a
        M = Inf;
        return;
    end

    if v == 0
        z = 1;
    else
        logU = log(q-1) + beta*(log(v)-log(eta));
        logDen = max(logU,0) + log1p(exp(-abs(logU)));
        z = exp(-logDen);
    end

    I = betainc(z,k-a,a+1);
    if I == 0
        M = 0;
    else
        logM = r*log(eta) - a*log(q-1) + log(k) + ...
            betaln(k-a,a+1) + log(I);
        M = local_exp_log(logM);
    end

elseif abs(q-1) < 1e-10
    s = 1+r/beta;
    if v == 0
        z = 0;
    else
        logz = beta*(log(v)-log(eta));
        if logz > log(realmax)
            z = Inf;
        else
            z = exp(logz);
        end
    end

    I = gammainc(z,s,'upper');
    if I == 0
        M = 0;
    else
        logM = r*log(eta) + gammaln(s) + log(I);
        M = local_exp_log(logM);
    end

else
    c = (2-q)/(1-q);
    if v == 0
        w = 1;
    else
        logU = log(1-q) + beta*(log(v)-log(eta));
        if logU >= 0
            M = 0;
            return;
        end
        w = -expm1(logU);
    end

    I = betainc(w,c,a+1);
    if I == 0
        M = 0;
    else
        logM = r*log(eta) - a*log(1-q) + log(c) + ...
            betaln(a+1,c) + log(I);
        M = local_exp_log(logM);
    end
end
end


% =====================================================================
% LOCAL FUNCTION: aman dari overflow/underflow
% =====================================================================
function x = local_exp_log(logx)
if logx > log(realmax)
    x = Inf;
elseif logx < log(realmin)
    x = 0;
else
    x = exp(logx);
end
end


% =====================================================================
% LOCAL FUNCTION: percentile tanpa Statistics Toolbox
% =====================================================================
function v = local_percentile(x,p)
x = sort(double(x(:)));
x = x(isfinite(x));
if isempty(x)
    v = NaN;
    return;
end
n = numel(x);
h = 1+(n-1)*p/100;
lo = floor(h);
hi = ceil(h);
if lo == hi
    v = x(lo);
else
    v = x(lo)+(h-lo)*(x(hi)-x(lo));
end
end


% =====================================================================
% LOCAL FUNCTION: ringkasan parameter bootstrap
% =====================================================================
function S = local_parameter_summary(R,valid,theta0)
names = ["q";"beta";"eta_juta"];
original = theta0(:);
meanV = nan(3,1); medianV = nan(3,1); bias = nan(3,1);
se = nan(3,1); ci90L = nan(3,1); ci90U = nan(3,1);
ci95L = nan(3,1); ci95U = nan(3,1); nV = zeros(3,1);

fields = {'q','beta','eta_juta'};
for k = 1:3
    allValues = R.(fields{k});
    x = allValues(valid);
    x = x(isfinite(x));
    nV(k) = numel(x);
    if isempty(x), continue; end
    meanV(k) = mean(x);
    medianV(k) = median(x);
    bias(k) = meanV(k)-original(k);
    if numel(x) > 1, se(k) = std(x,0); end
    ci90L(k) = local_percentile(x,5);
    ci90U(k) = local_percentile(x,95);
    ci95L(k) = local_percentile(x,2.5);
    ci95U(k) = local_percentile(x,97.5);
end

S = table(names,original,meanV,medianV,bias,se,ci90L,ci90U, ...
    ci95L,ci95U,nV, ...
    'VariableNames',{'Parameter','EstimasiDataAsli','MeanBootstrap', ...
    'MedianBootstrap','BiasBootstrap','SEBootstrap','CI90_Bawah', ...
    'CI90_Atas','CI95_Bawah','CI95_Atas','JumlahValid'});
end


% =====================================================================
% LOCAL FUNCTION: ringkasan risiko bootstrap
% =====================================================================
function S = local_risk_summary(R,valid,originalRisk)
names = ["VaR99";"TCE99";"TV99";"TSD99";"TVP99";"TSDP99"];
orig = [originalRisk.VaR;originalRisk.TCE;originalRisk.TV; ...
        originalRisk.TSD;originalRisk.TVP;originalRisk.TSDP];

fields = {'VaR99','TCE99','TV99','TSD99','TVP99','TSDP99'};
meanV = nan(6,1); medianV = nan(6,1); se = nan(6,1);
ci95L = nan(6,1); ci95U = nan(6,1); nFinite = zeros(6,1);
nNonFinite = zeros(6,1);

for k = 1:6
    allValues = R.(fields{k});
    x = allValues(valid);
    nNonFinite(k) = sum(~isfinite(x));
    x = x(isfinite(x));
    nFinite(k) = numel(x);
    if isempty(x), continue; end
    meanV(k) = mean(x);
    medianV(k) = median(x);
    if numel(x)>1, se(k)=std(x,0); end
    ci95L(k)=local_percentile(x,2.5);
    ci95U(k)=local_percentile(x,97.5);
end

S = table(names,orig,meanV,medianV,se,ci95L,ci95U,nFinite,nNonFinite, ...
    'VariableNames',{'Ukuran','NilaiDataAsli','MeanBootstrap', ...
    'MedianBootstrap','SEBootstrap','CI95_Bawah','CI95_Atas', ...
    'JumlahFinite','JumlahTidakFinite'});
end


% =====================================================================
% LOCAL FUNCTION: membuat grafik hasil bootstrap
% =====================================================================
function local_make_figures(R,valid,theta0,paramSummary,riskOriginal, ...
    yOriginal,firstSample,outDir)

if sum(valid) < 2
    warning('Grafik bootstrap tidak dibuat karena replikasi valid kurang dari 2.');
    return;
end

% Gambar 1: distribusi bootstrap q, beta, eta.
fig = figure('Color','w','Position',[80 80 1400 430]);
fields = {'q','beta','eta_juta'};
titles = {'Bootstrap q','Bootstrap beta','Bootstrap eta (juta rupiah)'};
for k = 1:3
    subplot(1,3,k);
    allValues = R.(fields{k});
    x = allValues(valid);
    histogram(x,'FaceColor',[0.35 0.55 0.72],'EdgeColor','w');
    hold on;
    xline(theta0(k),'r-','LineWidth',1.8);
    xline(paramSummary.CI95_Bawah(k),'k--','LineWidth',1.2);
    xline(paramSummary.CI95_Atas(k),'k--','LineWidth',1.2);
    title(titles{k});
    xlabel(fields{k});
    ylabel('Frekuensi');
    grid on;
    legend('Bootstrap','Estimasi data asli','Batas CI 95%','Location','best');
end
print(fig,fullfile(outDir,'01_distribusi_bootstrap_parameter.png'),'-dpng','-r300');
close(fig);

% Gambar 2: q bootstrap dibandingkan dengan batas momen kedua tiap replikasi.
fig = figure('Color','w','Position',[100 100 760 580]);
qv = R.q(valid);
q2v = R.q2star(valid);
scatter(qv,q2v,35,double(R.Momen2Hingga(valid)),'filled');
hold on;
lo = min([qv;q2v]); hi = max([qv;q2v]);
plot([lo hi],[lo hi],'k--','LineWidth',1.4);
xlabel('Estimasi q bootstrap');
ylabel('Batas momen kedua q_2^* bootstrap');
title('Pemeriksaan keberhinggaan momen kedua pada replikasi bootstrap');
cb = colorbar;
cb.Label.String = 'Status momen kedua (1 = hingga)';
grid on;
print(fig,fullfile(outDir,'02_q_dan_batas_momen_kedua.png'),'-dpng','-r300');
close(fig);

% Gambar 3: distribusi TVP/TSDP bootstrap pada p=0.99.
fig = figure('Color','w','Position',[100 100 1100 430]);
subplot(1,2,1);
v = R.TVP99(valid);
v = v(isfinite(v));
if ~isempty(v)
    histogram(v,'FaceColor',[0.30 0.58 0.45],'EdgeColor','w');
    hold on; xline(riskOriginal.TVP,'r-','LineWidth',1.8);
end
title('Bootstrap TVP pada p=0,99');
xlabel('TVP (juta rupiah)'); ylabel('Frekuensi'); grid on;

subplot(1,2,2);
v = R.TSDP99(valid);
v = v(isfinite(v));
if ~isempty(v)
    histogram(v,'FaceColor',[0.75 0.55 0.28],'EdgeColor','w');
    hold on; xline(riskOriginal.TSDP,'r-','LineWidth',1.8);
end
title('Bootstrap TSDP pada p=0,99');
xlabel('TSDP (juta rupiah)'); ylabel('Frekuensi'); grid on;
print(fig,fullfile(outDir,'03_distribusi_bootstrap_premi_p99.png'),'-dpng','-r300');
close(fig);

% Gambar 4: data asli vs sampel buatan pertama pada fungsi survival empiris.
if ~isempty(firstSample)
    xo = sort(yOriginal(:));
    xb = sort(firstSample(:));
    so = (numel(xo)-(1:numel(xo))')/numel(xo);
    sb = (numel(xb)-(1:numel(xb))')/numel(xb);
    mo = so>0; mb = sb>0;

    fig = figure('Color','w','Position',[100 100 850 600]);
    loglog(xo(mo),so(mo),'LineWidth',1.7);
    hold on;
    loglog(xb(mb),sb(mb),'LineWidth',1.7);
    xlabel('Pembayaran (juta rupiah; skala log)');
    ylabel('Survival empiris P(Y>y; skala log)');
    title('Data RITL asli dan satu sampel parametrik bootstrap');
    legend('Data asli','Sampel buatan replikasi 1','Location','southwest');
    grid on;
    print(fig,fullfile(outDir,'04_survival_data_asli_vs_bootstrap_001.png'),'-dpng','-r300');
    close(fig);
end
end


% =====================================================================
% LOCAL FUNCTION: laporan teks
% =====================================================================
function local_write_report(outDir,B,n,theta0,q1star0,q2star0, ...
    R,valid,paramSummary,riskSummary,sourceData,opts)

file = fullfile(outDir,'README_HASIL_BOOTSTRAP.txt');
fid = fopen(file,'w');
if fid < 0
    warning('Tidak dapat menulis README hasil bootstrap.');
    return;
end
cleanup = onCleanup(@() fclose(fid));

fprintf(fid,'PARAMETRIC BOOTSTRAP AHABC q-WEIBULL - DATA RITL\n');
fprintf(fid,'================================================\n\n');
fprintf(fid,'Sumber data: %s\n',sourceData);
fprintf(fid,'Jumlah observasi setiap sampel: %d\n',n);
fprintf(fid,'Jumlah bootstrap direncanakan: %d\n',B);
fprintf(fid,'Parameter pembangkit tetap: q=%.12f, beta=%.12f, eta=%.12f juta\n',theta0);
fprintf(fid,'q1* data asli = %.12f\n',q1star0);
fprintf(fid,'q2* data asli = %.12f\n\n',q2star0);

fprintf(fid,'PROSEDUR\n');
fprintf(fid,'1. Sampel bootstrap dibangkitkan secara independen dari q-Weibull(theta0).\n');
fprintf(fid,'2. Ukuran setiap sampel sama dengan data asli, yaitu n=%d.\n',n);
fprintf(fid,'3. Setiap sampel diestimasi ulang menggunakan AHABC-MLE.\n');
fprintf(fid,'4. Semua sampel menggunakan theta0 pembangkit yang sama; bukan rantai parameter.\n');
fprintf(fid,'5. Seed data dan seed AHABC dicatat terpisah untuk reproduksibilitas.\n');
fprintf(fid,'6. Loading a10 dan b10 ditahan tetap pada perhitungan interval premi.\n\n');

fprintf(fid,'PENGATURAN AHABC\n');
fprintf(fid,'FoodNumber=%d | limit=%d | maxFE=%d | maxCycle=%d\n', ...
    opts.FoodNumber,opts.limit,opts.maxFE,opts.maxCycle);
fprintf(fid,'maxBestTrial=%d | bestTol=%.3g\n\n',opts.maxBestTrial,opts.bestTol);

fprintf(fid,'HASIL STATUS\n');
fprintf(fid,'Replikasi valid: %d/%d\n',sum(valid),B);
fprintf(fid,'Replikasi ERROR: %d\n',B-sum(valid));
fprintf(fid,'Replikasi valid yang berhenti maxFE: %d\n',sum(R.Status(valid)=="maxFE"));
fprintf(fid,'Replikasi valid dengan momen kedua hingga: %d\n',sum(R.Momen2Hingga(valid)));
fprintf(fid,'Replikasi valid dengan momen kedua tidak hingga: %d\n\n',sum(~R.Momen2Hingga(valid)));

fprintf(fid,'RINGKASAN PARAMETER (CI percentile 95%%)\n');
for k=1:height(paramSummary)
    fprintf(fid,'%s: estimate asli=%.12g | mean boot=%.12g | SE=%.12g | CI95=[%.12g, %.12g]\n', ...
        char(paramSummary.Parameter(k)),paramSummary.EstimasiDataAsli(k), ...
        paramSummary.MeanBootstrap(k),paramSummary.SEBootstrap(k), ...
        paramSummary.CI95_Bawah(k),paramSummary.CI95_Atas(k));
end

fprintf(fid,'\nRINGKASAN RISIKO/PREMI PADA p=0.99\n');
for k=1:height(riskSummary)
    fprintf(fid,'%s: original=%.12g | mean boot=%.12g | SE=%.12g | CI95 finite=[%.12g, %.12g] | finite=%d | nonfinite=%d\n', ...
        char(riskSummary.Ukuran(k)),riskSummary.NilaiDataAsli(k), ...
        riskSummary.MeanBootstrap(k),riskSummary.SEBootstrap(k), ...
        riskSummary.CI95_Bawah(k),riskSummary.CI95_Atas(k), ...
        riskSummary.JumlahFinite(k),riskSummary.JumlahTidakFinite(k));
end

fprintf(fid,'\nBATAS INTERPRETASI\n');
fprintf(fid,'1. B=100 adalah tahap awal/pilot. Percentile CI ekor masih kasar; paper Xu et al. menggunakan B=999.\n');
fprintf(fid,'2. CI ini bersifat parametric dan kondisional pada model q-Weibull serta asumsi observasi independen.\n');
fprintf(fid,'3. Nilai TVP/TSDP bootstrap dikondisikan pada koefisien loading a10 dan b10 yang tetap.\n');
fprintf(fid,'4. Status maxFE berarti batas evaluasi tercapai, bukan bukti konvergensi formal.\n');
fprintf(fid,'5. Jika ada replikasi q>=q2*, TV dan TSD tidak berhingga; jangan membuat CI premi finite seolah-olah semua replikasi finite.\n');
fprintf(fid,'6. Hasil bootstrap tidak menggantikan eksperimen 400 seed. Keduanya menjawab sumber variasi yang berbeda.\n');
end
