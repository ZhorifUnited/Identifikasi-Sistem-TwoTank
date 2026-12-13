%% EAS Identifikasi Sistem, Semester Ganjil 2026/2027
%  Identifikasi linear dan nonlinear pada data twotankdata (System Identification Toolbox)
%  Ghozi Zhorif Althof, NRP 6009252002, Magister Teknik Fisika ITS

clear; clc; close all;
rng(0);                                            
set(0, 'DefaultAxesFontSize', 11, 'DefaultLineLineWidth', 1.1);
folder = fileparts(mfilename('fullpath')); if isempty(folder), folder = pwd; end
outdir = fullfile(folder, 'hasil'); if ~exist(outdir, 'dir'), mkdir(outdir); end
if exist(fullfile(outdir, 'log_run.txt'), 'file'), delete(fullfile(outdir, 'log_run.txt')); end
diary(fullfile(outdir, 'log_run.txt')); diary on
fprintf('Dijalankan: %s\nMATLAB %s\n', datestr(now), version);
vi = ver('ident');
if isempty(vi) || ~license('test', 'Identification_Toolbox')
    error(['System Identification Toolbox belum terpasang atau tidak berlisensi. ' ...
           'Pasang lewat Home > Add-Ons > Get Add-Ons > "System Identification Toolbox", lalu jalankan ulang.']);
end
fprintf('System Identification Toolbox %s\n', vi.Version);

%% 1. Data
% u : tegangan pompa yang mengisi tangki atas (V)
% y : level cairan di tangki bawah (m)
% 3000 sampel, waktu cuplik 0,2 s
f = cari_data(folder);                             
fprintf('Data dimuat dari: %s\n', f);
load(f, 'u', 'y');                                 
Ts = 0.2;
z  = iddata(y, u, Ts, 'Name', 'Sistem dua tangki', 'InputName', 'u', 'InputUnit', 'V', ...
            'OutputName', 'y', 'OutputUnit', 'm');
ze = z(1:1000);       
zv = z(1001:2000);    
zt = z(2001:3000);    
N  = size(ze, 1);
seg = {'Estimasi', ze; 'Validasi', zv; 'Uji', zt};
fprintf('\nStatistik data per segmen\n');
for k = 1:3
    d = seg{k, 2};
    fprintf('%-9s u: %.3f s.d. %.3f V (rata2 %.3f) | y: %.4f s.d. %.4f m (rata2 %.4f)\n', seg{k, 1}, ...
        min(d.u), max(d.u), mean(d.u), min(d.y), max(d.y), mean(d.y));
end
writematrix([(0:numel(u) - 1)' * Ts, u, y], fullfile(outdir, 'data_twotank.csv'));   

fig = figure('Position', [100 100 1000 520]);
t = (0:numel(u) - 1)' * Ts;
subplot(2, 1, 1); plot(t, u, 'Color', [0.20 0.35 0.65]); ylabel('u (V)'); grid on; tandai_segmen(t, Ts);
title('Data twotankdata dan pembagian segmen');
subplot(2, 1, 2); plot(t, y, 'Color', [0.80 0.35 0.10]); ylabel('y (m)'); xlabel('Waktu (s)'); grid on; tandai_segmen(t, Ts);
simpan_gambar(fig, fullfile(outdir, 'G01_data.png'));


Tr  = getTrend(ze, 0);
zed = detrend(ze, Tr); zvd = detrend(zv, Tr); ztd = detrend(zt, Tr);
y0  = Tr.OutputOffset; u0 = Tr.InputOffset;
fprintf('\nOffset dari data estimasi: u0 = %.4f V, y0 = %.4f m\n', u0, y0);

optC = compareOptions('InitialCondition', 'e');      

%% 3. Model linear
% 3a. ARX: orde dipilih dengan kriteria AIC atas galat prediksi satu langkah data validasi
%     (arxstruc + selstruc(V,'aic'))
fprintf('\n=== Seleksi orde ARX ===\n');
NN = struc(1:6, 1:6, 1:5);
V  = arxstruc(zed, zvd, NN);
nn_arx = selstruc(V, 'aic');
fprintf('Orde ARX terpilih [na nb nk] = [%d %d %d]\n', nn_arx);
na = nn_arx(1); nb_arx = nn_arx(2); nk = nn_arx(3);
plot_seleksi_arx(V, NN, nn_arx, outdir);

% 3b. OE: nb 1..3, nf 1..4, nk dari ARX; dipilih dengan kriteria tipe AIC atas galat simulasi data validasi
fprintf('\n=== Seleksi orde OE ===\n');
best = struct('crit', Inf);
for nf = 1:4
    for nb = 1:3
        try
            mo = oe(zed, [nb nf nk]);
            [~, fitv] = compare(zvd, mo, Inf, optC); fitv = ambil(fitv);
            ev = zvd.y - sim_raw(mo, zvd, Tr, true, optC) + y0;   % galat simulasi pada skala terdetrend
            d  = nb + nf; crit = mean(ev.^2) * (1 + 2 * d / N);
            fprintf('OE [nb nf nk] = [%d %d %d]  FIT validasi %.2f%%  kriteria %.4e\n', nb, nf, nk, fitv, crit);
            if crit < best.crit, best = struct('crit', crit, 'nn', [nb nf nk]); end
        catch ME
            fprintf('OE [%d %d %d] gagal: %s\n', nb, nf, nk, ME.message);
        end
    end
end
nn_oe = best.nn; fprintf('Orde OE terpilih [nb nf nk] = [%d %d %d]\n', nn_oe);

% 3c. Ruang keadaan: orde 1..5, dipilih dengan kriteria yang sama
fprintf('\n=== Seleksi orde ruang keadaan ===\n');
best = struct('crit', Inf);
for nx = 1:5
    try
        ms = ssest(zed, nx, 'Ts', Ts, 'Form', 'canonical', 'DisturbanceModel', 'none', 'Feedthrough', false);
        [~, fitv] = compare(zvd, ms, Inf, optC); fitv = ambil(fitv);
        ev = zvd.y - sim_raw(ms, zvd, Tr, true, optC) + y0;
        d  = nparams(ms, 'free'); crit = mean(ev.^2) * (1 + 2 * d / N);
        fprintf('SS orde %d  FIT validasi %.2f%%  kriteria %.4e\n', nx, fitv, crit);
        if crit < best.crit, best = struct('crit', crit, 'nx', nx); end
    catch ME
        fprintf('SS orde %d gagal: %s\n', nx, ME.message);
    end
end
nx_ss = best.nx; fprintf('Orde ruang keadaan terpilih n = %d\n', nx_ss);

%% 4. Estimasi akhir semua model
if exist('idSigmoidNetwork', 'class') == 8           % nama estimator R2021b ke atas
    fSig = @() idSigmoidNetwork(8); fWav = @() idWaveletNetwork; fPWL = @() idPiecewiseLinear; fUG = @() idUnitGain;
else                                                 % nama estimator versi lama
    fSig = @() sigmoidnet('NumberOfUnits', 8); fWav = @() wavenet; fPWL = @() pwlinear; fUG = @() unitgain;
end
optP = nlarxOptions('SearchMethod', 'lm');                       % fokus prediksi satu langkah
optS = nlarxOptions('SearchMethod', 'lm', 'Focus', 'simulation'); % fokus simulasi bebas
optH = nlhwOptions('SearchMethod', 'lm');
optP = set_iter(optP, 30); optS = set_iter(optS, 30); optH = set_iter(optH, 50);
mOE0 = oe(zed, nn_oe);     % blok linear model HW diinisialisasi dari model OE terpilih

def = { ...
 'ARX',            'Linear',    sprintf('ARX [na nb nk] = [%d %d %d]', nn_arx), @() arx(zed, nn_arx); ...
 'OE',             'Linear',    sprintf('OE [nb nf nk] = [%d %d %d]', nn_oe),   @() oe(zed, nn_oe); ...
 'SS',             'Linear',    sprintf('Ruang keadaan diskret orde %d', nx_ss),        @() ssest(zed, nx_ss, 'Ts', Ts, 'Form', 'canonical', 'DisturbanceModel', 'none', 'Feedthrough', false); ...
 'NARX_Sigmoid',   'Nonlinear', sprintf('NARX [%d %d %d], sigmoid 8 unit, fokus prediksi', nn_arx), @() nlarx(ze, nn_arx, fSig(), optP); ...
 'NARX_SigmoidSim','Nonlinear', sprintf('NARX [%d %d %d], sigmoid 8 unit, fokus simulasi', nn_arx),  @() nlarx(ze, nn_arx, fSig(), optS); ...
 'NARX_Wavelet',   'Nonlinear', sprintf('NARX [%d %d %d], wavelet network', nn_arx),                  @() nlarx(ze, nn_arx, fWav(), optP); ...
 'Hammerstein',    'Nonlinear', sprintf('Hammerstein [nb nf nk] = [%d %d %d], f(u) piecewise linear', nn_oe), @() nlhw(ze, mOE0, fPWL(), fUG(), optH); ...
 'HW',             'Nonlinear', sprintf('Hammerstein-Wiener [nb nf nk] = [%d %d %d], piecewise linear', nn_oe), @() nlhw(ze, mOE0, fPWL(), fPWL(), optH)};

M = struct(); R = {};
fprintf('\n=== Estimasi dan evaluasi ===\n');
for k = 1:size(def, 1)
    nama = def{k, 1}; lin = strcmp(def{k, 2}, 'Linear');
    try
        tic; mdl = def{k, 4}(); dt = toc;
        M.(nama) = mdl;
        if lin, dE = zed; dV = zvd; dT = ztd; else, dE = ze; dV = zv; dT = zt; end
        fE  = ambil(fit_of(dE, mdl, Inf, optC));
        fV1 = ambil(fit_of(dV, mdl, 1,   optC));
        fV  = ambil(fit_of(dV, mdl, Inf, optC));
        fT  = ambil(fit_of(dT, mdl, Inf, optC));
        yT  = sim_raw(mdl, dT, Tr, lin, optC); mseT = mean((zt.y - yT).^2);
        try np = nparams(mdl, 'free'); catch, try np = nparams(mdl); catch, np = NaN; end, end   % parameter bebas
        R(end + 1, :) = {nama, def{k, 2}, def{k, 3}, np, fE, fV1, fV, fT, mseT, dt}; %#ok<SAGROW>
        fprintf('%-16s FIT est %.2f | val pred1 %.2f | val sim %.2f | uji sim %.2f | MSE uji %.3e | %d param | %.1f s\n', ...
            nama, fE, fV1, fV, fT, mseT, np, dt);
        fid = fopen(fullfile(outdir, ['model_' nama '.txt']), 'w');
        if lin, txt = evalc('present(mdl)'); else, txt = evalc('disp(mdl)'); end
        fprintf(fid, '%s\n', txt); fclose(fid);
    catch ME
        fprintf('%-16s GAGAL: %s\n', nama, ME.message);
        R(end + 1, :) = {nama, def{k, 2}, def{k, 3}, NaN, NaN, NaN, NaN, NaN, NaN, NaN}; %#ok<SAGROW>
    end
end
Tab = cell2table(R, 'VariableNames', {'Model', 'Jenis', 'Struktur', 'JumlahParameter', ...
    'FIT_Estimasi_Sim', 'FIT_Validasi_Pred1', 'FIT_Validasi_Sim', 'FIT_Uji_Sim', 'MSE_Uji', 'Waktu_s'});
writetable(Tab, fullfile(outdir, 'tabel_hasil.csv'));
disp(Tab);

%% 5. Model terbaik tiap jenis (berdasarkan FIT validasi simulasi)
isL = strcmp(Tab.Jenis, 'Linear'); isN = ~isL;
bestL = pilih_terbaik(Tab, isL); bestN = pilih_terbaik(Tab, isN);   % FIT validasi tertinggi, selisih < 1% dipilih yang parameternya paling sedikit
fprintf('\nModel linear terbaik: %s | model nonlinear terbaik: %s\n', bestL, bestN);
mL = M.(bestL); mN = M.(bestN);
try
    pL = pole(mL); tauL = -Ts ./ log(abs(pL));
    fprintf('Kutub %s: %s | konstanta waktu (s): %s\n', bestL, mat2str(pL.', 4), mat2str(tauL.', 3));
catch ME
    fprintf('Kutub model linear tidak dihitung: %s\n', ME.message);
end

% 5a. Perbandingan respons pada data validasi dan uji
for s = 1:2
    if s == 1, dR = zv; dD = zvd; lab = 'validasi'; f = 'G03_banding_validasi.png';
    else,      dR = zt; dD = ztd; lab = 'uji';      f = 'G04_banding_uji.png'; end
    yL = sim_raw(mL, dD, Tr, true, optC); yN = sim_raw(mN, dR, Tr, false, optC);
    tt = dR.SamplingInstants;
    fig = figure('Position', [100 100 1000 420]);
    plot(tt, dR.y, 'k', tt, yL, '--', tt, yN, '-'); grid on;
    xlabel('Waktu (s)'); ylabel('y (m)');
    legend('Data', sprintf('%s (FIT %.1f%%)', bestL, fitpct(dR.y, yL)), ...
           sprintf('%s (FIT %.1f%%)', strrep(bestN, '_', ' '), fitpct(dR.y, yN)), 'Location', 'northoutside', 'Orientation', 'horizontal');
    title(sprintf('Simulasi bebas pada data %s', lab));
    simpan_gambar(fig, fullfile(outdir, f));
end

% 5b. Diagram batang FIT semua model
fig = figure('Position', [100 100 1000 420]);
bar(categorical(strrep(Tab.Model, '_', ' '), strrep(Tab.Model, '_', ' ')), [Tab.FIT_Validasi_Sim Tab.FIT_Uji_Sim]);
ylabel('FIT simulasi (%)'); legend('Validasi', 'Uji', 'Location', 'northoutside', 'Orientation', 'horizontal'); grid on;
ylim([max(0, min([Tab.FIT_Validasi_Sim; Tab.FIT_Uji_Sim]) - 10) 100]);
simpan_gambar(fig, fullfile(outdir, 'G05_fit_semua_model.png'));

% 5c. Analisis residual (prediksi satu langkah) pada data validasi
daftar = unique({'ARX', bestL}, 'stable'); nr = numel(daftar) + 1;
fig = figure('Position', [100 100 1000 300 * nr]);
for i = 1:numel(daftar), uji_residual(zvd, M.(daftar{i}), i, nr, daftar{i}); end
uji_residual(zv, mN, nr, nr, strrep(bestN, '_', ' '));
simpan_gambar(fig, fullfile(outdir, 'G06_residual.png'));

% 5d. Kurva keadaan tunak: level tunak sebagai fungsi tegangan pompa
ug = linspace(min(u), max(u), 21)'; L = 2000;               % 400 s, cukup untuk mencapai tunak
ysL = sim(mL, iddata([], ones(5000, 1), Ts)); if isa(ysL, 'iddata'), ysL = ysL.y; end, KL = ysL(end);   % gain tunak model linear
yssL = y0 + KL * (ug - u0);
yssN = nan(size(ug));
for k = 1:numel(ug)
    try ys = sim(mN, iddata([], ug(k) * ones(L, 1), Ts)); if isa(ys, 'iddata'), ys = ys.y; end, yssN(k) = mean(ys(end - 50:end)); end %#ok<TRYNC>
end
[uP, yP] = plateau_data(z, 200);                 % level tunak terukur pada setiap anak tangga >= 40 s
cD = sum(yP .* uP.^2) / sum(uP.^4); cN = sum(yssN .* ug.^2, 'omitnan') / sum(ug.^4 .* ~isnan(yssN));
ok = ~isnan(yssN);
R2D = 1 - sum((yP - cD * uP.^2).^2) / sum((yP - mean(yP)).^2);
R2N = 1 - sum((yssN(ok) - cN * ug(ok).^2).^2) / sum((yssN(ok) - mean(yssN(ok))).^2);
fprintf('Hukum kuadrat y = c u^2: c dari data %.5f m/V^2 (R^2 = %.4f), c dari model nonlinear %.5f m/V^2 (R^2 = %.4f)\n', cD, R2D, cN, R2N);
fig = figure('Position', [100 100 700 450]);
plot(ug, yssL, '--', ug, yssN, '-o', uP, yP, 'ks', 'MarkerSize', 5); grid on;
xlabel('u tetap (V)'); ylabel('y tunak (m)');
legend(sprintf('%s (gain tetap %.4f m/V)', bestL, KL), strrep(bestN, '_', ' '), 'Tunak terukur dari data', 'Location', 'northwest');
title('Kurva keadaan tunak: linear vs nonlinear');
simpan_gambar(fig, fullfile(outdir, 'G07_kurva_tunak.png'));
writematrix([ug yssL yssN], fullfile(outdir, 'kurva_tunak.csv'));
writematrix([uP yP], fullfile(outdir, 'tunak_data.csv'));
gl = gradient(yssN, ug);
fprintf('Gain lokal model nonlinear: %.4f m/V (u rendah) sampai %.4f m/V (u tinggi); gain linear %.4f m/V\n', ...
    gl(2), gl(end - 1), KL);

% 5e. Nonlinearitas statik model Hammerstein dan Hammerstein-Wiener
ui = linspace(min(u), max(u), 200)';
fig = figure('Position', [100 100 1200 380]); p = 0;
for nm = {'Hammerstein', 'HW'}
    if ~isfield(M, nm{1}), continue, end
    try
        mh = M.(nm{1}); p = p + 1;
        subplot(1, 3, p); plot(ui, evaluate(mh.InputNonlinearity, ui)); grid on;
        xlabel('u (V)'); ylabel('v'); title(sprintf('%s: f(u)', nm{1}));
        if strcmp(nm{1}, 'HW')
            w = sim(mh.LinearModel, iddata([], evaluate(mh.InputNonlinearity, ze.u), Ts)); if isa(w, 'iddata'), w = w.y; end
            xg = linspace(min(w), max(w), 200)'; p = p + 1;
            subplot(1, 3, p); plot(xg, evaluate(mh.OutputNonlinearity, xg)); grid on;
            xlabel('w'); ylabel('y (m)'); title('HW: h(w)');
        end
    catch ME
        fprintf('Plot nonlinearitas %s dilewati: %s\n', nm{1}, ME.message);
    end
end
simpan_gambar(fig, fullfile(outdir, 'G08_nonlinearitas_HW.png'));

% 5f. Respons frekuensi dan respons tangga model linear terbaik
try
    fig = figure('Position', [100 100 1000 400]);
    subplot(1, 2, 1); step(mL, 100); grid on; title(sprintf('Respons tangga %s', bestL));
    subplot(1, 2, 2); bode(mL); grid on; title(sprintf('Bode %s', bestL));
    simpan_gambar(fig, fullfile(outdir, 'G09_linear_step_bode.png'));
catch ME
    fprintf('Plot step/bode dilewati: %s\n', ME.message);
end

save(fullfile(outdir, 'model_eas.mat'), 'M', 'Tab', 'Tr', 'nn_arx', 'nn_oe', 'nx_ss', 'bestL', 'bestN');
fprintf('\nSelesai. Hasil tersimpan di %s\n', outdir);
diary off

%% ===================== fungsi lokal =====================
function nama = pilih_terbaik(Tab, idx)
% FIT validasi simulasi tertinggi; bila selisihnya < 1 poin persen, pilih yang parameternya paling sedikit.
    f = Tab.FIT_Validasi_Sim; f(~idx) = -Inf;
    kand = find(f >= max(f) - 1);
    [~, j] = min(Tab.JumlahParameter(kand));
    nama = Tab.Model{kand(j)};
end

function [uP, yP] = plateau_data(z, nmin)
% Level tunak terukur: rata-rata 10 s terakhir pada setiap anak tangga masukan yang panjangnya >= nmin sampel.
    u = z.u; y = z.y; ch = [1; find(diff(u) ~= 0) + 1; numel(u) + 1];
    uP = []; yP = [];
    for i = 1:numel(ch) - 1
        a = ch(i); b = ch(i + 1) - 1;
        if b - a + 1 >= nmin, uP(end + 1, 1) = u(a); yP(end + 1, 1) = mean(y(b - 49:b)); end %#ok<AGROW>
    end
end

function f = cari_data(folder)
% Mencari twotankdata.mat: path MATLAB, folder skrip, lalu folder contoh toolbox.
    f = which('twotankdata.mat');
    if ~isempty(f), return, end
    if exist(fullfile(folder, 'twotankdata.mat'), 'file'), f = fullfile(folder, 'twotankdata.mat'); return, end
    akar = {fullfile(matlabroot, 'toolbox', 'ident'), fullfile(matlabroot, 'examples', 'ident'), fullfile(matlabroot, 'examples')};
    for i = 1:numel(akar)
        if exist(akar{i}, 'dir')
            d = dir(fullfile(akar{i}, '**', 'twotankdata.mat'));
            if ~isempty(d), f = fullfile(d(1).folder, d(1).name); return, end
        end
    end
    error(['twotankdata.mat tidak ditemukan. Salin berkas itu ke folder skrip ini, ' ...
           'atau periksa dengan perintah: which twotankdata.mat']);
end

function v = ambil(f)
    if iscell(f), f = f{1}; end
    v = f(1);
end

function f = fit_of(data, mdl, k, opt)
    [~, f] = compare(data, mdl, k, opt);
end

function y = sim_raw(mdl, data, Tr, lin, opt)
% Keluaran simulasi bebas pada skala asli (m). Model linear memakai data terdetrend.
    yh = compare(data, mdl, Inf, opt);
    if iscell(yh), yh = yh{1}; end
    y = yh.y;
    if lin, y = y + Tr.OutputOffset; end
end

function f = fitpct(y, yh)
    f = 100 * (1 - norm(y - yh) / norm(y - mean(y)));
end

function o = set_iter(o, n)
    try
        o.SearchOptions.MaxIterations = n;
    catch
        try, o.SearchOption.MaxIter = n; catch, end %#ok<CTCH>
    end
end

function tandai_segmen(t, Ts)
    yl = ylim; hold on;
    for b = [1000 2000] * Ts, plot([b b], yl, 'k:'); end
    text(100, yl(2), 'Estimasi', 'VerticalAlignment', 'top');
    text(300, yl(2), 'Validasi', 'VerticalAlignment', 'top');
    text(500, yl(2), 'Uji', 'VerticalAlignment', 'top');
    hold off; xlim([t(1) t(end)]);
end

function plot_seleksi_arx(V, NN, nn_best, outdir)
% V(1,1:end-1) berisi loss validasi; NN berisi orde [na nb nk] tiap kandidat.
    loss = V(1, 1:end - 1)'; NN = V(2:end, 1:end - 1)'; np = sum(NN(:, 1:2), 2);
    u = unique(np); lmin = arrayfun(@(p) min(loss(np == p)), u);
    fig = figure('Position', [100 100 700 420]);
    semilogy(u, lmin, '-o'); hold on;
    ib = find(ismember(NN, nn_best, 'rows'), 1);
    if ~isempty(ib), semilogy(np(ib), loss(ib), 'rp', 'MarkerSize', 14, 'MarkerFaceColor', 'r'); end
    grid on; xlabel('Jumlah parameter (na + nb)'); ylabel('Loss prediksi pada data validasi');
    title(sprintf('Seleksi orde ARX, terpilih [%d %d %d] (AIC)', nn_best));
    simpan_gambar(fig, fullfile(outdir, 'G02_seleksi_orde_arx.png'));
    writematrix([NN loss], fullfile(outdir, 'seleksi_arx.csv'));
end

function uji_residual(data, mdl, baris, nr, nama)
% Autokorelasi residual dan korelasi silang residual-masukan, batas 99% = 2,58/sqrt(N).
    E = resid(data, mdl); e = E.y; e = e - mean(e); uu = data.u - mean(data.u);
    n = numel(e); lag = 25; c = 2.58 / sqrt(n);
    re = zeros(lag + 1, 1); for k = 0:lag, re(k + 1) = sum(e(1:n - k) .* e(1 + k:n)); end, re = re / re(1);
    lg = -lag:lag; reu = zeros(size(lg));
    for i = 1:numel(lg)
        k = lg(i);
        if k >= 0, reu(i) = sum(e(1 + k:n) .* uu(1:n - k)); else, reu(i) = sum(e(1:n + k) .* uu(1 - k:n)); end
    end
    reu = reu / sqrt(sum(e.^2) * sum(uu.^2));
    out1 = sum(abs(re(2:end)) > c); out2 = sum(abs(reu) > c);
    subplot(nr, 2, 2 * baris - 1); stem(0:lag, re, 'filled', 'MarkerSize', 3); hold on;
    plot([0 lag], [c c], 'r--', [0 lag], -[c c], 'r--'); grid on;
    title(sprintf('%s: autokorelasi e, %d/%d di luar batas', nama, out1, lag));
    subplot(nr, 2, 2 * baris); stem(lg, reu, 'filled', 'MarkerSize', 3); hold on;
    plot([-lag lag], [c c], 'r--', [-lag lag], -[c c], 'r--'); grid on;
    title(sprintf('%s: korelasi silang e-u, %d/%d di luar batas', nama, out2, numel(lg)));
    fprintf('Residual %s: autokorelasi di luar batas %d/%d, korelasi silang %d/%d\n', nama, out1, lag, out2, numel(lg));
end

function simpan_gambar(fig, file)
    try, ax = findall(fig, 'Type', 'axes'); for i = 1:numel(ax), ax(i).Toolbar.Visible = 'off'; end, catch, end %#ok<CTCH>
    try
        exportgraphics(fig, file, 'Resolution', 200);
    catch
        print(fig, file, '-dpng', '-r200');
    end
end
