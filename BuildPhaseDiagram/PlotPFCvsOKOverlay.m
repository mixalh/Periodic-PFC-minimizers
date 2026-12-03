% PlotPFCvsOKOverlay.m
%
% Overlay of the PFC phase boundaries (this paper) and the Ohta-Kawasaki
% (OK) phase boundaries of [JBJFOK] (van den Berg & Williams, Physica D 415
% (2021) 132732) in common reduced coordinates near the order-disorder
% transition, and the deviation between corresponding boundaries.
%
% MAP (derivation in the paper, Section 4). JBJFOK's energy is
%     E_OK(u) = mean[ |grad u|^2/(2 g^2) + (1-u^2)^2/4 + |grad v|^2/2 ],
%     -Lap v = u - m,  m = mean(u),   (g = JBJFOK's gamma)
% Writing u = m + w, rescaling space by sqrt(g) and w = phi/sqrt(g),
%     E_OK = (1-m^2)^2/4 + g^-2 * mean[ phi/2 (S(-Lap) + 3 mu^2 - a) phi
%                                       + mu phi^3 + phi^4/4 ],
% with S(s) = (s-1)^2/s, mu = sqrt(g) m, a = g - 2. The PFC energy is the
% same with S(s) = (s-1)^2, mu = m, a = alpha. So an OK point (m, g) is
% drawn at the PFC point (m, alpha) = (sqrt(g) m, g - 2). (In the
% Landau-Brazovskii coordinates of PLOTFILLEDPHASEDIAGRAMLB this is
% gammaLB = sqrt(6 g) m, tau = 3 g m^2 - g + 2 = g * tau_OK.)
% The two models differ only in the symbol off the critical shell s = 1.
%
% FIGURE  (a) the (m, alpha) plane of the paper's phase diagram, at full
%   scale (0 < alpha <= 1); (b) the same data in onset-scaled coordinates:
%   m/sqrt(alpha) against alpha on a log axis. Near onset every boundary
%   tends to a line m/sqrt(alpha) = const, so (b) resolves what (a)
%   squeezes into the origin. Fill and solid black lines: PFC
%   (PLOTFILLEDPHASEDIAGRAM's raster, colours and PHASEBOUNDARYLINES);
%   dashed lines: OK boundaries mapped as above.
%
% NUMBERS For each pair of corresponding boundaries the relative deviation
%   (c_OK - c_PFC)/c_PFC of c = m/sqrt(alpha) at equal alpha, i.e. the
%   relative shift of the boundary in m (or in gammaLB) at fixed alpha,
%   per alpha band, with a power-law fit |dc| ~ K alpha^p on 0.01..0.3.
%
% INPUT   EnergySurface.mat, CoexistenceCurves.mat (this folder, read only)
%         ../data/OK_JBJFOK_boundaries.mat: the OK boundary points.
%         These are JBJFOK's CurveCenters (m, g, SG left, SG right; the
%         data of its phase diagram, Fig. 1) and a table of its lamellar
%         energies.
% OUTPUT  ../Figures/PhaseDiagramOK.png (fig:PFCvsOK) and .fig,
%         PFCvsOK_Deviation.png/.fig, PFCvsOK_Deviation.csv, PFCvsOK_Results.mat
%
% RUN     from the repository root:  addpath(genpath(pwd)); PlotPFCvsOKOverlay
%
% See also PLOTFILLEDPHASEDIAGRAM, PLOTFILLEDPHASEDIAGRAMLB,
% PHASEBOUNDARYLINES, FILTERCURVETOMINIMAL, PAPERFIGURESTYLE.

clear;
close all;

Here   = fileparts(mfilename('fullpath'));
OutDir = fullfile(Here, '..', 'Figures');
if ~exist(OutDir, 'dir'), mkdir(OutDir); end
OKFile = fullfile(Here, '..', 'data', 'OK_JBJFOK_boundaries.mat');

%% ---------------------------------------------------------------- PFC data
if ~exist(fullfile(Here, 'EnergySurface.mat'), 'file') || ...
        ~exist(fullfile(Here, 'CoexistenceCurves.mat'), 'file')
    error('PlotPFCvsOKOverlay:noData', ...
        'EnergySurface.mat and CoexistenceCurves.mat are needed in %s (this script never rebuilds them).', Here);
end
Surface = BuildEnergySurface('', fullfile(Here, 'EnergySurface.mat'));
[M, A, Winner, AllSG, cmap, uniform_code] = BuildPhaseDiagramRaster(Surface);
Labs = [AllSG, -99];                     % Winner code -> SG id (-99 uniform)
AllSGm = unique([AllSG, -99]);
CC = load(fullfile(Here, 'CoexistenceCurves.mat'), 'CoexistenceCurves');
Curves = CC.CoexistenceCurves;

% The paper's boundary lines, minus stretches that do not lie on a
% boundary of the raster (near onset the energy differences fall below
% FILTERCURVETOMINIMAL's absolute tolerance 1e-6, and two lam/cyl and
% lam/DG stretches at alpha < 0.02 survive inside the O70 and cylinder
% regions; see the notes).
Lines = PhaseBoundaryLines(Surface, AllSGm, Curves);
keepLine = false(1, numel(Lines));
for i = 1:numel(Lines)
    L = Lines{i};
    v = L(2, :) > 0;
    if ~any(v), continue; end
    onB = local_on_raster_boundary(L(1, v), L(2, v), [], M, A, Winner, Labs);
    keepLine(i) = mean(onB) >= 0.5;
end
Lines = Lines(keepLine);

%% ----------------------------------------------------------------- OK data
if ~exist(OKFile, 'file')
    error('PlotPFCvsOKOverlay:noOK', 'OK data not found: %s', OKFile);
end
OK = load(OKFile);
okM = OK.CurveCenters(:, 1);  okG = OK.CurveCenters(:, 2);
okPair = OK.CurveCenters(:, 3:4);
okPair(okPair == -100) = -99;            % JBJFOK codes the mixed state -100
okA  = okG - 2;                          % alpha equivalent
okMu = sqrt(okG) .* okM;                 % PFC-mean equivalent
okPairs = unique(okPair, 'rows', 'stable');

%% -------------------------------------------- check of the OK normalisation
% Recompute JBJFOK's stored lamellar energies from the energy as written
% in JBJFOK (1D cosine series, minimised over amplitudes and wavenumber),
% and the energy ratio E_OK / (g^-2 E_PFC(mu, a)) that the map predicts
% to tend to 1 at onset.
LamCheck = local_lamellae_check(OK.Lamellae);

%% ------------------------------------------------------- pairs to compare
Pairs = {
    'Lamellae / O70',              [0 70]
    'O70 / hex. cylinders',        [70 -17]
    'O70 / double gyroid',         [70 230]
    'Double gyroid / hex. cyl.',   [230 -17]
    'Hex. cylinders / bcc',        [-17 229]
    'bcc / uniform',               [229 -99]
    'Lamellae / double gyroid',    [0 230]
    };
Bands = [0 0.01; 0.01 0.05; 0.05 0.1; 0.1 0.2; 0.2 0.3; 0.3 0.5; 0.5 0.75; 0.75 1];

Res = struct('name', {}, 'pair', {}, 'pfcA', {}, 'pfcC', {}, 'pfcAfilt', {}, ...
    'okA', {}, 'okC', {}, 'aCmp', {}, 'cPFC', {}, 'cOK', {}, 'rel', {}, 'band', {}, ...
    'slope', {}, 'c0PFC', {}, 'c0OK', {});
for p = 1:size(Pairs, 1)
    pr = Pairs{p, 2};
    % PFC: traced curve points that are a genuine boundary
    pa = []; pm = []; paf = [];
    for i = 1:numel(Curves)
        C = Curves(i);
        if ~isequal(sort([C.SG1, C.SG2]), sort(pr)), continue; end
        [Mp, Ap] = FilterCurveToMinimal(Surface, AllSGm, C);
        if isempty(Mp), continue; end
        ok = ~isnan(Mp) & Ap > 0;
        paf = [paf, Ap(ok)]; %#ok<AGROW>   % for the triple points
        idx = find(ok);
        ok(idx) = local_on_raster_boundary(Mp(idx), Ap(idx), pr, M, A, Winner, Labs);
        pa = [pa, Ap(ok)]; pm = [pm, Mp(ok)]; %#ok<AGROW>
    end
    [pa, iu] = unique(pa); pm = pm(iu);
    pc = pm ./ sqrt(pa);
    % OK
    io = ismember(okPair, pr, 'rows') | ismember(okPair, fliplr(pr), 'rows');
    oa = okA(io); oc = okMu(io) ./ sqrt(oa);
    [oa, o] = sort(oa); oc = oc(o);
    % compare at the OK alphas inside the PFC range
    in = oa >= min(pa) & oa <= max(pa);
    R.name = Pairs{p, 1}; R.pair = pr;
    R.pfcA = pa; R.pfcC = pc; R.pfcAfilt = sort(paf); R.okA = oa; R.okC = oc;
    R.aCmp = oa(in);
    R.cPFC = interp1(pa, pc, oa(in), 'pchip');
    R.cOK  = oc(in);
    R.rel  = (R.cOK - R.cPFC) ./ R.cPFC;
    R.band = nan(size(Bands, 1), 5);      % n, median|rel|, max|rel|, mean rel, max|dc|
    for b = 1:size(Bands, 1)
        s = R.aCmp > Bands(b, 1) & R.aCmp <= Bands(b, 2);
        if any(s)
            R.band(b, :) = [nnz(s), median(abs(R.rel(s))), max(abs(R.rel(s))), ...
                mean(R.rel(s)), max(abs(R.cOK(s) - R.cPFC(s)))];
        end
    end
    % growth near onset: dc = s1 alpha + s2 alpha^2 on 0 < alpha <= 0.1
    % (the map makes both models agree at alpha = 0; the data give a
    % finite dc/alpha there, i.e. linear growth)
    s = R.aCmp > 0 & R.aCmp <= 0.1;
    if nnz(s) >= 4
        R.slope = ([R.aCmp(s), R.aCmp(s).^2] \ (R.cOK(s) - R.cPFC(s)))';
    else
        R.slope = [NaN NaN];
    end
    R.c0PFC = [pa(1), pc(1)];
    R.c0OK  = [oa(1), oc(1)];
    Res(p) = R;
end

%% --------------------------------------------------------- triple points
% alpha of the triple points, from the FILTERCURVETOMINIMAL points (the
% raster check thins the curves next to a triple point)
Triple = {
    'O70 / DG / cylinders (DG appears)', min(local_get(Res, [70 230], 'pfcAfilt')), min(local_get(Res, [70 230], 'okA'))
    'Lam / O70 / DG (O70 ends)',         max(local_get(Res, [0 70], 'pfcAfilt')),   max(local_get(Res, [0 70], 'okA'))
    'bcc leaves the uniform edge',       max(local_get(Res, [229 -99], 'pfcAfilt')), max(local_get(Res, [229 -99], 'okA'))
    };

% width of the O70 window in c = m/sqrt(alpha) (lam/O70 to O70/cylinders)
aW = [0.001 0.01 0.03 0.1 0.2 0.3];
W = nan(numel(aW), 3);
for k = 1:numel(aW)
    W(k, 1) = aW(k);
    W(k, 2) = interp1(local_get(Res, [70 -17], 'pfcA'), local_get(Res, [70 -17], 'pfcC'), aW(k), 'pchip', NaN) ...
            - interp1(local_get(Res, [0 70], 'pfcA'),   local_get(Res, [0 70], 'pfcC'),   aW(k), 'pchip', NaN);
    W(k, 3) = interp1(local_get(Res, [70 -17], 'okA'),  local_get(Res, [70 -17], 'okC'),  aW(k), 'pchip', NaN) ...
            - interp1(local_get(Res, [0 70], 'okA'),    local_get(Res, [0 70], 'okC'),    aW(k), 'pchip', NaN);
end

%% --------------------------------------------------------------- report
fid = fopen(fullfile(OutDir, 'PFCvsOK_Deviation.csv'), 'w');
fprintf(fid, 'boundary,alpha_lo,alpha_hi,n,median_abs_rel,max_abs_rel,mean_rel,max_abs_dc\n');
fprintf('\nRelative deviation (c_OK - c_PFC)/c_PFC of c = m/sqrt(alpha) at equal alpha\n');
for p = 1:numel(Res)
    R = Res(p);
    fprintf(['\n%s\n  onset: PFC c=%.4f at alpha=%.1e, OK c=%.4f at alpha=%.1e\n', ...
        '  fit on alpha<=0.1: dc = %+.4f alpha %+.4f alpha^2  (relative: %+.3f alpha)\n'], ...
        R.name, R.c0PFC(2), R.c0PFC(1), R.c0OK(2), R.c0OK(1), R.slope, R.slope(1) / R.c0PFC(2));
    for b = 1:size(Bands, 1)
        if isnan(R.band(b, 1)), continue; end
        fprintf('  alpha in (%.2f, %.2f]: n=%3d  median %.2e  max %.2e  mean(signed) %+.2e  max|dc| %.2e\n', ...
            Bands(b, 1), Bands(b, 2), R.band(b, :));
        fprintf(fid, '%s,%.2f,%.2f,%d,%.4e,%.4e,%.4e,%.4e\n', R.name, Bands(b, 1), Bands(b, 2), R.band(b, :));
    end
end
fclose(fid);
fprintf('\nTriple points (alpha):\n');
for t = 1:size(Triple, 1)
    fprintf('  %-36s PFC %.3f   OK %.3f\n', Triple{t, :});
end
fprintf('\nOK boundaries drawn (pair, number of points, alpha range, mapped m range):\n');
for q = 1:size(okPairs, 1)
    io = ismember(okPair, okPairs(q, :), 'rows');
    fprintf('  %5d / %5d  n=%3d  alpha %.3f .. %.3f   m %.3f .. %.3f\n', okPairs(q, :), nnz(io), ...
        min(okA(io)), max(okA(io)), min(okMu(io)), max(okMu(io)));
end
fprintf('\nWidth of the O70 window in m/sqrt(alpha):\n');
fprintf('  alpha=%.3f  PFC %.4f  OK %.4f  (OK/PFC - 1 = %+.3f)\n', [W, W(:, 3) ./ W(:, 2) - 1]');
fprintf('\nLamellar energies of JBJFOK recomputed from its energy (relative error), and E_OK/(E_PFC/g^2):\n');
for i = 1:size(LamCheck, 1)
    fprintf('  g=%.4f m=%.4f  E_stored=%.6e  rel.err=%.1e  ratio=%.5f\n', LamCheck(i, :));
end

%% ------------------------------------------------------------ figure 1
names = containers.Map( ...
    {0, -17, 70, 136, 221, 223, 225, 229, 230}, ...
    {'Lamellae', 'Hex. cylinders', 'O70 (70)', '\sigma (136)', 'sc (221)', ...
     'A15 (223)', 'fcc (225)', 'bcc (229)', 'Double gyroid (230)'});

D = struct('M', M, 'A', A, 'Winner', Winner, 'AllSG', AllSG, 'cmap', cmap, ...
    'uniform_code', uniform_code, 'okPair', okPair, 'okPairs', okPairs, 'okA', okA, 'okMu', okMu);
D.Lines = Lines; D.names = names;      % cell and map: set as fields
f = local_overlay(D, 'scaled');
savefig(f, fullfile(OutDir, 'PhaseDiagramOK.fig'));
exportgraphics(f, fullfile(OutDir, 'PhaseDiagramOK.png'), 'Resolution', 300);

%% ------------------------------------------------------------ figure 2
f2 = figure('Position', [100, 100, 900, 600], 'Color', 'w');
ax = axes(f2); hold(ax, 'on');
cols = lines(numel(Res)); mk = {'o', 's', 'd', '^', 'v', '>', '<'};
h = gobjects(0); s = {};
for p = 1:numel(Res)
    R = Res(p);
    if isempty(R.aCmp), continue; end
    h(end+1) = plot(ax, R.aCmp, abs(R.rel), mk{p}, 'Color', cols(p, :), ...
        'MarkerSize', 3, 'MarkerFaceColor', cols(p, :)); %#ok<SAGROW>
    s{end+1} = R.name; %#ok<SAGROW>
end
aa = logspace(-3, 0, 20);
h(end+1) = plot(ax, aa, 0.05 * aa, 'k:', 'LineWidth', 1); s{end+1} = 'slope 1';
set(ax, 'XScale', 'log', 'YScale', 'log');
xlim(ax, [1e-3 1]); ylim(ax, [1e-5 3]);
xlabel(ax, '$\alpha$ ($=\gamma_{\rm OK}-2$ for OK)', 'Interpreter', 'latex');
ylabel(ax, '$|c_{\rm OK}-c_{\rm PFC}|/c_{\rm PFC}$, $c=m/\sqrt{\alpha}$', 'Interpreter', 'latex');
legend(ax, h, s, 'Location', 'north', 'NumColumns', 2);
box(ax, 'on'); grid(ax, 'on');
PaperFigureStyle(f2, 8);
savefig(f2, fullfile(OutDir, 'PFCvsOK_Deviation.fig'));
exportgraphics(f2, fullfile(OutDir, 'PFCvsOK_Deviation.png'), 'Resolution', 300);

save(fullfile(OutDir, 'PFCvsOK_Results.mat'), 'Res', 'Bands', 'Triple', 'W', 'LamCheck');
fprintf('\nWrote figures, table and results to %s\n', OutDir);

%% ===================================================== local functions
function f = local_overlay(D, RightPanel)
% Two-panel overlay of the PFC diagram (fill, solid lines) and the mapped
% OK boundaries (dashed). (a) the (m, alpha) plane at full scale.
% (b) RIGHTPANEL 'scaled': m/sqrt(alpha) against alpha on a log axis;
%     'loglog': m against alpha, both on log axes.
f = figure('Position', [100, 100, 1200, 650], 'Color', 'w');
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
WinnerPlot = D.Winner; WinnerPlot(D.Winner == D.uniform_code) = NaN;
nC = numel(D.AllSG);
scaled = strcmp(RightPanel, 'scaled');

% (a) the (m, alpha) plane, window of the paper's phase diagram
ax1 = nexttile(tl); hold(ax1, 'on');
pcolor(ax1, D.M, D.A, WinnerPlot); shading(ax1, 'flat');
colormap(ax1, D.cmap); clim(ax1, [0.5, nC + 1.5]);
for i = 1:numel(D.Lines)
    plot(ax1, D.Lines{i}(1, :), D.Lines{i}(2, :), 'k-', 'LineWidth', 0.9);
end
for q = 1:size(D.okPairs, 1)
    io = ismember(D.okPair, D.okPairs(q, :), 'rows');
    [a, o] = sort(D.okA(io)); mu = D.okMu(io); mu = mu(o);
    if a(1) < 2e-3, a = [0; a]; mu = [0; mu]; end   % starts at onset
    plot(ax1, mu, a, '--', 'Color', [0 0 0], 'LineWidth', 1.0);
end
xlim(ax1, [0 0.75]); ylim(ax1, [0 1]);
xlabel(ax1, '$m$', 'Interpreter', 'latex');
ylabel(ax1, '$\alpha$', 'Interpreter', 'latex');
title(ax1, '(a)', 'FontWeight', 'normal');
box(ax1, 'on'); set(ax1, 'Layer', 'top');

% (b) the neighbourhood of the bifurcation point
ax2 = nexttile(tl); hold(ax2, 'on');
if scaled
    X = D.M ./ sqrt(D.A);
else
    X = D.M; X(X <= 0) = NaN;
end
pcolor(ax2, X, D.A, WinnerPlot); shading(ax2, 'flat');
colormap(ax2, D.cmap); clim(ax2, [0.5, nC + 1.5]);
for i = 1:numel(D.Lines)
    v = D.Lines{i}(2, :) > 0 & D.Lines{i}(1, :) > 0;
    x = D.Lines{i}(1, v); a = D.Lines{i}(2, v);
    if scaled, x = x ./ sqrt(a); end
    hPFC = plot(ax2, x, a, 'k-', 'LineWidth', 0.9);
end
for q = 1:size(D.okPairs, 1)
    io = ismember(D.okPair, D.okPairs(q, :), 'rows');
    [a, o] = sort(D.okA(io)); mu = D.okMu(io); mu = mu(o);
    if scaled, mu = mu ./ sqrt(a); end
    hOK = plot(ax2, mu, a, '--', 'Color', [0 0 0], 'LineWidth', 1.0);
end
set(ax2, 'YScale', 'log');
ylim(ax2, [1e-3 1]);
if scaled
    xlim(ax2, [0.15 0.8]);
    xlabel(ax2, '$m/\sqrt{\alpha}$', 'Interpreter', 'latex');
else
    set(ax2, 'XScale', 'log');
    xlim(ax2, [5e-3 1]); set(ax2, 'XTick', [1e-2 1e-1 1]);
    xlabel(ax2, '$m$', 'Interpreter', 'latex');
end
ylabel(ax2, '$\alpha$', 'Interpreter', 'latex');
title(ax2, '(b)', 'FontWeight', 'normal');
box(ax2, 'on'); set(ax2, 'Layer', 'top');

% legend: the phases of the PFC diagram for 0 < alpha <= 1, then line types
inWin = D.A > 0 & D.A <= 1;
hL = gobjects(0); sL = {};
order = [0 70 230 -17 229 136 223 225 221];   % physical order, then the rest
order = [order(ismember(order, D.AllSG)), setdiff(D.AllSG, order, 'stable')];
for sg = order
    i = find(D.AllSG == sg);
    if ~any(D.Winner(inWin) == i), continue; end
    hL(end+1) = patch(ax2, NaN, NaN, D.cmap(i, :)); %#ok<AGROW>
    if isKey(D.names, sg), sL{end+1} = D.names(sg); else, sL{end+1} = sprintf('SG %g', sg); end %#ok<AGROW>
end
hL(end+1) = patch(ax2, NaN, NaN, [1 1 1], 'EdgeColor', [0 0 0]); sL{end+1} = 'Uniform';
hL(end+1) = hPFC; sL{end+1} = 'PFC boundary';
hL(end+1) = hOK;  sL{end+1} = 'OK boundary, mapped';
lg = legend(ax2, hL, sL, 'NumColumns', 3);
lg.Layout.Tile = 'south';
PaperFigureStyle(f, 9);
end

function v = local_get(Res, pr, field)
v = [];
for p = 1:numel(Res)
    if isequal(Res(p).pair, pr), v = Res(p).(field); return; end
end
end

function tf = local_on_raster_boundary(m, a, pr, M, A, Winner, Labs)
% True where the raster has a phase change within a few cells of (m, a);
% with PR given, the two phases on either side must be PR's.
la = log(A(:, 1));
tf = false(size(m));
W = 5;
for k = 1:numel(m)
    [~, r] = min(abs(la - log(a(k))));
    c  = m(k) / sqrt(a(k));
    cr = M(r, :) / sqrt(A(r, 1));
    [~, j] = min(abs(cr - c));
    w = Winner(r, max(1, j - W):min(end, j + W));
    sg = unique(Labs(w));
    if isempty(pr)
        tf(k) = numel(sg) >= 2;
    else
        tf(k) = all(ismember(pr, sg));
    end
end
end

function T = local_lamellae_check(Lam)
% [g, m, E_stored, rel. error of recomputed E, E_OK/(E_PFC(mu,a)/g^2)]
T = zeros(0, 5);
if isempty(Lam), return; end
sel = unique(round(linspace(1, size(Lam, 1), 8)));
N = 8; x = (0:63)' / 64 * 2 * pi; n = (1:N)';
opts = optimoptions('fminunc', 'Display', 'off', 'OptimalityTolerance', 1e-14, ...
    'StepTolerance', 1e-14, 'MaxFunctionEvaluations', 1e5, 'MaxIterations', 1e4);
for i = sel
    g = Lam(i, 1); m = Lam(i, 2); mu = sqrt(g) * m; a = g - 2;
    Eok = inf; Epfc = inf;
    for s0 = [0.3 1 2]
        p0 = [s0 * sqrt(max(4 * ((g - 2) / (3 * g) - m^2), 1e-8)); zeros(N - 1, 1); sqrt(g)];
        [~, e] = fminunc(@(p) okE(p, g, m, n, x), p0, opts); Eok = min(Eok, e);
        p0 = [s0 * sqrt(max(4 * (a / 3 - mu^2), 1e-8)); zeros(N - 1, 1); 1];
        [~, e] = fminunc(@(p) pfcE(p, a, mu, n, x), p0, opts); Epfc = min(Epfc, e);
    end
    T(end+1, :) = [g, m, Lam(i, 3), (Eok - Lam(i, 3)) / abs(Lam(i, 3)), Eok / (Epfc / g^2)]; %#ok<AGROW>
end
end

function E = okE(p, g, m, n, x)
% JBJFOK energy minus its uniform value for u = m + sum a_n cos(n q x)
a = p(1:end-1); q = p(end);
u = m + cos(x * n') * a;
k2 = (n * q).^2;
E = sum(a.^2 / 4 .* (k2 / g^2 + 1 ./ k2)) + mean((1 - u.^2).^2) / 4 - (1 - m^2)^2 / 4;
end

function E = pfcE(p, al, mu, n, x)
% PFC energy minus its uniform value for u = mu + sum a_n cos(n q x)
a = p(1:end-1); q = p(end);
u = mu + cos(x * n') * a;
k2 = (n * q).^2;
E = sum(a.^2 / 4 .* ((1 - k2).^2 - al)) + mean(u.^4) / 4 - mu^4 / 4;
end
