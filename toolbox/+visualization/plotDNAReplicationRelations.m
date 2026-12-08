function out = plotDNAReplicationRelations(phaseTbl, Ts, dataSets, batchNames, opts)
%PLOTDNAREPLICATIONRELATIONS  Visualise how per-cycle DNA replication relates to
% Cdk1 activation phase (P1/P2/P3), interphase N/C volume ratio and nuclear size.
%
% Stage-B (post-hoc) analysis, in the same spirit as plotPhaseGrowthContingency:
% the phase labels come from the Cdk1-waveform classifier and are never fed back.
% This function only asks how the amount of DNA replicated in a cycle co-varies
% with the phase call and with the two interphase geometry readouts.
%
% DNA REPLICATION metric (opts.dnaMetric), read straight from dataSet.cycle
% (produced by visualization.calcCycleAdditionalFeatures):
%   "foldChange" (default) - DNA_FC_CYCLE, current/previous cycle Q90 DNA
%       (1 = no net replication, 2 = one full round). Interpretable and robust
%       to mid-cycle intensity peaks (Q90 high-water mark per cycle).
%   "rate"       - DNA_RATE_CYCLE, replication rate per minute.
% Geometry comes from the extractShapeFeatures table (Ts):
%   N/C ratio = InterphaseNCvolRatioMean, nuclear size = InterphaseNucVolMean.
% Phase comes from phaseTbl (PhasePred / PhaseGMM / Phase).
%
% INPUTS
%   phaseTbl   : labelled-cycle table with join keys (DropletID, CycleInDroplet)
%                and a phase column. May also carry BatchName.
%   Ts         : cell array (one per batch) of extractShapeFeatures tables, or a
%                single such table. Supplies Position/Droplet + geometry columns.
%   dataSets   : cell array (one per batch) of dataSet structs, or a single
%                struct. Each needs .cycle with POS_ID/TRACK_ID/CYCLE_ID and the
%                DNA fold-change columns.
%   batchNames : string array of batch labels (optional for a single batch).
%   opts (name-value)
%     .phaseCol   : phase column. default "PhasePred"
%     .dnaMetric  : "foldChange" (default) | "rate"
%     .phasesToShow : default [1 2 3]
%     .plot       : draw the figure. default true
%     .saveDir    : if set, saves png+fig and the joined per-cycle CSV
%
% OUTPUT struct
%   .cycleTable : joined per-cycle table (phase, DNA metric, N/C ratio, nucVol)
%   .stats      : struct with Kruskal-Wallis p across phases and Spearman
%                 correlations of the DNA metric vs N/C ratio and nucVol
%   .fig        : figure handle (if plotted)
%
% USAGE
%   out = visualization.plotDNAReplicationRelations(out.pred, out.T, B.dataSet, "batch1");

arguments
    phaseTbl table
    Ts
    dataSets
    batchNames string = "batch1"
    opts.phaseCol (1,1) string = "PhasePred"
    opts.dnaMetric (1,1) string {mustBeMember(opts.dnaMetric,["foldChange","rate"])} = "foldChange"
    opts.phasesToShow (1,:) double = [1 2 3]
    opts.plot (1,1) logical = true
    opts.saveDir string = ""
end

if ~iscell(Ts),       Ts = {Ts};             end
if ~iscell(dataSets), dataSets = {dataSets};  end
nB = numel(Ts);
assert(numel(dataSets) == nB, "Ts and dataSets must have the same length.");
if numel(batchNames) < nB, batchNames = "batch" + string(1:nB); end

% ---- resolve the phase column ----
vn = string(phaseTbl.Properties.VariableNames);
phaseCol = opts.phaseCol;
if ~ismember(phaseCol, vn)
    alt = ["PhasePred","PhaseGMM","Phase"];
    hit = alt(ismember(alt, vn));
    assert(~isempty(hit), "phaseTbl has none of the phase columns: %s", strjoin([phaseCol alt], ", "));
    phaseCol = hit(1);
end

% ---- assemble a per-cycle table across batches ----
rows = cell(nB,1);
for b = 1:nB
    rows{b} = batchTable(Ts{b}, dataSets{b}, string(batchNames(b)), opts.dnaMetric);
end
G = vertcat(rows{:});   % BatchName DropletID CycleInDroplet NCvolRatio NucVol DNA

% ---- attach phase ----
P = phaseTbl;
P.DropletID      = string(P.DropletID);
P.CycleInDroplet = double(P.CycleInDroplet);
P.Phase          = double(P.(char(phaseCol)));
keys = ["DropletID","CycleInDroplet"];
if ismember("BatchName", vn) && numel(unique(G.BatchName)) > 1
    P.BatchName = string(P.BatchName);
    keys = ["BatchName", keys];
end
J = innerjoin(G, P(:, [keys "Phase"]), "Keys", keys);

% ---- keep valid, finite cycles ----
val = isfinite(J.DNA) & J.NucVol > 0 & J.NCvolRatio > 0 & ismember(J.Phase, opts.phasesToShow);
J = J(val,:);
fprintf("plotDNAReplicationRelations: %d valid cycles (", height(J));
for p = opts.phasesToShow, fprintf("P%d=%d ", p, sum(J.Phase==p)); end
fprintf(").\n");

% ---- stats ----
stats = struct();
if numel(unique(J.Phase)) > 1
    stats.kwPhase = kruskalwallis(J.DNA, J.Phase, "off");
    stats.dunn    = dunnPosthoc(J.DNA, J.Phase, opts.phasesToShow);   % Holm-adjusted pairwise
else
    stats.kwPhase = NaN;
    stats.dunn    = table();
end
[stats.rhoNC, stats.pNC]   = corr(J.DNA, J.NCvolRatio, "Type", "Spearman", "Rows", "complete");
[stats.rhoVol, stats.pVol] = corr(J.DNA, J.NucVol,     "Type", "Spearman", "Rows", "complete");
stats.withinPhase = withinPhaseTrends(J, opts.phasesToShow);

out = struct("cycleTable", J, "stats", stats, "phaseCol", phaseCol, "dnaMetric", opts.dnaMetric);

% ---- report ----
fprintf("== DNA %s vs phase | Kruskal-Wallis p = %.3g ==\n", opts.dnaMetric, stats.kwPhase);
for p = opts.phasesToShow
    d = J.DNA(J.Phase==p);
    fprintf("   P%d: median=%.3f IQR=[%.3f %.3f] n=%d\n", p, median(d), prctile(d,25), prctile(d,75), numel(d));
end
fprintf("== DNA %s vs N/C ratio: Spearman rho=%.3f p=%.2g (pooled) ==\n", opts.dnaMetric, stats.rhoNC, stats.pNC);
fprintf("== DNA %s vs nucVol   : Spearman rho=%.3f p=%.2g (pooled) ==\n", opts.dnaMetric, stats.rhoVol, stats.pVol);
fprintf("== Within-phase trends (pooled sign can reverse per phase) ==\n");
disp(stats.withinPhase);
if ~isempty(stats.dunn)
    fprintf("== Dunn post-hoc (Holm-adjusted) — pairwise phase comparisons ==\n");
    disp(stats.dunn);
end

% ---- plot ----
if opts.plot
    out.fig = drawFigure(J, stats, opts);
end

% ---- save ----
if strlength(opts.saveDir) > 0
    if ~exist(opts.saveDir, "dir"), mkdir(opts.saveDir); end
    writetable(J, fullfile(opts.saveDir, "dna_replication_relations_cycles.csv"));
    if ~isempty(stats.dunn)
        writetable(stats.dunn, fullfile(opts.saveDir, "dna_replication_phase_dunn.csv"));
    end
    if opts.plot && isfield(out, "fig")
        out.fig.Renderer = "painters";                             % vector renderer (opengl would rasterise)
        exportgraphics(out.fig, fullfile(opts.saveDir, "dna_replication_relations.pdf"), "ContentType","vector");  % Illustrator-editable master
        exportgraphics(out.fig, fullfile(opts.saveDir, "dna_replication_relations.png"), "Resolution", 200);       % raster preview
        savefig(out.fig, fullfile(opts.saveDir, "dna_replication_relations.fig"));
    end
    fprintf("saved to %s\n", opts.saveDir);
end
end

% =====================================================================
function G = batchTable(T, dataSet, batchName, dnaMetric)
% Per-cycle geometry (from Ts) + DNA metric (from dataSet.cycle) for one batch.
    tvn = string(T.Properties.VariableNames);
    need = ["Position","Droplet","CycleInDroplet","DropletID", ...
            "InterphaseNCvolRatioMean","InterphaseNucVolMean"];
    miss = need(~ismember(need, tvn));
    assert(isempty(miss), "%s: Ts table missing column(s): %s", batchName, strjoin(miss, ", "));
    assert(isfield(dataSet, "cycle") && istable(dataSet.cycle), ...
        "%s: dataSet.cycle missing.", batchName);

    c = dataSet.cycle;
    dnaCol = "DNA_FC_CYCLE"; if dnaMetric == "rate", dnaCol = "DNA_RATE_CYCLE"; end
    assert(ismember(dnaCol, string(c.Properties.VariableNames)), ...
        "%s: dataSet.cycle has no '%s' (run calcCycleAdditionalFeatures).", batchName, dnaCol);

    cKey = string(c.POS_ID) + "_" + string(c.TRACK_ID) + "_" + string(c.CYCLE_ID);
    tKey = string(T.Position) + "_" + string(T.Droplet) + "_" + string(T.CycleInDroplet);
    [tf, loc] = ismember(tKey, cKey);

    n = height(T);
    dna = nan(n,1);
    dna(tf) = c.(char(dnaCol))(loc(tf));

    G = table();
    G.BatchName      = repmat(batchName, n, 1);
    G.DropletID      = string(T.DropletID);
    G.CycleInDroplet = double(T.CycleInDroplet);
    G.NCvolRatio     = double(T.InterphaseNCvolRatioMean);
    G.NucVol         = double(T.InterphaseNucVolMean);
    G.DNA            = dna;
end

% =====================================================================
function W = withinPhaseTrends(J, phases)
% Per-phase quantification of the DNA-metric trend vs N/C ratio and vs nuclear
% volume (Spearman rho + OLS slope). Nuclear volume is taken in log10 (it spans
% decades) so slope_logVol is DNA change per 10x nuclear volume.
    ph = phases(:);
    n = zeros(numel(ph),1);
    rhoNC = n; pNC = n; slopeNC = n; rhoLogVol = n; pLogVol = n; slopeLogVol = n;
    for i = 1:numel(ph)
        s = J.Phase == ph(i);
        n(i) = nnz(s);
        if n(i) < 3, [rhoNC(i),pNC(i),slopeNC(i),rhoLogVol(i),pLogVol(i),slopeLogVol(i)] = deal(NaN); continue; end
        d = J.DNA(s); nc = J.NCvolRatio(s); lv = log10(J.NucVol(s));
        [rhoNC(i), pNC(i)]       = corr(d, nc, "Type", "Spearman");
        [rhoLogVol(i), pLogVol(i)] = corr(d, lv, "Type", "Spearman");
        bNC = polyfit(nc, d, 1);  slopeNC(i) = bNC(1);
        bLV = polyfit(lv, d, 1);  slopeLogVol(i) = bLV(1);
    end
    W = table("P"+string(ph), n, rhoNC, pNC, slopeNC, rhoLogVol, pLogVol, slopeLogVol, ...
        'VariableNames', {'Phase','n','rhoNC','pNC','slopeNC','rhoLogVol','pLogVol','slopeLogVol'});
end

% =====================================================================
function fig = drawFigure(J, stats, opts)
    phases = opts.phasesToShow;
    colors = phaseColors(phases);
    if opts.dnaMetric == "foldChange"
        dnaLbl = "DNA fold change (cycle Q90 curr/prev)";
    else
        dnaLbl = "DNA replication rate (a.u./min)";
    end

    % robust display limits so a few outlier cycles do not squash the bulk
    yTop = prctile(J.DNA, 99) + 0.3;
    yBot = max(0, min(J.DNA) - 0.1);
    dnaLim = [yBot yTop];

    fig = figure("Color", "w", "Position", [80 80 1040 780]);
    tl = tiledlayout(fig, 2, 2, "TileSpacing", "compact", "Padding", "compact");
    title(tl, "DNA replication  vs  Cdk1 phase / N-C ratio / nuclear size", "FontWeight", "bold");

    % --- (1) DNA by phase: swarm chart + box-and-whisker overlay ---
    ax1 = nexttile(tl,1); hold(ax1,"on");
    for i = 1:numel(phases)
        d = J.DNA(J.Phase==phases(i));
        d = d(isfinite(d));
        if isempty(d), continue; end
        % every cycle as a density-spread swarm ...
        swarmchart(ax1, repmat(i, numel(d), 1), d, 10, colors(i,:), "filled", ...
            "MarkerFaceAlpha", 0.45, "XJitterWidth", 0.55);
        % ... with a box-and-whisker drawn on top (faint fill so points show through,
        % outliers suppressed since the swarm already shows every point).
        boxchart(ax1, repmat(i, numel(d), 1), d, "BoxWidth", 0.45, ...
            "BoxFaceColor", colors(i,:), "BoxFaceAlpha", 0.12, ...
            "WhiskerLineColor", colors(i,:)*0.6, "LineWidth", 1.3, ...
            "MarkerStyle", "none");
    end
    if opts.dnaMetric == "foldChange"
        yline(ax1, 1, ":", "no repl.", "Color", [.5 .5 .5]);
        yline(ax1, 2, "--", "1 round", "Color", [.5 .5 .5]);
    end
    ax1.XTick = 1:numel(phases); ax1.XTickLabel = "P" + string(phases);
    xlim(ax1, [0.4 numel(phases)+0.6]);
    xlabel(ax1, "Cdk1 activation phase"); ylabel(ax1, dnaLbl);
    title(ax1, sprintf("DNA vs phase  (Kruskal-Wallis p = %.2g)", stats.kwPhase));
    % Dunn post-hoc significance brackets (Holm-adjusted) above the swarms; the
    % y-axis is extended just enough to hold the stacked significant pairs.
    ax1Top = sigBrackets(ax1, phases, stats, yTop, yBot);
    ylim(ax1, [yBot ax1Top]);

    W = stats.withinPhase;

    % --- (2) DNA vs N/C ratio: per-phase trend lines ---
    ax2 = nexttile(tl,2);
    scatterByPhase(ax2, J.NCvolRatio, J.DNA, J.Phase, phases, colors);
    for i = 1:numel(phases)
        phaseTrend(ax2, J.NCvolRatio(J.Phase==phases(i)), J.DNA(J.Phase==phases(i)), colors(i,:), false);
    end
    ylim(ax2, dnaLim);
    xlabel(ax2, "Interphase N/C volume ratio"); ylabel(ax2, dnaLbl);
    title(ax2, "DNA vs N/C ratio  (per-phase \rho: " + rhoLegend(W, "rhoNC") + ")");
    legend(ax2, "Location", "best", "Box", "off");

    % --- (3) DNA vs nuclear size: per-phase trend lines (fit in log10 x) ---
    ax3 = nexttile(tl,3);
    scatterByPhase(ax3, J.NucVol, J.DNA, J.Phase, phases, colors);
    set(ax3, "XScale", "log");
    for i = 1:numel(phases)
        phaseTrend(ax3, J.NucVol(J.Phase==phases(i)), J.DNA(J.Phase==phases(i)), colors(i,:), true);
    end
    ylim(ax3, dnaLim);
    xlabel(ax3, "Interphase nuclear volume (\mum^3)"); ylabel(ax3, dnaLbl);
    title(ax3, "DNA vs nuclear size  (per-phase \rho: " + rhoLegend(W, "rhoLogVol") + ")");

    % --- (4) geometry landscape coloured by DNA ---
    ax4 = nexttile(tl,4);
    scatter(ax4, J.NucVol, J.NCvolRatio, 26, J.DNA, "filled", "MarkerFaceAlpha", 0.8);
    set(ax4, "XScale", "log");
    ax4.CLim = [prctile(J.DNA,2) prctile(J.DNA,95)];   % robust: ignore the FC outlier
    cb = colorbar(ax4); cb.Label.String = dnaLbl;
    colormap(ax4, turboSafe());
    xlabel(ax4, "Interphase nuclear volume (\mum^3)"); ylabel(ax4, "Interphase N/C volume ratio");
    title(ax4, "Geometry landscape coloured by DNA replication");
end

% ---- helpers ----
function scatterByPhase(ax, x, y, phase, phases, colors)
    hold(ax, "on");
    for i = 1:numel(phases)
        sel = phase == phases(i);
        scatter(ax, x(sel), y(sel), 20, colors(i,:), "filled", ...
            "MarkerFaceAlpha", 0.55, "DisplayName", "P" + string(phases(i)));
    end
end

function phaseTrend(ax, x, y, col, logx)
% OLS trend line for one phase. When logx, fit y vs log10(x) and plot across the
% phase's x-range on the log axis; otherwise a straight fit in linear x.
    ok = isfinite(x) & isfinite(y) & (~logx | x > 0);
    if nnz(ok) < 3, return; end
    x = x(ok); y = y(ok);
    if logx
        p  = polyfit(log10(x), y, 1);
        xr = logspace(log10(min(x)), log10(max(x)), 50);
        yr = polyval(p, log10(xr));
    else
        p  = polyfit(x, y, 1);
        xr = linspace(min(x), max(x), 50);
        yr = polyval(p, xr);
    end
    plot(ax, xr, yr, "-", "Color", col*0.75, "LineWidth", 2, "HandleVisibility", "off");
end

function s = rhoLegend(W, col)
% "P1 +0.48, P2 -0.33, P3 +0.41" with a * on significant (p<0.05) phases.
    pcol = "p" + extractAfter(col, "rho");   % rhoNC->pNC, rhoLogVol->pLogVol
    parts = strings(height(W),1);
    for i = 1:height(W)
        star = ""; if W.(pcol)(i) < 0.05, star = "*"; end
        parts(i) = sprintf("%s %+.2f%s", W.Phase(i), W.(col)(i), star);
    end
    s = strjoin(parts, ", ");
end

function D = dunnPosthoc(y, g, phases)
% Dunn's post-hoc test after Kruskal-Wallis: pairwise mean-rank comparisons on the
% JOINT ranking (with tie correction), each z -> two-sided p, then Holm step-down
% correction across the pairs. Returns a table (Pair, z, pRaw, pAdj, sig).
    ok = isfinite(y);
    y = y(ok); g = g(ok);
    N = numel(y);
    R = tiedrank(y);                                  % joint ranks, ties averaged

    % tie correction for the shared variance term
    [~, ~, ic] = unique(y);
    t = accumarray(ic, 1);
    sigmaFac = (N*(N+1) - sum(t.^3 - t)/(N-1)) / 12;  % = N(N+1)/12 with no ties

    phases = phases(:).';
    keep   = arrayfun(@(p) nnz(g==p) > 0, phases);    % only phases actually present
    phases = phases(keep);
    k = numel(phases);
    if k < 2, D = table(); return; end

    n = zeros(k,1); meanR = zeros(k,1);
    for i = 1:k
        sel = g == phases(i);
        n(i) = nnz(sel);
        meanR(i) = mean(R(sel));
    end

    pairs = nchoosek(1:k, 2);
    np = size(pairs,1);
    Pair = strings(np,1); z = zeros(np,1); pRaw = zeros(np,1);
    for m = 1:np
        a = pairs(m,1); b = pairs(m,2);
        se      = sqrt(sigmaFac * (1/n(a) + 1/n(b)));
        z(m)    = (meanR(a) - meanR(b)) / se;
        pRaw(m) = 2 * (1 - normcdf(abs(z(m))));
        Pair(m) = sprintf("P%d-P%d", phases(a), phases(b));
    end
    pAdj = holmAdjust(pRaw);

    sig = repmat("ns", np, 1);
    sig(pAdj < 0.05)  = "*";
    sig(pAdj < 0.01)  = "**";
    sig(pAdj < 0.001) = "***";
    D = table(Pair, z, pRaw, pAdj, sig);
end

function pAdj = holmAdjust(p)
% Holm-Bonferroni step-down adjusted p-values (monotone, capped at 1).
    p = p(:);
    [ps, idx] = sort(p, "ascend");
    m = numel(ps);
    adj = ps .* (m - (1:m).' + 1);
    adj = min(cummax(adj), 1);
    pAdj = zeros(size(p));
    pAdj(idx) = adj;
end

function yTopOut = sigBrackets(ax, phases, stats, yTop, yBot)
% Draw stacked significance brackets for the Dunn pairs with pAdj < 0.05 and
% return the y value the axis should reach to hold them. No significant pair (or
% no Dunn table) leaves the original view (yTop) unchanged.
    yTopOut = yTop;
    if ~isfield(stats, "dunn") || isempty(stats.dunn), return; end
    sig = stats.dunn(stats.dunn.pAdj < 0.05, :);
    if isempty(sig), return; end
    step = 0.09 * (yTop - yBot);
    for m = 1:height(sig)
        nums = sscanf(char(sig.Pair(m)), "P%d-P%d");
        xa = find(phases == nums(1), 1);
        xb = find(phases == nums(2), 1);
        if isempty(xa) || isempty(xb), continue; end
        yb = yTop + m*step;                       % stack upward, one level per pair
        plot(ax, [xa xa xb xb], [yb-0.3*step yb yb yb-0.3*step], "-", ...
            "Color", [.3 .3 .3], "LineWidth", 1, "HandleVisibility", "off");
        text(ax, (xa+xb)/2, yb, sig.sig(m), "HorizontalAlignment", "center", ...
            "VerticalAlignment", "bottom", "FontSize", 11, "Color", [.2 .2 .2]);
    end
    yTopOut = yTop + (height(sig)+0.6)*step;
end

function C = phaseColors(phases)
    base = [0.20 0.45 0.80;   % P1 blue
            0.90 0.55 0.10;   % P2 orange
            0.75 0.20 0.25;   % P3 red
            0.35 0.65 0.35];  % P4 green
    C = zeros(numel(phases),3);
    for i = 1:numel(phases)
        C(i,:) = base(mod(phases(i)-1, size(base,1))+1, :);
    end
end

function cm = turboSafe()
    try cm = turbo(256); catch, cm = parula(256); end
end
