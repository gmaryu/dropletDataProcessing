function out = plotDNAReplicationSetpoint(phaseTbl, Ts, dataSets, batchNames, opts)
%PLOTDNAREPLICATIONSETPOINT  Is the DNA-replication ON switch a batch-invariant
% nuclear-volume set-point? Fits the ON switch per batch AND pooled, then shows
% whether the per-batch switch volumes cluster despite very different nuclear-size
% ranges between batches.
%
% Motivation: within a batch the DNA fold change turns ON (crosses FC>=fcThreshold)
% as the interphase nucleus grows past a volume threshold (see
% plotDNAReplicationThreshold). If that threshold is an ABSOLUTE set-point it
% should sit at the same nuclear volume in every batch, even when the batches'
% typical nuclear sizes differ by an order of magnitude. This function tests that
% by overlaying the per-batch ON thresholds (with bootstrap CI) on a common axis.
%
% A batch whose ENTIRE nuclear-size range lies above the set-point cannot locate
% the threshold (no cells straddle it -> replication is uniformly ON, AUC ~ 0.5,
% CI explodes). That is the expected signature of an absolute set-point, not a
% failure, so such batches are auto-flagged Identifiable=false and shown as "N.D."
% rather than being dropped silently.
%
% INPUTS  (same shape as visualization.plotDNAReplicationThreshold; multi-batch)
%   phaseTbl   : combined labelled-cycle table across batches (BatchName,
%                DropletID, CycleInDroplet + phase column).
%   Ts         : cell array of extractShapeFeatures tables, one per batch.
%   dataSets   : cell array of dataSet structs (each .cycle has DNA_FC_CYCLE).
%   batchNames : string array of batch labels (aligned with Ts / dataSets).
%   opts (name-value)
%     .phaseCol     : phase column. default "PhasePred"
%     .dnaMetric    : "foldChange" (default) | "rate"
%     .fcThreshold  : replicating if DNA metric >= this. default 1.3
%     .onPhases     : phases forming the ON edge. default 1
%     .offPhases    : phases forming the OFF edge. default [2 3]
%     .predictor    : geometry axis to profile, "nucVol" (default) | "ncRatio"
%     .minAUC       : batch counts as identifiable if ON AUC >= this. default 0.65
%     .maxCIratio   : and if ThreshHi/ThreshLo <= this (finite CI). default 50
%     .nBoot        : bootstrap resamples for CIs. default 300
%     .embryoBand   : [lo hi] reference band drawn on both panels (e.g. in-vivo
%                     nuclear-size range). default [] (none)
%     .embryoLabel  : label for that band. default "in-vivo range"
%     .plot         : draw the figure. default true
%     .saveDir      : if set, saves png+fig and the perBatch CSV
%
% OUTPUT struct
%   .perBatch  : table, one row per batch: Batch, NucVolMedian, Threshold,
%                ThreshLo, ThreshHi, AUC, Npos, N, FracBelowSetpoint,
%                FracReplicating, Identifiable.
%   .pooled    : one-row table with the pooled ON threshold + CI (the set-point).
%   .setpoint  : scalar pooled ON threshold (natural units).
%   .cycleTable: pooled joined valid-cycle table.
%   .fig       : figure handle (if plotted).
%
% USAGE
%   S  = out_Summary.sup.combined;                 % combined predictions
%   ds = cellfun(@(r) r.dataSet, raw, "uni", 0);   % dataSet per batch
%   out = visualization.plotDNAReplicationSetpoint(S, Ts, ds, batchNames, ...
%           embryoBand=[8000 30000], embryoLabel="embryo st.1-8", saveDir="...");

arguments
    phaseTbl table
    Ts cell
    dataSets cell
    batchNames string
    opts.phaseCol (1,1) string = "PhasePred"
    opts.dnaMetric (1,1) string {mustBeMember(opts.dnaMetric,["foldChange","rate"])} = "foldChange"
    opts.fcThreshold (1,1) double = 1.3
    opts.onPhases (1,:) double = 1
    opts.offPhases (1,:) double = [2 3]
    opts.predictor (1,1) string {mustBeMember(opts.predictor,["nucVol","ncRatio"])} = "nucVol"
    opts.minAUC (1,1) double = 0.65
    opts.maxCIratio (1,1) double = 50
    opts.nBoot (1,1) double = 300
    opts.embryoBand (1,:) double = []
    opts.embryoLabel (1,1) string = "in-vivo range"
    opts.plot (1,1) logical = true
    opts.saveDir string = ""
end

nB = numel(Ts);
assert(numel(dataSets) == nB && numel(batchNames) == nB, ...
    "Ts, dataSets and batchNames must have the same length.");

thrArgs = {"phaseCol", opts.phaseCol, "dnaMetric", opts.dnaMetric, ...
    "fcThreshold", opts.fcThreshold, "onPhases", opts.onPhases, ...
    "offPhases", opts.offPhases, "nBoot", opts.nBoot, "plot", false};

% ---- pooled fit (one join; its cycleTable is reused per batch) ----
pooledOut = visualization.plotDNAReplicationThreshold(phaseTbl, Ts, dataSets, batchNames, ...
    thrArgs{:}, "conditionName", "pooled");
J = pooledOut.cycleTable;                       % carries BatchName / Phase / NucVol / NCvolRatio / DNA
pooled = pickRow(pooledOut.thresholds, "ON", opts.predictor);
setpoint = pooled.Threshold;

% ---- per-batch fits, reusing the pooled join by subsetting its cycleTable ----
rows = cell(nB,1);
for b = 1:nB
    bn = string(batchNames(b));
    Jb = J(J.BatchName == bn, :);
    if isempty(Jb)
        rows{b} = batchRow(bn, NaN, nan(1,6), false, NaN, NaN); continue;
    end
    tb = visualization.plotDNAReplicationThreshold(phaseTbl, Ts, dataSets, bn, ...
        thrArgs{:}, "conditionName", bn, "cycleTable", Jb);
    r = pickRow(tb.thresholds, "ON", opts.predictor);
    ok = r.AUC >= opts.minAUC && isfinite(r.ThreshLo) && r.ThreshLo > 0 && ...
         (r.ThreshHi / r.ThreshLo) <= opts.maxCIratio;
    onCells = ismember(Jb.Phase, opts.onPhases);
    fracBelow = mean(pickPred(Jb(onCells,:), opts.predictor) < setpoint);
    fracRepl  = mean(Jb.DNA(onCells) >= opts.fcThreshold);
    nvMed = median(pickPred(Jb(onCells,:), opts.predictor));
    rows{b} = batchRow(bn, nvMed, [r.Threshold r.ThreshLo r.ThreshHi r.AUC r.Npos r.N], ...
        ok, fracBelow, fracRepl);
end
perBatch = vertcat(rows{:});

out = struct("perBatch", perBatch, "pooled", pooled, "setpoint", setpoint, ...
    "cycleTable", J, "predictor", opts.predictor);

% ---- report ----
unit = "um3"; if opts.predictor == "ncRatio", unit = "N/C"; end
fprintf("== DNA-replication ON set-point (%s) ==\n", opts.predictor);
fprintf("pooled set-point = %.4g %s  [%.4g - %.4g]  (AUC %.2f, n=%d)\n", ...
    setpoint, unit, pooled.ThreshLo, pooled.ThreshHi, pooled.AUC, pooled.N);
disp(perBatch);
idn = perBatch(perBatch.Identifiable, :);
if height(idn) >= 2
    fprintf("identifiable batches: nucVol median spans %.3gx, ON threshold spans %.3gx\n", ...
        max(idn.NucVolMedian)/min(idn.NucVolMedian), max(idn.Threshold)/min(idn.Threshold));
end

% ---- plot ----
if opts.plot
    out.fig = drawFigure(J, perBatch, pooled, opts);
end

% ---- save ----
if strlength(opts.saveDir) > 0
    if ~exist(opts.saveDir, "dir"), mkdir(opts.saveDir); end
    writetable(perBatch, fullfile(opts.saveDir, "dna_replication_setpoint.csv"));
    if opts.plot && isfield(out, "fig")
        out.fig.Renderer = "painters";                             % vector renderer (opengl would rasterise)
        exportgraphics(out.fig, fullfile(opts.saveDir, "dna_replication_setpoint.pdf"), "ContentType","vector");  % Illustrator-editable master
        exportgraphics(out.fig, fullfile(opts.saveDir, "dna_replication_setpoint.png"), "Resolution", 200);       % raster preview
        savefig(out.fig, fullfile(opts.saveDir, "dna_replication_setpoint.fig"));
    end
    fprintf("saved to %s\n", opts.saveDir);
end
end

% =====================================================================
function r = pickRow(thrTbl, edge, predictor)
% One threshold row for an (edge, predictor) pair.
    predName = "nucVol"; if predictor == "ncRatio", predName = "ncRatio"; end
    r = thrTbl(thrTbl.Edge == edge & thrTbl.Predictor == predName, :);
    r = r(1,:);
end

function v = pickPred(Jb, predictor)
% The predictor values (natural units) for the rows in Jb.
    if predictor == "ncRatio", v = Jb.NCvolRatio; else, v = Jb.NucVol; end
    v = v(v > 0);
end

function T = batchRow(bn, nvMed, vals, ok, fracBelow, fracRepl)
% vals = [Threshold ThreshLo ThreshHi AUC Npos N]
    T = table(bn, nvMed, vals(1), vals(2), vals(3), vals(4), vals(5), vals(6), ...
        fracBelow, fracRepl, ok, ...
        'VariableNames', {'Batch','NucVolMedian','Threshold','ThreshLo','ThreshHi', ...
        'AUC','Npos','N','FracBelowSetpoint','FracReplicating','Identifiable'});
end

% =====================================================================
function fig = drawFigure(J, perBatch, pooled, opts)
    % order batches by their median predictor value
    [~, ord] = sort(perBatch.NucVolMedian);
    P = perBatch(ord, :);
    setpoint = pooled.Threshold; band = [pooled.ThreshLo pooled.ThreshHi];
    predIsVol = opts.predictor == "nucVol";
    axLbl = "Interphase nuclear volume (\mum^3)";
    if ~predIsVol, axLbl = "Interphase N/C volume ratio"; end
    onLbl = "P" + strjoin(string(opts.onPhases), "+");

    fig = figure("Color", "w", "Position", [80 80 1200 540]);
    tl = tiledlayout(fig, 1, 2, "TileSpacing", "compact", "Padding", "compact");
    title(tl, sprintf("DNA-replication ON set-point across %d batches", height(P)), "FontWeight", "bold");

    % (A) per-batch ON-phase size distribution vs pooled set-point band
    ax = nexttile(tl, 1); hold(ax, "on"); ax.Toolbar.Visible = "off";
    if predIsVol, set(ax, "YScale", "log"); end
    n = height(P);
    patch(ax, [0.3 n+0.7 n+0.7 0.3], [band(1) band(1) band(2) band(2)], [1 0.85 0.85], ...
        "EdgeColor", "none", "FaceAlpha", 0.7);
    text(ax, 0.35, setpoint, " pooled set-point", "Color", [0.7 0 0], ...
        "VerticalAlignment", "bottom", "FontSize", 9);
    for i = 1:n
        sel = J.BatchName == P.Batch(i) & ismember(J.Phase, opts.onPhases);
        v = pickPredJ(J(sel,:), opts.predictor);
        scatter(ax, i + (rand(numel(v),1)-0.5)*0.32, v, 7, [.6 .6 .6], "filled", "MarkerFaceAlpha", 0.3);
        line(ax, [i-0.3 i+0.3], [median(v) median(v)], "Color", "k", "LineWidth", 2);
        if P.Identifiable(i)
            errorbar(ax, i, P.Threshold(i), P.Threshold(i)-P.ThreshLo(i), P.ThreshHi(i)-P.Threshold(i), ...
                "o", "Color", [0.85 0.1 0.1], "MarkerFaceColor", [0.85 0.1 0.1], ...
                "LineWidth", 1.8, "MarkerSize", 7, "CapSize", 9);
        else
            text(ax, i, band(2)*2.5, {"thr N.D.","(batch","above s.p.)"}, ...
                "HorizontalAlignment", "center", "Color", [0.4 0.4 0.4], "FontSize", 8);
        end
    end
    xlim(ax, [0.4 n+0.6]);
    drawEmbryo(ax, opts, "y");
    ax.XTick = 1:n; ax.XTickLabel = P.Batch + " (" + round(P.NucVolMedian) + ")"; ax.XTickLabelRotation = 20;
    ylabel(ax, axLbl);
    title(ax, sprintf("%s size (grey/median black) vs ON switch (red \\pm95%% CI)", onLbl));

    % (B) forest of identifiable thresholds + pooled
    ax = nexttile(tl, 2); hold(ax, "on"); ax.Toolbar.Visible = "off";
    if predIsVol, set(ax, "XScale", "log"); end
    Pid = P(P.Identifiable, :);
    thr = [Pid.Threshold; setpoint];
    lo  = [Pid.ThreshLo;  pooled.ThreshLo];
    hi  = [Pid.ThreshHi;  pooled.ThreshHi];
    auc = [Pid.AUC;       pooled.AUC];
    labs = [Pid.Batch; "POOLED"];
    m = numel(thr);
    drawEmbryo(ax, opts, "x", m);
    for i = 1:m
        cc = [0.2 0.2 0.7]; if i == m, cc = [0.85 0.1 0.1]; end
        errorbar(ax, thr(i), i, thr(i)-lo(i), hi(i)-thr(i), "horizontal", ...
            "o", "Color", cc, "MarkerFaceColor", cc, "LineWidth", 1.8, "MarkerSize", 7, "CapSize", 9);
        text(ax, hi(i)*1.06, i, sprintf("AUC %.2f", auc(i)), "FontSize", 9, "Color", cc);
    end
    ylim(ax, [0.3 m+0.9]); ax.YTick = 1:m; ax.YTickLabel = labs;
    if predIsVol
        ax.XScale = "log";                       % set last: errorbar() can reset the scale
        xlim(ax, [min(lo)*0.7, max(hi)*1.4]);
    end
    xlabel(ax, "ON switch " + string(axLbl));
    title(ax, "Identifiable ON thresholds (cluster \Rightarrow set-point)");
end

function v = pickPredJ(Jrows, predictor)
    if predictor == "ncRatio", v = Jrows.NCvolRatio; else, v = Jrows.NucVol; end
    v = v(v > 0);
end

function drawEmbryo(ax, opts, orient, m)
% Shade the optional in-vivo reference band along y (panel A) or x (panel B).
    if numel(opts.embryoBand) ~= 2, return; end
    e = opts.embryoBand; g = [0.85 0.9 0.85];
    if orient == "y"
        xl = xlim(ax);
        patch(ax, [xl(1) xl(2) xl(2) xl(1)], [e(1) e(1) e(2) e(2)], g, "EdgeColor", "none", "FaceAlpha", 0.4);
    else
        patch(ax, [e(1) e(2) e(2) e(1)], [0.3 0.3 m+0.7 m+0.7], g, "EdgeColor", "none", "FaceAlpha", 0.5);
        text(ax, sqrt(prod(e)), m+0.6, opts.embryoLabel, "HorizontalAlignment", "center", ...
            "Color", [0.2 0.5 0.2], "FontSize", 9);
    end
end
