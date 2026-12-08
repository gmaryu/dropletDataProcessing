function out = plotDNAReplicationThreshold(phaseTbl, Ts, dataSets, batchNames, opts)
%PLOTDNAREPLICATIONTHRESHOLD  Does DNA replication switch ON/OFF at a consistent
% nuclear volume or N/C volume ratio? Quantifies the switch point of the per-cycle
% DNA fold change against interphase nuclear volume vs N/C ratio, per Cdk1 phase.
%
% DNA fold change vs geometry is inverted-U shaped: replication is low at small
% nuclei / low N/C, peaks in the middle, and declines again at large nuclei.
% There are therefore two edges:
%   ON  edge  - replication turning on   (default phases: P1)   -> response = FC>=thr
%   OFF edge  - replication ceasing/arrest(default phases: P2,P3)-> response = FC< thr
% For each edge and each predictor (log10 nuclear volume, N/C ratio) a logistic
% regression gives the 50%% switch value (in natural units) and an AUC (how
% consistently that single value separates the two states). A higher AUC and a
% tighter bootstrap CI mean a more reproducible threshold; comparing nuclear
% volume vs N/C ratio AUC says which geometry variable sets the switch.
%
% Runs on ONE condition (batches are pooled). To compare conditions, call it once
% per condition with a distinct opts.conditionName and vertcat the .thresholds
% tables:
%   a = visualization.plotDNAReplicationThreshold(predA, TA, dsA, bnA, conditionName="ctrl");
%   b = visualization.plotDNAReplicationThreshold(predB, TB, dsB, bnB, conditionName="CHIR124");
%   compare = [a.thresholds; b.thresholds];
%
% INPUTS  (same as visualization.plotDNAReplicationRelations, whose join it reuses)
%   phaseTbl   : labelled-cycle table (DropletID, CycleInDroplet, phase column).
%   Ts         : extractShapeFeatures table, or cell array (one per batch).
%   dataSets   : dataSet struct (needs .cycle with DNA_FC_CYCLE), or cell array.
%   batchNames : string array of batch labels.
%   opts (name-value)
%     .phaseCol      : phase column. default "PhasePred"
%     .dnaMetric     : "foldChange" (default) | "rate"
%     .fcThreshold   : replicating if DNA metric >= this. default 1.3
%     .onPhases      : phases forming the ON edge.  default 1
%     .offPhases     : phases forming the OFF edge. default [2 3]
%     .conditionName : label carried into .thresholds and the figure. default ""
%     .nBoot         : bootstrap resamples for threshold/AUC CIs. default 0 (off)
%     .cycleTable    : precomputed joined table (e.g. from
%                      plotDNAReplicationRelations) to skip the join. default []
%     .plot          : draw the figure. default true
%     .saveDir       : if set, saves png+fig and the thresholds CSV
%
% OUTPUT struct
%   .thresholds : table, one row per (Edge, Predictor):
%                 Condition Edge Predictor N Npos Threshold ThreshLo ThreshHi
%                 AUC AUCLo AUCHi (Lo/Hi are bootstrap 2.5/97.5 pct, NaN if nBoot=0)
%   .cycleTable : the joined valid-cycle table used
%   .fig        : figure handle (if plotted)

arguments
    phaseTbl table
    Ts
    dataSets
    batchNames string = "batch1"
    opts.phaseCol (1,1) string = "PhasePred"
    opts.dnaMetric (1,1) string {mustBeMember(opts.dnaMetric,["foldChange","rate"])} = "foldChange"
    opts.fcThreshold (1,1) double = 1.3
    opts.onPhases (1,:) double = 1
    opts.offPhases (1,:) double = [2 3]
    opts.conditionName (1,1) string = ""
    opts.nBoot (1,1) double = 0
    opts.cycleTable = []
    opts.plot (1,1) logical = true
    opts.saveDir string = ""
end

% ---- joined valid-cycle table (reuse the sibling function's join) ----
if isempty(opts.cycleTable)
    r = visualization.plotDNAReplicationRelations(phaseTbl, Ts, dataSets, batchNames, ...
        "phaseCol", opts.phaseCol, "dnaMetric", opts.dnaMetric, ...
        "phasesToShow", unique([opts.onPhases opts.offPhases]), "plot", false);
    J = r.cycleTable;
else
    J = opts.cycleTable;
    need = ["DNA","NCvolRatio","NucVol","Phase"];
    miss = need(~ismember(need, string(J.Properties.VariableNames)));
    assert(isempty(miss), "cycleTable missing column(s): %s", strjoin(miss, ", "));
end

% ---- predictor definitions (natural-unit transform + label) ----
preds = struct( ...
    "name",  {"nucVol", "ncRatio"}, ...
    "get",   {@(T) log10(T.NucVol), @(T) T.NCvolRatio}, ...
    "toNat", {@(v) 10.^v,           @(v) v}, ...
    "unit",  {"um3",                ""}, ...
    "label", {"nuclear volume (\mum^3)", "N/C volume ratio"}, ...
    "logx",  {true,                 false});

% ---- edge definitions ----
edges = struct( ...
    "name",     {"ON", "OFF"}, ...
    "phases",   {opts.onPhases, opts.offPhases}, ...
    "arrested", {false, true}, ...          % OFF models P(arrested) = FC < thr
    "respName", {"replicating (FC>=thr)", "arrested (FC<thr)"});

% ---- fit every edge x predictor ----
rows = {};
fits = struct([]);   % keep fits for plotting
for e = 1:numel(edges)
    sel = ismember(J.Phase, edges(e).phases);
    Je  = J(sel,:);
    y   = double(Je.DNA >= opts.fcThreshold);
    if edges(e).arrested, y = 1 - y; end       % response = arrested
    for p = 1:numel(preds)
        x = preds(p).get(Je);
        ok = isfinite(x) & isfinite(y);
        [thr, auc, thrCI, aucCI, b] = fitSwitch(x(ok), y(ok), preds(p).toNat, opts.nBoot);
        rows(end+1,:) = {opts.conditionName, string(edges(e).name), string(preds(p).name), ...
            nnz(ok), sum(y(ok)==1), thr, thrCI(1), thrCI(2), auc, aucCI(1), aucCI(2)}; %#ok<AGROW>
        fits(e,p).b = b; fits(e,p).thr = thr; fits(e,p).auc = auc;
        fits(e,p).x = x(ok); fits(e,p).y = y(ok);
    end
end
thresholds = cell2table(rows, "VariableNames", ...
    {'Condition','Edge','Predictor','N','Npos','Threshold','ThreshLo','ThreshHi','AUC','AUCLo','AUCHi'});

out = struct("thresholds", thresholds, "cycleTable", J);

% ---- report ----
if strlength(opts.conditionName) > 0, fprintf("[%s] ", opts.conditionName); end
fprintf("DNA-replication switch (FC threshold = %.2f)\n", opts.fcThreshold);
disp(thresholds);

% ---- plot ----
if opts.plot
    out.fig = drawFigure(fits, edges, preds, opts);
end

% ---- save ----
if strlength(opts.saveDir) > 0
    if ~exist(opts.saveDir, "dir"), mkdir(opts.saveDir); end
    tag = "";
    if strlength(opts.conditionName) > 0, tag = "_" + matlab.lang.makeValidName(opts.conditionName); end
    writetable(thresholds, fullfile(opts.saveDir, "dna_replication_thresholds" + tag + ".csv"));
    if opts.plot && isfield(out, "fig")
        out.fig.Renderer = "painters";                             % vector renderer (opengl would rasterise)
        exportgraphics(out.fig, fullfile(opts.saveDir, "dna_replication_thresholds" + tag + ".pdf"), "ContentType","vector");  % Illustrator-editable master
        exportgraphics(out.fig, fullfile(opts.saveDir, "dna_replication_thresholds" + tag + ".png"), "Resolution", 200);       % raster preview
        savefig(out.fig, fullfile(opts.saveDir, "dna_replication_thresholds" + tag + ".fig"));
    end
    fprintf("saved to %s\n", opts.saveDir);
end
end

% =====================================================================
function [thr, auc, thrCI, aucCI, b] = fitSwitch(x, y, toNat, nBoot)
% Logistic fit y~x; 50% switch value in natural units + AUC, with optional
% bootstrap percentile CIs. Warnings (perfect separation) are silenced per fit.
    [thr, auc, b] = oneFit(x, y, toNat);
    thrCI = [NaN NaN]; aucCI = [NaN NaN];
    if nBoot >= 20 && numel(y) >= 10
        tb = nan(nBoot,1); ab = nan(nBoot,1);
        n = numel(y);
        for k = 1:nBoot
            idx = randi(n, n, 1);
            if numel(unique(y(idx))) < 2, continue; end
            [tb(k), ab(k)] = oneFit(x(idx), y(idx), toNat);
        end
        thrCI = prctile(tb, [2.5 97.5]);
        aucCI = prctile(ab, [2.5 97.5]);
    end
end

function [thr, auc, b] = oneFit(x, y, toNat)
    thr = NaN; auc = NaN; b = [NaN; NaN];
    if numel(unique(y)) < 2 || numel(y) < 3, return; end
    ws = warning("off", "all"); cleanup = onCleanup(@() warning(ws));
    try
        b = glmfit(x, y, "binomial");
        if abs(b(2)) > 0, thr = toNat(-b(1)/b(2)); end
    catch
    end
    try
        [~,~,~,auc] = perfcurve(y, x, 1);
        if auc < 0.5, auc = 1 - auc; end   % direction-free separability
    catch
    end
end

% =====================================================================
function fig = drawFigure(fits, edges, preds, opts)
    nE = numel(edges); nP = numel(preds);
    fig = figure("Color", "w", "Position", [80 80 520*nP 380*nE]);
    ttl = "DNA-replication switch vs nuclear volume / N/C ratio";
    if strlength(opts.conditionName) > 0, ttl = opts.conditionName + ":  " + ttl; end
    tl = tiledlayout(fig, nE, nP, "TileSpacing", "compact", "Padding", "compact");
    title(tl, ttl, "FontWeight", "bold");

    for e = 1:nE
        for p = 1:nP
            ax = nexttile(tl, (e-1)*nP + p); hold(ax, "on");
            ax.Toolbar.Visible = "off";   % keep the interactive toolbar out of exports
            F = fits(e,p);
            % jittered binary response
            jit = (rand(numel(F.y),1)-0.5)*0.08;
            xnat = preds(p).toNat(F.x);
            scatter(ax, xnat, F.y + jit, 12, [.5 .5 .5], "filled", "MarkerFaceAlpha", 0.4);
            % logistic curve
            if all(isfinite(F.b))
                xg = linspace(min(F.x), max(F.x), 100);
                yg = glmval(F.b, xg, "logit");
                plot(ax, preds(p).toNat(xg), yg, "-", "Color", [0 .45 .74], "LineWidth", 2);
            end
            if isfinite(F.thr)
                xline(ax, F.thr, "r--", thrLabel(F.thr, preds(p).unit), "LineWidth", 1.5);
            end
            yline(ax, 0.5, ":", "Color", [.6 .6 .6]);
            if preds(p).logx, set(ax, "XScale", "log"); end
            ylim(ax, [-0.15 1.15]);
            xlabel(ax, "Interphase " + preds(p).label);
            ylabel(ax, "P(" + edges(e).respName + ")");
            title(ax, sprintf("%s edge  |  %s  (AUC = %.2f)", edges(e).name, preds(p).name, F.auc));
        end
    end
end

function s = thrLabel(thr, unit)
    if thr >= 1e4
        s = sprintf("%.0fk %s", thr/1e3, unit);
    elseif thr >= 1
        s = sprintf("%.0f %s", thr, unit);
    else
        s = sprintf("%.4f", thr);
    end
end
