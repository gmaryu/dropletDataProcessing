function out = makeDatePhasePanel(raw, model, opts)
%MAKEDATEPHASEPANEL  Stage 2: score ONE date with the trained model and draw one paper panel.
%
% Takes a single batch's raw inputs (from postprocessing.loadPostprocessedBatch),
% extracts Cdk1 shape features, applies the ALREADY-TRAINED supervised phase model
% (postprocessing.applyPhaseClassifier — no refitting), and draws a single clean
% N/C-ratio vs period panel coloured by predicted phase. One call = one figure for
% one condition, so each per-date driver in scripts/<yymmdd>/ calls it once.
%
% USAGE (from a scripts/<yymmdd>/ driver — see the per-date template)
%   B     = postprocessing.loadPostprocessedBatch(root, experiment, matFile, signalCol, ...
%                                                 "DatasetVar","inhibitor_nuc");
%   S     = load(modelFile, "model");
%   out   = visualization.makeDatePhasePanel(B, S.model, "batchName","20240926_CHIR1", "saveDir",panelDir);
%
% INPUTS
%   raw   : struct(nucData, dataSet, traceInfo, refPath) for this date
%   model : the .model field from supervised_phase_model.mat
%   opts (name-value):
%     .batchName        : label for the title / applyPhaseClassifier
%     .xVar/.yVar/.sizeVar : scatter columns (defaults: N/C ratio, period, droplet vol)
%     .showTransitional : draw low-confidence cycles as open grey markers. default true
%     .markExtrapolated : outline cycles outside the training space (Novelty). default true
%     .saveDir          : if set, writes <batchName>_phase_panel.pdf/.png/.fig there
%
% OUTPUT struct: .T (features), .pred (applyPhaseClassifier table), .fig, .ax

arguments
    raw struct
    model struct
    opts.batchName (1,1) string = ""
    opts.xVar (1,1) string = "InterphaseNCvolRatioMean"
    opts.yVar (1,1) string = "CycleLength"
    opts.sizeVar (1,1) string = "InterphaseDropletVolMean"
    opts.showTransitional (1,1) logical = true
    opts.markExtrapolated (1,1) logical = true
    opts.saveDir string = ""
end

phaseColors = [0.267 0.005 0.329;    % Phase 1
               0.128 0.567 0.551;    % Phase 2
               0.993 0.906 0.144];   % Phase 3

% ---- extract features + apply the trained model (no refit) ----
T = postprocessing.extractShapeFeatures(raw.nucData, raw.dataSet, raw.traceInfo, raw.refPath);
pred = postprocessing.applyPhaseClassifier(T, model, "batchName", opts.batchName, ...
    "xVar", opts.xVar, "yVar", opts.yVar, "sizeVar", opts.sizeVar);

% ---- single panel: N/C ratio vs period, coloured by predicted phase ----
sz  = rescaleMarker(pred.(opts.sizeVar));
fig = figure("Name", "Phase panel — " + opts.batchName, "Color", "w", ...
    "Units", "centimeters", "Position", [2 2 8 7]);
ax  = axes(fig); hold(ax, "on");

for p = 1:3
    m = pred.PhasePred == p;
    if opts.showTransitional, m = m & ~pred.Transitional; end
    scatter(ax, pred.(opts.xVar)(m), pred.(opts.yVar)(m), sz(m), phaseColors(p,:), ...
        "filled", "MarkerFaceAlpha", 0.6, "MarkerEdgeColor", "none");
end
if opts.showTransitional
    mt = pred.Transitional;
    scatter(ax, pred.(opts.xVar)(mt), pred.(opts.yVar)(mt), sz(mt), [0.5 0.5 0.5], ...
        "o", "MarkerEdgeColor", [0.45 0.45 0.45], "LineWidth", 0.5);
end
if opts.markExtrapolated && any(pred.IsExtrapolated)
    me = pred.IsExtrapolated;
    scatter(ax, pred.(opts.xVar)(me), pred.(opts.yVar)(me), sz(me), "k", ...
        "o", "MarkerEdgeColor", "k", "LineWidth", 0.8);   % outside training space
end

set(ax, "XScale", "log"); grid(ax, "on"); box(ax, "on"); axis(ax, "square");
xlabel(ax, opts.xVar, "Interpreter", "none");
ylabel(ax, opts.yVar, "Interpreter", "none");
title(ax, opts.batchName, "Interpreter", "none");

lh = gobjects(3, 1);
for p = 1:3, lh(p) = scatter(ax, nan, nan, 36, phaseColors(p,:), "filled"); end
legend(ax, lh, ["Phase 1", "Phase 2", "Phase 3"], "Location", "northeast", ...
    "Box", "off", "FontSize", 8);

% ---- save ----
if strlength(opts.saveDir) > 0
    if ~exist(opts.saveDir, "dir"), mkdir(opts.saveDir); end
    stem = matlab.lang.makeValidName(opts.batchName);
    if strlength(opts.batchName) == 0, stem = "phase_panel"; end
    fig.Renderer = "painters";                                 % vector renderer (opengl would rasterise)
    exportgraphics(fig, fullfile(opts.saveDir, stem + "_phase_panel.pdf"), "ContentType", "vector");  % Illustrator-editable master
    exportgraphics(fig, fullfile(opts.saveDir, stem + "_phase_panel.png"), "Resolution", 300);        % raster preview
    savefig(fig, fullfile(opts.saveDir, stem + "_phase_panel.fig"));
    fprintf("saved panel for %s to %s\n", opts.batchName, opts.saveDir);
end

out = struct("T", T, "pred", pred, "fig", fig, "ax", ax);
end

% =====================================================================

function s = rescaleMarker(v)
% marker area ∝ droplet volume, clipped to the 5-95 percentile range
    lo = prctile(v, 5); hi = prctile(v, 95);
    if ~(hi > lo), s = repmat(36, size(v)); return; end
    s = 12 + 60 * min(max((v - lo) / (hi - lo), 0), 1);
    s(isnan(s)) = 12;
end
