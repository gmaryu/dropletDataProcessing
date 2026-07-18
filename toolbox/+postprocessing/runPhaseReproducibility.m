function out = runPhaseReproducibility(Ts, batchNames, opts)
%RUNPHASEREPRODUCIBILITY  Transfer-type phase reproducibility across batches.
%
% Fits a 3-component GMM on ONE representative batch's Cdk1 shape features, then
% APPLIES that fixed cluster geometry to every other (other-day) batch via a
% within-batch z-score (structure transfer, NOT a pooled fit; NOT absolute
% thresholds). Phases are numbered by CytoDistanceCorr (the only monotone-across-
% batches axis). The success gate is visual: an N/C-ratio vs Period scatter,
% coloured by phase, with droplet volume as marker size, that looks coherent on
% BOTH the representative and the transferred batches.
%
% The clustering features NEVER include N/C ratio, period, cycle number, volume
% or condition — those are Stage-B validation quantities shown only in the plot.
%
% INPUTS
%   Ts          : cell array of extractShapeFeatures output tables, one per batch
%   batchNames  : string array of batch labels, same length as Ts
%   opts (name-value):
%     .featNames : string array of feature columns to cluster on. The first axis
%                  numbers the phases and should be CytoDistanceCorr.
%                  default ["CytoDistanceCorr","InterphaseNucCytoRatioP90","TimeToHalfActivation_nuc"]
%     .repIdx    : index into Ts of the representative (fit) batch. default 1
%     .covarianceType : GMM covariance "diagonal"|"full"|"spherical". default
%                  "diagonal" (full-cov overfits orientation with small clusters).
%     .standardize : transfer standardization "fixed"|"withinBatch". default
%                  "fixed" (apply the rep batch's z-score stats; do NOT re-center
%                  per batch, which would erase real phase-composition differences).
%     .xVar      : scatter x column. default "InterphaseNCvolRatioMean" (N/C ratio)
%     .yVar      : scatter y column. default "CycleLength" (period)
%     .sizeVar   : marker-size column. default "InterphaseDropletVolMean" (volume)
%     .saveDir   : if set, saves the figure and the combined table there
%
% OUTPUT struct: .model (mu_,std_,gmm,phaseMap,featNames), .combined (one table,
%   all batches, with PhaseGMM + context columns), .fig (figure handle).

arguments
    Ts cell
    batchNames string
    opts.featNames string = ["CytoDistanceCorr","InterphaseNucCytoRatioP90","TimeToHalfActivation_nuc"]
    opts.repIdx (1,1) double = 1
    opts.covarianceType (1,1) string {mustBeMember(opts.covarianceType,["diagonal","full","spherical"])} = "diagonal"
    opts.standardize (1,1) string {mustBeMember(opts.standardize,["fixed","withinBatch"])} = "fixed"
    opts.xVar (1,1) string = "InterphaseNCvolRatioMean"
    opts.yVar (1,1) string = "CycleLength"
    opts.sizeVar (1,1) string = "InterphaseDropletVolMean"
    opts.saveDir string = ""
end

assert(numel(Ts) == numel(batchNames), "Ts and batchNames must have the same length.");
featNames = opts.featNames;
nB = numel(Ts);

% ---- fit on the representative batch ----
[Xrep, ~] = featureMatrix(Ts{opts.repIdx}, featNames);
model = fitPhaseModel(Xrep, featNames, opts.covarianceType);
fprintf("runPhaseReproducibility: fit on '%s' (n=%d), cov=%s, transfer standardize=%s, phases %s\n", ...
    batchNames(opts.repIdx), size(Xrep,1), opts.covarianceType, opts.standardize, mat2str(model.counts));

% ---- transfer to every batch and collect a combined table ----
parts = cell(nB,1);
for b = 1:nB
    T = Ts{b};
    [Xb, rowok] = featureMatrix(T, featNames);
    [phase, postConf] = applyPhaseModel(model, Xb, opts.standardize);

    tb = table();
    tb.BatchName = repmat(batchNames(b), sum(rowok), 1);
    tb.IsRepBatch = repmat(b == opts.repIdx, sum(rowok), 1);
    tb.PhaseGMM = phase;
    tb.PostConfidence = postConf;   % max GMM posterior (low = ambiguous/transitional)
    tb.(opts.xVar) = T.(opts.xVar)(rowok);
    tb.(opts.yVar) = T.(opts.yVar)(rowok);
    tb.(opts.sizeVar) = T.(opts.sizeVar)(rowok);
    if ismember("DropletID", string(T.Properties.VariableNames))
        tb.DropletID = string(T.DropletID(rowok));
    end
    if ismember("CycleInDroplet", string(T.Properties.VariableNames))
        tb.CycleInDroplet = T.CycleInDroplet(rowok);
    end
    parts{b} = tb;
end
combined = vertcat(parts{:});

% ---- plot: N/C ratio vs period, coloured by phase, size = volume ----
fig = plotReproducibilityGrid(combined, batchNames, opts);

% ---- save ----
if strlength(opts.saveDir) > 0
    if ~exist(opts.saveDir, "dir"), mkdir(opts.saveDir); end
    savefig(fig, fullfile(opts.saveDir, "phase_reproducibility.fig"));
    exportgraphics(fig, fullfile(opts.saveDir, "phase_reproducibility.png"), "Resolution", 200);
    writetable(combined, fullfile(opts.saveDir, "phase_reproducibility_cycles.csv"));
    % Save the fitted geometry so it can be transferred to future batches with
    % postprocessing.applyPhaseGMM (the unsupervised counterpart of
    % applyPhaseClassifier / supervised_phase_model.mat).
    save(fullfile(opts.saveDir, "phase_gmm_model.mat"), "model");
    fprintf("saved reproducibility outputs to %s\n", opts.saveDir);
end

out = struct("model", model, "combined", combined, "fig", fig);
end

% =====================================================================

function [X, rowok] = featureMatrix(T, featNames)
    missing = featNames(~ismember(featNames, string(T.Properties.VariableNames)));
    assert(isempty(missing), "Table is missing feature column(s): %s", strjoin(missing, ", "));
    X = nan(height(T), numel(featNames));
    for j = 1:numel(featNames)
        X(:,j) = T.(char(featNames(j)));
    end
    rowok = T.IsValidCycle & all(~isnan(X), 2);
    X = X(rowok, :);
end

function model = fitPhaseModel(X, featNames, covarianceType)
    % Fits the reference-frame model on the representative batch: z-score by the
    % rep batch's own stats, GMM(3), phases numbered by CytoDistanceCorr ascending.
    % Configurable features and covariance; no rule/agreement machinery.
    % Diagonal covariance is the default because full covariance overfits cluster
    % ORIENTATION when the smallest phase has few cycles, which was observed to let
    % the Phase-2 ellipse claim Phase-1-like tiny-nucleus cycles on transfer.
    mu_ = mean(X,1); sd_ = std(X,0,1); sd_(sd_==0) = 1;
    Xz = (X - mu_) ./ sd_;
    gm = fitgmdist(Xz, 3, "CovarianceType", covarianceType, "RegularizationValue", 1e-4, ...
        "Replicates", 50, "Options", statset("MaxIter", 1000));
    rawlbl = cluster(gm, Xz);

    anchorCol = find(featNames == "CytoDistanceCorr", 1);
    if isempty(anchorCol)
        warning("runPhaseReproducibility:noAnchor", ...
            "CytoDistanceCorr not among features; numbering phases by the first feature instead.");
        anchorCol = 1;
    end
    cm = arrayfun(@(c) median(X(rawlbl==c, anchorCol)), 1:3);
    [~, ord] = sort(cm, "ascend");
    phaseMap = zeros(3,1); for n = 1:3, phaseMap(ord(n)) = n; end

    phase = phaseMap(rawlbl);
    counts = [sum(phase==1), sum(phase==2), sum(phase==3)];
    model = struct("model", gm, "phaseMap", phaseMap, "mean_", mu_, "std_", sd_, ...
        "featNames", featNames, "anchorCol", anchorCol, "counts", counts);
end

function [phase, postConf] = applyPhaseModel(model, X, standardize)
    % Transfer the fixed cluster geometry to a new batch.
    %   "fixed"       : standardize with the REP batch's stored mean/std. Correct
    %                   when features are already cross-batch comparable in raw
    %                   units (cyto distance is measured against each batch's own
    %                   cyto-only reference; ratios and phase-fraction timings are
    %                   unit-free). A within-batch re-z-score would instead remove
    %                   the genuine phase-composition difference between batches and
    %                   push Phase-1-like cycles across the boundary.
    %   "withinBatch" : legacy structure transfer (re-z-score within this batch).
    if standardize == "fixed"
        mu_ = model.mean_; sd_ = model.std_;
    else
        mu_ = mean(X,1); sd_ = std(X,0,1); sd_(sd_==0) = 1;
    end
    Xz = (X - mu_) ./ sd_;
    P = posterior(model.model, Xz);
    [postConf, rawlbl] = max(P, [], 2);
    phase = model.phaseMap(rawlbl);
end

function fig = plotReproducibilityGrid(combined, batchNames, opts)
    phaseColors = [0.20 0.55 0.85;   % Phase 1
                   0.90 0.60 0.10;   % Phase 2
                   0.80 0.25 0.30];  % Phase 3
    nB = numel(batchNames);

    sz = combined.(opts.sizeVar);
    szScaled = rescaleMarker(sz);

    fig = figure("Name", "Phase reproducibility (N/C vs period)", "Color", "w");
    tl = tiledlayout(fig, "flow", "TileSpacing", "compact", "Padding", "compact");

    for b = 1:nB
        ax = nexttile(tl); hold(ax, "on");
        m = combined.BatchName == batchNames(b);
        for p = 1:3
            mp = m & combined.PhaseGMM == p;
            scatter(ax, combined.(opts.xVar)(mp), combined.(opts.yVar)(mp), ...
                szScaled(mp), phaseColors(p,:), "filled", ...
                "MarkerFaceAlpha", 0.6, "MarkerEdgeColor", "none");
        end
        isRep = any(combined.IsRepBatch(m));
        ttl = batchNames(b); if isRep, ttl = ttl + " (fit)"; end
        title(ax, ttl, "Interpreter", "none");
        xlabel(ax, opts.xVar, "Interpreter", "none");
        ylabel(ax, opts.yVar, "Interpreter", "none");
        grid(ax, "on"); box(ax, "on");
        xscale('log');
    end

    lh = gobjects(3,1);
    for p = 1:3
        lh(p) = scatter(nan, nan, 36, phaseColors(p,:), "filled");
    end
    legend(lh, ["Phase 1","Phase 2","Phase 3"], "Orientation", "horizontal", ...
        "Location", "southoutside");
    title(tl, sprintf("Transfer-type phase reproducibility  (marker size \\propto %s)", opts.sizeVar), ...
        "Interpreter", "tex");
end

function s = rescaleMarker(v)
    lo = prctile(v, 5); hi = prctile(v, 95);
    if ~(hi > lo), s = repmat(36, size(v)); return; end
    s = 12 + 60 * min(max((v - lo) / (hi - lo), 0), 1);
    s(isnan(s)) = 12;
end
