function out = makePhaseClassificationSummary(Ts, batchNames, labels, repRaw, opts)
%MAKEPHASECLASSIFICATIONSUMMARY  One summary figure for the Cdk1 3-phase classifier.
%
% Builds a multi-panel figure summarising the classifier:
%   (1) N/C ratio vs period coloured by phase, for BOTH the supervised (LDA) and
%       unsupervised (GMM) models.
%   (2) Cytoplasm-only reference vs a representative cycle from each phase, to
%       visualise what CytoDistanceCorr measures (P1 tracks the reference, P3
%       departs from it).
%   (3) GMM model-selection: BIC (elbow) and silhouette (peak) vs k, showing k=3.
%   (4) Leave-one-batch-out confusion matrix of the supervised classifier.
%
% USAGE
%   repRaw = struct('nucData',nucData20240926,'dataSet',dataSet20240926, ...
%                   'traceInfo',traceInfo20240926,'refPath',refPath20240926);
%   visualization.makePhaseClassificationSummary(Ts, batchNames, labels, repRaw);
%
% INPUTS
%   Ts,batchNames,labels : as for postprocessing.runPhaseClassifierSupervised
%   repRaw : struct(nucData,dataSet,traceInfo,refPath) for the representative
%            batch, used for panel 2 (needs the phase-resampled waveforms + the
%            cytoplasm-only reference template).
%   opts (name-value): featNamesSup, featNamesGMM, repIdx, xVar, yVar, saveDir.
%
% OUTPUT struct: .sup (supervised result), .gmm (unsupervised result),
%   .kselect (k, BIC, silhouette), .fig.
%
% SAVED MODELS (when opts.saveDir is set) — reuse on a NEW dataset without refit:
%   supervised_phase_model.mat      variables: model, lobo
%   phase_gmm_model.mat             variable : model
%   phase_classification_models.mat variables: supModel, supLobo, gmmModel, meta
% Apply them to a new batch (needs its OWN cytoplasm-only reference):
%   Tnew = postprocessing.extractShapeFeatures(nucDataNew,dataSetNew,traceInfoNew,refPathNew);
%   S = load(fullfile(saveDir,"supervised_phase_model.mat"),"model");
%   G = load(fullfile(saveDir,"phase_gmm_model.mat"),"model");
%   predSup = postprocessing.applyPhaseClassifier(Tnew, S.model, "batchName","20261101_new");
%   predGMM = postprocessing.applyPhaseGMM       (Tnew, G.model, "batchName","20261101_new");

arguments
    Ts cell
    batchNames string
    labels table
    repRaw struct
    opts.featNamesSup string = ["CytoDistanceCorr","InterphaseTotalCytoRatioP90","InterphaseNucCytoRatioSlope","TimeToHalfActivation_nuc","MaxSlopeLate_nucShape"]
    opts.featNamesGMM string = ["CytoDistanceCorr","InterphaseTotalCytoRatioP90","InterphaseNucCytoRatioSlope","TimeToHalfActivation_nuc","MaxSlopeLate_nucShape"]
    %opts.featNamesGMM string = ["CytoDistanceCorr","InterphaseTotalCytoRatioP90","InterphaseNucCytoRatioSlope","TimeToHalfActivation_nuc"]
    opts.gmmFitMode (1,1) string {mustBeMember(opts.gmmFitMode,["pooled","repBatch"])} = "pooled"
    opts.repIdx (1,1) double = 1
    opts.xVar (1,1) string = "InterphaseNCvolRatioMean"
    opts.yVar (1,1) string = "CycleLength"
    opts.saveDir string = ""
end

phaseColors = [0.267 0.005 0.329;    % Phase 1
               0.128 0.567 0.551;    % Phase 2
               0.993 0.906 0.144];   % Phase 3
phaseNames  = ["Phase 1","Phase 2","Phase 3"];

% ---- run both classifiers (vol/period/cycle are never used to classify) ----
sup = postprocessing.runPhaseClassifierSupervised(Ts, batchNames, labels, ...
    "featNames", opts.featNamesSup, "plot", false,"saveDir",opts.saveDir);
gmm = postprocessing.runPhaseGMM(Ts, batchNames, ...
    "featNames", opts.featNamesGMM, "fitMode", opts.gmmFitMode, "repIdx", opts.repIdx);
if isgraphics(gmm.fig), close(gmm.fig); end   % re-drawn inside this figure

% ---- representative-batch waveforms + cyto reference (panel 2) ----
[Trep, wf] = postprocessing.extractShapeFeatures(repRaw.nucData, repRaw.dataSet, repRaw.traceInfo, repRaw.refPath);
reffile = string(repRaw.refPath);
if isfolder(reffile), reffile = fullfile(reffile, "cytoplasm_only_reference_peak2peak.mat"); end
Rref = load(reffile, "cytoTemplateByCycle_peak2peak", "phase");
refTemplate = mean(Rref.cytoTemplateByCycle_peak2peak, 1, "omitnan");
phaseGrid = Rref.phase;

% predict phase for the representative batch, pick one representative cycle/phase
Xr = nan(height(Trep), numel(opts.featNamesSup));
for j = 1:numel(opts.featNamesSup), Xr(:,j) = Trep.(char(opts.featNamesSup(j))); end
rok = Trep.IsValidCycle & all(~isnan(Xr),2);
predRep = nan(height(Trep),1);
predRep(rok) = predict(sup.model.mdl, (Xr(rok,:)-sup.model.mu_)./sup.model.std_);

% ---- GMM k-selection (panel 3): pooled cycles when the GMM is pooled, else rep ----
if opts.gmmFitMode == "pooled"
    kselect = computeKselection(Ts, opts.featNamesGMM);
else
    kselect = computeKselection(Trep, opts.featNamesGMM);
end

% ================= figure =================
fig = figure("Name","Phase classification summary","Color","w","Position",[80 80 1280 780]);
tl = tiledlayout(fig, 2, 3, "TileSpacing","compact","Padding","compact");

% (1a) supervised scatter
ax = nexttile(tl);
scatterByPhase(ax, sup.combined, "PhasePred", opts.xVar, opts.yVar, phaseColors);
title(ax, "Supervised (LDA)  —  N/C vs period"); styleScatter(ax, opts);

% (1b) unsupervised scatter
ax = nexttile(tl);
scatterByPhase(ax, gmm.combined, "PhaseGMM", opts.xVar, opts.yVar, phaseColors);
title(ax, "Unsupervised (GMM)  —  N/C vs period"); styleScatter(ax, opts);

% (3) k-selection
ax = nexttile(tl); hold(ax,"on");
yyaxis(ax,"left");
plot(ax, kselect.k, kselect.BIC, "-o", "Color",[0.30 0.35 0.55], "LineWidth",1.6, "MarkerFaceColor",[0.30 0.35 0.55]);
ylabel(ax, "BIC");
yyaxis(ax,"right");
plot(ax, kselect.k, kselect.silhouette, "-s", "Color",[0.85 0.55 0.15], "LineWidth",1.6, "MarkerFaceColor",[0.85 0.55 0.15]);
ylabel(ax, "mean silhouette");
xline(ax, 3, ":k", "k=3", "LabelVerticalAlignment","bottom");
xlabel(ax, "number of components k"); title(ax, "GMM model selection  (BIC elbow + silhouette peak)");
grid(ax,"on"); xlim(ax,[0.7 6.3]); ax.XTick = 1:6;

% (2A) each representative vs ITS OWN cycle-number cyto reference (dashed, same colour)
ax = nexttile(tl); hold(ax,"on");
phaseNames = ["Phase 1","Phase 2","Phase 3"];
maxK = size(Rref.cytoTemplateByCycle_peak2peak, 1);
hRep = gobjects(0); leg = strings(0);
for p = 1:3
    idx = find(predRep==p & rok);
    if isempty(idx), continue; end
    med = median(Trep.CytoDistanceCorr(idx), "omitnan");
    [~,mi] = min(abs(Trep.CytoDistanceCorr(idx) - med));   % representative = median-distance cycle
    r = idx(mi);
    k = Trep.CycleInDroplet(r);
    hp = plot(ax, phaseGrid, wf.shapeTotal(r,:), "-", "Color",phaseColors(p,:), "LineWidth",1.8);
    if k>=1 && k<=maxK
        tmpl = Rref.cytoTemplateByCycle_peak2peak(k,:);
        if ~all(isnan(tmpl))
            plot(ax, phaseGrid, tmpl, "--", "Color",phaseColors(p,:), "LineWidth",1.2);  % its OWN reference
        end
    end
    hRep(end+1) = hp;                                                                      %#ok<AGROW>
    leg(end+1) = sprintf("%s (cyc %d, dist=%.2f)", phaseNames(p), k, Trep.CytoDistanceCorr(r)); %#ok<AGROW>
end
xline(ax, 0.5, ":", "Color",[0.7 0.7 0.7]);
xlabel(ax, "cycle phase (trough at 0.5)"); ylabel(ax, "whole-droplet Cdk1 (shape)");
title(ax, "Representative cycle vs its OWN cyto-only ref (dashed)");
legend(ax, hRep, leg, "Location","north", "Box","off", "FontSize",8); grid(ax,"on"); box(ax,"on");

% (2B) CytoDistanceCorr distribution by phase (each cycle scored against its own reference)
ax = nexttile(tl); hold(ax,"on");
cd = Trep.CytoDistanceCorr(rok); pp = predRep(rok);
for p = 1:3
    v = cd(pp==p); v = v(~isnan(v));
    if isempty(v), continue; end
    q = quantile(v, [0.25 0.5 0.75]); iqr = q(3)-q(1);
    lo = max(min(v), q(1)-1.5*iqr); hi = min(max(v), q(3)+1.5*iqr);
    plot(ax, [p p], [lo hi], "-", "Color",phaseColors(p,:), "LineWidth",1);                    % whisker
    rectangle(ax, "Position",[p-0.25 q(1) 0.5 max(iqr,eps)], "EdgeColor",phaseColors(p,:), "LineWidth",1.5); % IQR box
    plot(ax, p+[-0.25 0.25], [q(2) q(2)], "-", "Color",phaseColors(p,:), "LineWidth",2.5);      % median
    xj = p + (rand(numel(v),1)-0.5)*0.3;
    scatter(ax, xj, v, 8, phaseColors(p,:), "filled", "MarkerFaceAlpha",0.35, "MarkerEdgeColor","none");
end
set(ax, "XTick",1:3, "XTickLabel",["Phase 1","Phase 2","Phase 3"]); xlim(ax, [0.5 3.5]);
ylabel(ax, "CytoDistanceCorr  (1 - corr to own cyto ref)");
title(ax, "CytoDistanceCorr by phase (per-cycle, own reference)");
grid(ax,"on"); box(ax,"on");

% (4) LOBO confusion matrix
ax = nexttile(tl);
C = sup.lobo.confusion;
imagesc(ax, C); colormap(ax, flipud(gray)); axis(ax,"square");
ax.XTick = 1:3; ax.YTick = 1:3; ax.XTickLabel = phaseNames; ax.YTickLabel = phaseNames;
xlabel(ax, "predicted"); ylabel(ax, "manual (true)");
title(ax, sprintf("LOBO confusion  (overall acc = %.2f)", sup.lobo.overall));
thr = max(C(:))/2;
for i = 1:3
    for j = 1:3
        txt = sprintf("%d", C(i,j));
        if i==j, txt = sprintf("\\bf%d", C(i,j)); end
        if C(i,j) > thr, tcol = [1 1 1]; else, tcol = [0 0 0]; end
        text(ax, j, i, txt, "HorizontalAlignment","center", "Color",tcol, "FontSize",11);
    end
end

title(tl, "Cdk1 dynamics-based 3-phase classification — summary", "FontWeight","bold");

% ---- save ----
if strlength(opts.saveDir) > 0
    if ~exist(opts.saveDir,"dir"), mkdir(opts.saveDir); end
    fig.Renderer = "painters";                                 % vector renderer (opengl would rasterise)
    exportgraphics(fig, fullfile(opts.saveDir,"phase_classification_summary.pdf"), "ContentType","vector");  % Illustrator-editable master
    exportgraphics(fig, fullfile(opts.saveDir,"phase_classification_summary.png"), "Resolution",200);         % raster preview
    savefig(fig, fullfile(opts.saveDir,"phase_classification_summary.fig"));
    fprintf("saved summary figure to %s\n", opts.saveDir);

    % ---- persist the trained models so a future, out-of-batch dataset can be
    %      scored WITHOUT refitting, via postprocessing.applyPhaseClassifier
    %      (supervised) and postprocessing.applyPhaseGMM (unsupervised). Both are
    %      MATLAB objects (ClassificationDiscriminant / gmdistribution) and must be
    %      stored in a .mat file — they cannot be written to a plain .m code file. ----

    % (a) individual files in the EXACT form each apply* function loads:
    %     applyPhaseGMM expects a variable named `model`.
    model = gmm.model;                                                       %#ok<NASGU>
    save(fullfile(opts.saveDir,"phase_gmm_model.mat"), "model");
    %     applyPhaseClassifier expects `model` (+ `lobo`). runPhaseClassifierSupervised
    %     already wrote supervised_phase_model.mat above when saveDir was forwarded to
    %     it; re-write here so the bundle and the individual file can never diverge.
    model = sup.model; lobo = sup.lobo;                                      %#ok<NASGU>
    save(fullfile(opts.saveDir,"supervised_phase_model.mat"), "model", "lobo");

    % (b) one self-contained bundle (both models + provenance) for single-load reuse.
    supModel = sup.model;                                                    %#ok<NASGU>
    supLobo  = sup.lobo;                                                     %#ok<NASGU>
    gmmModel = gmm.model;                                                    %#ok<NASGU>
    meta = struct("createdOn",   datetime("now"), ...
                  "batchNames",  batchNames, ...
                  "repBatch",    batchNames(min(opts.repIdx, numel(batchNames))), ...
                  "featNamesSup",opts.featNamesSup, ...
                  "featNamesGMM",opts.featNamesGMM, ...
                  "loboOverall", sup.lobo.overall);                          %#ok<NASGU>
    save(fullfile(opts.saveDir,"phase_classification_models.mat"), ...
        "supModel", "supLobo", "gmmModel", "meta");

    fprintf("saved phase-classification models to %s\n", opts.saveDir);
    fprintf("  apply to a new batch with postprocessing.applyPhaseClassifier / applyPhaseGMM\n");
end

out = struct("sup",sup, "gmm",gmm, "kselect",kselect, "fig",fig);

end

% =====================================================================

function scatterByPhase(ax, tbl, phaseCol, xVar, yVar, colors)
    hold(ax,"on");
    for p = 1:3
        m = tbl.(phaseCol)==p;
        scatter(ax, tbl.(xVar)(m), tbl.(yVar)(m), 16, colors(p,:), "filled", ...
            "MarkerFaceAlpha",0.55, "MarkerEdgeColor","none");
    end
end

function styleScatter(ax, opts)
    set(ax, "XScale","log"); grid(ax,"on"); box(ax,"on");
    xlabel(ax, opts.xVar, "Interpreter","none"); ylabel(ax, opts.yVar, "Interpreter","none");
    lg = legend(ax, ["Phase 1","Phase 2","Phase 3"], "Location","northwest", "Box","off", "FontSize",8);
    lg.ItemTokenSize = [10 10];
end

function ks = computeKselection(Tsrc, featNames)
    % Tsrc: one feature table, or a cell array of them (pooled across batches).
    if istable(Tsrc), Tsrc = {Tsrc}; end
    parts = cell(numel(Tsrc),1);
    for b = 1:numel(Tsrc)
        T = Tsrc{b};
        Xb = nan(height(T), numel(featNames));
        for j = 1:numel(featNames), Xb(:,j) = T.(char(featNames(j))); end
        okb = T.IsValidCycle & all(~isnan(Xb),2);
        parts{b} = Xb(okb,:);
    end
    Xok = vertcat(parts{:});
    Z = (Xok - mean(Xok)) ./ std(Xok);
    kv = 1:6; BIC = nan(1,6); sil = nan(1,6);
    for k = kv
        g = fitgmdist(Z, k, "CovarianceType","diagonal", "RegularizationValue",1e-4, ...
            "Replicates",50, "Options",statset("MaxIter",1000));
        BIC(k) = g.BIC;
        if k >= 2, sil(k) = mean(silhouette(Z, cluster(g,Z))); end
    end
    ks = struct("k",kv, "BIC",BIC, "silhouette",sil, "n",size(Xok,1));
end
