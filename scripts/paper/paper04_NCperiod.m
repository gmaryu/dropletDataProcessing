%% paper04_NCperiod.m  —  P1->P2 N/C threshold SHIFT under perturbation (Fig 2)
%
% Fourth paper-panel driver (the "perturbation" figure). Unlike the other drivers,
% which describe ONE condition, this one loads BOTH arms of a single experiment —
% the control and its perturbation, living side by side in the same .mat — and asks
% whether the Cdk1-dynamics-defined P1->P2 transition occurs at a DIFFERENT
% nucleo-cytoplasmic (N/C) volume ratio once the perturbation is applied.
%
% THE CLAIM: if the same droplet geometry (N/C) requires a different intracellular
% state to switch P1->P2, then the transition is not gated by N/C geometry alone.
% A reproducible upward/downward SHIFT of the N/C50 threshold under perturbation is
% the evidence. For 20240926_CHIR124 (Chk1 inhibitor) the single-day result is an
% upward shift (control ~2.0% -> inhibitor ~3.2%, LRT p~1.8e-5, parallel), i.e. the
% inhibitor raises the N/C ratio needed to reach Phase 2.
%
% WHY THIS IS NOT CIRCULAR / how the arms stay comparable
%   * The supervised classifier NEVER sees N/C, period, volume or condition — only
%     Cdk1 waveform SHAPE. "The P1/P2 boundary sits at N/C = X" is therefore an
%     emergent measurement, and a shift in it is a real change in the switch.
%   * The SAME pooled, fixed-stats control-trained model from build_phase_models is
%     applied to BOTH arms WITHOUT refit (postprocessing.applyPhaseClassifier).
%     Retraining on the perturbation would absorb the very shift being tested.
%   * Each arm is scored against ITS OWN cytoplasm-only reference (built from that
%     arm's Nuc(-) droplets), because CytoDistanceCorr and the B-plan amplitude
%     normalisation are measured against it. To keep the comparison fair, BOTH
%     references are built here identically with cfg.signalCol (MAIN_SIGNAL) and
%     cached under results/ (the paper02 self-contained-copy philosophy) rather than
%     mixing a freshly-built perturbation reference against the folder-default one.
%
% PANELS
%   1 (baseline)     NC_threshold_P1P2_pooled : where the P1->P2 switch sits in N/C
%                    across the FIVE control datasets the phase models were trained on
%                    (the GMM training set), with the batch-level (extract) bootstrap
%                    CI. This is the multi-day headline boundary the shift is measured
%                    against; it depends only on cfg, not on the target experiment.
%   2 (perturbation) NC_threshold_by_condition : control vs perturbation P1->P2 N/C50,
%                    for the single target experiment, with the shift / slope LRTs.
%
% Layers (see the paper-panel pipeline design):
%   compute : toolbox/+visualization/buildCytoplasmReference   (per-arm reference)
%             toolbox/+postprocessing/extractShapeFeatures      (Cdk1 shape features)
%             toolbox/+postprocessing/applyPhaseClassifier      (pooled model, no refit)
%             toolbox/+postprocessing/estimatePhaseTransitionNC (pooled baseline N/C50)
%             toolbox/+postprocessing/compareTransitionNC        (N/C50 shift + LRT)
%   driver  : this file  (pooled baseline -> score both arms -> compare -> save)
%
% CAVEAT (do not overstate): the perturbation panel is a SINGLE biological day —
% compareTransitionNC's CI is a droplet-cluster bootstrap WITHIN that day, so day-to-
% day variability is NOT in it (frame the shift as single-day / preliminary until
% replicated). The pooled baseline panel, by contrast, DOES bootstrap across extracts.
%
% Models are NEVER refit for production here: build_phase_models must have run first
% (results/models/supervised_phase_model.mat). The pooled baseline uses
% estimatePhaseTransitionNC's own supervised fit on the training cycles (same data the
% production model was trained on), matching paper03's SUPP N/C50 number. Output:
%   results/ncperiod/<experiment>/   (idempotent; overwrites on re-run).

%% ---- headless robustness ----------------------------------------------------
% Run via `matlab -batch` (no display): keep every figure invisible so the offscreen
% software-GL path never stalls exportgraphics (see paper03's run note).
set(groot, "defaultFigureVisible", "off");

%% ---- pick the ONE experiment + its two arms --------------------------------
targetKey  = "20260626_morpholino";   % the 2024-09-26 CHIR124 (Chk1 inhibitor) experiment
ctrlVar    = "control_nuc";        % Nuc(+) control arm         (scored)
ctrlCytVar = "control_cyt";        % Nuc(-) control reference   (built)
pertVar    = "morpholino_nuc";      % Nuc(+) perturbation arm    (scored)
pertCytVar = "morpholino_cyt";      % Nuc(-) perturbation reference (built)
ctrlName   = "control";            % labels for compareTransitionNC / the figure
pertName   = "morpholino";
rebuildRef = false;                % true = always rebuild refs; false = reuse cached .mat

cfg = paper00_config;              % paths, registry, figure style, loader

%% ---- output folders --------------------------------------------------------
outDir = fullfile(cfg.outRoot, "ncperiod", targetKey);
refDir = fullfile(outDir, "reference");           % per-arm cyto references live here
if ~isfolder(outDir), mkdir(outDir); end

%% ---- require the pooled production model (built once by build_phase_models) -
supFile = fullfile(cfg.modelDir, "supervised_phase_model.mat");
assert(isfile(supFile), ...
    "paper04_NCperiod: pooled supervised model not found (%s). Run build_phase_models first.", supFile);
S = load(supFile, "model");        % pooled, fixed-stats LDA (applied to both arms, no refit)

%% ============================================================================
%  PANEL 1 (baseline) — pooled P1->P2 N/C50 across the 5 GMM training datasets
%  ============================================================================
% The perturbation shift below is measured against a BASELINE: where the P1->P2
% switch sits in N/C across the five control datasets the phase models were trained
% on (the same 5 that built the GMM). estimatePhaseTransitionNC classifies every
% training cycle (N/C is NEVER used to classify), fits the pooled P1-vs-P2 logistic,
% and bootstraps N/C50 at the EXTRACT (batch) level — the honest CI that generalises
% across days. This reproduces the multi-day headline number (the HARD-RULE source;
% see paper03) as a single standalone panel: log-N/C logistic, binned points sized by
% count, the N/C50 line and its batch-level CI band.
%
% This panel depends ONLY on cfg (the 5 trainingKeys), not on targetKey, so it is
% produced before the per-experiment perturbation section.
labels           = readtable(cfg.labelsFile);                 % manual P1/P2/P3 labels
[Ts, batchNames] = loadTrainingFeatures(cfg, cfg.trainingKeys);
ncPool           = postprocessing.estimatePhaseTransitionNC(Ts, batchNames, labels, ...
    "makeFig", true, "saveDir", outDir);                     % writes NC_threshold_P1P2.pdf + .png
localPooledBoundary(ncPool, cfg.figSpec, outDir);             % standalone panel (pdf + png300 + fig)
close all force;

%% ============================================================================
%  PANEL 2 (perturbation) — control vs perturbation P1->P2 N/C50 SHIFT
%  ============================================================================
r = cfg.registry(char(targetKey));

%% ---- build & cache each arm's OWN cytoplasm-only reference ------------------
% Each condition is scored against a reference built from ITS Nuc(-) droplets, both
% built identically with cfg.signalCol so the N/C50 comparison is fair. The build is
% the slow step, so it is cached (reused unless rebuildRef or the .mat is missing).
refCtrl = buildOrReuseRef(cfg, r, ctrlCytVar, fullfile(refDir, ctrlName), rebuildRef);
refPert = buildOrReuseRef(cfg, r, pertCytVar, fullfile(refDir, pertName), rebuildRef);

%% ---- score each arm: load -> features -> apply pooled model (no refit) ------
Pc = scoreArm(cfg, r, ctrlVar, refCtrl, S.model, ctrlName);
Pi = scoreArm(cfg, r, pertVar, refPert, S.model, pertName);

%% ---- compute + plot: P1->P2 N/C50 threshold shift, control vs perturbation --
% compareTransitionNC fits a P1-vs-P2 logistic on log(N/C) per arm (droplet-cluster
% bootstrap CI), then likelihood-ratio tests for a threshold SHIFT and a slope
% (sharpness) change across the two arms. It writes NC_threshold_by_condition.png.
out = postprocessing.compareTransitionNC({Pc, Pi}, [ctrlName, pertName], ...
    "ncVar", "InterphaseNCvolRatioMean", "saveDir", outDir);
close all force;

%% ---- console summary --------------------------------------------------------
fprintf("\n================ paper04 N/C-shift figure built ================\n");
fprintf(" experiment : %s   (%s vs %s)\n", targetKey, ctrlName, pertName);
fprintf(" signal     : %s\n", cfg.signalCol);
fprintf(" baseline   : pooled N/C50 = %.2f%%  batch CI [%.2f, %.2f]   (5 training datasets)\n", ...
    100*ncPool.nc50, 100*ncPool.ciBatch(1), 100*ncPool.ciBatch(2));
for k = 1:numel(out.condNames)
    fprintf("  %-10s N/C50 = %6.2f%%  95%%CI [%.2f, %.2f]   (P1=%d P2=%d, extrap dropped=%d)\n", ...
        out.condNames(k), 100*out.nc50(k), 100*out.ci(k,1), 100*out.ci(k,2), ...
        out.nP1(k), out.nP2(k), out.nExtrapDropped(k));
end
fprintf(" [shift] N/C50 differs?      LRT chi2=%.2f df=%d p=%.2e\n", ...
    out.shiftTest.stat, out.shiftTest.df, out.shiftTest.p);
fprintf(" [slope] sharpness differs?  LRT chi2=%.2f df=%d p=%.2e\n", ...
    out.slopeTest.stat, out.slopeTest.df, out.slopeTest.p);
fprintf(" NOTE: single biological day — the CI does NOT include day-to-day variability.\n");
fprintf(" saved to   : %s\n", outDir);
fprintf("===============================================================\n");


% =====================================================================
% Local helpers (driver-private)
% =====================================================================

function refFile = buildOrReuseRef(cfg, r, cytVar, saveDir, rebuild)
%BUILDORREUSEREF  Build (or reuse a cached) cytoplasm-only reference for ONE arm.
%   Writes cytoplasm_only_reference_peak2peak.mat into saveDir using cfg.signalCol,
%   the same signal every downstream shape feature is scored with. Cached: an
%   existing .mat is reused unless `rebuild` is set. Returns the reference .mat path
%   to hand to loadPostprocessedBatch as RefPath.
    if ~isfolder(saveDir), mkdir(saveDir); end
    refFile = fullfile(saveDir, "cytoplasm_only_reference_peak2peak.mat");
    if rebuild || ~isfile(refFile)
        refFile = visualization.buildCytoplasmReference(cfg.analysisRoot, r.experiment, r.matFile, ...
            "DatasetVar", cytVar, "SignalCol", cfg.signalCol, "SaveDir", saveDir);
    else
        fprintf("paper04_NCperiod: reusing cached reference %s\n", refFile);
    end
end

function pred = scoreArm(cfg, r, nucVar, refFile, model, condName)
%SCOREARM  Load one Nuc(+) arm, extract Cdk1 shape features, apply the pooled model.
%   The arm is loaded against ITS OWN reference (refFile), features are Cdk1 waveform
%   SHAPE only, and the pooled control-trained model is applied WITHOUT refit. Returns
%   the applyPhaseClassifier table (PhasePred + InterphaseNCvolRatioMean + DropletID +
%   IsExtrapolated) that compareTransitionNC consumes.
    B = postprocessing.loadPostprocessedBatch(cfg.analysisRoot, r.experiment, r.matFile, ...
            r.signalCol, "DatasetVar", nucVar, "RefPath", refFile);
    T = postprocessing.extractShapeFeatures(B.nucData, B.dataSet, B.traceInfo, B.refPath);
    fprintf("paper04_NCperiod: %-10s (%s) -> %d droplets\n", condName, nucVar, height(T));
    pred = postprocessing.applyPhaseClassifier(T, model, "batchName", condName);
end

function [Ts, batchNames] = loadTrainingFeatures(cfg, keys)
%LOADTRAININGFEATURES  Load the training datasets and extract Cdk1 shape features.
%   One feature table per key (Cdk1 waveform SHAPE only), plus the 8-digit-date batch
%   name each labelled cycle is keyed on in labels.xlsx. Same load/extract path as
%   build_phase_models / paper03; each key's control_nuc is scored against its folder
%   default (control) reference via cfg.load.
    nB = numel(keys); Ts = cell(1, nB); batchNames = strings(1, nB);
    for k = 1:nB
        B = cfg.load(keys(k));
        Ts{k} = postprocessing.extractShapeFeatures(B.nucData, B.dataSet, B.traceInfo, B.refPath);
        batchNames(k) = regexp(keys(k), '^\d{8}', 'match', 'once');   % 8-digit date = labels key
        fprintf("loaded %-22s -> batch %s : %d droplets\n", keys(k), batchNames(k), height(Ts{k}));
    end
end

function f = localPooledBoundary(nc, spec, saveDir)
%LOCALPOOLEDBOUNDARY  Standalone P1->P2 N/C boundary panel across the training set.
%   Reproduces panel A of estimatePhaseTransitionNC as its own paper-styled figure:
%   binned P(Phase 2) points sized by cycle count, the pooled logistic curve, the
%   N/C50 line and its batch-level (extract) bootstrap CI band, on a log N/C axis.
%   Reads the pooled result struct nc (nc.sup.combined + nc.nc50 + nc.ciBatch); the
%   logistic curve is recomputed from the classified cycles so the line, the points
%   and the printed N/C50 all come from one fit.
    C  = nc.sup.combined;
    m  = ismember(C.PhasePred,[1 2]) & C.InterphaseNCvolRatioMean>0 & ~isnan(C.InterphaseNCvolRatioMean);
    x  = log(C.InterphaseNCvolRatioMean(m));
    y  = double(C.PhasePred(m) == 2);
    b  = glmfit(x, y, "binomial");
    nc50 = nc.nc50; ci = nc.ciBatch;

    f  = figure("Units","centimeters", "Position",[2 2 7 6]);
    ax = gca; hold(ax, "on");
    % batch-level CI band behind everything
    patch(ax, [ci(1) ci(2) ci(2) ci(1)], [0 0 1 1], [.8 .2 .2], "FaceAlpha",.10, "EdgeColor","none");
    % binned observed P(Phase 2), marker area grows with the bin's cycle count
    edges = linspace(min(x), max(x), 18); [~,~,ib] = histcounts(x, edges);
    for k = 1:numel(edges)-1
        s = ib==k; if nnz(s) < 8, continue; end
        scatter(ax, exp(mean(x(s))), mean(y(s)), 12+0.8*nnz(s), [.35 .35 .35], "filled", ...
            "MarkerFaceAlpha",.6, "MarkerEdgeColor","none");
    end
    % pooled logistic curve + N/C50 line
    xg = linspace(min(x), max(x), 200); pg = 1 ./ (1 + exp(-(b(1) + b(2)*xg)));
    plot(ax, exp(xg), pg, "-", "Color",[.15 .2 .5], "LineWidth",2.2);
    xline(ax, nc50, "-", "Color",[.8 .2 .2], "LineWidth",2, "Label",sprintf("N/C_{50}=%.2f%%", 100*nc50));
    set(ax, "XScale","log"); ylim(ax, [0 1]); grid(ax, "on"); box(ax, "on");
    xlabel(ax, "N/C ratio"); ylabel(ax, "P(Phase 2 | N/C)");
    title(ax, sprintf("P1\\rightarrowP2 boundary  %.2f%% [%.2f-%.2f]", 100*nc50, 100*ci(1), 100*ci(2)));
    set(ax, spec.axSpec{:});

    exportgraphics(f, fullfile(saveDir, "NC_threshold_P1P2_pooled.pdf"), "ContentType","vector");
    exportgraphics(f, fullfile(saveDir, "NC_threshold_P1P2_pooled.png"), "Resolution",300);
    % Save the .fig so it opens cleanly by double-click. TWO things must be baked in,
    % because this driver runs under set(groot,"defaultFigureVisible","off"):
    %   * Visible='on'      — otherwise the saved .fig reopens as a hidden window
    %                         (looks like nothing happened).
    %   * Renderer=painters — the default OpenGL renderer, restoring this VISIBLE wide
    %                         log-N/C axis (dashed grid + constant line), falls back to
    %                         software vertex processing and HANGS on open ("not
    %                         responding"). painters is a 2-D CPU/vector renderer: this
    %                         figure then reopens in <1 s. Setting Renderer also sets
    %                         RendererMode='manual', so the choice sticks in the .fig.
    % In -batch there is no display, so neither setting pops a window.
    set(f, "Visible", "on", "Renderer", "painters");
    savefig(f, fullfile(saveDir, "NC_threshold_P1P2_pooled.fig"));
    fprintf("paper04_NCperiod: pooled boundary %.2f%% [%.2f, %.2f]  saved NC_threshold_P1P2_pooled\n", ...
        100*nc50, 100*ci(1), 100*ci(2));
end
