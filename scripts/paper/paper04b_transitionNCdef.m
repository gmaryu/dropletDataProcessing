%% paper04b_transitionNCdef.m  —  Is the P1->P2 N/C50 shift robust to the N/C definition?
%
% Companion to paper04_NCperiod. paper04 measures the Cdk1-defined P1->P2 transition
% against the interphase-MEAN N/C (InterphaseNCvolRatioMean) and finds that it shifts
% under perturbation (CHIR124: to HIGHER N/C; aphidicolin: to LOWER N/C).
%
% WHY RE-CHECK: the interphase mean grows with the cycle's own interphase length (a
% longer interphase lets the nucleus grow longer). paper07 showed that CHIR124
% shortens interphase at low N/C; then the same cycle-START N/C maps to a LOWER mean
% N/C under CHIR, which alone would push the CHIR curve to higher mean N/C — the
% direction of the observed shift. This driver re-estimates N/C50 on:
%   InterphaseNCvolRatioMean  (paper04's axis)
%   StartNCvolRatio           (fixed window after interphase start; set before the
%                              interphase elapses -> free of that artefact)
%   EndNCvolRatio             (window before interphase end; the most inflated)
% on the SAME cycles (all three finite) and the SAME phase labels. Reading:
%   shift persists on START               -> a real change of the transition threshold
%   shift shrinks START < MEAN < END      -> (partly) an axis artefact of interphase length
% It also reports, per condition and phase, how far the mean / end N/C sit above the
% start N/C (the inflation) and the median interphase length that drives it.
%
% Phase labels: the pooled supervised model from build_phase_models, applied WITHOUT
% refit; each arm scored against ITS OWN cytoplasm reference (as in paper04). The
% reference is reused from results/ncperiod or results/chk1delay if already built.
%
% ONE experiment per run: set targetKey below, or define it before calling
% (matlab -batch "targetKey=""20240913_Aphidicolin""; paper04b_transitionNCdef").
% Output: results/ncperiod/<experiment>/ncdef/   (idempotent)
% CAVEAT: single biological day; droplet-cluster bootstrap CIs are within-day.

%% ---- headless robustness ----------------------------------------------------
set(groot, "defaultFigureVisible", "off");

%% ---- the ONE experiment -----------------------------------------------------
if ~exist("targetKey", "var"), targetKey = "20240926_CHIR124"; end
targetKey  = convertCharsToStrings(targetKey);
rebuildRef = false;
ncDefs     = ["InterphaseNCvolRatioMean", "StartNCvolRatio", "EndNCvolRatio"];

cfg  = paper00_config;
r    = cfg.registry(char(targetKey));
spec = armSpec(targetKey);                 % control first, perturbation second
outDir = fullfile(cfg.outRoot, "ncperiod", targetKey, "ncdef");
if ~isfolder(outDir), mkdir(outDir); end

supFile = fullfile(cfg.modelDir, "supervised_phase_model.mat");
assert(isfile(supFile), "paper04b: pooled supervised model not found (%s). Run build_phase_models first.", supFile);
S = load(supFile, "model");

%% ---- score both arms (phase + all three N/C columns) --------------------------
names = [spec.ctrl.name, spec.pert.name];
preds = cell(1,2); Tfull = cell(1,2);
armsList = [spec.ctrl, spec.pert];
for a = 1:2
    ref = findOrBuildRef(cfg, r, targetKey, armsList(a), rebuildRef);
    [preds{a}, Tfull{a}] = scoreArm(cfg, r, armsList(a), ref, S.model);
end

%% ---- common cycle set: all three N/C definitions finite ----------------------
for a = 1:2
    ok = true(height(preds{a}), 1);
    for v = ncDefs, ok = ok & isfinite(preds{a}.(v)) & preds{a}.(v) > 0; end
    fprintf("paper04b: %-12s %d/%d classified cycles have all three N/C values\n", ...
        names(a), nnz(ok), height(preds{a}));
    preds{a} = preds{a}(ok, :);
end

%% ---- N/C50 per definition ---------------------------------------------------------
rows = {};
for v = ncDefs
    o = postprocessing.compareTransitionNC(preds, names, "ncVar", v, "saveDir", fullfile(outDir, v));
    close all force;
    for k = 1:2
        rows(end+1, :) = {v, names(k), o.nc50(k), o.ci(k,1), o.ci(k,2), o.nP1(k), o.nP2(k), ... %#ok<SAGROW>
            o.nc50(2)/o.nc50(1), o.shiftTest.p, o.slopeTest.p};
    end
end
Summ = cell2table(rows, 'VariableNames', ["Definition","Condition","NC50","CILo","CIHi","nP1","nP2", ...
    "Ratio","ShiftP","SlopeP"]);
Summ.Definition = string(Summ.Definition); Summ.Condition = string(Summ.Condition);
writetable(Summ, fullfile(outDir, "transition_NC50_by_definition.csv"));

%% ---- axis inflation diagnostic ------------------------------------------------
drows = {};
for a = 1:2
    P = preds{a};
    for ph = [1 2]
        m = P.PhasePred == ph;
        drows(end+1, :) = {names(a), ph, nnz(m), median(P.InterphaseDurMin(m), "omitnan"), ... %#ok<SAGROW>
            median(log10(P.InterphaseNCvolRatioMean(m) ./ P.StartNCvolRatio(m)), "omitnan"), ...
            median(log10(P.EndNCvolRatio(m) ./ P.StartNCvolRatio(m)), "omitnan")};
    end
end
Infl = cell2table(drows, 'VariableNames', ["Condition","Phase","n","IntDurMed","InflMeanMed","InflEndMed"]);
Infl.Condition = string(Infl.Condition);
writetable(Infl, fullfile(outDir, "transition_axis_inflation.csv"));

visualization.plotTransitionNCdef(Summ, Infl, "title", targetKey + ": P1->P2 N/C50 vs N/C definition", ...
    "saveDir", outDir);
close all force;

%% ---- console summary --------------------------------------------------------
fprintf("\n================ paper04b N/C-definition check ================\n");
fprintf(" experiment : %s   (%s vs %s)\n", targetKey, names(1), names(2));
disp(Summ);
disp(Infl);
fprintf(" NOTE: single biological day; same cycles and phase labels for all definitions.\n");
fprintf(" saved to   : %s\n", outDir);
fprintf("================================================================\n");


% =====================================================================
% Local helpers (driver-private)
% =====================================================================

function spec = armSpec(targetKey)
%ARMSPEC  Control and perturbation arms per experiment (control listed first).
    arm = @(name, nucVar, cytVar, refFolders) struct("name", string(name), "nucVar", string(nucVar), ...
        "cytVar", string(cytVar), "refFolders", string(refFolders));
    switch targetKey
        case {"20240926_CHIR124", "20250613_CHIR124"}
            spec.ctrl = arm("control", "control_nuc",   "control_cyt",   "control");
            spec.pert = arm("CHIR124", "inhibitor_nuc", "inhibitor_cyt", "inhibitor");
        case {"20240913_Aphidicolin", "20250615_Aphidicolin"}
            spec.ctrl = arm("control",     "control_nuc",   "control_cyt",   "control");
            spec.pert = arm("aphidicolin", "inhibitor_nuc", "inhibitor_cyt", "aphidicolin");
        otherwise
            error("paper04b: no armSpec for '%s'.", targetKey);
    end
end

function refFile = findOrBuildRef(cfg, r, targetKey, armS, rebuild)
%FINDORBUILDREF  Reuse a cached per-arm cytoplasm reference (paper04 or paper07
%   caches, built identically with cfg.signalCol), else build one under ncperiod.
    fname = "cytoplasm_only_reference_peak2peak.mat";
    cands = [fullfile(cfg.outRoot, "ncperiod",  targetKey, "reference", armS.refFolders, fname), ...
             fullfile(cfg.outRoot, "chk1delay", targetKey, "reference", armS.refFolders, fname)];
    if ~rebuild
        hit = cands(arrayfun(@isfile, cands));
        if ~isempty(hit)
            refFile = hit(1); fprintf("paper04b: reusing cached reference %s\n", refFile); return;
        end
    end
    saveDir = fileparts(cands(1));
    if ~isfolder(saveDir), mkdir(saveDir); end
    refFile = visualization.buildCytoplasmReference(cfg.analysisRoot, r.experiment, r.matFile, ...
        "DatasetVar", armS.cytVar, "SignalCol", cfg.signalCol, "SaveDir", saveDir);
end

function [pred, T] = scoreArm(cfg, r, armS, refFile, model)
%SCOREARM  Load one Nuc(+) arm, extract shape features (incl. start/end N/C), apply the
%   pooled model, and attach the start/end N/C + interphase length to the predictions.
    B = postprocessing.loadPostprocessedBatch(cfg.analysisRoot, r.experiment, r.matFile, ...
            r.signalCol, "DatasetVar", armS.nucVar, "RefPath", refFile);
    T = postprocessing.extractShapeFeatures(B.nucData, B.dataSet, B.traceInfo, B.refPath);
    pred = postprocessing.applyPhaseClassifier(T, model, "batchName", armS.name);
    extra = ["StartNCvolRatio","EndNCvolRatio","InterphaseDurMin"];
    tk = string(T.DropletID) + "_" + string(T.CycleInDroplet);
    pk = string(pred.DropletID) + "_" + string(pred.CycleInDroplet);
    [tf, loc] = ismember(pk, tk);
    assert(all(tf), "paper04b: %s predictions could not be matched back to the feature table.", armS.name);
    for v = extra, pred.(v) = T.(v)(loc); end
    fprintf("paper04b: %-12s (%s) -> %d cycles classified\n", armS.name, armS.nucVar, height(pred));
end
