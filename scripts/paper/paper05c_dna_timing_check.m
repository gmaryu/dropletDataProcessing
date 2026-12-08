%% paper05c_dna_timing_check.m  —  is "P2 replicates most" a cycle-length artefact?
%
% Follow-up to paper05b (control vs CHIR124 DNA-replication ON switch). Tests the
% three weak points of the claim "P2's Cdk1 pattern is produced by mild Chk1
% activation from DNA-replication stress":
%   1. TIMING CONFOUND  DNA_FC_CYCLE accumulates over the whole cycle; P2 (delayed
%      Cdk1 activation) cycles are longer, so P2 could show the highest FC at the SAME
%      replication rate. -> rate = log2FC / duration, and log2FC ~ phase + log(duration)
%      [+ log(nucVol)] with droplet-cluster bootstrap CIs (analyzeReplicationTiming).
%   2. PHASE-LABEL DEPENDENCE OF THE ONSET  paper05b fit the ON switch on P1 cycles
%      only, but CHIR124 itself moves cycles P2 -> P1. Refit on P1, P1+P2 and all
%      phases (compareDNAReplicationOnset onPhases).
%   3. REPLICATION DAY  run on both CHIR124 days (runKeys).
%
% Duration = dataSet.cycle.DURATION (min, the current cycle): DNA_FC_CYCLE compares
% this cycle's Q90 with the previous cycle's, i.e. it spans ~one cycle.
% Sensitivity: InterphaseDurMin (from extractShapeFeatures) is reported alongside.
%
% Output: results/dnainit/<key>/timing/   + results/dnainit/timing_summary.csv
% HARD RULE: per-day results; do not pool days into one N/C / set-point estimate.

%% ---- headless robustness ----------------------------------------------------
set(groot, "defaultFigureVisible", "off");

if ~exist("runKeys", "var"), runKeys = ["20240926_CHIR124", "20250613_CHIR124"]; end
runKeys = convertCharsToStrings(runKeys);
nBoot   = 1000;
scopes  = struct("name", {"P1", "P1+P2", "all"}, "phases", {1, [1 2], [1 2 3]});

cfg = paper00_config;
supFile = fullfile(cfg.modelDir, "supervised_phase_model.mat");
assert(isfile(supFile), "paper05c: pooled supervised model not found (%s). Run build_phase_models first.", supFile);
S = load(supFile, "model");

summ = {};
for key = runKeys
    r = cfg.registry(char(key));
    spec = armSpec(key);
    arms = [spec.ctrl, spec.pert];
    names = [arms.name];
    outDir = fullfile(cfg.outRoot, "dnainit", key, "timing");
    if ~isfolder(outDir), mkdir(outDir); end

    %% ---- load both arms -> joined per-cycle table with durations ------------
    J = cell(1,2);
    for a = 1:2
        ref = findOrBuildRef(cfg, r, key, arms(a));
        B = postprocessing.loadPostprocessedBatch(cfg.analysisRoot, r.experiment, r.matFile, ...
                r.signalCol, "DatasetVar", arms(a).nucVar, "RefPath", ref);
        ds = ensureDNAFeatures(B.dataSet, names(a));
        T  = postprocessing.extractShapeFeatures(B.nucData, ds, B.traceInfo, B.refPath);
        pred = postprocessing.applyPhaseClassifier(T, S.model, "batchName", names(a));
        rel = visualization.plotDNAReplicationRelations(pred, T, ds, names(a), ...
            "phaseCol", "PhasePred", "plot", false);
        J{a} = attachDurations(rel.cycleTable, T, ds);
        fprintf("paper05c: %s %-12s %d cycles (%d with duration)\n", key, names(a), ...
            height(J{a}), nnz(isfinite(J{a}.Duration)));
    end

    %% ---- 1. timing confound -------------------------------------------------
    R  = postprocessing.analyzeReplicationTiming(J, names, "durCol", "Duration", "nBoot", nBoot);
    Ri = postprocessing.analyzeReplicationTiming(J, names, "durCol", "InterphaseDurMin", "nBoot", nBoot);

    %% ---- 2. onset threshold by phase scope ----------------------------------
    sens = {}; onsetAll = cell(1, numel(scopes));
    for s = 1:numel(scopes)
        C = postprocessing.compareDNAReplicationOnset(J, names, "onPhases", scopes(s).phases, "nBoot", nBoot);
        on = C.onset; on.Scope = repmat(string(scopes(s).name), height(on), 1);
        onsetAll{s} = on;
        for p = 1:height(C.shift)
            sens(end+1,:) = {string(scopes(s).name), C.shift.Predictor(p), C.shift.Ratio(p), ...
                C.shift.RatioLo(p), C.shift.RatioHi(p), C.shift.BootP(p), C.shift.LRshiftP(p)}; %#ok<SAGROW>
        end
    end
    onsetSens = cell2table(sens, "VariableNames", {'Scope','Predictor','Ratio','RatioLo','RatioHi','BootP','LRshiftP'});
    onsetTbl = vertcat(onsetAll{:});

    %% ---- figure + tables ----------------------------------------------------
    visualization.plotReplicationTiming(R, onsetSens, ...
        "title", key + ": DNA replication — cycle-length confound & onset scope (" + names(1) + " vs " + names(2) + ")", ...
        "saveDir", outDir);
    close all force;
    writetable(R.byPhase,  fullfile(outDir, "by_phase_duration_rate.csv"));
    writetable(R.tests,    fullfile(outDir, "phase_tests.csv"));
    writetable(R.effects,  fullfile(outDir, "phase_effects_adjusted.csv"));
    writetable(Ri.effects, fullfile(outDir, "phase_effects_adjusted_interphaseDur.csv"));
    writetable(Ri.byPhase, fullfile(outDir, "by_phase_interphaseDur.csv"));
    writetable(onsetSens,  fullfile(outDir, "onset_shift_by_scope.csv"));
    writetable(onsetTbl,   fullfile(outDir, "onset_thresholds_by_scope.csv"));

    %% ---- console ------------------------------------------------------------
    fprintf("\n================ paper05c: %s ================\n", key);
    fprintf(" [duration / log2FC / rate per phase]  (Duration = cycle DURATION)\n"); disp(R.byPhase);
    fprintf(" [rank-sum tests]\n"); disp(R.tests);
    fprintf(" [phase effect on log2FC vs P1: raw vs adjusted, droplet bootstrap]\n"); disp(R.effects);
    fprintf(" [same, adjusted by InterphaseDurMin]\n"); disp(Ri.effects);
    fprintf(" [ON threshold shift by fit scope]\n"); disp(onsetSens);
    disp(onsetTbl(:, ["Scope","Condition","Predictor","N","nDroplets","FracRep","Threshold","ThreshLo","ThreshHi","AUC"]));

    for c = 1:2
        e = R.effects(R.effects.Condition == names(c) & R.effects.Contrast == "P2-P1", :);
        rb = R.byPhase(R.byPhase.Condition == names(c), :);
        summ(end+1,:) = {key, names(c), rb.DurMed(rb.Phase==1), rb.DurMed(rb.Phase==2), ...
            rb.RateMed(rb.Phase==1), rb.RateMed(rb.Phase==2), rb.RateMed(rb.Phase==3), ...
            e.Coef(e.Model=="raw"), e.Coef(e.Model=="+log dur"), e.CILo(e.Model=="+log dur"), e.CIHi(e.Model=="+log dur")}; %#ok<SAGROW>
    end
end

Summ = cell2table(summ, "VariableNames", {'Day','Condition','DurMedP1','DurMedP2', ...
    'RateMedP1','RateMedP2','RateMedP3','P2effRaw','P2effDurAdj','P2effDurAdjLo','P2effDurAdjHi'});
writetable(Summ, fullfile(cfg.outRoot, "dnainit", "timing_summary.csv"));
fprintf("\n================ paper05c summary (per day) ================\n");
disp(Summ);
fprintf(" NOTE: per-day; LR p are cycle-level, prefer droplet-bootstrap CIs.\n");


% =====================================================================
% Local helpers (driver-private; armSpec/findOrBuildRef as in paper04b/05b)
% =====================================================================

function J = attachDurations(J, T, ds)
%ATTACHDURATIONS  Add Duration (dataSet.cycle.DURATION, min) and InterphaseDurMin.
    c = ds.cycle;
    cKey = string(c.POS_ID) + "_" + string(c.TRACK_ID) + "_" + string(c.CYCLE_ID);
    tKey = string(T.Position) + "_" + string(T.Droplet) + "_" + string(T.CycleInDroplet);
    [tf, loc] = ismember(tKey, cKey);
    dur = nan(height(T), 1); dur(tf) = double(c.DURATION(loc(tf)));
    Tk = string(T.DropletID) + "_" + string(T.CycleInDroplet);
    Jk = string(J.DropletID) + "_" + string(J.CycleInDroplet);
    [tf2, loc2] = ismember(Jk, Tk);
    assert(all(tf2), "paper05c: cycle table rows could not be matched back to the feature table.");
    J.Duration         = dur(loc2);
    J.InterphaseDurMin = double(T.InterphaseDurMin(loc2));
end

function spec = armSpec(targetKey)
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
            error("paper05c: no armSpec for '%s'.", targetKey);
    end
end

function refFile = findOrBuildRef(cfg, r, targetKey, armS)
    fname = "cytoplasm_only_reference_peak2peak.mat";
    cands = [fullfile(cfg.outRoot, "ncperiod",  targetKey, "reference", armS.refFolders, fname), ...
             fullfile(cfg.outRoot, "chk1delay", targetKey, "reference", armS.refFolders, fname)];
    hit = cands(arrayfun(@isfile, cands));
    if ~isempty(hit)
        refFile = hit(1); fprintf("paper05c: reusing cached reference %s\n", refFile); return;
    end
    saveDir = fileparts(cands(1));
    if ~isfolder(saveDir), mkdir(saveDir); end
    refFile = visualization.buildCytoplasmReference(cfg.analysisRoot, r.experiment, r.matFile, ...
        "DatasetVar", armS.cytVar, "SignalCol", cfg.signalCol, "SaveDir", saveDir);
end

function ds = ensureDNAFeatures(ds, armName)
    hasCol = isfield(ds, "cycle") && istable(ds.cycle) && ...
             ismember("DNA_FC_CYCLE", string(ds.cycle.Properties.VariableNames));
    if ~hasCol
        fprintf("paper05c: %s missing DNA_FC_CYCLE -> calcCycleAdditionalFeatures\n", armName);
        ds = visualization.calcCycleAdditionalFeatures(ds);
    end
end
