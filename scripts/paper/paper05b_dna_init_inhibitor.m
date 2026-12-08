%% paper05b_dna_init_inhibitor.m  —  DNA-replication ON switch vs nuclear size: control vs inhibitor
%
% Perturbation companion to paper05_dna_init. paper05 establishes, on control
% droplets, that DNA replication switches ON (P1 cycles, DNA_FC >= 1.3) above a
% near-absolute nuclear-volume set-point. This driver asks, within ONE experiment
% day, how an inhibitor moves that switch:
%   * CHIR124 (Chk1 inhibitor)      -> earlier finding: ON volume threshold ~2x higher
%   * aphidicolin (Pol alpha/delta) -> replication itself impaired
%
% Both arms of the same day are processed identically: each arm's Nuc(+) droplets
% are scored against a cytoplasm reference built from ITS OWN Nuc(-) droplets
% (cached refs from paper04/04b/07 are reused), the pooled production supervised
% model is APPLIED without refit, and DNA_FC_CYCLE is read from dataSet.cycle.
% NOTE: the control arm therefore uses the per-arm cached reference, not the
% folder-default one paper05 single mode uses — the control numbers may differ
% slightly from results/dnainit/<key>/threshold.
%
% Layers:
%   compute : postprocessing.extractShapeFeatures / applyPhaseClassifier
%             postprocessing.compareDNAReplicationOnset   (ON-edge shift, droplet bootstrap)
%   plot    : visualization.plotDNAReplicationRelations / plotDNAReplicationThreshold (per arm)
%             visualization.plotDNAReplicationOnsetComparison                          (arms)
%   driver  : this file
%
% Output: results/dnainit/<targetKey>/inhibitor/{<arm>/relations, <arm>/threshold, compare}/
% HARD RULE: single biological day — report the shift as this day's, not as a
% general N/C / set-point estimate.

%% ---- headless robustness ----------------------------------------------------
set(groot, "defaultFigureVisible", "off");

%% ---- the ONE experiment -----------------------------------------------------
if ~exist("targetKey", "var"), targetKey = "20240926_CHIR124"; end
targetKey  = convertCharsToStrings(targetKey);
rebuildRef = false;
nBoot      = 1000;

cfg  = paper00_config;
r    = cfg.registry(char(targetKey));
spec = armSpec(targetKey);                        % reference arm first
arms = [spec.ctrl, spec.pert];
names = [arms.name];
outDir = fullfile(cfg.outRoot, "dnainit", targetKey, "inhibitor");
cmpDir = fullfile(outDir, "compare");
for d = [outDir, cmpDir], if ~isfolder(d), mkdir(d); end, end

supFile = fullfile(cfg.modelDir, "supervised_phase_model.mat");
assert(isfile(supFile), "paper05b: pooled supervised model not found (%s). Run build_phase_models first.", supFile);
S = load(supFile, "model");

%% ---- per arm: load -> phase -> DNA relations + threshold ----------------------
J = cell(1,2); relOut = cell(1,2); thrOut = cell(1,2);
for a = 1:2
    ref = findOrBuildRef(cfg, r, targetKey, arms(a), rebuildRef);
    B = postprocessing.loadPostprocessedBatch(cfg.analysisRoot, r.experiment, r.matFile, ...
            r.signalCol, "DatasetVar", arms(a).nucVar, "RefPath", ref);
    ds   = ensureDNAFeatures(B.dataSet, names(a));
    T    = postprocessing.extractShapeFeatures(B.nucData, ds, B.traceInfo, B.refPath);
    pred = postprocessing.applyPhaseClassifier(T, S.model, "batchName", names(a));
    fprintf("paper05b: %-12s (%s) -> %d droplets, %d classified cycles\n", ...
        names(a), arms(a).nucVar, height(T), height(pred));

    armDir = fullfile(outDir, names(a));
    relOut{a} = visualization.plotDNAReplicationRelations(pred, T, ds, names(a), ...
        "phaseCol", "PhasePred", "saveDir", fullfile(armDir, "relations"));
    close all force;
    thrOut{a} = visualization.plotDNAReplicationThreshold(pred, T, ds, names(a), ...
        "phaseCol", "PhasePred", "conditionName", names(a), "nBoot", 500, ...
        "cycleTable", relOut{a}.cycleTable, "saveDir", fullfile(armDir, "threshold"));
    close all force;
    J{a} = relOut{a}.cycleTable;
end

%% ---- control vs inhibitor: ON-edge shift ------------------------------------
Cmp = postprocessing.compareDNAReplicationOnset(J, names, "nBoot", nBoot);
visualization.plotDNAReplicationOnsetComparison(Cmp, J, ...
    "title", targetKey + ": DNA replication ON switch, " + names(1) + " vs " + names(2), ...
    "saveDir", cmpDir);
close all force;

writetable(Cmp.onset,      fullfile(cmpDir, "onset_thresholds.csv"));
writetable(Cmp.shift,      fullfile(cmpDir, "onset_shift.csv"));
writetable(Cmp.phaseComp,  fullfile(cmpDir, "phase_composition.csv"));
writetable(Cmp.dnaByPhase, fullfile(cmpDir, "dna_by_phase.csv"));
writetable(Cmp.nucVolOn,   fullfile(cmpDir, "p1_nucvol.csv"));
allThr = vertcat(thrOut{1}.thresholds, thrOut{2}.thresholds);
writetable(allThr, fullfile(cmpDir, "threshold_edges_both_arms.csv"));
wp = cell(1,2);
for a = 1:2
    wp{a} = relOut{a}.stats.withinPhase;
    wp{a}.Condition = repmat(names(a), height(wp{a}), 1);
end
writetable(vertcat(wp{:}), fullfile(cmpDir, "within_phase_trends.csv"));

%% ---- console summary --------------------------------------------------------
fprintf("\n================ paper05b DNA onset: %s ================\n", targetKey);
fprintf(" arms : %s (%s) vs %s (%s)\n", names(1), arms(1).nucVar, names(2), arms(2).nucVar);
fprintf(" [phase composition] chi2 p = %s\n", num2str(Cmp.phaseChi2P, 3));
disp(Cmp.phaseComp);
fprintf(" [DNA FC per phase]\n"); disp(Cmp.dnaByPhase);
fprintf(" [P1 nuclear volume] rank-sum p = %s\n", num2str(Cmp.nucVolOnP, 3)); disp(Cmp.nucVolOn);
fprintf(" [ON switch, droplet bootstrap n=%d]\n", nBoot); disp(Cmp.onset);
fprintf(" [shift pert/ref]\n"); disp(Cmp.shift);
fprintf(" [ON/OFF edges per arm]\n"); disp(allThr);
fprintf(" [within-phase DNA vs log nucVol]\n");
disp(vertcat(wp{:}));
fprintf(" NOTE: single biological day. LR p-values are cycle-level (anti-conservative);\n");
fprintf("       prefer the droplet-bootstrap ratio CI.\n");
fprintf(" saved to : %s\n", outDir);
fprintf("=========================================================\n");


% =====================================================================
% Local helpers (driver-private; armSpec/findOrBuildRef as in paper04b)
% =====================================================================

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
            error("paper05b: no armSpec for '%s'.", targetKey);
    end
end

function refFile = findOrBuildRef(cfg, r, targetKey, armS, rebuild)
    fname = "cytoplasm_only_reference_peak2peak.mat";
    cands = [fullfile(cfg.outRoot, "ncperiod",  targetKey, "reference", armS.refFolders, fname), ...
             fullfile(cfg.outRoot, "chk1delay", targetKey, "reference", armS.refFolders, fname)];
    if ~rebuild
        hit = cands(arrayfun(@isfile, cands));
        if ~isempty(hit)
            refFile = hit(1); fprintf("paper05b: reusing cached reference %s\n", refFile); return;
        end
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
        fprintf("paper05b: %s missing DNA_FC_CYCLE -> calcCycleAdditionalFeatures\n", armName);
        ds = visualization.calcCycleAdditionalFeatures(ds);
    end
end
