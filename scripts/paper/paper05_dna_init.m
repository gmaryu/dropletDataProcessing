%% paper05_dna_init.m  —  DNA-replication set-point vs Cdk1 phase / nuclear size (Fig 3)
%
% Fifth paper-panel driver (the "replication set-point" figure). Where paper03/04
% describe the Cdk1 PHASE call, this driver asks the downstream question the phase
% call enables: how does the AMOUNT of DNA replicated in a cell cycle relate to the
% phase (P1/P2/P3) and to interphase geometry (nuclear volume, N/C ratio)?
%
% TWO RUN MODES (set targetKey at the top):
%   * targetKey = "" (empty)  -> POOLED cross-batch figure over all cfg.trainingKeys.
%       Produces panels (1) relations, (2) threshold AND (3) set-point. The set-point
%       IS a cross-batch invariance claim (a near-absolute nuclear-volume threshold
%       that sits at ~the same volume in every extract even though the extracts'
%       nuclear sizes span ~12x), so it only means something pooled.
%   * targetKey = "<registry key>"  -> SINGLE-dataset figure for one condition.
%       Produces ONLY panels (1) relations and (2) threshold for that one batch.
%       Panel (3) is skipped: a set-point cannot be established from a single batch.
%
% THE CLAIMS (see the DNA-replication set-point memory / dna_replication_analysis.md):
%   * Non-monotonic vs geometry: DNA fold change is highest in P2, lowest in P3,
%     P1 intermediate (Relations panel + Kruskal-Wallis).
%   * Sign reversal within phase (Simpson): DNA-vs-nuclear-size is POSITIVE in P1
%     (bigger -> more replication) and NEGATIVE in P2 (bigger -> stalling). Always
%     read stats.withinPhase per phase, never the pooled rho.
%   * ON is a threshold, OFF is not: replication turning ON separates cleanly on
%     nuclear volume (high AUC, tight CI); arrest (OFF) is graded (AUC~0.5, CI
%     diverges) — Threshold panel, ON vs OFF edge.
%   * Near-absolute set-point ~7k um^3 (POOLED only): the per-batch ON thresholds
%     cluster and do NOT track batch nuclear size. The one batch (20240821) whose
%     nuclei sit entirely above the set-point is correctly flagged N.D. — a positive
%     control, not a failure.
%
% WHY THIS IS A STAGE-B (post-hoc) ANALYSIS — never circular
%   The phase labels come from the Cdk1-waveform-only classifier and are NEVER fed
%   back into the DNA analysis (exactly like plotPhaseGrowthContingency). The
%   supervised model is the SAME pooled, fixed-stats production model from
%   build_phase_models, APPLIED to each batch WITHOUT refit
%   (postprocessing.applyPhaseClassifier). The DNA metric (DNA_FC_CYCLE, current/
%   previous cycle Q90 fold change) is an independent read-out from dataSet.cycle.
%
% Layers (see the paper-panel pipeline design):
%   compute : toolbox/+postprocessing/extractShapeFeatures     (Cdk1 shape features)
%             toolbox/+postprocessing/applyPhaseClassifier      (pooled model, no refit)
%             toolbox/+visualization/calcCycleAdditionalFeatures (DNA_FC_CYCLE, if missing)
%   plot    : toolbox/+visualization/plotDNAReplicationRelations (4-panel + withinPhase)
%             toolbox/+visualization/plotDNAReplicationThreshold  (ON/OFF edge logistic)
%             toolbox/+visualization/plotDNAReplicationSetpoint    (per-batch + pooled)
%   driver  : this file (load batch(es) -> apply model -> DNA relations/threshold[/setpoint])
%
% Models are NEVER refit here: build_phase_models must have run first
% (results/models/supervised_phase_model.mat). Output:
%   results/dnainit/pooled/{relations,threshold,setpoint}/   (POOLED mode)
%   results/dnainit/<targetKey>/{relations,threshold}/       (SINGLE mode; idempotent)

%% ---- headless robustness ----------------------------------------------------
% Run via `matlab -batch` (no display): keep every figure invisible so the offscreen
% software-GL path never stalls exportgraphics, and close each heavy figure once
% saved (see paper03's run note). savefig repairs to painters/visible internally.
set(groot, "defaultFigureVisible", "off");

%% ---- pick the run mode ------------------------------------------------------
% "" -> pooled over all training batches (adds the cross-batch set-point panel).
% "<registry key>" -> single dataset, relations + threshold only.
targetKey = "20240926_CHIR124";   % single-dataset: 20240926 CHIR124 control droplets

cfg = paper00_config;             % paths, registry, figure style, loader
if strlength(targetKey) == 0
    keys     = cfg.trainingKeys;  % all 5 control training datasets (pooled set-point)
    modeName = "pooled";
    doSetpoint = true;
else
    assert(isKey(cfg.registry, char(targetKey)), ...
        "paper05_dna_init: unknown targetKey '%s'. Known keys: %s", ...
        targetKey, strjoin(string(cfg.registry.keys), ", "));
    keys     = targetKey;         % ONE dataset
    modeName = targetKey;
    doSetpoint = false;           % a set-point needs multiple batches
end

%% ---- output folders --------------------------------------------------------
outDir = fullfile(cfg.outRoot, "dnainit", modeName);
relDir = fullfile(outDir, "relations");
thrDir = fullfile(outDir, "threshold");
spDir  = fullfile(outDir, "setpoint");
dirs = [outDir, relDir, thrDir];
if doSetpoint, dirs = [dirs, spDir]; end
for d = dirs, if ~isfolder(d), mkdir(d); end, end

%% ---- require the pooled production model (built once by build_phase_models) -
supFile = fullfile(cfg.modelDir, "supervised_phase_model.mat");
assert(isfile(supFile), ...
    "paper05_dna_init: pooled supervised model not found (%s). Run build_phase_models first.", supFile);
S = load(supFile, "model");               % pooled, fixed-stats LDA (applied, never refit)

%% ---- load each batch: features + DNA columns + applied phase ---------------
% Each control batch is loaded against its OWN (folder-default control) cytoplasm
% reference, features are Cdk1 waveform SHAPE only, the pooled model is applied
% without refit, and dataSet.cycle is guaranteed to carry DNA_FC_CYCLE. The plot
% functions consume aligned cell arrays {Ts, dataSets} + one combined phaseTbl.
nB         = numel(keys);
Ts         = cell(1, nB);
dataSets   = cell(1, nB);
preds      = cell(1, nB);
for k = 1:nB
    B           = cfg.load(keys(k));
    dataSets{k} = ensureDNAFeatures(B.dataSet, keys(k));     % DNA_FC_CYCLE present
    Ts{k}       = postprocessing.extractShapeFeatures(B.nucData, dataSets{k}, B.traceInfo, B.refPath);
    preds{k}    = postprocessing.applyPhaseClassifier(Ts{k}, S.model, "batchName", keys(k));
    fprintf("loaded %-22s -> %d droplets, %d classified cycles\n", ...
        keys(k), height(Ts{k}), height(preds{k}));
end
% Combined per-cycle phase table (BatchName = datasetKey, matching batchNames so the
% DNA-function join keys on batch when there is more than one).
combined   = vertcat(preds{:});
batchNames = keys;

%% ---- PANEL 1: DNA vs phase / N/C / nuclear size ---------------------------
% Four panels + the per-phase trend table (stats.withinPhase), which is where the
% within-phase sign reversal lives. Reuse its joined cycleTable downstream so the
% (Ts,dataSet)->phase join is computed once.
relOut = visualization.plotDNAReplicationRelations(combined, Ts, dataSets, batchNames, ...
    "phaseCol", "PhasePred", "saveDir", relDir);
close all force;

%% ---- PANEL 2: ON/OFF replication threshold vs geometry ---------------------
% ON edge = P1 (replicating, FC>=thr), OFF edge = P2+P3 (arrested). Bootstrap CIs
% on the logistic 50% switch value + AUC show ON is a sharp threshold while OFF is
% graded. conditionName tags the .thresholds table + figure with the run mode.
thrOut = visualization.plotDNAReplicationThreshold(combined, Ts, dataSets, batchNames, ...
    "phaseCol", "PhasePred", "conditionName", modeName, ...
    "nBoot", 500, "cycleTable", relOut.cycleTable, "saveDir", thrDir);
close all force;

%% ---- PANEL 3: batch-invariant nuclear-volume set-point (POOLED only) -------
% Per-batch + pooled ON threshold on nuclear volume; embryoBand overlays the in-vivo
% stage-1..8 nuclear-size range. Skipped in single-dataset mode (no cross-batch
% invariance to test).
spOut = [];
if doSetpoint
    spOut = visualization.plotDNAReplicationSetpoint(combined, Ts, dataSets, batchNames, ...
        "phaseCol", "PhasePred", "predictor", "nucVol", "nBoot", 300, ...
        "embryoBand", [8000 30000], "embryoLabel", "embryo st.1-8", "saveDir", spDir);
    close all force;
end

%% ---- console summary --------------------------------------------------------
fprintf("\n================ paper05 DNA figure built (%s) ================\n", modeName);
fprintf(" batches    : %s\n", strjoin(keys, ", "));
fprintf(" signal     : %s   (DNA metric = DNA_FC_CYCLE, Q90 fold change)\n", cfg.signalCol);
fprintf(" [relations] DNA vs phase Kruskal-Wallis p = %.3g\n", relOut.stats.kwPhase);
if isfield(relOut.stats, "dunn") && ~isempty(relOut.stats.dunn)
    fprintf("   Dunn post-hoc (Holm-adjusted) pairwise:\n");
    disp(relOut.stats.dunn);
end
fprintf("   within-phase DNA-vs-log(nucVol) slope (sign reversal expected P1>0, P2<0):\n");
disp(relOut.stats.withinPhase(:, {'Phase','n','rhoLogVol','pLogVol','slopeLogVol'}));
fprintf(" [threshold] ON vs OFF edge (nuclear volume) — ON should be the sharp one:\n");
disp(thrOut.thresholds(:, intersect(["Edge","Predictor","Threshold","AUC","ThreshLo","ThreshHi"], ...
    string(thrOut.thresholds.Properties.VariableNames), "stable")));
if doSetpoint
    fprintf(" [setpoint]  pooled ON set-point = %.0f um^3  [%.0f, %.0f]  (AUC %.2f)\n", ...
        spOut.setpoint, spOut.pooled.ThreshLo, spOut.pooled.ThreshHi, spOut.pooled.AUC);
    idn = spOut.perBatch(spOut.perBatch.Identifiable, :);
    fprintf("   identifiable batches: %d/%d  (N.D. batches sit above the set-point)\n", ...
        height(idn), height(spOut.perBatch));
    if ~isempty(idn)
        fprintf("   per-batch thr does NOT track nuclear size: size span %.1fx, threshold span %.1fx\n", ...
            max(idn.NucVolMedian)/min(idn.NucVolMedian), max(idn.Threshold)/min(idn.Threshold));
    end
    fprintf(" NOTE: set-point is a cross-batch invariance claim; single-day perturbation\n");
    fprintf("       comparisons (e.g. CHIR124) belong in paper04, not this pooled figure.\n");
else
    fprintf(" [setpoint]  skipped (single-dataset mode — needs multiple batches).\n");
end
fprintf(" saved to   : %s\n", outDir);
fprintf("===================================================================\n");


% =====================================================================
% Local helpers (driver-private)
% =====================================================================

function ds = ensureDNAFeatures(ds, batchKey)
%ENSUREDNAFEATURES  Guarantee dataSet.cycle carries the DNA fold-change column.
%   The DNA analysis reads DNA_FC_CYCLE straight from dataSet.cycle. Most batches
%   ship it (calcCycleAdditionalFeatures ran during postprocessing), but some
%   older exports (e.g. 20240821) did not, and those would error in the DNA join.
%   Recompute the cycle-level features for any such batch so the driver is robust
%   regardless of when the batch was exported.
    hasCol = isfield(ds, "cycle") && istable(ds.cycle) && ...
             ismember("DNA_FC_CYCLE", string(ds.cycle.Properties.VariableNames));
    if ~hasCol
        fprintf("paper05_dna_init: %s missing DNA_FC_CYCLE -> calcCycleAdditionalFeatures\n", batchKey);
        ds = visualization.calcCycleAdditionalFeatures(ds);
    end
end
