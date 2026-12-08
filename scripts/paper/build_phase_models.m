%% build_phase_models.m  —  fit the phase classifiers once, save for every downstream driver
%
% Model-building stage of the paper-panel pipeline (the "paper00 stage"). It reads
% the 5 training datasets named in paper00_config, extracts Cdk1 shape features from
% each, then fits BOTH phase models on the pooled labelled cycles:
%   * supervised  : fixed-stats LDA (postprocessing.runPhaseClassifierSupervised),
%                   the analysis basis for paper03+ (each cycle -> P1/P2/P3).
%   * unsupervised: pooled 3-component GMM (postprocessing.runPhaseGMM,
%                   fitMode="pooled"), an independent 3-phase view / repro check.
% Both are fit on Cdk1 waveform SHAPE only — never N/C, period, volume, cycle number
% or condition — so the downstream N/C-vs-period readouts stay independent checks.
%
% Run this ONCE. Downstream paperNN drivers load the saved models and APPLY them
% (postprocessing.applyPhaseClassifier / applyPhaseGMM); they never refit.
%
% OUTPUT (under cfg.modelDir = results/models/):
%   supervised_phase_model.mat        {model, lobo}         -> applyPhaseClassifier
%   phase_gmm_model.mat               {model}               -> applyPhaseGMM
%   phase_classification_models.mat   {supModel,supLobo,gmmModel,meta}  bundle
%   phase_classification_summary.pdf/.png/.fig, supervised_phase_cycles.csv
%   gmm_projection/*                  GMM 2-D separation diagnostic

cfg  = paper00_config;
keys = cfg.trainingKeys;
nB   = numel(keys);

%% Load each training batch & extract shape features
Ts         = cell(1, nB);
raw        = cell(1, nB);
batchNames = strings(1, nB);
for k = 1:nB
    B          = cfg.load(keys(k));
    raw{k}     = B;
    Ts{k}      = postprocessing.extractShapeFeatures(B.nucData, B.dataSet, B.traceInfo, B.refPath);
    % batchName must match the BatchName column in labels.xlsx (the 8-digit date).
    batchNames(k) = regexp(keys(k), '^\d{8}', 'match', 'once');
    fprintf("loaded %-22s -> batch %s : %d droplets\n", keys(k), batchNames(k), height(Ts{k}));
end
repIdx = find(keys == cfg.repKey, 1);
assert(~isempty(repIdx), "repKey '%s' is not in trainingKeys.", cfg.repKey);

%% Manual P1/P2/P3 labels (fit the supervised classifier)
labels = readtable(cfg.labelsFile);

%% Fit both models + save + summary figure
% makePhaseClassificationSummary runs runPhaseClassifierSupervised (pooled fixed-stats
% LDA) and runPhaseGMM (pooled GMM), then writes all model .mat files, the CSV of
% classified cycles, and the summary figure into cfg.modelDir.
repRaw = struct("nucData",   raw{repIdx}.nucData, ...
                "dataSet",   raw{repIdx}.dataSet, ...
                "traceInfo", raw{repIdx}.traceInfo, ...
                "refPath",   raw{repIdx}.refPath);
out = visualization.makePhaseClassificationSummary(Ts, batchNames, labels, repRaw, ...
        "gmmFitMode", "pooled", "repIdx", repIdx, "saveDir", cfg.modelDir);

%% GMM 2-D separation diagnostic (pooled -> project all batches)
visualization.plotGMMprojection(out, Ts, "Subset", "all", ...
        "SaveDir", fullfile(cfg.modelDir, "gmm_projection"));

%% Console report
fprintf("\n================ phase models built ================\n");
fprintf(" training batches : %s\n", strjoin(batchNames, ", "));
fprintf(" supervised LOBO  : overall=%.3f  P1/P2=%.3f  P2/P3=%.3f\n", ...
    out.sup.lobo.overall, out.sup.lobo.accP1P2, out.sup.lobo.accP2P3);
gc = out.gmm.model.counts;
fprintf(" GMM (pooled)     : P1=%d P2=%d P3=%d cycles\n", gc(1), gc(2), gc(3));
fprintf(" models saved to  : %s\n", cfg.modelDir);
fprintf("   apply downstream with postprocessing.applyPhaseClassifier / applyPhaseGMM\n");
fprintf("====================================================\n");
