%% paper03_phase.m  —  Cdk1 3-phase classification figure (Fig 1)
%
% Third paper-panel driver (the "phase classification" figure). It presents the
% Cdk1-dynamics-based P1/P2/P3 classifier that every later driver (paper04-06)
% keys its analysis on. The figure carries TWO SEPARATE claims, kept distinct:
%
%   * GMM (unsupervised) — "Cdk1 activity splits into 3 groups". Shown on the
%     representative date (20240926) ALONE, on purpose: a 3-cluster structure
%     visible WITHIN one homogeneous extract rebuts the criticism that pooling
%     different days manufactured the clusters. MAIN GMM panels are therefore
%     single-date (repBatch fit).
%   * Supervised (LDA) — "P1/P2 overlap, so draw the boundary with a classifier"
%     and "rising N/C vol ratio shifts the Phase". The supervised model itself
%     STAYS the pooled, fixed-stats production model from build_phase_models;
%     only the DISPLAY is single-date (20240926 cycles coloured by that model).
%
% MAIN vs SUPP (see the Fig1 design memory):
%   MAIN (results/phase/<key>/main/) — single-date, 20240926 only:
%     - phase_classification_summary : repBatch GMM + k-selection + rep waveforms,
%                                      pooled supervised LOBO confusion
%     - gmm_projection/              : single-date LDA 2-D separation of the GMM groups
%     - <key>_phase_panel           : supervised N/C-vs-period scatter (pooled model,
%                                      single-date display) via makeDatePhasePanel
%   SUPP (results/phase/<key>/supp/) — pooled / multi-day:
%     - pooled/                      : the pooled GMM summary + projection copied from
%                                      results/models/ (built once by build_phase_models)
%     - transfer/                    : the pooled supervised model applied to the OTHER
%                                      training days (reproducibility across extracts)
%     - NC_threshold_P1P2           : multi-day, batch-level bootstrap N/C50 forest
%
% HARD RULE — never quote an N/C50 value + CI from a single day. The single-date
% MAIN scatter is ILLUSTRATION only; the ONLY headline N/C50 number in this figure
% comes from estimatePhaseTransitionNC's batch-level (multi-day) bootstrap below.
%
% Layers (see the paper-panel pipeline design):
%   compute : toolbox/+postprocessing (extractShapeFeatures, apply*/estimate*)
%   plot    : toolbox/+visualization  (makePhaseClassificationSummary,
%                                      plotGMMprojection, makeDatePhasePanel)
%   driver  : this file  (load 5 training batches -> apply saved models -> plot)  <- MAIN = ONE date
%
% Models are NEVER refit here for production: build_phase_models must have run
% first (results/models/*.mat). This driver APPLIES the pooled supervised model,
% and only fits a repBatch GMM as a single-date ILLUSTRATION written under
% results/phase/ — it never touches the pooled models in results/models/.
%
% Output: results/phase/<experiment>/{main,supp}/  (idempotent; overwrites on re-run).

%% ---- headless robustness ----------------------------------------------------
% This driver is run via `matlab -batch` (no display): the GPU is unavailable and
% figures render through the offscreen software-GL path. Keep every figure INVISIBLE
% and close each heavy one as soon as it is saved — many simultaneously-open figures
% under software rendering can stall exportgraphics (that hang cost a full run once).
set(groot, "defaultFigureVisible", "off");

%% ---- pick the ONE date this figure is built on -----------------------------
cfg     = paper00_config;                 % paths, registry, figure style, loader
mainKey = cfg.repKey;                     % "20240926_CHIR124" — the MAIN single date
keys    = cfg.trainingKeys;               % all 5 training datasets (SUPP needs them all)

%% ---- output folders --------------------------------------------------------
outDir  = fullfile(cfg.outRoot, "phase", mainKey);
mainDir = fullfile(outDir, "main");
suppDir = fullfile(outDir, "supp");
for d = [outDir, mainDir, suppDir], if ~isfolder(d), mkdir(d); end, end

%% ---- require the pooled production models (built once by build_phase_models)
supFile = fullfile(cfg.modelDir, "supervised_phase_model.mat");
assert(isfile(supFile), ...
    "paper03_phase: pooled supervised model not found (%s). Run build_phase_models first.", supFile);
S = load(supFile, "model");               % pooled, fixed-stats LDA (the analysis basis)

%% ---- load every training batch + extract Cdk1 shape features ----------------
% Same load/extract as build_phase_models: the MAIN repBatch summary needs the
% pooled supervised fit + the rep-batch GMM, and the SUPP transfer / N/C50 panels
% need all five. Features are Cdk1 waveform SHAPE only (never N/C, period, vol).
nB         = numel(keys);
Ts         = cell(1, nB);
raw        = cell(1, nB);
batchNames = strings(1, nB);
for k = 1:nB
    B          = cfg.load(keys(k));
    raw{k}     = struct("nucData", B.nucData, "dataSet", B.dataSet, ...
                        "traceInfo", B.traceInfo, "refPath", B.refPath);
    Ts{k}      = postprocessing.extractShapeFeatures(B.nucData, B.dataSet, B.traceInfo, B.refPath);
    batchNames(k) = regexp(keys(k), '^\d{8}', 'match', 'once');   % 8-digit date = labels.xlsx key
    fprintf("loaded %-22s -> batch %s : %d droplets\n", keys(k), batchNames(k), height(Ts{k}));
end
repIdx = find(keys == mainKey, 1);
assert(~isempty(repIdx), "paper03_phase: repKey '%s' is not in trainingKeys.", mainKey);

labels = readtable(cfg.labelsFile);       % manual P1/P2/P3 labels (supervised LOBO)

%% ============================================================================
%  MAIN  —  20240926 ONLY
%  ============================================================================

%% ---- MAIN 1: single-date GMM summary (repBatch) + pooled supervised LOBO ----
% gmmFitMode="repBatch" with repIdx = 20240926 makes the GMM, its k-selection and
% the representative waveforms single-date (the "3 groups within one extract"
% claim), while the supervised classifier is still fit on all pooled cycles.
% saveDir = mainDir writes an ILLUSTRATION repBatch GMM here; it does NOT overwrite
% the pooled production model in results/models/.
mainSummary = visualization.makePhaseClassificationSummary(Ts, batchNames, labels, raw{repIdx}, ...
    "gmmFitMode", "repBatch", "repIdx", repIdx, "saveDir", mainDir);

%% ---- MAIN 2: single-date GMM 2-D separation projection ----------------------
% Free the large summary figure first (only its struct is needed below), then draw
% the projection with a lighter grid and no extra PCA/loadings figures — those are
% backup slides and the SUPP pooled projection already carries them (from
% build_phase_models). GridN 120 + Extras=false is the headless-safe combination.
if isfield(mainSummary, "fig") && isgraphics(mainSummary.fig), close(mainSummary.fig); end
visualization.plotGMMprojection(mainSummary, Ts, "Subset", "rep", "RepIndex", repIdx, ...
    "GridN", 120, "Extras", false, "SaveDir", fullfile(mainDir, "gmm_projection"));
close all force;

%% ---- MAIN 3: supervised N/C-vs-period scatter (pooled model, single date) ---
% Applies the POOLED production LDA to the 20240926 cycles (no refit): the model
% stays multi-day, only the displayed points are single-date. No N/C50 number is
% printed here — this panel is illustration (see HARD RULE).
mainPanel = visualization.makeDatePhasePanel(raw{repIdx}, S.model, ...
    "batchName", mainKey, "saveDir", mainDir);
close all force;

%% ============================================================================
%  SUPP  —  pooled / multi-day
%  ============================================================================

%% ---- SUPP 1: copy the pooled GMM summary + projection (built once) ----------
% build_phase_models already wrote the pooled (n=all-5) GMM summary and projection
% into results/models/. Copy them into supp/pooled/ so the SUPP folder is
% self-contained; they are NOT regenerated here (no pooled refit).
pooledDir = fullfile(suppDir, "pooled");
if ~isfolder(pooledDir), mkdir(pooledDir); end
copyIfPresent(fullfile(cfg.modelDir, "phase_classification_summary.pdf"), pooledDir);
copyIfPresent(fullfile(cfg.modelDir, "phase_classification_summary.fig"), pooledDir);
copyIfPresent(fullfile(cfg.modelDir, "gmm_projection"),                    fullfile(pooledDir, "gmm_projection"));

%% ---- SUPP 2: transfer — pooled supervised model applied to the OTHER days ---
% Reproducibility across extracts: score each non-rep training day with the SAME
% pooled model (no refit) and draw its N/C-vs-period phase scatter.
transferDir = fullfile(suppDir, "transfer");
if ~isfolder(transferDir), mkdir(transferDir); end
for k = 1:nB
    if k == repIdx, continue; end          % rep date is the MAIN panel
    visualization.makeDatePhasePanel(raw{k}, S.model, ...
        "batchName", keys(k), "saveDir", transferDir);
    close all force;
end

%% ---- SUPP 3: multi-day batch-level N/C50 forest (the ONLY headline N/C50) ----
% Reuses the pooled supervised result already computed inside the MAIN summary
% (mainSummary.sup) so the classifier is not refit. Batch-level bootstrap = the
% inference unit that generalises across extracts; this is the sole source of any
% N/C50 value + CI quoted for this figure.
ncOut = postprocessing.estimatePhaseTransitionNC(Ts, batchNames, labels, ...
    "sup", mainSummary.sup, "saveDir", suppDir);
close all force;

%% ---- console summary --------------------------------------------------------
gc = mainSummary.gmm.model.counts;
fprintf("\n================ paper03 phase figure built ================\n");
fprintf(" MAIN date        : %s  (single-date GMM + pooled-model display)\n", mainKey);
fprintf(" supervised LOBO  : overall=%.3f  P1/P2=%.3f  P2/P3=%.3f  (pooled model)\n", ...
    mainSummary.sup.lobo.overall, mainSummary.sup.lobo.accP1P2, mainSummary.sup.lobo.accP2P3);
fprintf(" MAIN GMM (repBat): P1=%d P2=%d P3=%d cycles (20240926 only)\n", gc(1), gc(2), gc(3));
fprintf(" N/C50 (batch CI) : %.3f  [%.3f, %.3f]   <- multi-day headline (HARD RULE)\n", ...
    ncOut.nc50, ncOut.ciBatch(1), ncOut.ciBatch(2));
fprintf(" MAIN saved to    : %s\n", mainDir);
fprintf(" SUPP saved to    : %s\n", suppDir);
fprintf("============================================================\n");


% =====================================================================
% Local helpers (driver-private)
% =====================================================================

function copyIfPresent(src, dstDir)
%COPYIFPRESENT  Copy a pooled build output into the SUPP folder if it exists.
%   src may be a file or a folder; a missing src is skipped with a note (the SUPP
%   panels are secondary and must never abort the MAIN figure).
    if isfile(src) || isfolder(src)
        copyfile(src, dstDir);
    else
        fprintf("paper03_phase: pooled output not found, skipped copy: %s\n", src);
    end
end
