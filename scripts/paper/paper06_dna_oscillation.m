%% paper06_dna_oscillation.m  —  DNA-replication limit & maternal-resource exhaustion (Fig 4)
%
% Sixth paper-panel driver. paper05 established a nuclear-volume set-point for
% switching replication ON; this driver closes the loop with the RESOURCE side of
% the same story: how many rounds of DNA replication a droplet's finite maternal
% pool can actually sustain, and what that implies for an embryo.
%
% TWO COMPLEMENTARY DIRECTIONS (forward + reverse of the same resource-scaling law)
%
%   FORWARD  (visualization.predReplicationLimit)
%     Given a droplet's diameter d and sperm count m, and an embryo reference
%     (diameter D = 1300 um, MBT at cycle N = 12), predict how many replication
%     rounds k the droplet's share of maternal resources can support:
%         k = log2(1 + (2/m)*d_rate*(d/D)^3*(2^N - 1)).
%     This is a PREDICTION from geometry alone -- it never looks at the DNA data.
%
%   REVERSE  (postprocessing.estimateReplicationExhaustion)   <-- new in this driver
%     For droplets that actually reached Phase 3 (Cdk1 arrest), read the DNA/cyto
%     ratio at the arrested plateau (DNACR_P3) and at t=0 (DNACR_t0). Their log2
%     ratio is the effective number of replication rounds the droplet completed,
%         kObs = log2(DNACR_P3 / DNACR_t0),
%     and inverting the SAME law (holding D and d_rate fixed, using the droplet's
%     own d and m) gives the embryo cycle number at which a D-diameter embryo would
%     exhaust that maternal-resource pool:
%         K = log2(1 + (m/(2*d_rate))*(D/d)^3*(2^kObs - 1)).
%     Where the forward direction ASSUMES N = 12 and predicts k, the reverse
%     MEASURES kObs and predicts K. If arrest matches the reference embryo, K ~ 12;
%     the spread of K across very different droplet sizes tests whether maternal
%     resource exhaustion is a size-invariant set-point (like paper05's ON switch).
%
% WHY THIS DRIVER RUNS PER-DATASET (NOT pooled)
%   An earlier pooled-over-five-controls version washed out real per-dataset
%   structure: the forward predReplicationLimit prediction correlates with the
%   observed rounds (positive) and observed rounds fall with sperm count on the
%   quality-controlled batches, but two low-quality batches destroyed both signals
%   when pooled -- 20240821_control replicates before t=0 (biasing the DNACR_t0
%   anchor) and 20250806_HistonemRNA stops oscillating before Phase 3 (its "arrest"
%   is not a true replication plateau; kObs goes negative). So this driver processes
%   each dataset on its own (runKeys), writing results/dnaosc/<dataset>/, and the
%   default runKeys are the two quality-controlled controls that reproduce the
%   earlier predicted-vs-observed and rounds-vs-sperm findings.
%
% WHY THIS IS STAGE-B (post-hoc) -- never circular
%   Phase 3 comes from the Cdk1-waveform-only classifier and is never fed back into
%   the DNA/resource calculation. DNACR_DNA (DNA/cytoplasm ratio) is an independent
%   read-out from dataSet.cycle. Same discipline as paper05 / plotPhaseGrowthContingency.
%
% Layers (see the paper-panel pipeline design):
%   compute : toolbox/+postprocessing/extractShapeFeatures      (Cdk1 shape features)
%             toolbox/+postprocessing/applyPhaseClassifier       (pooled model, no refit)
%             toolbox/+visualization/calcCycleAdditionalFeatures  (DNACR_DNA, if missing)
%             toolbox/+postprocessing/estimateReplicationExhaustion (kObs, K per droplet)
%   plot    : toolbox/+visualization/plotReplicationExhaustion    (4-panel K figure)
%   driver  : this file (load 5 batches -> apply model -> estimate & plot K)
%
% Models are NEVER refit here: build_phase_models must have run first
% (results/models/supervised_phase_model.mat). Output:
%   results/dnaosc/<experiment>/exhaustion/  (idempotent).

%% ---- headless robustness ----------------------------------------------------
set(groot, "defaultFigureVisible", "off");

%% ---- config ---------------------------------------------------------------
cfg = paper00_config;                     % paths, registry, figure style, loader

% Embryo reference + dilution assumption (kept identical to predReplicationLimit so
% the forward and reverse directions are exact inverses of one another).
EMBRYO_DIAMETER = 1300;   % D (um)
MBT_CYCLE       = 12;     % N (canonical midblastula-transition cycle)
DILUTION_RATE   = 0.7;    % d_rate

% RUNS: process each dataset on its OWN (per-dataset, NOT pooled). Pooling the five
% controls masked real per-dataset structure and was contaminated by two low-quality
% batches, so each run below is a single dataset written to results/dnaosc/<name>/:
%   - 20240821_control is EXCLUDED: DNA replication is already under way at t=0, so
%     the DNACR_t0 anchor (and every kObs derived from it) is biased low.
%   - 20250806_HistonemRNA is EXCLUDED: the Cdk1 oscillation stops before Phase 3,
%     so its "arrest" DNACR is not a genuine replication plateau (kObs goes negative).
% The two quality-controlled controls kept here are the reproducibility test for the
% earlier predicted-vs-observed (positive) and rounds-vs-sperm (1-sperm > 2-sperm)
% findings. Add cfg.repKey ("20240926_CHIR124") to also reproduce those on CHIR124.
runKeys = ["20250808_HistonemRNA", "20260626_morpholino"];

%% ---- require the pooled production model (built once by build_phase_models) -
supFile = fullfile(cfg.modelDir, "supervised_phase_model.mat");
assert(isfile(supFile), ...
    "paper06_dna_oscillation: pooled supervised model not found (%s). Run build_phase_models first.", supFile);
S = load(supFile, "model");               % pooled, fixed-stats LDA (applied, never refit)

%% ---- per-dataset loop ------------------------------------------------------
for r = 1:numel(runKeys)
    key = runKeys(r);

    exDir = fullfile(cfg.outRoot, "dnaosc", key, "exhaustion");
    if ~isfolder(exDir), mkdir(exDir); end

    % load -> DNA features -> Cdk1 shape features -> applied phase (no refit)
    B       = cfg.load(key);
    dataSet = ensureDNAFeatures(B.dataSet, key);          % DNACR_DNA + DNA_FC_CYCLE present
    T       = postprocessing.extractShapeFeatures(B.nucData, dataSet, B.traceInfo, B.refPath);
    pred    = postprocessing.applyPhaseClassifier(T, S.model, "batchName", key);
    fprintf("loaded %-22s -> %d droplets, %d classified cycles\n", key, height(T), height(pred));

    % REVERSE: per-droplet effective rounds + embryo exhaustion cycle K
    res = postprocessing.estimateReplicationExhaustion(pred, T, dataSet, key, ...
        "phaseCol", "PhasePred", "arrestPhase", 3, ...
        "embryoDiameter", EMBRYO_DIAMETER, "dilutionRate", DILUTION_RATE, ...
        "refCycle", MBT_CYCLE, "p3Representative", "p95", "minSperm", 1);

    visualization.plotReplicationExhaustion(res, "colorBy", "SpermCount", "saveDir", exDir);
    close all force;

    % ---- console summary (per dataset) ----
    d = res.droplets;
    fprintf("\n============== paper06 DNA-oscillation / exhaustion: %s ==============\n", key);
    fprintf(" signal        : %s   (DNA metric = DNACR_DNA, DNA/cyto ratio)\n", cfg.signalCol);
    fprintf(" embryo ref    : D = %g um, N(MBT) = %g, d_rate = %.2f\n", EMBRYO_DIAMETER, MBT_CYCLE, DILUTION_RATE);
    fprintf(" arrested drops: %d  (with invertible K: %d)\n", res.stats.nDroplets, res.stats.nValidK);
    if res.stats.nValidK > 0
        fprintf(" kObs   median : %.2f rounds  IQR=[%.2f %.2f]\n", ...
            res.stats.kObsMedian, res.stats.kObsIQR(1), res.stats.kObsIQR(2));
        fprintf(" Kpred  median : %.2f cycles  IQR=[%.2f %.2f]  (MAD %.2f)\n", ...
            res.stats.KpredMedian, res.stats.KpredIQR(1), res.stats.KpredIQR(2), res.stats.KpredMAD);
        fprintf(" [validation] predicted vs observed rounds: Pearson r=%.2f p=%.2g | median(kObs-kForward)=%.2f\n", ...
            res.stats.corrObsPred, res.stats.pObsPred, res.stats.kObsMinusFwdMedian);
        fprintf(" [validation] kObs vs sperm: Spearman rho=%.2f p=%.2g | 1sperm-2sperm median delta=%.2f rounds\n", ...
            res.stats.rhoObsVsSperm, res.stats.pObsVsSperm, res.stats.sperm1minus2);
        disp(res.stats.spermTable);
        fprintf(" K vs size     : Spearman rho=%.2f p=%.2g  (ideal size-invariant set-point: ~0)\n", ...
            res.stats.rhoKvsDia, res.stats.pKvsDia);
    end
    fprintf(" saved to      : %s\n", fileparts(exDir));
    fprintf("=======================================================================\n");
end


% =====================================================================
% Local helpers (driver-private)
% =====================================================================

function ds = ensureDNAFeatures(ds, batchKey)
%ENSUREDNAFEATURES  Guarantee dataSet.cycle carries DNACR_DNA and DNA_FC_CYCLE.
%   The reverse analysis reads DNACR_DNA (DNA/cytoplasm ratio) straight from
%   dataSet.cycle. Both DNACR_DNA and DNA_FC_CYCLE are produced by
%   calcCycleAdditionalFeatures; recompute for any batch missing either so the
%   driver is robust regardless of when the batch was exported.
    hasCols = isfield(ds, "cycle") && istable(ds.cycle) && ...
        all(ismember(["DNACR_DNA","DNA_FC_CYCLE"], string(ds.cycle.Properties.VariableNames)));
    if ~hasCols
        fprintf("paper06_dna_oscillation: %s missing DNACR_DNA/DNA_FC_CYCLE -> calcCycleAdditionalFeatures\n", batchKey);
        ds = visualization.calcCycleAdditionalFeatures(ds);
    end
end
