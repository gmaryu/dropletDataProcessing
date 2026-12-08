function cfg = paper00_config()
%PAPER00_CONFIG  Shared, lightweight configuration for every paper-panel driver.
%
% This is the ONE place that knows where the data lives, which datasets exist, and
% how each is loaded. Every scripts/paper/paperNN driver starts with
%   cfg = paper00_config;
% and then looks up the single dataset it needs from cfg.registry. No heavy compute
% happens here — this only assembles paths, the dataset registry, the training-set
% definition for build_phase_models, and the figure style spec.
%
% Layers (see the paper-panel pipeline design):
%   compute : toolbox/+postprocessing   (pure fns -> tables/structs)
%   plot    : toolbox/+visualization    (table -> figure)
%   driver  : scripts/paper/paperNN     (load -> compute -> plot -> save) <- uses this
%
% OUTPUT struct cfg with fields:
%   analysisRoot : root that contains exports/<experiment>/ (the postprocessed data)
%   toolboxPath  : repo toolbox on the path (+postprocessing / +visualization)
%   outRoot      : results/            (drivers write results/<section>/<experiment>/)
%   modelDir     : results/models/     (build_phase_models writes the phase models here)
%   labelsFile   : manual P1/P2/P3 labels.xlsx used to fit the supervised classifier
%   signalCol    : default whole-droplet Cdk1 column ("MAIN_SIGNAL", see memory)
%   registry     : containers.Map, datasetKey -> struct describing one dataset
%                  (experiment, matFile, datasetVar, refPath, keepListFile,
%                   signalCol, isControl, conditionLabel). These fields feed
%                  postprocessing.loadPostprocessedBatch directly.
%   trainingKeys : ordered datasetKeys used to FIT the phase models (build stage)
%   repKey       : representative dataset among trainingKeys (GMM rep / panel-2 waveforms)
%   figSpec      : customFigSpec from visualization.plotFiguresPreamble (fonts/colours)
%   load         : @(datasetKey) -> postprocessing.loadPostprocessedBatch struct B
%                  (convenience wrapper so drivers never repeat the arg unpacking)

% ---- paths ----
cfg = struct();
cfg.analysisRoot = "/Users/gembu/University of Michigan Dropbox/LSA-YangLab/progress/projects/n2c_period_elongation/MATLAB";
cfg.toolboxPath  = fullfile(fileparts(fileparts(mfilename("fullpath"))), "..", "toolbox");
cfg.toolboxPath  = string(getCanonicalPath(cfg.toolboxPath));
repoRoot         = fileparts(cfg.toolboxPath);
cfg.outRoot      = fullfile(repoRoot, "results");
cfg.modelDir     = fullfile(cfg.outRoot, "models");
cfg.labelsFile   = fullfile(cfg.analysisRoot, "exports", "mixedExtractBatch", "labels.xlsx");
cfg.signalCol    = "MAIN_SIGNAL";

addpath(cfg.toolboxPath);   % +postprocessing / +visualization

% ---- dataset registry -------------------------------------------------------
% One entry per dataset actually used by a paper panel. A datasetKey names a
% (experiment, condition) pair: the control droplets of an experiment use the bare
% experiment name; a perturbation condition in the same experiment gets a suffixed
% key so both can coexist. RefPath = "" resolves to the experiment folder's default
% (shared/control) cytoplasm-only reference — correct for CONTROL droplets only; a
% perturbation must point RefPath at a reference built from ITS OWN Nuc(-) droplets.
reg = containers.Map("KeyType","char","ValueType","any");

reg("20240926_CHIR124")     = entry("20240926_CHIR124",     "data_postprocessed_20260604_124409.mat", "control_nuc", "", "",                          true,  "CHIR124 (2024-09-26) control droplets");
reg("20240821_control")     = entry("20240821_control",     "data_postprocessed_20260324_160324.mat", "control_nuc", "", "",                          true,  "Control (2024-08-21)");
reg("20250808_HistonemRNA") = entry("20250808_HistonemRNA", "data_postprocessed_20260707_162902.mat", "control_nuc", "", "Plateauphasedroplets.mat", true,  "Histone mRNA (2025-08-08) plateau-phase controls");
reg("20260626_morpholino")  = entry("20260626_morpholino",  "data_postprocessed_20260706_123300.mat", "control_nuc", "", "",                          true,  "Morpholino (2026-06-26) control droplets");
reg("20250806_HistonemRNA") = entry("20250806_HistonemRNA", "data_postprocessed_20260707_175905.mat", "control_nuc", "", "",                          true,  "Histone mRNA (2025-08-06) control droplets");
reg("20250613_CHIR124")     = entry("20250613_CHIR124",     "data_postprocessed_20260707_164432.mat", "control_nuc", "", "",                          true,  "CHIR124 (2025-06-13) control droplets");
reg("20240913_Aphidicolin") = entry("20240913_Aphidicolin", "data_postprocessed_20260401_143216.mat", "control_nuc", "", "",                          true,  "Aphidicolin (2024-09-13) control droplets");
reg("20250615_Aphidicolin") = entry("20250615_Aphidicolin", "data_postprocessed_20260922_224603.mat", "control_nuc", "", "",                          true,  "Aphidicolin (2025-06-15) control droplets");
cfg.registry = reg;

% ---- training set for build_phase_models ------------------------------------
% The 5 control datasets whose labelled cycles fit BOTH the supervised (pooled,
% fixed-stats LDA) and the unsupervised (pooled GMM) phase models. Trained once;
% downstream drivers apply the saved models, they never refit.
cfg.trainingKeys = ["20240926_CHIR124", "20240821_control", "20250808_HistonemRNA", ...
                    "20260626_morpholino", "20250806_HistonemRNA"];
cfg.repKey       = "20240926_CHIR124";   % representative batch (panel-2 waveforms / rep-fit fallback)

% ---- figure style -----------------------------------------------------------
visualization.plotFiguresPreamble;   % populates customFigSpec in this workspace
cfg.figSpec = customFigSpec;

% ---- convenience loader -----------------------------------------------------
cfg.load = @(datasetKey) loadFromRegistry(cfg, datasetKey);
end

% =====================================================================

function e = entry(experiment, matFile, datasetVar, refPath, keepListFile, isControl, conditionLabel)
%ENTRY  One registry row. signalCol defaults to MAIN_SIGNAL (overridable per row).
    e = struct( ...
        "experiment",     string(experiment), ...
        "matFile",        string(matFile), ...
        "datasetVar",     string(datasetVar), ...
        "refPath",        string(refPath), ...
        "keepListFile",   string(keepListFile), ...
        "signalCol",      "MAIN_SIGNAL", ...
        "isControl",      logical(isControl), ...
        "conditionLabel", string(conditionLabel));
end

function B = loadFromRegistry(cfg, datasetKey)
%LOADFROMREGISTRY  Registry lookup -> postprocessing.loadPostprocessedBatch struct.
    key = char(datasetKey);
    assert(isKey(cfg.registry, key), ...
        "paper00_config: unknown datasetKey '%s'. Known keys: %s", ...
        key, strjoin(string(cfg.registry.keys), ", "));
    r = cfg.registry(key);
    B = postprocessing.loadPostprocessedBatch(cfg.analysisRoot, r.experiment, r.matFile, r.signalCol, ...
            "DatasetVar", r.datasetVar, "RefPath", r.refPath, "KeepListFile", r.keepListFile);
end

function p = getCanonicalPath(p)
%GETCANONICALPATH  Resolve a possibly-relative path with .. segments to absolute.
    p = char(p);
    if isfolder(p)
        d = dir(p); p = d(1).folder;   % dir() reports the canonical folder
    end
end
