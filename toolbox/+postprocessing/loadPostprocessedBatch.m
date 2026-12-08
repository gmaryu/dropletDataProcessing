function B = loadPostprocessedBatch(rootPath, experiment, matFile, signalCol, opts)
%LOADPOSTPROCESSEDBATCH  Load one postprocessed batch and assemble extractShapeFeatures inputs.
%
% Shared loader for both pipeline stages (build_phase_models / run_paper_panels):
% reads a data_postprocessed_*.mat, drops ignored rows, and reshapes each droplet
% trace into the nucData / traceInfo form that postprocessing.extractShapeFeatures
% expects. Factored out so the per-batch reshaping loop lives in exactly one place.
%
% INPUTS
%   rootPath   : analysis root; the batch is read from <rootPath>/exports/<experiment>/
%   experiment : exports subfolder name (e.g. "20240926_CHIR124")
%   matFile    : postprocessed .mat file name
%   signalCol  : whole-droplet Cdk1 column, "MAIN_SIGNAL" | "WholeMean_RATIO"
%   opts.DatasetVar   : variable name of the dataset struct inside matFile.
%                 default "control_nuc"; set to the perturbation condition's own
%                 struct for other conditions, e.g. "inhibitor_nuc", "mRNA_nuc".
%   opts.RefPath      : cytoplasmic reference for this CONDITION. A perturbation
%                 needs a reference built from ITS OWN Nuc(-) droplets, not the
%                 control's, because CytoDistanceCorr and the B-plan amplitude
%                 normalisation are measured against it. Accepts a full .mat path,
%                 or a name relative to exports/<experiment>/ (e.g.
%                 "cytoplasm_only_reference_peak2peak_inhibitor.mat"). default ""
%                 -> exports/<experiment>/ (the folder's default reference file,
%                 which is the shared/control reference — correct ONLY for control).
%   opts.KeepListFile : optional .mat with a `Plateauphasedroplets` {pos,track} cell.
%                 When given, every row is marked ignored and only the listed
%                 droplets are un-ignored (the 20250808 plateau-phase keep-list case).
%
% OUTPUT struct B: nucData, dataSet (ignored rows removed), traceInfo, refPath
%   (refPath resolves to this condition's cytoplasmic reference file or folder).

arguments
    rootPath   (1,1) string
    experiment (1,1) string
    matFile    (1,1) string
    signalCol  (1,1) string
    opts.DatasetVar   (1,1) string = "control_nuc"
    opts.RefPath      (1,1) string = ""
    opts.KeepListFile (1,1) string = ""
end

resultDataPath = fullfile(rootPath, "exports", experiment);

% Resolve this condition's cytoplasmic reference. "" -> the experiment folder's
% default (shared/control) reference; a path that already exists is used as-is;
% otherwise it is treated as a name relative to the experiment folder.
if strlength(opts.RefPath) == 0
    refPath = resultDataPath;
elseif isfile(opts.RefPath) || isfolder(opts.RefPath)
    refPath = opts.RefPath;
else
    refPath = fullfile(resultDataPath, opts.RefPath);
end
dsVar = char(opts.DatasetVar);
S = load(fullfile(resultDataPath, matFile), dsVar);
assert(isfield(S, dsVar), ...
    "Dataset variable '%s' not found in %s. Available conditions may use a different name (e.g. inhibitor_nuc, mRNA_nuc).", ...
    opts.DatasetVar, fullfile(resultDataPath, matFile));
dataSet = S.(dsVar);

% Optional explicit keep-list: mark everything ignored, then un-ignore the listed droplets.
if strlength(opts.KeepListFile) > 0
    K    = load(fullfile(resultDataPath, opts.KeepListFile), "Plateauphasedroplets");
    keep = K.Plateauphasedroplets;
    dataSet.info.IGNORED(:)       = 1;
    dataSet.cycle.IGNORED(:)      = 1;
    dataSet.timeSeries.IGNORED(:) = 1;
    for i = 1:size(keep, 1)
        p = keep{i,1}; d = keep{i,2};
        dataSet.info.IGNORED(dataSet.info.POS_ID == p & dataSet.info.TRACK_ID == d)                   = 0;
        dataSet.cycle.IGNORED(dataSet.cycle.POS_ID == p & dataSet.cycle.TRACK_ID == d)                = 0;
        dataSet.timeSeries.IGNORED(dataSet.timeSeries.POS_ID == p & dataSet.timeSeries.TRACK_ID == d) = 0;
    end
end

last_frame_num   = max(dataSet.timeSeries.POSITION_T);
num_nuc_droplets = sum(dataSet.info.IGNORED == 0);

nuc_WholeCdk1_signal = nan(num_nuc_droplets, last_frame_num + 1);
nuc_nucCdk1_signal   = nan(num_nuc_droplets, last_frame_num + 1);
nuc_cytCdk1_signal   = nan(num_nuc_droplets, last_frame_num + 1);
nuc_nucVol           = nan(num_nuc_droplets, last_frame_num + 1);
nuc_dropletVol       = nan(num_nuc_droplets, last_frame_num + 1);
nuc_NCVolRatio       = nan(num_nuc_droplets, last_frame_num + 1);

dataSet.info(dataSet.info.IGNORED == 1, :)             = [];
dataSet.cycle(dataSet.cycle.IGNORED == 1, :)           = [];
dataSet.timeSeries(dataSet.timeSeries.IGNORED == 1, :) = [];

traceInfo          = table;
traceInfo.TraceRow = (1:num_nuc_droplets)';
for i = 1:size(dataSet.info, 1)
    pos    = dataSet.info.POS_ID(i);
    id     = dataSet.info.TRACK_ID(i);
    tsMask = dataSet.timeSeries.POS_ID == pos & dataSet.timeSeries.TRACK_ID == id;
    sig    = dataSet.timeSeries.(char(signalCol))(tsMask);
    n      = numel(sig);
    nuc_WholeCdk1_signal(i, 1:n) = sig;
    nuc_nucCdk1_signal(i, 1:n)   = dataSet.timeSeries.NucMean_RATIO(tsMask);
    nuc_cytCdk1_signal(i, 1:n)   = dataSet.timeSeries.CytMean_RATIO(tsMask);
    nuc_nucVol(i, 1:n)           = dataSet.timeSeries.NUC_VOLUMEUM3(tsMask);
    nuc_dropletVol(i, 1:n)       = dataSet.timeSeries.VOLUMEUM3(tsMask);
    nuc_NCVolRatio(i, 1:n)       = dataSet.timeSeries.NCVR(tsMask);
    traceInfo.PositionNumber(i)  = pos;
    traceInfo.DropletNumber(i)   = id;
end

nucData.WholeMean_RATIO = nuc_WholeCdk1_signal;
nucData.nucMean_RATIO   = nuc_nucCdk1_signal;
nucData.cytMean_RATIO   = nuc_cytCdk1_signal;
nucData.nucVol          = nuc_nucVol;
nucData.dropletVol      = nuc_dropletVol;
nucData.NCVolRatio      = nuc_NCVolRatio;

traceInfo.DropletID = strcat("P", string(traceInfo.PositionNumber), ...
                             "_D", string(traceInfo.DropletNumber));

B = struct("nucData", nucData, "dataSet", dataSet, "traceInfo", traceInfo, "refPath", refPath);
end
