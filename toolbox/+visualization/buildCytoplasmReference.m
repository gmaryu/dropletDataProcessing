function refFile = buildCytoplasmReference(rootPath, experiment, matFile, opts)
%BUILDCYTOPLASMREFERENCE  Build ONE condition's cytoplasm-only (Nuc-) reference.
%
% Loads a condition's cytoplasm-only droplet dataset (its "<cond>_cyt" struct),
% reshapes the whole-droplet Cdk1 traces, and calls visualization.makeCytoplasmReference
% to write that condition's cytoplasm_only_reference_peak2peak.mat. Each perturbation
% condition needs its OWN reference (built from ITS Nuc(-) droplets), because
% CytoDistanceCorr and the B-plan amplitude normalisation are measured against it —
% the control's reference is NOT valid for a perturbation.
%
% This is the prerequisite for scoring a condition: run it once per condition, then
% pass the returned refFile as RefPath to postprocessing.loadPostprocessedBatch /
% visualization.makeDatePhasePanel.
%
% INPUTS
%   rootPath   : analysis root; data read from <rootPath>/exports/<experiment>/
%   experiment : exports subfolder name (e.g. "20240926_CHIR124")
%   matFile    : postprocessed .mat file name
%   opts (name-value):
%     .DatasetVar : cytoplasm-only dataset struct for THIS condition. default
%                   "control_cyt"; e.g. "inhibitor_cyt", "mRNA_cyt".
%     .SignalCol  : whole-droplet Cdk1 column. default "WholeMean_RATIO".
%     .SaveDir    : output folder for the reference .mat. default
%                   <experiment>/plots/cytoplasmReference_<cond> (cond = DatasetVar
%                   with a trailing "_cyt" removed).
%
% OUTPUT
%   refFile : full path to the written cytoplasm_only_reference_peak2peak.mat
%             (feed this to loadPostprocessedBatch's RefPath).

arguments
    rootPath   (1,1) string
    experiment (1,1) string
    matFile    (1,1) string
    opts.DatasetVar (1,1) string = "control_cyt"
    opts.SignalCol  (1,1) string = "WholeMean_RATIO"
    opts.SaveDir    (1,1) string = ""
end

resultDataPath = fullfile(rootPath, "exports", experiment);
dsVar = char(opts.DatasetVar);
S = load(fullfile(resultDataPath, matFile), dsVar);
assert(isfield(S, dsVar), ...
    "Cytoplasm dataset variable '%s' not found in %s.", opts.DatasetVar, fullfile(resultDataPath, matFile));
cyt = S.(dsVar);

% ---- reshape whole-droplet traces (cyt reference only needs the whole signal) ----
last_frame_num  = max(cyt.timeSeries.POSITION_T);
num_cyt_droplets = sum(cyt.info.IGNORED == 0);
cyt_Cdk1_signal = nan(num_cyt_droplets, last_frame_num + 1);

cyt.info(cyt.info.IGNORED == 1, :)             = [];
cyt.cycle(cyt.cycle.IGNORED == 1, :)           = [];
cyt.timeSeries(cyt.timeSeries.IGNORED == 1, :) = [];

cytoTraceInfo          = table;
cytoTraceInfo.TraceRow = (1:num_cyt_droplets)';
for i = 1:size(cyt.info, 1)
    pos    = cyt.info.POS_ID(i);
    id     = cyt.info.TRACK_ID(i);
    tsMask = cyt.timeSeries.POS_ID == pos & cyt.timeSeries.TRACK_ID == id;
    sig    = cyt.timeSeries.(char(opts.SignalCol))(tsMask);
    cyt_Cdk1_signal(i, 1:numel(sig)) = sig;
    cytoTraceInfo.PositionNumber(i)  = pos;
    cytoTraceInfo.DropletNumber(i)   = id;
end
cytoTraceInfo.DropletID = strcat("P", string(cytoTraceInfo.PositionNumber), ...
                                 "_D", string(cytoTraceInfo.DropletNumber));

% ---- resolve save dir + build the reference ----
if strlength(opts.SaveDir) > 0
    saveDir = char(opts.SaveDir);
else
    cond    = erase(opts.DatasetVar, "_cyt");
    saveDir = char(fullfile(resultDataPath, "plots", "cytoplasmReference_" + cond));
end
visualization.makeCytoplasmReference(cyt_Cdk1_signal, cytoTraceInfo, cyt.cycle, saveDir);

refFile = fullfile(saveDir, "cytoplasm_only_reference_peak2peak.mat");
fprintf("built cytoplasm reference (%s) -> %s\n", opts.DatasetVar, refFile);
end
