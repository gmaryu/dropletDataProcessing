%% paper08_chk1_phase3.m  —  Is the Phase 3 Cdk1 waveform shaped by Chk1?
%
% Phase 3 cycles (supervised class 3: long period, low interphase Cdk1 plateau) are
% compared between the control arm (Chk1 active) and the Chk1-inhibitor arm of ONE day:
%   (A) Phase 3 period is shorter with Chk1 inhibited.
%   (B-D) interphase NUCLEAR Cdk1 activity, relative to the cytoplasm of the same cycle,
%         rises earlier with Chk1 inhibited -> Chk1 holds nuclear Cdk1 low in interphase.
% Cycles are mapped from time to cycle phase (Cdk1 peak -> next peak) so that cycles of
% different length are comparable (postprocessing.analyzePhaseWaveform). Two axes:
%   peak2peak : Cdk1 peak -> next peak (whole cycle; mitotic exit takes a larger share
%               of the shorter inhibitor cycles)
%   nucleus   : nuclear-mask onset -> NEB (interphase only, real nuclear mask only)
%
% ONE experiment per run: set targetKey below or before calling
% (matlab -batch "targetKey=""20250613_CHIR124""; paper08_chk1_phase3").
% Requires build_phase_models (pooled supervised model, applied without refit) and
% reuses the per-arm cytoplasm references cached by paper07 (built if missing).
% Output: results/chk1delay/<experiment>/phase3/   (idempotent)
% CAVEAT: single day per run; Phase 3 is a treatment-affected label and the control
% Phase 3 cycles sit at higher N/C — see the "ncMatched" rows of the effects table.

set(groot, "defaultFigureVisible", "off");

if ~exist("targetKey", "var"), targetKey = "20240926_CHIR124"; end
targetKey = convertCharsToStrings(targetKey);

cfg  = paper00_config;
r    = cfg.registry(char(targetKey));
spec = armSpec(targetKey);
hi = spec.high; lo = spec.low; condNames = [hi.name, lo.name];
outDir = fullfile(cfg.outRoot, "chk1delay", targetKey, "phase3");
refDir = fullfile(cfg.outRoot, "chk1delay", targetKey, "reference");
if ~isfolder(outDir), mkdir(outDir); end

modelFile = fullfile(cfg.modelDir, "supervised_phase_model.mat");
assert(isfile(modelFile), "paper08: %s not found — run build_phase_models first.", modelFile);
S = load(modelFile, "model");

nucDatas = cell(1,2); Ts = cell(1,2); Ds = cell(1,2);
armsList = [hi, lo];
for a = 1:2
    ref = fullfile(refDir, armsList(a).name, "cytoplasm_only_reference_peak2peak.mat");
    if ~isfile(ref)
        ref = visualization.buildCytoplasmReference(cfg.analysisRoot, r.experiment, r.matFile, ...
            "DatasetVar", armsList(a).cytVar, "SignalCol", cfg.signalCol, "SaveDir", fileparts(ref));
    end
    B = postprocessing.loadPostprocessedBatch(cfg.analysisRoot, r.experiment, r.matFile, ...
            r.signalCol, "DatasetVar", armsList(a).nucVar, "RefPath", ref);
    T = postprocessing.extractShapeFeatures(B.nucData, B.dataSet, B.traceInfo, B.refPath);
    pred = postprocessing.applyPhaseClassifier(T, S.model, "batchName", armsList(a).name);
    [tf, loc] = ismember(string(T.DropletID) + "_" + string(T.CycleInDroplet), ...
                         pred.DropletID + "_" + string(pred.CycleInDroplet));
    T.PhasePred = nan(height(T), 1);
    T.PhasePred(tf) = double(pred.PhasePred(loc(tf)));
    nucDatas{a} = B.nucData; Ds{a} = B.dataSet; Ts{a} = T;
    fprintf("paper08: %-12s (%s) -> %d cycles, %d Phase 3\n", armsList(a).name, armsList(a).nucVar, ...
        height(T), nnz(T.PhasePred==3));
end

for align = ["peak2peak", "nucleus"]
    stem = "phase3_waveform";
    if align == "nucleus", stem = stem + "_nucleus"; end
    pw = postprocessing.analyzePhaseWaveform(nucDatas, Ts, Ds, condNames, ...
        "controlName", hi.name, "phase", 3, "align", align);
    writetable(pw.effects, fullfile(outDir, stem + "_effects.csv"));
    writetable(pw.cycles,  fullfile(outDir, stem + "_cycles.csv"));
    save(fullfile(outDir, stem + "_results.mat"), "pw");
    visualization.plotPhaseWaveform(pw, condNames, "controlName", hi.name, "labels", spec.labels, ...
        "title", targetKey + ": Phase 3 cycles, " + spec.labels(1) + " vs " + spec.labels(2), ...
        "saveDir", outDir, "fileStem", stem);
    close all force;
end

fprintf("\n================ paper08 Phase 3 x Chk1 ================\n");
fprintf(" experiment : %s  (high Chk1 = %s, low = %s)\n", targetKey, hi.name, lo.name);
fprintf(" saved to   : %s\n", outDir);
fprintf("========================================================\n");

% =====================================================================
function spec = armSpec(targetKey)
%ARMSPEC  high = more Chk1 activity (same convention as paper07's experimentSpec).
    arm = @(name, nucVar, cytVar) struct("name", string(name), "nucVar", string(nucVar), "cytVar", string(cytVar));
    switch targetKey
        case {"20240926_CHIR124", "20250613_CHIR124"}
            spec.high = arm("control",   "control_nuc",   "control_cyt");
            spec.low  = arm("inhibitor", "inhibitor_nuc", "inhibitor_cyt");
            spec.labels = ["Control", "CHIR-124"];
        otherwise
            error("paper08: no armSpec for '%s'.", targetKey);
    end
end
