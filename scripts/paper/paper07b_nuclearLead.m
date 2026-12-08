%% paper07b_nuclearLead.m  —  H2: does the nucleus lead mitotic entry more under higher Chk1?
%
% Follow-up to paper07_chk1delay. User hypothesis H2 (2026-09-30): cytoplasmic Chk1
% restrains Cdk1 activation, but cyclin B1 imports into the nucleus, so the nucleus
% reaches the local cyclin B1-Cdk1 level for M entry first — the nucleus rescues
% timing under strong inhibition (motivated by 20250615, where aphidicolin Nuc(-)
% droplets were SLOWER than Nuc(+) at matched droplet size).
%
% The nuclear Cdk1 FRET signal ends at NEB, so H2 is tested with measures available
% up to NEB (postprocessing.analyzeNuclearLead), high-Chk1 minus low-Chk1 arm at
% matched cycle-start N/C:
%   fCytoNEB  cytoplasmic activation progress at NEB       H2: lower
%   dNC       rise of nuclear-over-cytoplasmic activity     H2: higher
%   NEBtoPeak minutes from NEB to the Cdk1 peak             H2: longer
% plus NEB-aligned median nuclear / cytoplasmic activity traces per arm.
%
% ONE experiment per run: set targetKey below or before calling
% (matlab -batch "targetKey=""20250615_Aphidicolin""; paper07b_nuclearLead").
% Reuses the per-arm cytoplasm references cached by paper07 (built if missing).
% Output: results/chk1delay/<experiment>/nuclearlead/   (idempotent)
% CAVEAT: single day per run; the Cdk1 sensor reports ACTIVITY, not cyclin B1 amount
% or localisation — H2's import step is inferred, not observed.

set(groot, "defaultFigureVisible", "off");

if ~exist("targetKey", "var"), targetKey = "20250615_Aphidicolin"; end
targetKey = convertCharsToStrings(targetKey);

cfg  = paper00_config;
r    = cfg.registry(char(targetKey));
spec = armSpec(targetKey);
hi = spec.high; lo = spec.low; condNames = [hi.name, lo.name];
outDir = fullfile(cfg.outRoot, "chk1delay", targetKey, "nuclearlead");
refDir = fullfile(cfg.outRoot, "chk1delay", targetKey, "reference");
if ~isfolder(outDir), mkdir(outDir); end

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
    nucDatas{a} = B.nucData; Ds{a} = B.dataSet;
    Ts{a} = postprocessing.extractShapeFeatures(B.nucData, B.dataSet, B.traceInfo, B.refPath);
    fprintf("paper07b: %-12s (%s) -> %d cycles\n", armsList(a).name, armsList(a).nucVar, height(Ts{a}));
end

nl = postprocessing.analyzeNuclearLead(nucDatas, Ts, Ds, condNames, "controlName", hi.name);
writetable(nl.effects, fullfile(outDir, "nuclear_lead_effects.csv"));
writetable(nl.cycles,  fullfile(outDir, "nuclear_lead_cycles.csv"));
visualization.plotNuclearLead(nl, condNames, "controlName", hi.name, ...
    "title", targetKey + ": nucleus vs cytoplasm at mitotic entry (" + hi.name + " = high Chk1)", "saveDir", outDir);
close all force;

fprintf("\n================ paper07b nuclear-lead (H2) ================\n");
fprintf(" experiment : %s  (high Chk1 = %s, low = %s)\n", targetKey, hi.name, lo.name);
disp(nl.effects);
fprintf(" saved to   : %s\n", outDir);
fprintf("=============================================================\n");

% =====================================================================
function spec = armSpec(targetKey)
%ARMSPEC  high = more Chk1 activity (same convention as paper07's experimentSpec).
    arm = @(name, nucVar, cytVar) struct("name", string(name), "nucVar", string(nucVar), "cytVar", string(cytVar));
    switch targetKey
        case {"20240926_CHIR124", "20250613_CHIR124"}
            spec.high = arm("control",   "control_nuc",   "control_cyt");
            spec.low  = arm("inhibitor", "inhibitor_nuc", "inhibitor_cyt");
        case {"20240913_Aphidicolin", "20250615_Aphidicolin"}
            spec.high = arm("aphidicolin", "inhibitor_nuc", "inhibitor_cyt");
            spec.low  = arm("control",     "control_nuc",   "control_cyt");
        otherwise
            error("paper07b: no armSpec for '%s'.", targetKey);
    end
end
