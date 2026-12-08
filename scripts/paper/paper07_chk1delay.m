%% paper07_chk1delay.m  —  Period lengthening: Chk1 signalling vs the nucleus (Fig 4)
%
% MAIN QUESTION: of the cell-cycle period lengthening seen in nucleated droplets,
% how much is due to Chk1 signalling and how much to nuclear parameters (nuclear
% size / N/C) acting independently of Chk1?
%
% Observations motivating the design:
%   * Nuc(-) droplets are already shorter under the Chk1 inhibitor -> a nucleus-
%     independent Chk1 contribution (baseline Chk1 activity, or an effect of the
%     sperm-added extract itself; not separable without a sperm-free extract).
%   * Nuc(+) lengthens far more than Nuc(-) -> nuclear parameters matter.
%   * At the same cycle ID / start time control runs longer than the inhibitor, BUT
%     the inhibitor also changes nuclear size, and the N/C -> period trend looks
%     similar under Chk1 inhibition -> the gap could be position on a shared curve.
%
% DESIGN (postprocessing.decomposeChk1NuclearPeriod): 2x2 {Nuc-, Nuc+} x {control,
% inhibitor} at matched cycle start time, reference = Nuc(-) inhibitor (no nucleus,
% no Chk1). The control Nuc(+) lengthening L splits exactly into
%   A  Chk1, no nucleus         B1 Chk1 x nucleus at the same N/C
%   B2 N/C difference (arms sit at different points of the curve)
%   C  nucleus, no Chk1         (+ small curve-fit residual)
% Composite answer: Chk1 signalling = A + B1  vs  nuclear size / N/C = B2 + C.
% B2 is downstream of the inhibitor (it changes the N/C reached) but acts THROUGH
% size; it is reported on its own.
%
% N/C = cycle-START N/C (fixed 10-min window after the interphase-start trough;
% StartNCvolRatio from extractShapeFeatures), NOT the interphase mean, because a
% long cycle lets the nucleus grow longer and inflates the mean (period -> size).
% The interphase-mean version is run as a sensitivity comparison.
%
% No phase model is needed here. Each Nuc(+) arm is scored against ITS OWN Nuc(-)
% cytoplasm reference (as in paper04), references cached under reference/.
%
% CAVEATS: single biological day (20240926); droplet-cluster bootstrap CIs are
% within-day. Cycle-to-cycle feedback (Chk1 -> longer cycle -> bigger nucleus ->
% longer next cycle) can move part of a Chk1 effect into B2 over successive cycles.
%
% Layers:
%   compute : +visualization/buildCytoplasmReference, +postprocessing/extractShapeFeatures
%             (adds StartNCvolRatio), +postprocessing/decomposeChk1NuclearPeriod
%   plot    : +visualization/plotChk1NuclearDecomposition
%   driver  : this file (ONE experiment, both arms, Nuc+ and Nuc-)
% MECHANISM (postprocessing.analyzeNuclearGrowth): why the inhibitor's N/C trajectory
% is lower — interphase growth rate vs mitotic reset vs timing (Shapley split).
% EXPERIMENTS: targetKey switches between 20240926_CHIR124 (Chk1 inhibited) and
% 20240913_Aphidicolin (Chk1 activated by replication stress); experimentSpec maps
% each to a "high Chk1" and a "low Chk1" arm. The aphidicolin day also has sperm-
% free extract droplets, compared with the Nuc(-) droplets (compareNucleusFreePeriod).
% Output: results/chk1delay/<experiment>/{decomposition,nucgrowth,nucleusfree}/ (idempotent)
% (Earlier interaction analyses — compareChk1Delay / ...Matched / compareNuclearVolume —
%  remain in the toolbox; their outputs from the previous driver version sit in
%  results/chk1delay/<experiment>/ and are not regenerated here.)

%% ---- headless robustness ----------------------------------------------------
set(groot, "defaultFigureVisible", "off");

%% ---- the ONE experiment + its arms ------------------------------------------
% targetKey selects the experiment; experimentSpec (bottom) defines which arm has
% the HIGHER Chk1 activity ("high" = the controlName of the compute functions) and
% which is the reference ("low"):
%   20240926_CHIR124     high = control (Chk1 active)   low = CHIR124 (Chk1 inhibited)
%   20240913_Aphidicolin high = aphidicolin (replication stress -> Chk1 activated)
%                        low  = control
% so every term reads "what the extra Chk1 activity adds" in both experiments.
if ~exist("targetKey", "var"), targetKey = "20240913_Aphidicolin"; end   % or set before calling
targetKey  = convertCharsToStrings(targetKey);
rebuildRef = false;           % reuse cached per-arm cytoplasm references
nBoot      = 1000;            % primary (start N/C)
nBootSens  = 300;             % sensitivity (interphase-mean N/C)

cfg  = paper00_config;
r    = cfg.registry(char(targetKey));
spec = experimentSpec(targetKey);
hi = spec.high; lo = spec.low;
condNames = [hi.name, lo.name];

outDir = fullfile(cfg.outRoot, "chk1delay", targetKey);
refDir = fullfile(outDir, "reference");
decDir = fullfile(outDir, "decomposition");
ngDir  = fullfile(outDir, "nucgrowth");
nfDir  = fullfile(outDir, "nucleusfree");
for d = [decDir, ngDir], if ~isfolder(d), mkdir(d); end, end

%% ---- per-arm cytoplasm references (cached) ----------------------------------
refHi = buildOrReuseRef(cfg, r, hi.cytVar, fullfile(refDir, hi.name), rebuildRef);
refLo = buildOrReuseRef(cfg, r, lo.cytVar, fullfile(refDir, lo.name), rebuildRef);

%% ---- load Nuc(+) arms (shape table with start/end N/C) and Nuc(-) arms ------
[Th, Dh] = loadNucArm(cfg, r, hi.nucVar, refHi, hi.name);
[Tl, Dl] = loadNucArm(cfg, r, lo.nucVar, refLo, lo.name);
Dh = ensureDNAFeatures(Dh, hi.name);     % DNA_FC_CYCLE for the growth mechanism
Dl = ensureDNAFeatures(Dl, lo.name);
Ch = loadCytArm(cfg, r, hi.cytVar, refHi, hi.name);
Cl = loadCytArm(cfg, r, lo.cytVar, refLo, lo.name);

%% ---- primary decomposition (cycle-START N/C) -------------------------------
dec = postprocessing.decomposeChk1NuclearPeriod({Th, Tl}, {Dh, Dl}, {Ch, Cl}, condNames, ...
    "controlName", hi.name, "ncVar", "StartNCvolRatio", "nBoot", nBoot);
writetable(dec.overall, fullfile(decDir, "decomposition_overall.csv"));
writetable(dec.bins,    fullfile(decDir, "decomposition_by_timebin.csv"));
writetable(dec.nuc,     fullfile(decDir, "cycles_nuc.csv"));
writetable(dec.cyt,     fullfile(decDir, "cycles_cyt.csv"));
visualization.plotChk1NuclearDecomposition(dec, condNames, ...
    "controlName", hi.name, "effectName", spec.effectName, "saveDir", decDir);
close all force;

%% ---- sensitivity: interphase-MEAN N/C (reverse-causation-prone) -------------
decMean = postprocessing.decomposeChk1NuclearPeriod({Th, Tl}, {Dh, Dl}, {Ch, Cl}, condNames, ...
    "controlName", hi.name, "ncVar", "InterphaseNCvolRatioMean", "nBoot", nBootSens);
writetable(decMean.overall, fullfile(decDir, "decomposition_overall_interphaseMeanNC.csv"));
visualization.plotChk1NuclearDecomposition(decMean, condNames, ...
    "controlName", hi.name, "effectName", spec.effectName, "saveDir", decDir, "fileTag", "_interphaseMeanNC");
close all force;

%% ---- mechanism: why do the N/C trajectories differ? -------------------------
% Split the per-time climb of the cycle-start N/C into interphase GROWTH RATE,
% MITOTIC RESET (DNA content / nuclear re-formation) and TIMING (cycle speed ->
% feedback), on the same start-time bins as the decomposition.
ng = postprocessing.analyzeNuclearGrowth({Th, Tl}, {Dh, Dl}, condNames, ...
    "controlName", hi.name, "nBoot", nBoot, "binEdges", dec.info.binEdges);
writetable(ng.effects, fullfile(ngDir, "growth_condition_effects.csv"));
writetable(ng.budget,  fullfile(ngDir, "growth_slope_budget.csv"));
writetable(ng.bins,    fullfile(ngDir, "growth_slope_budget_by_timebin.csv"));
writetable(ng.cycles,  fullfile(ngDir, "growth_cycles.csv"));
visualization.plotNuclearGrowthMechanism(ng, condNames, "controlName", hi.name, "saveDir", ngDir);
close all force;

%% ---- nucleus-free droplets: drug without DNA, and the sperm-addition effect -
% Only when the experiment has sperm-free extract droplets (noSperm files).
nf = [];
if ~isempty(spec.noSperm)
    if ~isfolder(nfDir), mkdir(nfDir); end
    nsHi = loadNoSperm(cfg, r, spec.noSperm(1));
    nsLo = loadNoSperm(cfg, r, spec.noSperm(2));
    sets = [hi.name+" noSperm", lo.name+" noSperm", hi.name+" Nuc-", lo.name+" Nuc-"];
    contr = [sets(1) sets(2);    % drug effect with no DNA at all
             sets(3) sets(4);    % = A (nucleus-free droplets of the sperm-added extract)
             sets(4) sets(2);    % sperm-addition effect, low arm
             sets(3) sets(1)];   % sperm-addition effect, high arm
    nf = postprocessing.compareNucleusFreePeriod({nsHi, nsLo, Ch, Cl}, sets, contr, "nBoot", nBoot);
    writetable(nf.contrasts, fullfile(nfDir, "nucleus_free_contrasts.csv"));
    visualization.plotNucleusFreePeriod(nf, ...
        "colors", [0.98 0.70 0.45; 0.55 0.70 0.95; 0.85 0.35 0.10; 0.15 0.35 0.75], ...
        "styles", ["--","--","-","-"], ...
        "title", targetKey + ": nucleus-free droplets (noSperm extract vs Nuc(-) of sperm-added extract)", ...
        "saveDir", nfDir);
    close all force;
end

%% ---- console summary --------------------------------------------------------
fprintf("\n================ paper07 %s-vs-nucleus decomposition ================\n", spec.effectName);
fprintf(" experiment : %s   (high = %s, low/reference = %s; Nuc+ and Nuc-)\n", targetKey, hi.name, lo.name);
fprintf(" reference  : Nuc(-) %s; L = Nuc(+) %s over it\n", lo.name, hi.name);
fprintf(" [primary: cycle-START N/C]\n");
disp(dec.overall);
fprintf(" [sensitivity: interphase-MEAN N/C]\n");
disp(decMean.overall(ismember(decMean.overall.Term, ["A","B1","B2","C","Chk1_direct","NucSize","L"]), :));
fprintf(" [mechanism of the N/C-trajectory difference]\n");
disp(ng.effects);
disp(ng.budget);
if ~isempty(nf)
    fprintf(" [nucleus-free contrasts]\n");
    disp(nf.contrasts);
end
fprintf(" NOTE: single day; B2 is treatment-induced but size-mediated (see header).\n");
fprintf(" saved to   : %s\n", outDir);
fprintf("=======================================================================\n");


% =====================================================================
% Local helpers (driver-private)
% =====================================================================

function refFile = buildOrReuseRef(cfg, r, cytVar, saveDir, rebuild)
%BUILDORREUSEREF  Build (or reuse a cached) cytoplasm-only reference for ONE arm.
    if ~isfolder(saveDir), mkdir(saveDir); end
    refFile = fullfile(saveDir, "cytoplasm_only_reference_peak2peak.mat");
    if rebuild || ~isfile(refFile)
        refFile = visualization.buildCytoplasmReference(cfg.analysisRoot, r.experiment, r.matFile, ...
            "DatasetVar", cytVar, "SignalCol", cfg.signalCol, "SaveDir", saveDir);
    else
        fprintf("paper07: reusing cached reference %s\n", refFile);
    end
end

function [T, dataSet] = loadNucArm(cfg, r, nucVar, refFile, condName)
%LOADNUCARM  Nuc(+) arm -> extractShapeFeatures table (incl. StartNCvolRatio) + dataSet.
    B = postprocessing.loadPostprocessedBatch(cfg.analysisRoot, r.experiment, r.matFile, ...
            r.signalCol, "DatasetVar", nucVar, "RefPath", refFile);
    dataSet = B.dataSet;
    T = postprocessing.extractShapeFeatures(B.nucData, dataSet, B.traceInfo, B.refPath);
    T = attachPhase(T, cfg, condName);
    fprintf("paper07: Nuc+ %-10s (%s) -> %d cycles, %d valid, %d with start N/C\n", condName, nucVar, ...
        height(T), nnz(T.IsValidCycle), nnz(T.IsValidCycle & T.StartNCvolRatio > 0));
end

function T = attachPhase(T, cfg, condName)
%ATTACHPHASE  Cdk1 phase (P1/P2/P3) from the POOLED supervised model, applied without
%   refit to this arm (scored against its own cyto reference) -> T.PhasePred
%   (NaN = not scored). Carried into cycles_nuc.csv for phase-stratified summaries
%   (paper07c); the decomposition itself does not use it.
    f = fullfile(cfg.modelDir, "supervised_phase_model.mat");
    assert(isfile(f), "paper07: %s not found — run build_phase_models first.", f);
    S = load(f, "model");
    pred = postprocessing.applyPhaseClassifier(T, S.model, "batchName", condName);
    [tf, loc] = ismember(string(T.DropletID) + "_" + string(T.CycleInDroplet), ...
                         pred.DropletID + "_" + string(pred.CycleInDroplet));
    T.PhasePred = nan(height(T), 1);
    T.PhasePred(tf) = double(pred.PhasePred(loc(tf)));
end

function ds = ensureDNAFeatures(ds, condName)
%ENSUREDNAFEATURES  Add DNA_FC_CYCLE (calcCycleAdditionalFeatures) if missing.
    if ~ismember("DNA_FC_CYCLE", string(ds.cycle.Properties.VariableNames))
        fprintf("paper07: %s missing DNA_FC_CYCLE -> calcCycleAdditionalFeatures\n", condName);
        ds = visualization.calcCycleAdditionalFeatures(ds);
    end
end

function dataSet = loadCytArm(cfg, r, cytVar, refFile, condName)
%LOADCYTARM  Nuc(-) arm -> dataSet (only its cycle table is used: start time, period).
    B = postprocessing.loadPostprocessedBatch(cfg.analysisRoot, r.experiment, r.matFile, ...
            r.signalCol, "DatasetVar", cytVar, "RefPath", refFile);
    dataSet = B.dataSet;
    fprintf("paper07: Nuc- %-10s (%s) -> %d cycles\n", condName, cytVar, height(dataSet.cycle));
end

function spec = experimentSpec(targetKey)
%EXPERIMENTSPEC  Arm definitions per experiment. high = more Chk1 activity.
    arm = @(name, nucVar, cytVar) struct("name", string(name), "nucVar", string(nucVar), "cytVar", string(cytVar));
    ns  = @(file, var, name) struct("file", string(file), "var", string(var), "name", string(name));
    switch string(targetKey)
        case "20240926_CHIR124"
            spec.high = arm("control",   "control_nuc",   "control_cyt");
            spec.low  = arm("inhibitor", "inhibitor_nuc", "inhibitor_cyt");
            spec.effectName = "Chk1";
            spec.noSperm = [];
        case "20240913_Aphidicolin"
            spec.high = arm("aphidicolin", "inhibitor_nuc", "inhibitor_cyt");
            spec.low  = arm("control",     "control_nuc",   "control_cyt");
            spec.effectName = "Aphidicolin";
            spec.noSperm = [ns("data_noSperm_inhibitor.mat", "data_noSP_inhibitor", "aphidicolin noSperm"), ...
                            ns("data_noSperm_control.mat",   "data_noSP_control",   "control noSperm")];
        case "20250613_CHIR124"        % replicate day of the CHIR124 experiment
            spec.high = arm("control",   "control_nuc",   "control_cyt");
            spec.low  = arm("inhibitor", "inhibitor_nuc", "inhibitor_cyt");
            spec.effectName = "Chk1";
            spec.noSperm = [];
        case "20250615_Aphidicolin"    % replicate day of the aphidicolin experiment (no noSperm files)
            spec.high = arm("aphidicolin", "inhibitor_nuc", "inhibitor_cyt");
            spec.low  = arm("control",     "control_nuc",   "control_cyt");
            spec.effectName = "Aphidicolin";
            spec.noSperm = [];
        otherwise
            error("paper07: no experimentSpec for '%s'.", targetKey);
    end
end

function ds = loadNoSperm(cfg, r, nsSpec)
%LOADNOSPERM  Sperm-free extract droplets (separate .mat; only .cycle/.info used).
    S  = load(fullfile(cfg.analysisRoot, "exports", r.experiment, nsSpec.file), nsSpec.var);
    ds = S.(char(nsSpec.var));
    fprintf("paper07: noSperm %-22s -> %d cycles\n", nsSpec.name, height(ds.cycle));
end
