%% paper07c_ncPeriodCollapse.m  —  one panel: N/C sets the nuclear period lengthening
%                                   whether Chk1 is active or inhibited
%
% Summary panel for the paper07 Chk1-vs-nucleus analysis. Claim shown (the one that
% holds on both CHIR124 days): the way the period grows with cycle-start N/C is the
% same with Chk1 active (control) and inhibited (CHIR124); Chk1 adds only a
% nucleus-INDEPENDENT offset (A). The raw period-vs-N/C curves are NOT used, because
% on 20250613 the control curve sits 20-45 min above CHIR at every N/C (that offset
% is A, present without a nucleus too).
%
% y = period added by the nucleus, dP = P(Nuc+) - P(Nuc-, same arm, same start time)
%     (postprocessing.nucleusAttributablePeriod) — subtracts A and the slow drift of
%     the nucleus-free oscillator after encapsulation.
% x = cycle-START N/C (not the interphase mean, which a long cycle inflates).
% MAIN = 20240926_CHIR124, INSET = 20250613_CHIR124 replicate. Each axes is
% annotated with THIS panel's estimate: control - CHIR dP at the same start N/C
% (mean over CHIR cycles, 95% droplet-bootstrap CI).
%
% RESULT / WHY NOT THE DECOMPOSITION'S B1 (found 2026-09-30): the curves do NOT
% coincide — with Chk1 active the nucleus adds ~7-8 min more at the same start N/C
% on both days (0926 +6.9 [4.8,10.6], 0613 +8.1 [4.0,12.6]), small next to the
% 0 -> 80-150 min rise with N/C itself. decomposeChk1NuclearPeriod's B1 compares
% cycles at the same N/C but different TIMES (its N/C curves pool all times): on
% 0926 a CHIR cycle reaches a given N/C 75-216 min later, when the nucleus-free
% period is up to ~30 min longer, which pushed B1 down to -3.4. dP subtracts each
% cycle's own-time Nuc(-) baseline instead. On 0613 (no time lag) B1 +2.4 [-3.5,8.8]
% and the dP gap overlap. dP assumes the nuclear effect is ADDITIVE to the
% cytoplasmic period.
%
% REQUIRES paper07_chk1delay run for both keys (reads their decomposition/ CSVs:
% cycles_nuc.csv, cycles_cyt.csv, decomposition_overall.csv). No raw data reload.
% THREE VERSIONS (2026-10-01): all cycles (arm colours); Phase 3 excluded (P3 =
% arrest-like cycles, where maternal-resource depletion may activate Chk1 strongly);
% all cycles with points coloured by Cdk1 phase. Plus the gap within each phase.
% Phase = pooled supervised model applied by paper07 (Phase column of cycles_nuc.csv).
% Output: results/chk1delay/summary/nc_period_collapse{,_noP3,_byPhase}.{pdf,png,fig},
%         curves CSVs, nc_period_collapse_gap_by_phase.csv.
% CAVEAT: additivity of the nuclear effect is assumed; do not reuse for aphidicolin
% 20250615, where Nuc(-) is slower than Nuc(+).

set(groot, "defaultFigureVisible", "off");

mainKey  = "20240926_CHIR124";
insetKey = "20250613_CHIR124";
condNames = ["control", "inhibitor"];                        % [high low] Chk1 activity
labels    = ["control (Chk1 active)", "CHIR-124 (Chk1 inhibited)"];
nBoot     = 1000;
nBootPhase = 500;                % per-phase subsets (sensitivity table)
if ~exist("recompute", "var"), recompute = false; end   % false = reuse cached bootstrap results (replot only)

cfg    = paper00_config;
outDir = fullfile(cfg.outRoot, "chk1delay", "summary");
if ~isfolder(outDir), mkdir(outDir); end

% ---- load both days (paper07 per-cycle tables, with the pooled-model Phase) ----
[dM, b1M] = loadDay(cfg, mainKey);
[dI, b1I] = loadDay(cfg, insetKey);

% ---- compute (cached: the bootstraps take ~15 min; replots reuse the .mat) ------
cacheFile = fullfile(outDir, "nc_period_collapse_results.mat");
if ~recompute && isfile(cacheFile)
    load(cacheFile, "resM", "resI", "resMx", "resIx", "G");
    fprintf("paper07c: reusing cached results %s\n", cacheFile);
else
    resM  = postprocessing.nucleusAttributablePeriod(dM.nuc, dM.cyt, condNames, "nBoot", nBoot);
    resI  = postprocessing.nucleusAttributablePeriod(dI.nuc, dI.cyt, condNames, "nBoot", nBoot);
    % P3 = arrest-like cycles (late nuclear Cdk1 activation), plausibly where maternal
    % resources run out and Chk1 is strongly activated (user's view). Excluding them
    % asks whether the Chk1 x nucleus gap exists in the oscillating (P1/P2) regime too.
    resMx = postprocessing.nucleusAttributablePeriod(dropP3(dM.nuc), dM.cyt, condNames, "nBoot", nBoot);
    resIx = postprocessing.nucleusAttributablePeriod(dropP3(dI.nuc), dI.cyt, condNames, "nBoot", nBoot);
    G = [gapRows(mainKey, dM, resM, resMx, condNames, nBootPhase); ...
         gapRows(insetKey, dI, resI, resIx, condNames, nBootPhase)];
    save(cacheFile, "resM", "resI", "resMx", "resIx", "G");
end

% ---- (1) all cycles, coloured by arm -------------------------------------------
visualization.plotNucleusAttributablePeriod(resM, resI, "spec", cfg.figSpec, "labels", labels, ...
    "insetTitle", dayLabel(insetKey) + " (replicate)", ...
    "mainNote", [dayLabel(mainKey); gapNote(resM)], "insetNote", gapNote(resI), ...
    "saveDir", outDir, "stem", "nc_period_collapse");
close all force;

% ---- (2) Phase 3 excluded --------------------------------------------------------
visualization.plotNucleusAttributablePeriod(resMx, resIx, "spec", cfg.figSpec, "labels", labels, ...
    "insetTitle", dayLabel(insetKey) + " (replicate), P3 excluded", ...
    "mainNote", [dayLabel(mainKey) + ", P3 excluded"; gapNote(resMx)], "insetNote", gapNote(resIx), ...
    "saveDir", outDir, "stem", "nc_period_collapse_noP3");
close all force;

% ---- (3) all cycles, points coloured by phase ---------------------------------------
visualization.plotNucleusAttributablePeriod(resM, resI, "spec", cfg.figSpec, "labels", labels, ...
    "colorBy", "phase", "figSizeCm", [8.5 7.6], ...
    "insetTitle", dayLabel(insetKey) + " (replicate)", ...
    "mainNote", [dayLabel(mainKey); gapNote(resM)], ...
    "insetNote", gapNote(resI), "saveDir", outDir, "stem", "nc_period_collapse_byPhase");
close all force;

% ---- (4) the control - CHIR gap within each phase ------------------------------------
writetable(G, fullfile(outDir, "nc_period_collapse_gap_by_phase.csv"));

writetable(curveTable(resM, mainKey),   fullfile(outDir, "nc_period_collapse_curves_" + mainKey  + ".csv"));
writetable(curveTable(resI, insetKey),  fullfile(outDir, "nc_period_collapse_curves_" + insetKey + ".csv"));
writetable(curveTable(resMx, mainKey),  fullfile(outDir, "nc_period_collapse_noP3_curves_" + mainKey  + ".csv"));
writetable(curveTable(resIx, insetKey), fullfile(outDir, "nc_period_collapse_noP3_curves_" + insetKey + ".csv"));

fprintf("\n================ paper07c N/C-collapse panels ================\n");
fprintf(" control - CHIR period added by the nucleus, at the same start N/C (min):\n");
disp(G);
fprintf(" phase composition of Nuc+ cycles (pooled supervised model):\n");
disp(phaseCounts(mainKey, dM.nuc)); disp(phaseCounts(insetKey, dI.nuc));
fprintf(" for reference, decomposition B1 (same N/C, time-pooled curves): %s | %s\n", b1M, b1I);
fprintf(" saved to %s\n", outDir);
fprintf("=============================================================\n");


% =====================================================================
function [d, b1txt] = loadDay(cfg, key)
%LOADDAY  One day's paper07 per-cycle tables (+ that day's decomposition B1 as text).
    dd = fullfile(cfg.outRoot, "chk1delay", key, "decomposition");
    files = fullfile(dd, ["cycles_nuc.csv", "cycles_cyt.csv", "decomposition_overall.csv"]);
    miss = files(~isfile(files));
    assert(isempty(miss), "paper07c: missing %s — run paper07_chk1delay for %s first.", strjoin(miss, ", "), key);
    d.nuc = readtable(files(1), "TextType","string");
    d.cyt = readtable(files(2), "TextType","string");
    assert(ismember("Phase", string(d.nuc.Properties.VariableNames)), ...
        "paper07c: %s cycles_nuc.csv has no Phase column — re-run paper07_chk1delay (phase added 2026-10-01).", key);
    ov = readtable(files(3), "TextType","string");
    b1 = ov(ov.Term=="B1", :);
    b1txt = sprintf("%s B1 = %+.1f [%+.1f, %+.1f]", key, b1.Estimate, b1.CILo, b1.CIHi);
end

function T = dropP3(T)
    T = T(~(T.Phase == 3), :);            % unclassified (NaN) cycles are kept
end

function G = gapRows(key, d, resAll, resNoP3, condNames, nBoot)
%GAPROWS  control - CHIR gap (period added by the nucleus, same start N/C) for all
%   cycles, P3 excluded, and within each phase (skipped if < 20 cycles in an arm).
    subset = ["all"; "noP3"; "P1"; "P2"; "P3"];
    nH = nan(5,1); nL = nan(5,1); est = nan(5,1); lo = nan(5,1); hi = nan(5,1);
    R = {resAll, resNoP3};
    for i = 1:5
        if i <= 2
            r = R{i};
        else
            sub = d.nuc(d.nuc.Phase == i-2, :);
            if nnz(sub.Condition==condNames(1)) < 20 || nnz(sub.Condition==condNames(2)) < 20
                nH(i) = nnz(sub.Condition==condNames(1)); nL(i) = nnz(sub.Condition==condNames(2));
                continue;
            end
            r = postprocessing.nucleusAttributablePeriod(sub, d.cyt, condNames, "nBoot", nBoot);
        end
        nH(i) = r.n.nucHigh; nL(i) = r.n.nucLow;
        est(i) = r.gap(1); lo(i) = r.gap(2); hi(i) = r.gap(3);
    end
    G = table(repmat(key,5,1), subset, nH, nL, est, lo, hi, ...
        'VariableNames', ["Day","Subset","n_control","n_CHIR","gap_min","CILo","CIHi"]);
end

function T = phaseCounts(key, nuc)
    ph = strings(height(nuc),1); ph(:) = "unclassified";
    for p = 1:3, ph(nuc.Phase==p) = "P" + p; end
    T = groupcounts(table(nuc.Condition, ph, 'VariableNames', ["Condition","Phase"]), ["Condition","Phase"]);
    T.Day = repmat(key, height(T), 1);
end

function s = gapNote(res)
    s = ["control - CHIR at same N/C:"; sprintf("%+.1f [%+.1f, %+.1f] min", res.gap)];
end

function s = dayLabel(key)
    d = char(regexp(key, '^\d{8}', 'match', 'once'));
    s = string(d(1:4)) + "-" + d(5:6) + "-" + d(7:8);
end

function T = curveTable(res, key)
    c = res.curves;
    T = table(repmat(key, numel(c.xGrid), 1), 10.^c.xGrid(:), c.f_high(:), c.f_high_lo(:), c.f_high_hi(:), ...
        c.f_low(:), c.f_low_lo(:), c.f_low_hi(:), c.diff(:), c.diff_lo(:), c.diff_hi(:), ...
        'VariableNames', ["Day","StartNC","dP_control","dP_control_lo","dP_control_hi", ...
        "dP_CHIR","dP_CHIR_lo","dP_CHIR_hi","diff","diff_lo","diff_hi"]);
end
