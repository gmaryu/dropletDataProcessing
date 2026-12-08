function fig = plotDNAReplicationOnsetComparison(C, cycleTables, opts)
%PLOTDNAREPLICATIONONSETCOMPARISON  Figure for postprocessing.compareDNAReplicationOnset.
%
%   fig = visualization.plotDNAReplicationOnsetComparison(C, {Jctrl, Jpert}, "saveDir", d)
%
% 2x3 panels (reference condition = C.names(1), perturbation = C.names(2)):
%   (a) DNA fold change per phase, conditions side by side (rank-sum p per phase)
%   (b) phase composition (stacked fractions, chi-square p)
%   (c) ON edge: P(replicating) vs nuclear volume — binned (Wilson CI) + logistic,
%       switch value +- droplet-bootstrap CI per condition
%   (d) same vs N/C volume ratio
%   (e) nuclear volume of ON-phase cycles, replicating (filled) vs not (open)
%   (f) switch-value forest per predictor with pert/ref ratio + bootstrap p

arguments
    C (1,1) struct
    cycleTables (1,2) cell
    opts.title (1,1) string = ""
    opts.saveDir (1,1) string = ""
    opts.fileName (1,1) string = "dna_onset_comparison"
end

names = C.names;
col   = [0.25 0.25 0.25; 0.80 0.15 0.20];     % reference grey, perturbation red
phCol = [0.20 0.45 0.80; 0.90 0.55 0.10; 0.75 0.20 0.25];
thr   = C.fcThreshold;

fig = figure("Color", "w", "Position", [60 60 1320 780]);
tl = tiledlayout(fig, 2, 3, "TileSpacing", "compact", "Padding", "compact");
if strlength(opts.title) > 0, title(tl, opts.title, "Interpreter", "none"); end

% ---- (a) DNA FC per phase ----------------------------------------------------
ax = nexttile(tl); hold(ax, "on");
phases = C.dnaByPhase.Phase';
for k = 1:numel(phases)
    for c = 1:2
        d = cycleTables{c}.DNA(cycleTables{c}.Phase == phases(k));
        d = d(isfinite(d));
        if isempty(d), continue; end
        xpos = k + (c - 1.5) * 0.36;
        boxchart(ax, repmat(xpos, numel(d), 1), d, "BoxWidth", 0.3, "BoxFaceColor", col(c,:), ...
            "MarkerStyle", "none", "WhiskerLineColor", col(c,:));
        swarmchart(ax, repmat(xpos, numel(d), 1), d, 6, col(c,:), "filled", ...
            "MarkerFaceAlpha", 0.25, "XJitterWidth", 0.22);
    end
    yl = 2.9;
    text(ax, k, yl, pLabel(C.dnaByPhase.RankSumP(k)), "HorizontalAlignment", "center", ...
        "VerticalAlignment", "bottom", "FontSize", 8);
end
yline(ax, thr, ":", "Color", [0.5 0.5 0.5]);
yline(ax, 1, "-", "Color", [0.8 0.8 0.8]);
xticks(ax, 1:numel(phases)); xticklabels(ax, "P" + string(phases));
xlim(ax, [0.4 numel(phases) + 0.6]); ylim(ax, [0 3.2]);   % few FC>3 outliers clipped (kept in stats)
ylabel(ax, "DNA fold change (Q90, cycle / prev)");
title(ax, "(a) DNA replication per phase");
legendPatches(ax, names, col);

% ---- (b) phase composition ---------------------------------------------------
ax = nexttile(tl); hold(ax, "on");
F = zeros(2, numel(phases)); N = zeros(2, 1);
for c = 1:2
    r = C.phaseComp(C.phaseComp.Condition == names(c), :);
    F(c,:) = r.Frac'; N(c) = sum(r.n);
end
bh = bar(ax, 1:2, F, 0.6, "stacked", "EdgeColor", "none");
for k = 1:numel(bh), bh(k).FaceColor = phCol(k,:); end
for c = 1:2
    cum = 0;
    for k = 1:numel(phases)
        if F(c,k) > 0.04
            text(ax, c, cum + F(c,k)/2, sprintf("%.0f%%", 100*F(c,k)), "HorizontalAlignment", "center", ...
                "Color", "w", "FontSize", 8, "FontWeight", "bold");
        end
        cum = cum + F(c,k);
    end
end
xticks(ax, 1:2); xticklabels(ax, names + " (n=" + string(N') + ")");
ylim(ax, [0 1.08]); ylabel(ax, "fraction of cycles");
legend(ax, bh, "P" + string(phases), "Location", "northoutside", "Orientation", "horizontal", "Box", "off");
title(ax, sprintf("(b) phase composition  (\\chi^2 p=%s)", fmtP(C.phaseChi2P)));

% ---- (c,d) ON-edge curves ----------------------------------------------------
predLabels = ["nuclear volume (\mum^3)", "N/C volume ratio"];
tags = ["(c)", "(d)"];
for p = 1:2
    ax = nexttile(tl); hold(ax, "on");
    allX = [C.curves(1,p).xRaw; C.curves(2,p).xRaw];
    xg = linspace(min(log10(allX)), max(log10(allX)), 200);
    for c = 1:2
        cv = C.curves(c,p);
        if cv.ci(1) > 0 && isfinite(cv.ci(2))
            patch(ax, [cv.ci(1) cv.ci(2) cv.ci(2) cv.ci(1)], [0 0 1 1], col(c,:), ...
                "FaceAlpha", 0.10, "EdgeColor", "none", "HandleVisibility", "off");
        end
        errorbar(ax, cv.x, cv.frac, cv.frac - cv.lo, cv.hi - cv.frac, "o", "Color", col(c,:), ...
            "MarkerFaceColor", col(c,:), "MarkerSize", 4, "CapSize", 0, "HandleVisibility", "off");
        yv = 1 ./ (1 + exp(-(cv.b(1) + cv.b(2) * xg)));   % both predictors fit in log10
        plot(ax, 10.^xg, yv, "-", "Color", col(c,:), "LineWidth", 1.6, ...
            "DisplayName", sprintf("%s  thr=%s", names(c), fmtNum(cv.thr)));
        xline(ax, cv.thr, "--", "Color", col(c,:), "HandleVisibility", "off");
    end
    s = C.shift(p,:);
    set(ax, "XScale", "log"); ylim(ax, [0 1]);
    xlabel(ax, predLabels(p)); ylabel(ax, sprintf("P(replicating: FC \\geq %.2g)", thr));
    title(ax, sprintf("%s ON edge (P1) vs %s", tags(p), extractBefore(predLabels(p) + " (", " (")));
    legend(ax, "Location", "southeast", "Box", "off", "FontSize", 8);
    text(ax, 0.03, 0.97, sprintf("ratio %.2f [%.2f, %.2f]\nboot p=%s", s.Ratio, s.RatioLo, s.RatioHi, fmtP(s.BootP)), ...
        "Units", "normalized", "VerticalAlignment", "top", "FontSize", 8);
end

% ---- (e) nuclear volume of ON-phase cycles, replicating vs not ----------------
ax = nexttile(tl); hold(ax, "on");
for c = 1:2
    J = C.onCycles{c};
    for rep = [0 1]
        v = J.NucVol(J.Rep == rep);
        if isempty(v), continue; end
        xpos = c + (rep - 0.5) * 0.36;
        mk = {"filled"}; if rep == 0, mk = {}; end
        swarmchart(ax, repmat(xpos, numel(v), 1), v, 8, col(c,:), mk{:}, ...
            "MarkerFaceAlpha", 0.4, "XJitterWidth", 0.25);
        plot(ax, xpos + [-0.14 0.14], median(v) * [1 1], "-", "Color", "k", "LineWidth", 1.5);
    end
    yline(ax, C.curves(c,1).thr, "--", "Color", col(c,:));
end
set(ax, "YScale", "log");
xticks(ax, [0.82 1.18 1.82 2.18]);
xticklabels(ax, ["no rep", "rep", "no rep", "rep"]);
xlim(ax, [0.4 2.6]);
ylabel(ax, "nuclear volume (\mum^3)");
title(ax, sprintf("(e) P1 nuclear volume (%s vs %s, p=%s)", names(1), names(2), fmtP(C.nucVolOnP)));

% ---- (f) switch-value forest -------------------------------------------------
ax = nexttile(tl); hold(ax, "on");
O = C.onset;
yl = strings(0);
yy = 0; yt = [];
for p = 1:2
    for c = 1:2
        yy = yy + 1;
        r = O(O.Predictor == C.predictors(p) & O.Condition == names(c), :);
        ref = O.Threshold(O.Predictor == C.predictors(p) & O.Condition == names(1));
        plot(ax, [r.ThreshLo r.ThreshHi] / ref, [yy yy], "-", "Color", col(c,:), "LineWidth", 2);
        plot(ax, r.Threshold / ref, yy, "o", "MarkerFaceColor", col(c,:), "MarkerEdgeColor", col(c,:));
        yt(end+1) = yy; yl(end+1) = sprintf("%s | %s (AUC %.2f, n=%d)", C.predictors(p), names(c), r.AUC, r.N);
    end
    yy = yy + 0.5;
end
xline(ax, 1, ":", "Color", [0.5 0.5 0.5]);
set(ax, "YDir", "reverse", "XScale", "log");
yticks(ax, yt); yticklabels(ax, yl); ylim(ax, [0.4 5.1]);
xlabel(ax, "ON switch value / " + names(1));
title(ax, "(f) ON threshold (droplet bootstrap 95% CI)");

% ---- save --------------------------------------------------------------------
if strlength(opts.saveDir) > 0
    if ~isfolder(opts.saveDir), mkdir(opts.saveDir); end
    fig.Renderer = "painters";
    base = fullfile(opts.saveDir, opts.fileName);
    exportgraphics(fig, base + ".pdf", "ContentType", "vector");
    exportgraphics(fig, base + ".png", "Resolution", 200);
    set(fig, "Visible", "on"); savefig(fig, base + ".fig"); set(fig, "Visible", "off");
end
end

% =====================================================================
function legendPatches(ax, names, col)
    h = gobjects(1, numel(names));
    for c = 1:numel(names)
        h(c) = plot(ax, NaN, NaN, "s", "MarkerFaceColor", col(c,:), "MarkerEdgeColor", "none");
    end
    legend(ax, h, names, "Location", "northoutside", "Orientation", "horizontal", "Box", "off");
end

function s = pLabel(p)
    if ~isfinite(p), s = "n.a."; return; end
    s = "p=" + fmtP(p);
end

function s = fmtP(p)
    if ~isfinite(p), s = "n.a."; elseif p < 1e-3, s = sprintf("%.1e", p); else, s = sprintf("%.3f", p); end
end

function s = fmtNum(v)
    if ~isfinite(v), s = "N.D."; elseif v >= 100, s = sprintf("%.0f", v); else, s = sprintf("%.3g", v); end
end
