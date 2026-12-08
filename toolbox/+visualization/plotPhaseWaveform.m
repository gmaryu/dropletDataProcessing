function fig = plotPhaseWaveform(pw, condNames, opts)
%PLOTPHASEWAVEFORM  Figure for postprocessing.analyzePhaseWaveform (Chk1 holds nuclear
% Cdk1 low during the interphase of Phase 3 cycles).
%   (A) cycle period per arm (swarm + box); title = high-minus-low median gap.
%   (B) cycle-phase waveform per arm, one axis each: nucleus (solid) and cytoplasm
%       (dashed) median activity, shaded = IQR of the nucleus. 0 = cytoplasmic minimum,
%       1 = cytoplasmic peak of the same cycle; phase 0/1 = consecutive Cdk1 peaks,
%       or nuclear-mask onset / NEB when pw.opts.align = "nucleus".
%   (C) nucleus - cytoplasm vs cycle phase, both arms, band = bootstrap 95% CI of the
%       median; the bar on top marks phases where the arm difference CI excludes 0.
%   (D) per-cycle late-interphase nucleus - cytoplasm (swarm + box).
%
% INPUTS
%   pw        : analyzePhaseWaveform output
%   condNames : condition names as used in pw; opts.controlName = high-Chk1 arm (blue)
%   opts      : .controlName, .labels (display names, same order as [high low]),
%               .title, .saveDir, .fileStem
%
% OUTPUT
%   fig : figure handle.

arguments
    pw struct
    condNames string
    opts.controlName string = ""
    opts.labels string = strings(0,1)
    opts.title string = ""
    opts.saveDir string = ""
    opts.fileStem string = "phase_waveform"
end
if strlength(opts.controlName)==0, opts.controlName = condNames(1); end
hi = opts.controlName; lo = condNames(condNames~=hi);
arms = [hi lo]; cols = [0.15 0.35 0.75; 0.80 0.15 0.15];
labs = arms; if numel(opts.labels)==2, labs = opts.labels(:).'; end
T = pw.cycles; E = pw.effects; ph = pw.opts.phase;
eff = @(q) E(E.Quantity==q & E.Subset=="all", :);
if pw.opts.align == "nucleus"
    xl = "nuclear lifetime (mask onset \rightarrow NEB)"; xs = "nuclear lifetime"; wl = "lifetime";
else
    xl = "cycle phase (Cdk1 peak \rightarrow next peak)"; xs = "cycle phase"; wl = "phase";
end

fig = figure("Color","w","Position",[60 60 1500 760]);
tl = tiledlayout(fig, 2, 4, "TileSpacing","compact","Padding","compact");
ttl = "Phase " + ph + " cycles: " + labs(1) + " vs " + labs(2);
if strlength(opts.title) > 0, ttl = opts.title; end
title(tl, ttl, "FontWeight","bold", "Interpreter","none");

% ---- (A) period ------------------------------------------------------------------
ax = nexttile(tl, 1, [2 1]);
swarmBox(ax, T, "Period", arms, labs, cols);
ylabel(ax, "cycle period (min)");
e = eff("Period");
title(ax, {"Period", gapText(e, "min")}, "FontWeight","normal");

% ---- (B) cycle-phase waveforms, one axis per arm ----------------------------------
axB = gobjects(1,2);
for a = 1:2
    w = pw.wave.(matlab.lang.makeValidName(arms(a)));
    ax = nexttile(tl, 2 + 4*(a-1), [1 2]); hold(ax,"on"); axB(a) = ax;
    ok = w.nucCoverage >= 0.5;
    nm = w.nucMed; nm(~ok) = NaN; q1 = w.nucQ25; q3 = w.nucQ75;
    fill(ax, [w.phi(ok) fliplr(w.phi(ok))], [q1(ok) fliplr(q3(ok))], cols(a,:), ...
        "FaceAlpha",0.15, "EdgeColor","none", "HandleVisibility","off");
    hN = plot(ax, w.phi, nm, "-", "Color",cols(a,:), "LineWidth",2);
    hC = plot(ax, w.phi, w.cytoMed, "--", "Color",cols(a,:), "LineWidth",2);
    xline(ax, w.intStartPhi, ":", "Cdk1 trough", "Color",[.5 .5 .5], "HandleVisibility","off", ...
        "LabelVerticalAlignment","middle", "LabelHorizontalAlignment","right");
    if w.nebPhi < 0.99
        xline(ax, w.nebPhi, ":", "NEB", "Color",[.5 .5 .5], "HandleVisibility","off", ...
            "LabelVerticalAlignment","middle", "LabelHorizontalAlignment","left");
    end
    yline(ax, 0, ":", "Color",[.6 .6 .6], "HandleVisibility","off");
    xlim(ax, [0 1]); ylabel(ax, "Cdk1 activity (norm.)");
    title(ax, labs(a) + " (Phase " + ph + ", n=" + w.n + " cycles, " + w.nDroplets + " droplets)", ...
        "FontWeight","normal", "Interpreter","none");
    legend(ax, [hN hC], ["nucleus","cytoplasm"], "Location","north", "Box","off");
    if a == 2, xlabel(ax, xl); end
end
linkaxes(axB, "xy"); ylim(axB(1), [-0.25 1.1]);

% ---- (C) nucleus - cytoplasm vs phase ---------------------------------------------
ax = nexttile(tl, 4); hold(ax,"on"); h = gobjects(1,2);
for a = 1:2
    w = pw.wave.(matlab.lang.makeValidName(arms(a)));
    ok = w.nucCoverage >= 0.5 & all(isfinite(w.diffCI), 1);
    fill(ax, [w.phi(ok) fliplr(w.phi(ok))], [w.diffCI(1,ok) fliplr(w.diffCI(2,ok))], cols(a,:), ...
        "FaceAlpha",0.18, "EdgeColor","none", "HandleVisibility","off");
    dm = w.diffMed; dm(~ok) = NaN;
    h(a) = plot(ax, w.phi, dm, "-", "Color",cols(a,:), "LineWidth",2);
end
yline(ax, 0, ":", "Color",[.5 .5 .5], "HandleVisibility","off");
g = pw.diffGap; sig = g.ci(1,:) > 0 | g.ci(2,:) < 0;
yl = ylim(ax); ys = nan(size(g.phi)); ys(sig) = yl(2);
plot(ax, g.phi, ys, "k-", "LineWidth",3, "HandleVisibility","off");
lw = pw.opts.lateWindow;
patch(ax, lw([1 2 2 1]), yl([1 1 2 2]), [.5 .5 .5], "FaceAlpha",0.07, "EdgeColor","none", "HandleVisibility","off");
xlim(ax, [0 1]); ylim(ax, yl);
xlabel(ax, xs); ylabel(ax, "nucleus - cytoplasm (norm.)");
title(ax, {"Nuclear over cytoplasmic Cdk1", "band = 95% CI; black bar = arms differ"}, "FontWeight","normal");
legend(ax, h, labs, "Location","northwest", "Box","off", "Interpreter","none");

% ---- (D) per-cycle late-interphase difference -------------------------------------
ax = nexttile(tl, 8);
swarmBox(ax, T, "dLate", arms, labs, cols);
yline(ax, 0, ":", "Color",[.5 .5 .5]);
ylabel(ax, sprintf("nucleus - cytoplasm, %s %.1f-%.1f", wl, lw(1), lw(2)));
title(ax, {"Late interphase", gapText(eff("dLate"), "")}, "FontWeight","normal");

if strlength(opts.saveDir) > 0
    if ~isfolder(opts.saveDir), mkdir(opts.saveDir); end
    base = fullfile(opts.saveDir, opts.fileStem);
    fig.Renderer = "painters";
    exportgraphics(fig, base + ".png", "Resolution", 300);
    exportgraphics(fig, base + ".pdf", "ContentType", "vector");
    set(fig, "Visible", "on");            % a .fig saved invisible reopens hidden
    savefig(fig, base + ".fig");
end
end

% =====================================================================
function swarmBox(ax, T, yVar, arms, labs, cols)
    hold(ax, "on");
    for a = 1:2
        y = T.(yVar)(T.Condition==arms(a)); y = y(isfinite(y));
        swarmchart(ax, a*ones(size(y)), y, 14, cols(a,:), "filled", ...
            "MarkerFaceAlpha",0.45, "XJitterWidth",0.5);
        boxchart(ax, a*ones(size(y)), y, "BoxFaceColor","none", "BoxEdgeColor","k", ...
            "WhiskerLineColor","k", "MarkerStyle","none", "BoxWidth",0.45, "LineWidth",1.2);
    end
    n = arrayfun(@(a) nnz(T.Condition==arms(a) & isfinite(T.(yVar))), 1:2);
    set(ax, "XTick", 1:2, "XTickLabel", labs + " (n=" + n + ")", "TickLabelInterpreter","none");
    xlim(ax, [0.4 2.6]);
end

function s = gapText(e, unit)
    if strlength(unit) > 0, unit = " " + unit; end
    if e.P < 0.001, p = "p<0.001"; else, p = sprintf("p=%.3f", e.P); end
    s = sprintf("\\Delta median = %+.3g%s [%.3g, %.3g], %s", e.Gap_highMinusLow, unit, e.CILo, e.CIHi, p);
end
