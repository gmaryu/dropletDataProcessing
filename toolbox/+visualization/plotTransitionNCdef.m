function fig = plotTransitionNCdef(S, D, opts)
%PLOTTRANSITIONNCDEF  How the P1->P2 N/C50 shift depends on the N/C definition.
%
% Companion to scripts/paper/paper04b_transitionNCdef. The interphase-MEAN N/C
% grows with the cycle's own interphase length, so if a perturbation changes
% interphase length, part of an N/C50 "shift" can come from the axis itself. The
% cycle-START N/C is set before the interphase elapses; the END N/C is the most
% duration-inflated. A shift that is real (a different intracellular threshold)
% should persist on the start axis; an axis artefact grows start < mean < end.
%
% Panels:
%   (1) N/C50 per condition for each N/C definition (95% droplet-bootstrap CI),
%       with the perturbation/control ratio and the LRT shift p-value.
%   (2) per condition and phase: how much the N/C grows from interphase start to
%       the interphase mean and end (log10 fold), i.e. the axis inflation.
%
% INPUTS
%   S : summary table (Definition, Condition, NC50, CILo, CIHi, nP1, nP2, Ratio, ShiftP)
%   D : inflation table (Condition, Phase, n, IntDurMed, InflMeanMed, InflEndMed)
%   opts (name-value)
%     .condColors : C x 3, in the order of unique(S.Condition,"stable"). default blue / orange-red
%     .title      : figure title. default ""
%     .saveDir    : if set, saves png + pdf + fig.
%
% OUTPUT
%   fig : figure handle.

arguments
    S table
    D table
    opts.condColors double = []
    opts.title string = ""
    opts.saveDir string = ""
end
conds = unique(S.Condition, "stable"); defs = unique(S.Definition, "stable");
if isempty(opts.condColors), opts.condColors = [0.15 0.35 0.75; 0.85 0.35 0.10]; end
defLbl = replace(defs, ["InterphaseNCvolRatioMean","StartNCvolRatio","EndNCvolRatio"], ...
                       ["interphase MEAN","cycle START","interphase END"]);

fig = figure("Color","w","Position",[80 80 1250 470]);
tl = tiledlayout(fig, 1, 2, "TileSpacing","compact","Padding","compact");
if strlength(opts.title) > 0, title(tl, opts.title, "FontWeight","bold", "Interpreter","none"); end

% ---- (1) N/C50 forest ----------------------------------------------------------
ax = nexttile(tl,1); hold(ax,"on");
nD = numel(defs); off = linspace(-0.15, 0.15, numel(conds)); h = gobjects(numel(conds),1);
for d = 1:nD
    for c = 1:numel(conds)
        r = S(S.Definition==defs(d) & S.Condition==conds(c), :);
        if isempty(r), continue; end
        y = nD - d + 1 + off(c);
        plot(ax, 100*[r.CILo r.CIHi], [y y], "-", "Color",opts.condColors(c,:), "LineWidth",2);
        h(c) = plot(ax, 100*r.NC50, y, "o", "MarkerSize",8, "MarkerFaceColor",opts.condColors(c,:), ...
            "MarkerEdgeColor","k");
    end
    r2 = S(S.Definition==defs(d), :);
    txt = sprintf("  ratio %.2f, p=%.2g", r2.Ratio(end), r2.ShiftP(end));
    text(ax, 100*max(r2.CIHi), nD - d + 1, txt, "FontSize",9, "VerticalAlignment","middle");
end
set(ax, "XScale","log"); grid(ax,"on"); ax.GridAlpha = 0.12;
ax.YTick = 1:nD; ax.YTickLabel = flip(defLbl); ylim(ax, [0.5 nD+0.5]);
xl = 100*[min(S.CILo) max(S.CIHi)]; xlim(ax, [xl(1)/1.3, xl(2)*3]);
xlabel(ax, "P1\rightarrowP2 N/C50 (%)"); title(ax, "N/C50 by N/C definition (95% CI)");
legend(ax, h(isgraphics(h)), conds(isgraphics(h)), "Location","southeast","Box","off");

% ---- (2) axis inflation from start ---------------------------------------------
ax = nexttile(tl,2); hold(ax,"on");
phases = unique(D.Phase, "stable"); xk = 0; xt = []; xtl = strings(0,1);
for p = 1:numel(phases)
    for c = 1:numel(conds)
        r = D(D.Phase==phases(p) & D.Condition==conds(c), :);
        if isempty(r), continue; end
        xk = xk + 1;
        bar(ax, xk-0.18, r.InflMeanMed, 0.34, "FaceColor",opts.condColors(c,:), "FaceAlpha",0.55, "EdgeColor","none");
        bar(ax, xk+0.18, r.InflEndMed,  0.34, "FaceColor",opts.condColors(c,:), "FaceAlpha",0.95, "EdgeColor","none");
        text(ax, xk, max(r.InflEndMed, r.InflMeanMed), sprintf("\n%.0f min", r.IntDurMed), ...
            "HorizontalAlignment","center", "VerticalAlignment","bottom", "FontSize",8);
        xt(end+1) = xk; xtl(end+1) = "P" + phases(p) + " " + conds(c); %#ok<AGROW>
    end
    xk = xk + 0.6;
end
ax.XTick = xt; ax.XTickLabel = xtl; ax.TickLabelInterpreter = "none"; grid(ax,"on"); ax.GridAlpha = 0.12;
ylabel(ax, "median log_{10}(N/C / start N/C)");
title(ax, "Axis inflation: mean (light) and end (dark) vs start; label = median interphase");

if strlength(opts.saveDir) > 0
    if ~isfolder(opts.saveDir), mkdir(opts.saveDir); end
    base = fullfile(opts.saveDir, "transition_NC_by_definition");
    fig.Renderer = "painters";
    exportgraphics(fig, base + ".pdf", "ContentType","vector");
    exportgraphics(fig, base + ".png", "Resolution",200);
    fig.Visible = "on";
    savefig(fig, base + ".fig");
    fprintf("saved to %s\n", opts.saveDir);
end
end
