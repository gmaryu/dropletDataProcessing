function fig = plotChk1DelayScatter(cycles, condNames, opts)
%PLOTCHK1DELAYSCATTER  Cycle start time vs period, control vs Chk1 inhibitor, split
% into replication-active and pre-replication cycles (two panels).
%
% Companion figure for postprocessing.compareChk1Delay. Each panel is one cycle
% group; within a panel every condition arm is a scatter of cycle start time vs
% cycle period with a LOWESS trend, so the control-minus-inhibitor gap and where in
% developmental time it opens are both visible. If the Chk1-dependent replication
% checkpoint lengthens control cycles, the control trend should sit ABOVE the
% inhibitor trend in the "replication-active" panel and much less so in the
% "pre-replication" panel (the difference-in-differences the test quantifies).
%
% INPUTS
%   cycles    : per-cycle table from compareChk1Delay (.cycles): Condition, Group
%               ("active"/"pre"), StartTime, Period.
%   condNames : string array of condition labels, drawn in this order (control first
%               is conventional; the control arm is filled, others open).
%   opts (name-value)
%     .controlName : condition drawn as filled markers. default condNames(1)
%     .stats       : the compareChk1Delay output struct, for the interaction
%                    annotation. default [] (no annotation)
%     .lowessSpan  : LOWESS neighbourhood fraction. default 0.5
%     .colors      : C x 3 line colours, one per condName. default a fixed palette
%     .saveDir     : if set, saves png + pdf + fig. default ""
%
% OUTPUT
%   fig : the figure handle.

arguments
    cycles table
    condNames string
    opts.controlName string = ""
    opts.stats = []
    opts.lowessSpan (1,1) double = 0.5
    opts.colors double = []
    opts.saveDir string = ""
end

if strlength(opts.controlName)==0, opts.controlName = condNames(1); end
C = numel(condNames);
if isempty(opts.colors)
    base = [0.15 0.35 0.75;    % control blue
            0.85 0.35 0.10;    % inhibitor orange-red
            0.30 0.60 0.30;    % extra green
            0.55 0.30 0.65];   % extra purple
    opts.colors = base(mod(0:C-1, size(base,1))+1, :);
end

groups   = ["active","pre"];
grpTitle = ["Replication-active cycles  (DNA replicating)", ...
            "Pre-replication cycles  (Phase-1, not yet replicating)"];

% shared axis limits so the two panels are directly comparable
xAll = cycles.StartTime(isfinite(cycles.StartTime));
yAll = cycles.Period(isfinite(cycles.Period));
xLim = [min(xAll), prctile(xAll,99.5)];
yLim = [max(0, min(yAll)-5), prctile(yAll,99)+5];

fig = figure("Color","w","Position",[80 80 1120 470]);
tl = tiledlayout(fig, 1, 2, "TileSpacing","compact","Padding","compact");
title(tl, "Cell-cycle period vs start time — control vs Chk1 inhibitor", "FontWeight","bold");

for g = 1:numel(groups)
    ax = nexttile(tl, g); hold(ax,"on");
    legEntries = strings(0,1); legHandles = [];
    for i = 1:C
        sel = cycles.Group==groups(g) & cycles.Condition==condNames(i);
        x = cycles.StartTime(sel); y = cycles.Period(sel);
        ok = isfinite(x) & isfinite(y); x = x(ok); y = y(ok);
        if isempty(x), continue; end
        col = opts.colors(i,:);
        isCtrl = condNames(i)==opts.controlName;
        if isCtrl
            h = scatter(ax, x, y, 16, col, "filled", "MarkerFaceAlpha",0.35, ...
                "MarkerEdgeColor","none");
        else
            h = scatter(ax, x, y, 20, col, "MarkerEdgeAlpha",0.55, "LineWidth",0.6);
        end
        % LOWESS trend (halo + coloured line)
        [xs, ys] = lowessFit(x, y, opts.lowessSpan);
        if ~isempty(xs)
            plot(ax, xs, ys, "-", "Color",[1 1 1 0.8], "LineWidth",4, "HandleVisibility","off");
            plot(ax, xs, ys, "-", "Color",col, "LineWidth",2, "HandleVisibility","off");
        end
        legHandles(end+1) = h;                                    %#ok<AGROW>
        legEntries(end+1) = sprintf("%s (n=%d)", condNames(i), numel(x)); %#ok<AGROW>
    end
    xlim(ax,xLim); ylim(ax,yLim); grid(ax,"on"); ax.GridAlpha = 0.12;
    xlabel(ax,"Cycle start time (min)"); ylabel(ax,"Cycle period (min)");
    title(ax, grpTitle(g));
    if ~isempty(legHandles)
        legend(ax, legHandles, legEntries, "Location","northwest","Box","off");
    end
end

% interaction annotation across the layout
if ~isempty(opts.stats) && isfield(opts.stats,"test")
    t = opts.stats.test;
    txt = sprintf("Condition\\times replication interaction: %+.1f min " + ...
        "(95%%CI [%+.1f, %+.1f], p = %.3g)\n" + ...
        "= extra control-minus-inhibitor period gap in replicating vs pre cycles", ...
        t.interaction, t.interactionCI(1), t.interactionCI(2), t.interactionP);
    subtitle(tl, txt);
end

% ---- save -------------------------------------------------------------------
if strlength(opts.saveDir) > 0
    if ~isfolder(opts.saveDir), mkdir(opts.saveDir); end
    fig.Renderer = "painters";                                 % vector; avoids OpenGL raster
    exportgraphics(fig, fullfile(opts.saveDir,"chk1_delay_period_vs_starttime.pdf"), "ContentType","vector");
    exportgraphics(fig, fullfile(opts.saveDir,"chk1_delay_period_vs_starttime.png"), "Resolution",200);
    fig.Visible = "on";                                        % headless .fig opens without OpenGL hang
    savefig(fig, fullfile(opts.saveDir,"chk1_delay_period_vs_starttime.fig"));
    fprintf("saved to %s\n", opts.saveDir);
end
end

% =====================================================================
function [xs, ys] = lowessFit(x, y, span)
%LOWESSFIT  Locally-weighted linear regression (tricube weights), toolbox-free.
%   Evaluated on a sorted grid across x. span is the fraction of points in each
%   local neighbourhood. Robust enough for a trend overlay; not a formal fit.
    x = x(:); y = y(:);
    ok = isfinite(x) & isfinite(y); x = x(ok); y = y(ok);
    n = numel(x);
    if n < 5, xs = []; ys = []; return; end
    [xsrt, ord] = sort(x); ysrt = y(ord);
    k = max(3, round(span*n));                    % neighbourhood size
    ng = min(80, n);
    xs = linspace(xsrt(1), xsrt(end), ng).';
    ys = nan(ng,1);
    for i = 1:ng
        d = abs(xsrt - xs(i));
        [~, idx] = mink(d, k);
        xd = xsrt(idx); yd = ysrt(idx);
        dmax = max(abs(xd - xs(i)));
        if dmax <= 0, ys(i) = mean(yd); continue; end
        w = (1 - (abs(xd - xs(i))/dmax).^3).^3;   % tricube
        W = diag(w);
        A = [ones(numel(xd),1), xd];
        b = (A.'*W*A) \ (A.'*W*yd);
        ys(i) = b(1) + b(2)*xs(i);
    end
    good = isfinite(ys); xs = xs(good); ys = ys(good);
end
