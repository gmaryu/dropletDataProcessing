function fig = plotNucleusFreePeriod(nf, opts)
%PLOTNUCLEUSFREEPERIOD  Figure for postprocessing.compareNucleusFreePeriod.
%   (1) period vs cycle start time for every nucleus-free set, LOWESS trends
%   (2) time-matched contrasts (A - B) with 95% droplet-bootstrap CIs
%
% INPUTS
%   nf   : compareNucleusFreePeriod output.
%   opts (name-value)
%     .colors  : S x 3 colours, in the order of unique(nf.cycles.Set,"stable"). default palette
%     .styles  : S line styles. default solid for all
%     .title   : figure title. default "Nucleus-free droplets"
%     .saveDir : if set, saves png + pdf + fig. default ""
%
% OUTPUT
%   fig : figure handle.

arguments
    nf struct
    opts.colors double = []
    opts.styles string = string.empty
    opts.title string = "Nucleus-free droplets"
    opts.saveDir string = ""
end
sets = unique(nf.cycles.Set, "stable"); S = numel(sets);
if isempty(opts.colors)
    base = [0.15 0.35 0.75; 0.55 0.70 0.95; 0.85 0.35 0.10; 0.98 0.70 0.45; 0.3 0.6 0.3; 0.6 0.6 0.6];
    opts.colors = base(mod(0:S-1, size(base,1))+1, :);
end
if isempty(opts.styles), opts.styles = repmat("-", 1, S); end

fig = figure("Color","w","Position",[80 80 1250 480]);
tl = tiledlayout(fig, 1, 2, "TileSpacing","compact","Padding","compact");
title(tl, opts.title, "FontWeight","bold", "Interpreter","none");

ax = nexttile(tl,1); hold(ax,"on"); h = gobjects(S,1);
for i = 1:S
    m = nf.cycles.Set==sets(i);
    x = nf.cycles.StartTime(m); y = nf.cycles.Period(m);
    scatter(ax, x, y, 6, opts.colors(i,:), "filled", "MarkerFaceAlpha",0.12, "MarkerEdgeColor","none", ...
        "HandleVisibility","off");
    [xs, ys] = lowessGrid(x, y, 0.4);
    plot(ax, xs, ys, "-", "Color",[1 1 1 0.8], "LineWidth",4, "HandleVisibility","off");
    h(i) = plot(ax, xs, ys, opts.styles(i), "Color",opts.colors(i,:), "LineWidth",2.2);
end
legend(ax, h, sets + " (n=" + arrayfun(@(s) nnz(nf.cycles.Set==s), sets) + ")", ...
    "Location","northwest","Box","off","Interpreter","none");
grid(ax,"on"); ax.GridAlpha = 0.12;
xlabel(ax,"Cycle start time (min)"); ylabel(ax,"Period (min)");
yy = nf.cycles.Period; ylim(ax, [0 prctile(yy, 99.5)]);
title(ax, "Period vs start time (nucleus-free)");

ax = nexttile(tl,2); hold(ax,"on");
C = nf.contrasts; K = height(C); ypos = K:-1:1;
for k = 1:K
    plot(ax, [C.CILo(k) C.CIHi(k)], [ypos(k) ypos(k)], "k-", "LineWidth",1.4);
    plot(ax, C.Estimate(k), ypos(k), "o", "MarkerSize",8, "MarkerFaceColor",[0.2 0.2 0.2], "MarkerEdgeColor","k");
    text(ax, C.CIHi(k), ypos(k), sprintf("  %+.1f [%+.1f, %+.1f], p=%.2g", C.Estimate(k), C.CILo(k), C.CIHi(k), C.P(k)), ...
        "FontSize",9, "VerticalAlignment","middle");
end
xline(ax, 0, "-", "Color",[.5 .5 .5]);
ax.YTick = fliplr(ypos); ax.YTickLabel = flipud(C.Contrast); ax.TickLabelInterpreter = "none";
ylim(ax, [0.4 K+0.6]);
xr = [min([C.CILo; 0]) max([C.CIHi; 0])]; pad = 0.1*range(xr)+eps;
xlim(ax, [xr(1)-pad, xr(2) + 1.0*range(xr) + pad]);
xlabel(ax, "time-matched period difference (min)");
title(ax, "Contrasts (A - B), 95% droplet bootstrap");

if strlength(opts.saveDir) > 0
    if ~isfolder(opts.saveDir), mkdir(opts.saveDir); end
    base = fullfile(opts.saveDir, "nucleus_free_period");
    fig.Renderer = "painters";
    exportgraphics(fig, base + ".pdf", "ContentType","vector");
    exportgraphics(fig, base + ".png", "Resolution",200);
    fig.Visible = "on";
    savefig(fig, base + ".fig");
    fprintf("saved to %s\n", opts.saveDir);
end
end

function [xs, ys] = lowessGrid(x, y, span)
    x = x(:); y = y(:); ok = isfinite(x) & isfinite(y); x = x(ok); y = y(ok);
    n = numel(x); if n < 5, xs = []; ys = []; return; end
    xs = linspace(min(x), max(x), min(80, n)); ys = nan(size(xs));
    k = max(5, round(span*n));
    for i = 1:numel(xs)
        [~, idx] = mink(abs(x - xs(i)), k);
        xd = x(idx); yd = y(idx); dmax = max(abs(xd - xs(i)));
        if dmax <= 0, ys(i) = mean(yd); continue; end
        w = (1 - (abs(xd - xs(i))/dmax).^3).^3;
        sw = sum(w); mx = sum(w.*xd)/sw; my = sum(w.*yd)/sw; sxx = sum(w.*(xd-mx).^2);
        if sxx <= eps, ys(i) = my; else, ys(i) = my + sum(w.*(xd-mx).*(yd-my))/sxx*(xs(i)-mx); end
    end
    ok = isfinite(ys); xs = xs(ok); ys = ys(ok);
end
