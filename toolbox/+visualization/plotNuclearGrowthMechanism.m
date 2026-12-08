function fig = plotNuclearGrowthMechanism(ng, condNames, opts)
%PLOTNUCLEARGROWTHMECHANISM  Figure for postprocessing.analyzeNuclearGrowth: why is the
% N/C trajectory lower under the Chk1 inhibitor — growth rate, mitotic reset, or timing?
%
% Six panels (2 x 3):
%   (1) interphase growth rate (log10 N/C per min) vs cycle-start N/C
%   (2) interphase duration vs cycle-start N/C
%   (3) mitotic reset (next start N/C / this end N/C, log10) vs end N/C
%   (4) DNA fold change vs cycle-start N/C (if available)
%       -> (1)-(4): control vs inhibitor, LOWESS trends; titles carry the matched
%          condition effect (control - inhibitor, 95% CI, p).
%   (5) per-time start-N/C slope per start-time bin, control vs inhibitor
%   (6) Shapley split of the slope difference into rate / reset / timing (95% CI)
%
% INPUTS
%   ng        : analyzeNuclearGrowth output.
%   condNames : condition labels (control first is conventional).
%   opts (name-value)
%     .controlName : default condNames(1)
%     .colors      : 2 x 3 arm colours. default blue / orange-red
%     .saveDir     : if set, saves png + pdf + fig. default ""
%
% OUTPUT
%   fig : figure handle.

arguments
    ng struct
    condNames string
    opts.controlName string = ""
    opts.colors double = []
    opts.saveDir string = ""
end
if strlength(opts.controlName)==0, opts.controlName = condNames(1); end
ctrl = opts.controlName; inh = condNames(condNames~=ctrl);
if isempty(opts.colors), opts.colors = [0.15 0.35 0.75; 0.85 0.35 0.10]; end
cols = opts.colors;
T = ng.cycles; E = ng.effects;

fig = figure("Color","w","Position",[60 60 1420 820]);
tl = tiledlayout(fig, 2, 3, "TileSpacing","compact","Padding","compact");
title(tl, "Why do the N/C trajectories differ?  (" + ctrl + " vs " + inh + ")", "FontWeight","bold");

specs = { ...
  "rate",   "logNC0",   "growthRate",    "Interphase growth rate (log_{10} N/C / min)", "Cycle-start N/C", "(1) Growth rate"; ...
  "IntDur", "logNC0",   "interphaseDur", "Interphase duration (min)",                  "Cycle-start N/C", "(2) Interphase duration"; ...
  "R",      "logNCend", "reset",         "Mitotic reset  log_{10}(next start / end)",  "Interphase-end N/C", "(3) Mitotic reset"; ...
  "DNA_FC", "logNC0",   "dnaFC",         "DNA fold change (cycle Q90)",                "Cycle-start N/C", "(4) DNA replication"};
for p = 1:4
    ax = nexttile(tl, p); hold(ax,"on");
    yv = specs{p,1}; xv = specs{p,2};
    if ~any(isfinite(T.(yv)))
        text(ax, 0.5, 0.5, "not available", "Units","normalized", "HorizontalAlignment","center");
        title(ax, specs{p,6}); continue;
    end
    for a = 1:2
        arm = ctrl; if a == 2, arm = inh; end
        m = T.Condition==arm & isfinite(T.(yv)) & isfinite(T.(xv));
        x = 10.^T.(xv)(m); y = T.(yv)(m);
        if a == 1
            scatter(ax, x, y, 12, cols(a,:), "filled", "MarkerFaceAlpha",0.3, "MarkerEdgeColor","none", "HandleVisibility","off");
        else
            scatter(ax, x, y, 14, cols(a,:), "MarkerEdgeAlpha",0.45, "LineWidth",0.5, "HandleVisibility","off");
        end
        [xs, ys] = lowessGrid(T.(xv)(m), y, 0.5);
        plot(ax, 10.^xs, ys, "-", "Color",[1 1 1 0.8], "LineWidth",4, "HandleVisibility","off");
        plot(ax, 10.^xs, ys, "-", "Color",cols(a,:), "LineWidth",2, "DisplayName",arm);
    end
    set(ax,"XScale","log"); grid(ax,"on"); ax.GridAlpha = 0.12;
    if p == 3 || p == 1, yline(ax, 0, "-", "Color",[.5 .5 .5], "HandleVisibility","off"); end
    if p == 4, yline(ax, [1 2], ":", "Color",[.5 .5 .5], "HandleVisibility","off"); end
    xlabel(ax, specs{p,5}); ylabel(ax, specs{p,4});
    e = E(E.Quantity==specs{p,3}, :);
    title(ax, sprintf("%s:  %s-%s = %+.3g [%+.3g, %+.3g], p=%.2g", specs{p,6}, ctrl, inh, ...
        e.Effect_ctrlMinusInh, e.CILo, e.CIHi, e.P));
    if p == 1, legend(ax, "Location","best","Box","off"); end
    % robust y limits (ignore extreme tails)
    yy = T.(yv)(isfinite(T.(yv)));
    if ~isempty(yy), ylim(ax, prctile(yy,[1 99]) + [-0.05 0.05]*range(prctile(yy,[1 99]))); end
end

% ---- (5) per-time slope per bin ---------------------------------------------
ax = nexttile(tl, 5); hold(ax,"on");
Bn = ng.bins; k = (1:height(Bn)).';
plot(ax, k-0.08, Bn.s_ctrl, "o-", "Color",cols(1,:), "MarkerFaceColor",cols(1,:), "LineWidth",1.8, "DisplayName",ctrl);
plot(ax, k+0.08, Bn.s_inh,  "o-", "Color",cols(2,:), "MarkerFaceColor","w", "LineWidth",1.8, "DisplayName",inh);
yline(ax, 0, "-", "Color",[.5 .5 .5], "HandleVisibility","off");
ax.XTick = k; ax.XTickLabel = compose("%.0f-%.0f", Bn.tLo, Bn.tHi);
xlim(ax, [0.5 height(Bn)+0.5]); grid(ax,"on"); ax.GridAlpha = 0.12;
xlabel(ax,"Cycle start time bin (min)"); ylabel(ax,"start-N/C slope (log_{10} per 100 min)");
title(ax,"(5) How fast start N/C climbs over time");
legend(ax,"Location","best","Box","off");

% ---- (6) Shapley split of the slope difference -------------------------------
ax = nexttile(tl, 6); hold(ax,"on");
B = ng.budget;
rows  = ["rate","reset","timing","ds"];
names = ["growth rate (direct)","mitotic reset","timing (cycle speed)","total difference"];
bc    = [0.55 0.30 0.70; 0.25 0.65 0.35; 0.95 0.60 0.15; 0 0 0];
ypos = numel(rows):-1:1;
for i = 1:numel(rows)
    r = B(B.Term==rows(i), :);
    barh(ax, ypos(i), r.Estimate_per100min, 0.6, "FaceColor",bc(i,:), "EdgeColor","none", "FaceAlpha",0.85);
    plot(ax, [r.CILo r.CIHi], [ypos(i) ypos(i)], "k-", "LineWidth",1.2);
    frac = ""; if isfinite(r.FracOfDs), frac = sprintf("  %.0f%%", 100*r.FracOfDs); end
    text(ax, max([r.CIHi r.Estimate_per100min 0]), ypos(i), sprintf("  %+.3f [%+.3f, %+.3f]%s", ...
        r.Estimate_per100min, r.CILo, r.CIHi, frac), "FontSize",8, "VerticalAlignment","middle");
end
xline(ax, 0, "-", "Color",[.4 .4 .4]);
ax.YTick = fliplr(ypos); ax.YTickLabel = fliplr(names); ylim(ax, [0.4 numel(rows)+0.6]);
sub = B(ismember(B.Term, rows), :);
xr = [min([sub.CILo; 0]) max(sub.CIHi)]; pad = 0.1*range(xr) + eps;
xlim(ax, [xr(1)-pad, xr(2) + 0.9*range(xr)]);
xlabel(ax, ctrl + " - " + inh + " slope (log_{10} N/C per 100 min)");
title(ax, "(6) Slope difference " + ctrl + " - " + inh + " (Shapley split)");

% ---- save --------------------------------------------------------------------
if strlength(opts.saveDir) > 0
    if ~isfolder(opts.saveDir), mkdir(opts.saveDir); end
    base = fullfile(opts.saveDir, "nuclear_growth_mechanism");
    fig.Renderer = "painters";
    exportgraphics(fig, base + ".pdf", "ContentType","vector");
    exportgraphics(fig, base + ".png", "Resolution",200);
    fig.Visible = "on";
    savefig(fig, base + ".fig");
    fprintf("saved to %s\n", opts.saveDir);
end
end

% =====================================================================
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
