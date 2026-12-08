function fig = plotChk1NuclearDecomposition(dec, condNames, opts)
%PLOTCHK1NUCLEARDECOMPOSITION  Figure for postprocessing.decomposeChk1NuclearPeriod:
% how much of the period lengthening is Chk1 signalling vs the nucleus itself.
%
% Six panels (2 x 3):
%   (1) Nuc(-): period vs cycle start time, control vs inhibitor (+ LOWESS)
%       -> component A, the nucleus-independent Chk1 effect.
%   (2) Nuc(+): period vs cycle-START N/C, both arms, LOWESS curves + 95% bands.
%       If the curves coincide, Chk1 barely changes the N/C -> period mapping.
%   (3) Chk1 effect at FIXED start N/C (control curve - inhibitor curve, 95% band),
%       against the Nuc(-) baseline A (dashed band) and 0.
%       Above A -> an extra Chk1 x nucleus effect at matched geometry (B1 > 0).
%   (4) start N/C vs start time per arm (+ LOWESS): where on the shared curve each
%       arm sits over time — the source of B2 (N/C difference).
%   (5) per start-time bin contributions A / B1 / B2 / C (+ residual) stacked, with
%       the total lengthening L over the no-nucleus, no-Chk1 reference.
%   (6) overall contributions with 95% CI and % of L, plus the two composites:
%       Chk1 signalling (A+B1) vs nuclear size / N/C mediated (B2+C).
%
% INPUTS
%   dec       : decomposeChk1NuclearPeriod output.
%   condNames : condition labels (control first is conventional).
%   opts (name-value)
%     .controlName : the Chk1-active arm (filled markers). default condNames(1)
%     .colors      : 2 x 3 arm colours. default blue / orange-red
%     .saveDir     : if set, saves png + pdf + fig. default ""
%     .fileTag     : suffix for the saved file names. default ""
%     .effectName  : name of what distinguishes the high arm from the reference arm,
%                    used in the labels (e.g. "Chk1" for control vs CHIR124,
%                    "Aphidicolin" for aphidicolin vs control). default "Chk1"
%
% OUTPUT
%   fig : figure handle.

arguments
    dec struct
    condNames string
    opts.controlName string = ""
    opts.colors double = []
    opts.saveDir string = ""
    opts.fileTag string = ""
    opts.effectName string = "Chk1"
end
if strlength(opts.controlName)==0, opts.controlName = condNames(1); end
ctrl = opts.controlName; inh = condNames(condNames~=ctrl);
if isempty(opts.colors), opts.colors = [0.15 0.35 0.75; 0.85 0.35 0.10]; end
colC = opts.colors(1,:); colI = opts.colors(2,:);
compCol = struct("A",[0.20 0.40 0.80], "B1",[0.55 0.30 0.70], "B2",[0.95 0.60 0.15], ...
                 "C",[0.25 0.65 0.35], "resid",[0.62 0.62 0.62]);
eN = opts.effectName;
compLbl = struct("A","A  "+eN+", no nucleus", "B1","B1 "+eN+" x nucleus (same N/C)", ...
                 "B2","B2 N/C difference", "C","C  nucleus, no "+eN, "resid","residual (fit)");

fig = figure("Color","w","Position",[60 60 1420 820]);
tl = tiledlayout(fig, 2, 3, "TileSpacing","compact","Padding","compact");
title(tl, "Period lengthening: " + eN + " vs nucleus (" + ctrl + " vs " + inh + "; N/C = " + dec.opts.ncVar + ")", ...
    "FontWeight","bold", "Interpreter","none");

O = dec.overall;
getO = @(t) O(O.Term==t, :);

% ---- (1) Nuc(-) period vs start time ---------------------------------------
ax = nexttile(tl,1); hold(ax,"on");
scatterTrend(ax, dec.cyt, ctrl, colC, true);
scatterTrend(ax, dec.cyt, inh,  colI, false);
a = getO("A");
xlabel(ax,"Cycle start time (min)"); ylabel(ax,"Period (min)");
title(ax, sprintf("Nuc(-):  A = %+.1f min [%+.1f, %+.1f]", a.Estimate, a.CILo, a.CIHi));
legend(ax, ctrl + " (n=" + nnz(dec.cyt.Condition==ctrl) + ")", inh + " (n=" + nnz(dec.cyt.Condition==inh) + ")", ...
    "Location","northwest","Box","off");
grid(ax,"on"); ax.GridAlpha = 0.12;

% ---- (2) Nuc(+) period vs start N/C with curves -----------------------------
ax = nexttile(tl,2); hold(ax,"on");
cv = dec.curves; xg = 10.^cv.xGrid;
m = dec.nuc.Condition==ctrl;
scatter(ax, dec.nuc.NC0(m), dec.nuc.Period(m), 12, colC, "filled", "MarkerFaceAlpha",0.3, "MarkerEdgeColor","none");
scatter(ax, dec.nuc.NC0(~m), dec.nuc.Period(~m), 14, colI, "MarkerEdgeAlpha",0.45, "LineWidth",0.5);
bandFill(ax, xg, cv.f_ctrl_lo, cv.f_ctrl_hi, colC);
bandFill(ax, xg, cv.f_inh_lo,  cv.f_inh_hi,  colI);
hC = plot(ax, xg, cv.f_ctrl, "-", "Color",colC, "LineWidth",2.2);
hI = plot(ax, xg, cv.f_inh,  "-", "Color",colI, "LineWidth",2.2);
set(ax,"XScale","log"); grid(ax,"on"); ax.GridAlpha = 0.12;
xlabel(ax,"Cycle-start N/C volume ratio"); ylabel(ax,"Period (min)");
title(ax,"Nuc(+): period vs start N/C");
legend(ax, [hC hI], [ctrl inh], "Location","northwest","Box","off");

% ---- (3) Chk1 effect at fixed start N/C vs Nuc(-) baseline -------------------
ax = nexttile(tl,3); hold(ax,"on");
xl = [min(xg) max(xg)];
patch(ax, [xl fliplr(xl)], [cv.A_lo cv.A_lo cv.A_hi cv.A_hi], compCol.A, ...
    "FaceAlpha",0.15, "EdgeColor","none");
plot(ax, xl, [cv.A cv.A], "--", "Color",compCol.A, "LineWidth",1.5);
yline(ax, 0, "-", "Color",[.5 .5 .5]);
bandFill(ax, xg, cv.diff_lo, cv.diff_hi, [0.3 0.3 0.3]);
plot(ax, xg, cv.diff, "-", "Color","k", "LineWidth",2);
set(ax,"XScale","log"); grid(ax,"on"); ax.GridAlpha = 0.12;
xlabel(ax,"Cycle-start N/C volume ratio"); ylabel(ax, ctrl + " - " + inh + " period (min)");
title(ax, eN + " effect at the same start N/C (dashed = Nuc(-) A)");

% ---- (4) start N/C trajectory over time ------------------------------------
ax = nexttile(tl,4); hold(ax,"on");
for arm = [ctrl inh]
    mm = dec.nuc.Condition==arm; isCtrl = arm==ctrl;
    col = colC; if ~isCtrl, col = colI; end
    if isCtrl
        scatter(ax, dec.nuc.StartTime(mm), dec.nuc.NC0(mm), 12, col, "filled", "MarkerFaceAlpha",0.3, "MarkerEdgeColor","none");
    else
        scatter(ax, dec.nuc.StartTime(mm), dec.nuc.NC0(mm), 14, col, "MarkerEdgeAlpha",0.45, "LineWidth",0.5);
    end
    [xs, ys] = lowessGrid(dec.nuc.StartTime(mm), dec.nuc.logNC(mm), 0.5);
    plot(ax, xs, 10.^ys, "-", "Color",[1 1 1 0.8], "LineWidth",4);
    plot(ax, xs, 10.^ys, "-", "Color",col, "LineWidth",2);
end
set(ax,"YScale","log"); grid(ax,"on"); ax.GridAlpha = 0.12;
xlabel(ax,"Cycle start time (min)"); ylabel(ax,"Cycle-start N/C volume ratio");
title(ax,"Start N/C over time (source of B2)");

% ---- (5) per-bin stacked contributions ------------------------------------
ax = nexttile(tl,5); hold(ax,"on");
Bn = dec.bins; comps = ["A","B1","B2","C","resid"];
legH = gobjects(0); legT = strings(0,1);
for k = 1:height(Bn)
    if ~isfinite(Bn.L(k)), continue; end
    pos = 0; neg = 0;
    for cName = comps
        v = Bn.(cName)(k);
        if ~isfinite(v), continue; end
        if v >= 0, y0 = pos; pos = pos + v; else, y0 = neg; neg = neg + v; end
        h = patch(ax, k + [-0.32 0.32 0.32 -0.32], [y0 y0 y0+v y0+v], compCol.(cName), ...
            "EdgeColor","w", "LineWidth",0.5);
        if k == find(isfinite(Bn.L), 1)
            legH(end+1) = h; legT(end+1) = compLbl.(cName); %#ok<AGROW>
        end
    end
    errorbar(ax, k, Bn.L(k), Bn.L(k)-Bn.L_lo(k), Bn.L_hi(k)-Bn.L(k), "kd", ...
        "MarkerFaceColor","k", "MarkerSize",6, "LineWidth",1.2);
end
yline(ax, 0, "-", "Color",[.4 .4 .4]);
ax.XTick = 1:height(Bn);
ax.XTickLabel = compose("%.0f-%.0f", Bn.tLo, Bn.tHi);
xlim(ax, [0.4 height(Bn)+0.6]); grid(ax,"on"); ax.GridAlpha = 0.12;
xlabel(ax,"Cycle start time bin (min)"); ylabel(ax,"Contribution to lengthening (min)");
title(ax,"Contributions over time  (\diamondsuit = total L)");
if ~isempty(legH), legend(ax, legH, legT, "Location","northwest","Box","off","FontSize",8); end

% ---- (6) overall contributions with CI ------------------------------------
ax = nexttile(tl,6); hold(ax,"on");
rows  = ["A","B1","B2","C","resid","Chk1_direct","NucSize","L"];
names = [compLbl.A, compLbl.B1, compLbl.B2, compLbl.C, "residual", ...
         eN+" direct (A+B1)", "Nuclear size/N/C (B2+C)", "L  total"];
cols  = [compCol.A; compCol.B1; compCol.B2; compCol.C; compCol.resid; ...
         0.10 0.25 0.60; 0.15 0.50 0.25; 0 0 0];
nR = numel(rows); ypos = nR:-1:1;
for i = 1:nR
    r = getO(rows(i)); if isempty(r), continue; end
    barh(ax, ypos(i), r.Estimate, 0.6, "FaceColor",cols(i,:), "EdgeColor","none", "FaceAlpha",0.85);
    plot(ax, [r.CILo r.CIHi], [ypos(i) ypos(i)], "-", "Color","k", "LineWidth",1.2);
    text(ax, max([r.CIHi, r.Estimate, 0]), ypos(i), sprintf("  %+.1f [%+.1f, %+.1f]  %.0f%%", ...
        r.Estimate, r.CILo, r.CIHi, 100*r.FracOfL), "FontSize",8, "VerticalAlignment","middle");
end
xline(ax, 0, "-", "Color",[.4 .4 .4]);
ax.YTick = fliplr(ypos); ax.YTickLabel = fliplr(names); ylim(ax, [0.4 nR+0.6]);
xr = [min([O.CILo; 0]) max(O.CIHi)]; pad = 0.1*range(xr) + eps;
xlim(ax, [xr(1)-pad, xr(2) + 0.9*range(xr)]);
xlabel(ax,"min (weighted over control start times)");
title(ax,"Overall decomposition of L (95% CI, % of L)");

% ---- save --------------------------------------------------------------------
if strlength(opts.saveDir) > 0
    if ~isfolder(opts.saveDir), mkdir(opts.saveDir); end
    base = fullfile(opts.saveDir, "chk1_nucleus_period_decomposition" + opts.fileTag);
    fig.Renderer = "painters";
    exportgraphics(fig, base + ".png", "Resolution",200);
    % Vector PDF of thousands of scatter points can hit a transient Java I/O timeout
    % under matlab -batch (hit on 20250613); retry once, then keep the PNG/.fig and warn.
    for attempt = 1:2
        try
            exportgraphics(fig, base + ".pdf", "ContentType","vector");
            break
        catch err
            if attempt == 2
                warning("plotChk1NuclearDecomposition:pdf", "PDF export failed (%s); PNG and .fig saved.", err.message);
            end
        end
    end
    fig.Visible = "on";
    savefig(fig, base + ".fig");
    fprintf("saved to %s\n", opts.saveDir);
end
end

% =====================================================================
function scatterTrend(ax, T, arm, col, filled)
    m = T.Condition==arm;
    x = T.StartTime(m); y = T.Period(m);
    if filled
        scatter(ax, x, y, 10, col, "filled", "MarkerFaceAlpha",0.2, "MarkerEdgeColor","none");
    else
        scatter(ax, x, y, 12, col, "MarkerEdgeAlpha",0.35, "LineWidth",0.5);
    end
    [xs, ys] = lowessGrid(x, y, 0.5);
    plot(ax, xs, ys, "-", "Color",[1 1 1 0.8], "LineWidth",4, "HandleVisibility","off");
    plot(ax, xs, ys, "-", "Color",col, "LineWidth",2, "HandleVisibility","off");
end

function bandFill(ax, x, lo, hi, col)
    ok = isfinite(x) & isfinite(lo) & isfinite(hi);
    if nnz(ok) < 2, return; end
    x = x(ok); lo = lo(ok); hi = hi(ok);
    fill(ax, [x fliplr(x)], [lo fliplr(hi)], col, "FaceAlpha",0.18, "EdgeColor","none", ...
        "HandleVisibility","off");
end

function [xs, ys] = lowessGrid(x, y, span)
%LOWESSGRID  Tricube local-linear smoother on a sorted grid (toolbox-free).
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
