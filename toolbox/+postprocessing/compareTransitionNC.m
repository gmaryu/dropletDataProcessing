function out = compareTransitionNC(preds, condNames, opts)
%COMPARETRANSITIONNC  Compare the P1->P2 N/C threshold across conditions (perturbation test).
%
% Companion to postprocessing.estimatePhaseTransitionNC. That function estimates a
% single pooled N/C50; this one asks whether the Cdk1-defined P1->P2 transition
% occurs at a DIFFERENT nucleo-cytoplasmic volume ratio under a perturbation. A
% reproducible SHIFT means the transition is not gated by droplet geometry (N/C)
% alone but also reflects intracellular state (what the perturbation changed).
%
% The phase labels must come from applyPhaseClassifier with the SAME control-trained
% model applied to every condition WITHOUT refitting — retraining on the perturbation
% would absorb the very shift being tested. Each condition should already be scored
% against ITS OWN cytoplasmic reference.
%
% USAGE
%   S = load(fullfile("...","supervised_phase_model.mat"),"model");
%   Bc = postprocessing.loadPostprocessedBatch(root,exp,mat,"MAIN_SIGNAL","DatasetVar","control_nuc","RefPath",refCtrl);
%   Bi = postprocessing.loadPostprocessedBatch(root,exp,mat,"MAIN_SIGNAL","DatasetVar","inhibitor_nuc","RefPath",refInh);
%   Tc = postprocessing.extractShapeFeatures(Bc.nucData,Bc.dataSet,Bc.traceInfo,Bc.refPath);
%   Ti = postprocessing.extractShapeFeatures(Bi.nucData,Bi.dataSet,Bi.traceInfo,Bi.refPath);
%   Pc = postprocessing.applyPhaseClassifier(Tc,S.model,"batchName","control");
%   Pi = postprocessing.applyPhaseClassifier(Ti,S.model,"batchName","inhibitor");
%   out = postprocessing.compareTransitionNC({Pc,Pi}, ["control","inhibitor"]);
%
% INPUTS
%   preds     : cell array of applyPhaseClassifier output tables, one per condition
%               (each needs PhasePred and the ncVar column; DropletID + IsExtrapolated
%               used when present).
%   condNames : string array of condition labels, same length as preds.
%   opts (name-value):
%     .ncVar           : N/C column. default "InterphaseNCvolRatioMean"
%     .dropExtrapolated: exclude IsExtrapolated cycles (outside training space). default true
%     .clusterVar      : bootstrap cluster column. default "DropletID" (avoids
%                        within-droplet pseudoreplication); falls back to per-row.
%     .nBoot           : cluster-bootstrap resamples. default 2000
%     .makeFig/.saveDir
%
% OUTPUT struct: .condNames, .nc50, .ci (per condition), .nP1/.nP2, .nExtrapDropped,
%   .support (N/C range with both classes), .shiftTest / .slopeTest (likelihood-ratio
%   tests), .pooledModel, .fig.

arguments
    preds cell
    condNames string
    opts.ncVar (1,1) string = "InterphaseNCvolRatioMean"
    opts.dropExtrapolated (1,1) logical = true
    opts.clusterVar (1,1) string = "DropletID"
    opts.nBoot (1,1) double = 2000
    opts.makeFig (1,1) logical = true
    opts.saveDir string = ""
end

assert(numel(preds) == numel(condNames), "preds and condNames must have the same length.");
nC = numel(preds);

% ---- assemble per-condition P1/P2 data + per-condition N/C50 ----
X = cell(nC,1); Y = cell(nC,1); G = cell(nC,1);
nc50 = nan(nC,1); ci = nan(nC,2);
nP1 = zeros(nC,1); nP2 = zeros(nC,1); nExtrap = zeros(nC,1);
supp = nan(nC,2);
for k = 1:nC
    T  = preds{k};
    vn = string(T.Properties.VariableNames);
    assert(all(ismember(["PhasePred", opts.ncVar], vn)), ...
        "Condition '%s' table needs columns PhasePred and %s.", condNames(k), opts.ncVar);

    keep = ismember(T.PhasePred,[1 2]) & T.(char(opts.ncVar)) > 0 & ~isnan(T.(char(opts.ncVar)));
    if opts.dropExtrapolated && ismember("IsExtrapolated", vn)
        nExtrap(k) = sum(keep & T.IsExtrapolated);
        keep = keep & ~T.IsExtrapolated;
    end

    x = log(T.(char(opts.ncVar))(keep));
    y = double(T.PhasePred(keep) == 2);
    if ismember(opts.clusterVar, vn)
        g = string(T.(char(opts.clusterVar))(keep));
    else
        g = string((1:numel(y))');   % fallback: per-cycle (no clustering available)
    end
    X{k} = x(:); Y{k} = y(:); G{k} = g(:);
    nP1(k) = sum(y==0); nP2(k) = sum(y==1);

    if nP1(k) > 0 && nP2(k) > 0
        b = glmfit(x, y, "binomial");
        if b(2) ~= 0, nc50(k) = exp(-b(1)/b(2)); end
        ci(k,:) = bootNC50(x, y, g, opts.nBoot, 100+k);
        supp(k,:) = exp([min(x) max(x)]);
        if nc50(k) < supp(k,1) || nc50(k) > supp(k,2)
            warning("compareTransitionNC:extrapolatedNC50", ...
                "Condition '%s' N/C50=%.2f%% lies outside its observed N/C support [%.2f, %.2f]%% — extrapolated, treat with care.", ...
                condNames(k), 100*nc50(k), 100*supp(k,1), 100*supp(k,2));
        end
    else
        warning("compareTransitionNC:degenerate", ...
            "Condition '%s' lacks both P1 and P2 (P1=%d P2=%d); N/C50 not estimated.", ...
            condNames(k), nP1(k), nP2(k));
    end
end

% ---- pooled logistic + likelihood-ratio tests (shift vs slope) ----
xp = vertcat(X{:});                                   % all log(N/C), column
yp = vertcat(Y{:});                                   % all P2 indicator, column
cp = repelem(condNames(:), cellfun(@numel, Y(:)));    % matching condition label per row
tb = table(yp(:), xp(:), categorical(cp(:)), 'VariableNames', {'P2','logNC','cond'});
m0 = fitglm(tb, "P2 ~ 1 + logNC",        "Distribution","binomial");   % no condition
m1 = fitglm(tb, "P2 ~ 1 + logNC + cond", "Distribution","binomial");   % parallel N/C50 shift
m2 = fitglm(tb, "P2 ~ 1 + logNC*cond",   "Distribution","binomial");   % + slope (sharpness) change
shiftTest = lrt(m0, m1);   % does N/C50 differ across conditions?
slopeTest = lrt(m1, m2);   % does the transition sharpness differ?

fprintf('\n============ P1->P2 N/C threshold by condition ============\n');
for k = 1:nC
    fprintf('  %-16s N/C50 = %6.2f%%  95%%CI [%.2f, %.2f]   (P1=%d P2=%d, extrap dropped=%d)\n', ...
        condNames(k), 100*nc50(k), 100*ci(k,1), 100*ci(k,2), nP1(k), nP2(k), nExtrap(k));
end
fprintf('  [shift] N/C50 differs across conditions?  LRT chi2=%.2f  df=%d  p=%.2e\n', shiftTest.stat, shiftTest.df, shiftTest.p);
fprintf('  [slope] transition sharpness differs?     LRT chi2=%.2f  df=%d  p=%.2e\n', slopeTest.stat, slopeTest.df, slopeTest.p);
fprintf('  NOTE: a reproducible SHIFT => the P1->P2 switch reflects intracellular state, not N/C geometry alone.\n');

% ---- figure ----
fig = gobjects(1);
if opts.makeFig
    colors = lines(max(nC,3));
    fig = figure("Color","w", "Name","P1->P2 N/C threshold by condition", "Position",[80 80 660 480]);
    ax = axes(fig); hold(ax,"on");
    h = gobjects(nC,1); shown = false(nC,1);
    for k = 1:nC
        if isnan(nc50(k)), continue; end
        x = X{k}; y = Y{k}; b = glmfit(x, y, "binomial");
        xg = linspace(min(x), max(x), 200);
        pg = 1 ./ (1 + exp(-(b(1) + b(2)*xg)));
        edges = linspace(min(x), max(x), 14); [~,~,ib] = histcounts(x, edges);
        for e = 1:numel(edges)-1
            s = ib==e; if nnz(s) < 6, continue; end
            scatter(ax, exp(mean(x(s))), mean(y(s)), 30+2*nnz(s), colors(k,:), "filled", "MarkerFaceAlpha",0.5, "MarkerEdgeColor","none");
        end
        patch(ax, [ci(k,1) ci(k,2) ci(k,2) ci(k,1)], [0 0 1 1], colors(k,:), "FaceAlpha",0.08, "EdgeColor","none");
        h(k) = plot(ax, exp(xg), pg, "-", "Color",colors(k,:), "LineWidth",2.2);
        xline(ax, nc50(k), "--", "Color",colors(k,:), "LineWidth",1.5, ...
            "Label",sprintf("%s %.2f%%", condNames(k), 100*nc50(k)), "Interpreter","none");
        shown(k) = true;
    end
    set(ax, "XScale","log"); ylim(ax,[0 1]); grid(ax,"on"); box(ax,"on");
    xlabel(ax, opts.ncVar, "Interpreter","none"); ylabel(ax, "P(Phase 2 | N/C)");
    title(ax, sprintf("P1\\rightarrowP2 N/C threshold by condition  (shift p=%.2g)", shiftTest.p));
    if any(shown), legend(ax, h(shown), condNames(shown), "Location","southeast", "Box","off", "Interpreter","none"); end

    if strlength(opts.saveDir) > 0
        if ~exist(opts.saveDir,"dir"), mkdir(opts.saveDir); end
        fig.Renderer = "painters";                                 % vector renderer (opengl would rasterise)
        exportgraphics(fig, fullfile(opts.saveDir,"NC_threshold_by_condition.pdf"), "ContentType","vector");  % Illustrator-editable master
        exportgraphics(fig, fullfile(opts.saveDir,"NC_threshold_by_condition.png"), "Resolution",200);        % raster preview
        % MATLAB-editable .fig. Force Visible='on' so it does not reopen as a hidden
        % window when this runs headless (defaultFigureVisible off); the renderer is
        % already painters above, which keeps the saved .fig from hanging on open
        % (opengl would fall back to software vertex processing on the log axis).
        set(fig, "Visible", "on");
        savefig(fig, fullfile(opts.saveDir,"NC_threshold_by_condition.fig"));
        fprintf('  saved figure to %s\n', opts.saveDir);
    end
end

out = struct("condNames",condNames, "nc50",nc50, "ci",ci, "nP1",nP1, "nP2",nP2, ...
    "nExtrapDropped",nExtrap, "support",supp, "shiftTest",shiftTest, "slopeTest",slopeTest, ...
    "pooledModel",m2, "fig",fig);
end

% =====================================================================

function ci = bootNC50(x, y, grp, B, seed)
% Cluster bootstrap: resample the levels of grp (droplets) with replacement,
% refit the P1-vs-P2 logistic, take the percentile CI of N/C50.
    rng(seed);
    u = unique(grp); nc = nan(B,1);
    for i = 1:B
        pick = u(randi(numel(u), numel(u), 1));
        idx = [];
        for j = 1:numel(pick), idx = [idx; find(grp==pick(j))]; end %#ok<AGROW>
        yy = y(idx);
        if numel(unique(yy)) < 2, continue; end
        b = glmfit(x(idx), yy, "binomial");
        if b(2) ~= 0, nc(i) = exp(-b(1)/b(2)); end
    end
    nc = nc(isfinite(nc) & nc > 0 & nc < 1);
    if isempty(nc), ci = [NaN NaN]; else, ci = prctile(nc, [2.5 97.5]); end
end

function s = lrt(mSmall, mBig)
% Likelihood-ratio test between nested binomial GLMs (deviance difference ~ chi2).
    stat = mSmall.Deviance - mBig.Deviance;
    df   = mBig.NumEstimatedCoefficients - mSmall.NumEstimatedCoefficients;
    s = struct("stat",stat, "df",df, "p",1 - chi2cdf(stat, df));
end
