function out = runPhaseClassifierSupervised(Ts, batchNames, labels, opts)
%RUNPHASECLASSIFIERSUPERVISED  Supervised 3-phase Cdk1 classifier (production).
%
% Companion to the unsupervised postprocessing.runPhaseGMM. The
% unsupervised GMM is kept as independent evidence that 3-phase Cdk1 structure
% EXISTS (blind-label agreement ~0.87); this function instead trains a supervised
% discriminant on hand-labeled cycles to place the P1/P2/P3 boundaries where the
% biology says they are (leave-one-batch-out ~0.91), and labels every cycle.
%
% Only Cdk1-dynamics shape features are used (never N/C, period, volume, cycle
% number, condition) so the N/C-vs-period scatter stays an independent check.
% Standardization uses the training set's fixed mean/std (NOT a within-batch
% re-z-score, which erases genuine phase-composition differences between batches).
%
% INPUTS
%   Ts          : cell array of extractShapeFeatures tables, one per batch
%   batchNames  : string array of batch labels, same length as Ts
%   labels      : table with columns BatchName, DropletID, CycleInDroplet, Phase
%                 (Phase in {1,2,3}). BatchName may be string or numeric; it is
%                 matched against batchNames as text.
%   opts (name-value):
%     .featNames    : shape features to classify on. default the 5-axis set
%                     [CytoDistanceCorr, InterphaseTotalCytoRatioP90,
%                      InterphaseNucCytoRatioSlope, TimeToHalfActivation_nuc,
%                      MaxSlopeLate_nucShape]. The last axis sharpens P3 (the late
%                      pre-mitotic nuclear rise); it is a timing/shape feature, so
%                      amplitude-based late features (which proved batch-unstable)
%                      are deliberately not used.
%     .discrimType  : fitcdiscr type, "pseudolinear" (default) | "pseudoquadratic"
%     .confThreshold: max-posterior below this is flagged Transitional. default 0.6
%     .xVar/.yVar/.sizeVar : scatter columns (validation only, not used to classify)
%     .plot         : draw the N/C-vs-period scatter coloured by predicted phase. default true
%     .saveDir      : if set, saves the figure + combined table + model
%
% OUTPUT struct: .model (mu_,std_,mdl,featNames,discrimType,confThreshold),
%   .lobo (overall/perContrast accuracy + confusion), .combined (all cycles:
%   PhasePred, PostConfidence, Transitional + context), .fig.

arguments
    Ts cell
    batchNames string
    labels table
    opts.featNames string = ["CytoDistanceCorr","InterphaseTotalCytoRatioP90","InterphaseNucCytoRatioSlope","TimeToHalfActivation_nuc","MaxSlopeLate_nucShape"]
    opts.discrimType (1,1) string {mustBeMember(opts.discrimType,["pseudolinear","pseudoquadratic","linear","quadratic"])} = "pseudolinear"
    opts.confThreshold (1,1) double = 0.6
    opts.xVar (1,1) string = "InterphaseNCvolRatioMean"
    opts.yVar (1,1) string = "CycleLength"
    opts.sizeVar (1,1) string = "InterphaseDropletVolMean"
    opts.plot (1,1) logical = true
    opts.saveDir string = ""
end

assert(numel(Ts) == numel(batchNames), "Ts and batchNames must have the same length.");
featNames = opts.featNames;

% ---- join manual labels to their feature rows ----
[Xlab, yLab, bLab] = joinLabels(Ts, batchNames, labels, featNames);
ok = all(~isnan(Xlab),2);
Xlab = Xlab(ok,:); yLab = yLab(ok); bLab = bLab(ok);
fprintf("runPhaseClassifierSupervised: %d labeled cycles (P1=%d P2=%d P3=%d) across %d batches\n", ...
    numel(yLab), sum(yLab==1), sum(yLab==2), sum(yLab==3), numel(unique(bLab)));

% ---- leave-one-batch-out validation ----
lobo = loboValidate(Xlab, yLab, bLab, opts.discrimType);
fprintf("LOBO: overall=%.3f  P1/P2=%.3f  P2/P3=%.3f  (train fixed-stats, %s)\n", ...
    lobo.overall, lobo.accP1P2, lobo.accP2P3, opts.discrimType);

% ---- final model on ALL labeled cycles ----
mu_ = mean(Xlab,1); sd_ = std(Xlab,0,1); sd_(sd_==0) = 1;
mdl = fitcdiscr((Xlab-mu_)./sd_, yLab, "DiscrimType", opts.discrimType);
model = struct("mu_",mu_,"std_",sd_,"mdl",mdl,"featNames",featNames, ...
    "discrimType",opts.discrimType,"confThreshold",opts.confThreshold);

% ---- classify every cycle in every batch ----
combined = classifyAll(Ts, batchNames, model, opts);

% ---- plot ----
fig = gobjects(1);
if opts.plot
    fig = plotSupervisedGrid(combined, batchNames, opts);
end

% ---- save ----
if strlength(opts.saveDir) > 0
    if ~exist(opts.saveDir,"dir"), mkdir(opts.saveDir); end
    writetable(combined, fullfile(opts.saveDir,"supervised_phase_cycles.csv"));
    save(fullfile(opts.saveDir,"supervised_phase_model.mat"), "model", "lobo");
    if isgraphics(fig)
        fig.Renderer = "painters";                                 % vector renderer (opengl would rasterise)
        exportgraphics(fig, fullfile(opts.saveDir,"supervised_phase_scatter.pdf"), "ContentType","vector");  % Illustrator-editable master
        exportgraphics(fig, fullfile(opts.saveDir,"supervised_phase_scatter.png"), "Resolution", 200);       % raster preview
    end
    fprintf("saved supervised outputs to %s\n", opts.saveDir);
end

out = struct("model",model,"lobo",lobo,"combined",combined,"fig",fig);
end

% =====================================================================

function [X, yy, bidx] = joinLabels(Ts, batchNames, labels, featNames)
    req = ["BatchName","DropletID","CycleInDroplet","Phase"];
    assert(all(ismember(req, string(labels.Properties.VariableNames))), ...
        "labels must have columns: %s", strjoin(req,", "));
    bkey = string(labels.BatchName);
    did  = string(labels.DropletID);
    cyc  = double(labels.CycleInDroplet);
    ph   = double(labels.Phase);
    n = height(labels);
    X = nan(n, numel(featNames)); yy = ph; bidx = nan(n,1); matched = false(n,1);
    for i = 1:n
        bi = find(batchNames == bkey(i), 1);
        if isempty(bi), continue; end
        bidx(i) = bi; T = Ts{bi};
        r = string(T.DropletID)==did(i) & T.CycleInDroplet==cyc(i);
        if nnz(r)==1
            matched(i) = true;
            for j = 1:numel(featNames)
                X(i,j) = T.(char(featNames(j)))(find(r,1));
            end
        end
    end
    if any(~matched)
        badk = unique(bkey(~matched));
        warning("runPhaseClassifierSupervised:unmatched", ...
            "%d/%d labels did not match a cycle (check BatchName/DropletID/CycleInDroplet). Unmatched batch keys: %s", ...
            sum(~matched), n, strjoin(badk, ", "));
    end
    X = X(matched,:); yy = yy(matched); bidx = bidx(matched);
end

function lobo = loboValidate(X, y, b, discrimType)
    pred = nan(size(y));
    for bb = unique(b)'
        tr = b~=bb; te = b==bb;
        mu = mean(X(tr,:)); sd = std(X(tr,:)); sd(sd==0)=1;
        m = fitcdiscr((X(tr,:)-mu)./sd, y(tr), "DiscrimType", discrimType);
        pred(te) = predict(m, (X(te,:)-mu)./sd);
    end
    C = confusionmat(y, pred, "Order", [1 2 3]);
    lobo = struct();
    lobo.confusion = C;
    lobo.overall = mean(pred==y);
    m12 = y~=3; lobo.accP1P2 = mean(pred(m12)==y(m12));
    m23 = y~=1; lobo.accP2P3 = mean(pred(m23)==y(m23));
    lobo.predicted = pred;
end

function combined = classifyAll(Ts, batchNames, model, opts)
    fn = model.featNames; parts = cell(numel(Ts),1);
    for b = 1:numel(Ts)
        T = Ts{b};
        X = nan(height(T), numel(fn));
        for j = 1:numel(fn), X(:,j) = T.(char(fn(j))); end
        rowok = T.IsValidCycle & all(~isnan(X),2);
        Xz = (X(rowok,:) - model.mu_) ./ model.std_;
        [ph, score] = predict(model.mdl, Xz);
        conf = max(score, [], 2);

        tb = table();
        tb.BatchName = repmat(batchNames(b), sum(rowok), 1);
        tb.PhasePred = ph;
        tb.PostConfidence = conf;
        tb.Transitional = conf < model.confThreshold;
        tb.(opts.xVar) = T.(opts.xVar)(rowok);
        tb.(opts.yVar) = T.(opts.yVar)(rowok);
        tb.(opts.sizeVar) = T.(opts.sizeVar)(rowok);
        if ismember("DropletID", string(T.Properties.VariableNames))
            tb.DropletID = string(T.DropletID(rowok));
        end
        if ismember("CycleInDroplet", string(T.Properties.VariableNames))
            tb.CycleInDroplet = T.CycleInDroplet(rowok);
        end
        parts{b} = tb;
    end
    combined = vertcat(parts{:});
end

function fig = plotSupervisedGrid(combined, batchNames, opts)
    phaseColors = [0.20 0.55 0.85; 0.90 0.60 0.10; 0.80 0.25 0.30];
    nB = numel(batchNames);
    szScaled = rescaleMarker(combined.(opts.sizeVar));

    fig = figure("Name","Supervised phase classification (N/C vs period)","Color","w");
    tl = tiledlayout(fig,"flow","TileSpacing","compact","Padding","compact");
    for b = 1:nB
        ax = nexttile(tl); hold(ax,"on");
        m = combined.BatchName == batchNames(b);
        for p = 1:3
            mp = m & combined.PhasePred==p & ~combined.Transitional;
            scatter(ax, combined.(opts.xVar)(mp), combined.(opts.yVar)(mp), ...
                szScaled(mp), phaseColors(p,:), "filled", "MarkerFaceAlpha",0.6, "MarkerEdgeColor","none");
        end
        mt = m & combined.Transitional;   % low-confidence cycles
        scatter(ax, combined.(opts.xVar)(mt), combined.(opts.yVar)(mt), ...
            szScaled(mt), [0.5 0.5 0.5], "o", "MarkerEdgeColor",[0.4 0.4 0.4], "LineWidth",0.5);
        title(ax, batchNames(b), "Interpreter","none");
        xlabel(ax, opts.xVar, "Interpreter","none"); ylabel(ax, opts.yVar, "Interpreter","none");
        grid(ax,"on"); box(ax,"on"); xscale(ax,"log");
    end
    lh = gobjects(4,1);
    for p = 1:3, lh(p) = scatter(nan,nan,36,phaseColors(p,:),"filled"); end
    lh(4) = scatter(nan,nan,36,[0.5 0.5 0.5],"o","MarkerEdgeColor",[0.4 0.4 0.4]);
    legend(lh, ["Phase 1","Phase 2","Phase 3","Transitional"], "Orientation","horizontal","Location","southoutside");
    title(tl, sprintf("Supervised phase (marker size \\propto %s)", opts.sizeVar), "Interpreter","tex");
end

function s = rescaleMarker(v)
    lo = prctile(v,5); hi = prctile(v,95);
    if ~(hi>lo), s = repmat(36,size(v)); return; end
    s = 12 + 60*min(max((v-lo)/(hi-lo),0),1); s(isnan(s)) = 12;
end
