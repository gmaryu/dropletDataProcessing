function out = estimateReplicationExhaustion(phaseTbl, Ts, dataSets, batchNames, opts)
%ESTIMATEREPLICATIONEXHAUSTION  Embryo-cycle at which maternal resources run out,
% estimated per droplet from the OBSERVED DNA/cytoplasm ratio at arrest (Phase 3).
%
% This is the reverse of visualization.predReplicationLimit. predReplicationLimit
% asks the FORWARD question: given a droplet's size and sperm count, and an embryo
% reference (diameter D, MBT at cycle N), how many replication rounds k can the
% droplet's share of maternal resources sustain? This function asks the INVERSE,
% data-driven question: given how many rounds a droplet ACTUALLY completed before it
% arrested, at what embryo cycle number K would an embryo of diameter D exhaust the
% same maternal resource pool?
%
% THE MODEL (identical resource-scaling law as predReplicationLimit, inverted)
%   New DNA synthesised by m sperm over k rounds  ~  m*(2^k - 1).
%   Maternal resource in a droplet of diameter d  ~  d_rate*(d/D)^3 * (embryo pool),
%   where the embryo pool supports (2^N - 1) rounds from a single fertilisation.
%   predReplicationLimit forward:  k = log2(1 + (2/m)*d_rate*(d/D)^3*(2^N - 1)).
%   Solving the SAME relation for the embryo cycle number instead of k gives
%       K = log2(1 + (m/(2*d_rate))*(D/d)^3*(2^kObs - 1)),
%   using the droplet's OWN diameter d and sperm count m, the embryo reference
%   diameter D, and the observed number of rounds kObs. (Self-consistency check: if
%   a droplet arrests exactly where the forward model with N predicts, K == N.)
%
% OBSERVED ROUNDS FROM DNA/CYTO RATIO
%   DNA accumulates cycle-by-cycle and plateaus once the droplet arrests (Phase 3).
%   The fold accumulation from the first cycle (t=0) to the arrested plateau is the
%   effective number of successful replication rounds:
%       kObs = log2( DNACR_p3 / DNACR_t0 ).
%   DNACR is the DNA/cytoplasm ratio (dataSet.cycle.DNACR_DNA, the same column
%   predReplicationLimit reads for its t=0 anchor DNACR1 = DNACR_DNA(1)).
%
% INTERPRETING K
%   K near the canonical MBT cycle  -> the droplet's arrest matches an embryo that
%     depletes maternal resources at the normal midblastula transition.
%   K < canonical  -> resources would be exhausted EARLIER than in a wild-type
%     embryo (this droplet arrested "prematurely" relative to the D/N reference).
%   K > canonical  -> the droplet sustained more rounds than the reference embryo.
%   Because the size (d) and sperm (m) dependence is divided out, the SPREAD of K
%   across droplets of very different sizes is the biologically meaningful readout:
%   a tight distribution means a size-invariant maternal-resource set-point.
%
% INPUTS  (same shapes as visualization.plotDNAReplicationRelations)
%   phaseTbl   : per-cycle phase table with DropletID, CycleInDroplet, a phase
%                column (default PhasePred) and (for >1 batch) BatchName.
%   Ts         : extractShapeFeatures table, or cell array (one per batch). Maps
%                DropletID/CycleInDroplet -> Position(POS_ID)/Droplet(TRACK_ID)/CYCLE_ID.
%   dataSets   : dataSet struct, or cell array (one per batch). Needs .cycle with
%                POS_ID/TRACK_ID/CYCLE_ID and the DNACR column, and .info with
%                POS_ID/TRACK_ID/ORIGINAL_MED_DIAMETER/SPERM_COUNT.
%   batchNames : string array of batch labels (optional for a single batch).
%   opts (name-value)
%     .phaseCol        phase column. default "PhasePred"
%     .arrestPhase     phase index that marks arrest. default 3
%     .embryoDiameter  reference embryo diameter D (um). default 1300
%     .dilutionRate    d_rate, same assumed dilution as predReplicationLimit. default 0.7
%     .dnacrCol        DNA/cyto ratio column in dataSet.cycle. default "DNACR_DNA"
%     .p3Representative how to summarise DNACR over the droplet's P3 (arrested)
%                       cycles -> the plateau DNA/cyto level. The plateau is the
%                       HIGH-water mark of DNA once replication stops, so a high
%                       percentile is the natural estimator; a single P3 cycle makes
%                       every option collapse to that cycle's value.
%                       "p95"(default) | "p90" | "max" | "median" | "first"
%     .minSperm        minimum sperm count to keep a droplet. default 1
%     .refCycle        embryo MBT cycle N for the FORWARD reference. default 12
%
% OUTPUT struct
%   .droplets  : one row per Phase-3 droplet with BatchName, DropletID, POS_ID,
%                TRACK_ID, Diameter, SpermCount, DNACR_t0, DNACR_p3, DNACR_max,
%                nP3Cycles, kObs, Kpred, kForward (predReplicationLimit forward k
%                at N=refCycle, for reference).
%   .stats     : summary (n, medians/IQR of kObs and Kpred, Spearman of Kpred vs
%                diameter and vs sperm count -> tests residual size dependence).
%   .params    : the resolved options (D, d_rate, N, ...).

arguments
    phaseTbl table
    Ts
    dataSets
    batchNames string = "batch1"
    opts.phaseCol (1,1) string = "PhasePred"
    opts.arrestPhase (1,1) double = 3
    opts.embryoDiameter (1,1) double = 1300
    opts.dilutionRate (1,1) double = 0.7
    opts.dnacrCol (1,1) string = "DNACR_DNA"
    opts.p3Representative (1,1) string {mustBeMember(opts.p3Representative,["median","first","max","p90","p95"])} = "p95"
    opts.minSperm (1,1) double = 1
    opts.refCycle (1,1) double = 12
end

if ~iscell(Ts),       Ts = {Ts};            end
if ~iscell(dataSets), dataSets = {dataSets}; end
nB = numel(Ts);
assert(numel(dataSets) == nB, "Ts and dataSets must have the same length.");
if numel(batchNames) < nB, batchNames = "batch" + string(1:nB); end

% ---- resolve the phase column ----
vn = string(phaseTbl.Properties.VariableNames);
phaseCol = opts.phaseCol;
if ~ismember(phaseCol, vn)
    alt = ["PhasePred","PhaseGMM","Phase"];
    hit = alt(ismember(alt, vn));
    assert(~isempty(hit), "phaseTbl has none of the phase columns: %s", strjoin([phaseCol alt], ", "));
    phaseCol = hit(1);
end

% ---- build one per-cycle table across batches (DNACR + phase + geometry) ----
rows = cell(nB,1);
for b = 1:nB
    rows{b} = batchCycleTable(Ts{b}, dataSets{b}, string(batchNames(b)), opts.dnacrCol);
end
G = vertcat(rows{:});   % BatchName DropletID CYCLE_ID POS_ID TRACK_ID DNACR Diameter SpermCount

% ---- attach phase to each cycle ----
P = phaseTbl;
P.DropletID      = string(P.DropletID);
P.CycleInDroplet = double(P.CycleInDroplet);
P.Phase          = double(P.(char(phaseCol)));
keys = ["DropletID","CycleInDroplet"];
if ismember("BatchName", vn) && numel(unique(G.BatchName)) > 1
    P.BatchName = string(P.BatchName);
    keys = ["BatchName", keys];
end
J = outerjoin(G, P(:, [keys "Phase"]), "Keys", keys, "MergeKeys", true, "Type", "left");
% cycles with no phase call (invalid/unclassified) keep DNACR but Phase = NaN.
if ~ismember("Phase", string(J.Properties.VariableNames)), J.Phase = nan(height(J),1); end

% ---- per-droplet estimation ------------------------------------------------
J.DropKey = J.BatchName + "|" + J.DropletID;
uKeys = unique(J.DropKey, "stable");

D      = opts.embryoDiameter;
d_rate = opts.dilutionRate;
N      = opts.refCycle;

C = cell(numel(uKeys), 1);
for i = 1:numel(uKeys)
    d = J(J.DropKey == uKeys(i), :);
    d = sortrows(d, "CYCLE_ID");

    dia = firstFinite(d.Diameter);
    m   = firstFinite(d.SpermCount);
    if ~isfinite(dia) || dia <= 0 || ~isfinite(m) || m < opts.minSperm
        continue                          % need geometry + at least minSperm sperm
    end

    % t=0 anchor: DNACR of the first (earliest) cycle, as in predReplicationLimit.
    t0Rows = d(isfinite(d.DNACR), :);
    if isempty(t0Rows), continue; end
    DNACR_t0  = t0Rows.DNACR(1);
    DNACR_max = max(d.DNACR, [], "omitnan");

    % arrested (Phase-3) cycles of this droplet.
    p3 = d(d.Phase == opts.arrestPhase & isfinite(d.DNACR), :);
    nP3 = height(p3);
    if nP3 == 0, continue; end            % only droplets that reach arrest
    switch opts.p3Representative
        case "first",  DNACR_p3 = p3.DNACR(1);
        case "max",    DNACR_p3 = max(p3.DNACR, [], "omitnan");
        case "p90",    DNACR_p3 = prctile(p3.DNACR, 90);
        case "p95",    DNACR_p3 = prctile(p3.DNACR, 95);
        case "median", DNACR_p3 = median(p3.DNACR, "omitnan");
        otherwise,     DNACR_p3 = prctile(p3.DNACR, 95);
    end

    if ~(isfinite(DNACR_t0) && DNACR_t0 > 0 && isfinite(DNACR_p3) && DNACR_p3 > 0)
        continue
    end

    kObs = log2(DNACR_p3 / DNACR_t0);                       % effective rounds
    Kpred = invertReplicationLimit(kObs, dia, m, D, d_rate); % embryo exhaustion cycle
    kFwd  = log2(1 + (2/m)*d_rate*(dia/D).^3*((2.^N)-1));   % forward reference k

    C{i} = table(d.BatchName(1), d.DropletID(1), d.POS_ID(1), d.TRACK_ID(1), ...
        dia, m, DNACR_t0, DNACR_p3, DNACR_max, nP3, kObs, Kpred, kFwd, ...
        'VariableNames', {'BatchName','DropletID','POS_ID','TRACK_ID', ...
        'Diameter','SpermCount','DNACR_t0','DNACR_p3','DNACR_max','nP3Cycles', ...
        'kObs','Kpred','kForward'});
end
droplets = vertcat(C{:});
if isempty(droplets)
    droplets = table('Size',[0 13], ...
        'VariableTypes', ["string","string","double","double","double","double", ...
                          "double","double","double","double","double","double","double"], ...
        'VariableNames', {'BatchName','DropletID','POS_ID','TRACK_ID','Diameter', ...
        'SpermCount','DNACR_t0','DNACR_p3','DNACR_max','nP3Cycles','kObs','Kpred','kForward'});
end

% ---- summary stats ----------------------------------------------------------
stats = struct();
stats.nDroplets = height(droplets);
validK = droplets(isfinite(droplets.Kpred), :);
stats.nValidK = height(validK);
if stats.nValidK > 0
    stats.kObsMedian  = median(validK.kObs, "omitnan");
    stats.kObsIQR     = prctile(validK.kObs, [25 75]);
    stats.KpredMedian = median(validK.Kpred, "omitnan");
    stats.KpredIQR    = prctile(validK.Kpred, [25 75]);
    stats.KpredMAD    = mad(validK.Kpred, 1);
else
    [stats.kObsMedian, stats.KpredMedian, stats.KpredMAD] = deal(NaN);
    stats.kObsIQR = [NaN NaN]; stats.KpredIQR = [NaN NaN];
end
% residual size / sperm dependence of K (ideal set-point => rho ~ 0)
if stats.nValidK >= 3
    [stats.rhoKvsDia, stats.pKvsDia]     = corr(validK.Kpred, validK.Diameter,   "Type","Spearman","Rows","complete");
    [stats.rhoKvsSperm, stats.pKvsSperm] = corr(validK.Kpred, validK.SpermCount, "Type","Spearman","Rows","complete");
else
    [stats.rhoKvsDia, stats.pKvsDia, stats.rhoKvsSperm, stats.pKvsSperm] = deal(NaN);
end

% Validation of the FORWARD model: observed rounds (kObs) should track the
% predReplicationLimit prediction (kForward), and kObs should DECREASE with sperm
% count (a shared resource split among more nuclei). These reproduce the earlier
% predicted-vs-observed and rounds-vs-sperm analyses on this data.
okOP = isfinite(droplets.kObs) & isfinite(droplets.kForward);
if nnz(okOP) >= 3
    [stats.corrObsPred,    stats.pObsPred]    = corr(droplets.kForward(okOP), droplets.kObs(okOP), "Type","Pearson");
    [stats.rhoObsVsSperm,  stats.pObsVsSperm] = corr(droplets.kObs(okOP), droplets.SpermCount(okOP), "Type","Spearman");
    % median residual observed-minus-predicted (0 = model on-target)
    stats.kObsMinusFwdMedian = median(droplets.kObs(okOP) - droplets.kForward(okOP), "omitnan");
else
    [stats.corrObsPred, stats.pObsPred, stats.rhoObsVsSperm, stats.pObsVsSperm, stats.kObsMinusFwdMedian] = deal(NaN);
end
% per-sperm-count kObs summary (median/IQR/n) for the boxplot + 1-vs-2 sperm delta
sc = droplets.SpermCount(okOP); ko = droplets.kObs(okOP);
uSC = unique(sc(isfinite(sc)));
spTbl = table('Size',[numel(uSC) 5], 'VariableTypes', ["double","double","double","double","double"], ...
    'VariableNames', {'SpermCount','n','kObsMedian','kObsQ25','kObsQ75'});
for i = 1:numel(uSC)
    v = ko(sc == uSC(i));
    spTbl.SpermCount(i) = uSC(i);
    spTbl.n(i) = numel(v);
    spTbl.kObsMedian(i) = median(v, "omitnan");
    q = prctile(v, [25 75]); spTbl.kObsQ25(i) = q(1); spTbl.kObsQ75(i) = q(2);
end
stats.spermTable = spTbl;
% 1-sperm vs 2-sperm median difference (the ~1-cycle offset reported earlier)
if all(ismember([1 2], uSC))
    stats.sperm1minus2 = spTbl.kObsMedian(spTbl.SpermCount==1) - spTbl.kObsMedian(spTbl.SpermCount==2);
else
    stats.sperm1minus2 = NaN;
end

out = struct();
out.droplets = droplets;
out.stats    = stats;
out.params   = struct("embryoDiameter", D, "dilutionRate", d_rate, "refCycle", N, ...
                      "arrestPhase", opts.arrestPhase, "phaseCol", phaseCol, ...
                      "dnacrCol", opts.dnacrCol, "p3Representative", opts.p3Representative, ...
                      "minSperm", opts.minSperm);

% ---- report -----------------------------------------------------------------
fprintf("estimateReplicationExhaustion: %d arrested droplets (%d with valid K) | D=%g um, d_rate=%.2f, N_ref=%g\n", ...
    stats.nDroplets, stats.nValidK, D, d_rate, N);
if stats.nValidK > 0
    fprintf("   kObs  median=%.2f IQR=[%.2f %.2f] rounds\n", stats.kObsMedian, stats.kObsIQR(1), stats.kObsIQR(2));
    fprintf("   Kpred median=%.2f IQR=[%.2f %.2f] cycles (embryo exhaustion at D=%g um)\n", ...
        stats.KpredMedian, stats.KpredIQR(1), stats.KpredIQR(2), D);
    fprintf("   Kpred vs diameter Spearman rho=%.2f p=%.2g | vs sperm rho=%.2f p=%.2g (ideal set-point: ~0)\n", ...
        stats.rhoKvsDia, stats.pKvsDia, stats.rhoKvsSperm, stats.pKvsSperm);
    fprintf("   [validation] observed vs predicted rounds: Pearson r=%.2f p=%.2g | median(kObs-kForward)=%.2f\n", ...
        stats.corrObsPred, stats.pObsPred, stats.kObsMinusFwdMedian);
    fprintf("   [validation] kObs vs sperm Spearman rho=%.2f p=%.2g | median(1sperm)-median(2sperm)=%.2f rounds\n", ...
        stats.rhoObsVsSperm, stats.pObsVsSperm, stats.sperm1minus2);
end
end

% =====================================================================
function G = batchCycleTable(T, dataSet, batchName, dnacrCol)
% Per-cycle DNACR (from dataSet.cycle) + droplet geometry (from dataSet.info),
% keyed on the extractShapeFeatures identity columns so it joins to the phase table.
    tvn = string(T.Properties.VariableNames);
    need = ["Position","Droplet","CycleInDroplet","DropletID"];
    miss = need(~ismember(need, tvn));
    assert(isempty(miss), "%s: Ts table missing column(s): %s", batchName, strjoin(miss, ", "));
    assert(isfield(dataSet,"cycle") && istable(dataSet.cycle), "%s: dataSet.cycle missing.", batchName);
    assert(isfield(dataSet,"info")  && istable(dataSet.info),  "%s: dataSet.info missing.", batchName);

    c = dataSet.cycle;
    cvn = string(c.Properties.VariableNames);
    assert(ismember(dnacrCol, cvn), ...
        "%s: dataSet.cycle has no '%s' (run calcCycleAdditionalFeatures).", batchName, dnacrCol);

    % DNACR per (POS_ID,TRACK_ID,CYCLE_ID) mapped onto the Ts rows.
    cKey = string(c.POS_ID) + "_" + string(c.TRACK_ID) + "_" + string(c.CYCLE_ID);
    tKey = string(T.Position) + "_" + string(T.Droplet) + "_" + string(T.CycleInDroplet);
    [tf, loc] = ismember(tKey, cKey);
    n = height(T);
    dnacr = nan(n,1);
    dnacr(tf) = c.(char(dnacrCol))(loc(tf));

    % Droplet geometry per (POS_ID,TRACK_ID) from info.
    info = dataSet.info;
    ivn = string(info.Properties.VariableNames);
    assert(all(ismember(["ORIGINAL_MED_DIAMETER","SPERM_COUNT"], ivn)), ...
        "%s: dataSet.info needs ORIGINAL_MED_DIAMETER and SPERM_COUNT.", batchName);
    iKey = string(info.POS_ID) + "_" + string(info.TRACK_ID);
    dKey = string(T.Position) + "_" + string(T.Droplet);
    [df, dloc] = ismember(dKey, iKey);
    dia = nan(n,1); sperm = nan(n,1);
    dia(df)   = info.ORIGINAL_MED_DIAMETER(dloc(df));
    sperm(df) = info.SPERM_COUNT(dloc(df));

    G = table();
    G.BatchName      = repmat(batchName, n, 1);
    G.DropletID      = string(T.DropletID);
    G.CycleInDroplet = double(T.CycleInDroplet);
    G.CYCLE_ID       = double(T.CycleInDroplet);
    G.POS_ID         = double(T.Position);
    G.TRACK_ID       = double(T.Droplet);
    G.DNACR          = dnacr;
    G.Diameter       = dia;
    G.SpermCount     = sperm;
end

% =====================================================================
function K = invertReplicationLimit(kObs, d, m, D, d_rate)
% Inverse of predReplicationLimit: embryo cycle number K at which a D-diameter
% embryo would exhaust the maternal-resource pool this droplet actually consumed.
%   2^kObs - 1 = (2/m)*d_rate*(d/D)^3 * (2^K - 1)   =>
%   K = log2( 1 + (m/(2*d_rate))*(D/d)^3*(2^kObs - 1) ).
    arg = 1 + (m/(2*d_rate)) * (D/d).^3 * ((2.^kObs) - 1);
    if arg > 0
        K = log2(arg);
    else
        K = NaN;      % droplet lost DNA (kObs << 0): not physically invertible
    end
end

% =====================================================================
function v = firstFinite(x)
    x = x(isfinite(x));
    if isempty(x), v = NaN; else, v = x(1); end
end
