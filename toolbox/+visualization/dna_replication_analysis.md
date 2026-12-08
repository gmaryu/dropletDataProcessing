# DNA replication vs Cdk1 phase / nuclear geometry — analysis suite

Post-hoc (Stage-B) tools that ask how the **amount of DNA replicated in a cell
cycle** relates to the **Cdk1 activation phase** (P1/P2/P3) and to the two
interphase geometry read-outs, **nuclear volume** and **N/C volume ratio**.

These are *diagnostic* analyses layered on top of the phase classifier. The phase
labels come from the Cdk1-waveform-only classifier and are **never** fed back —
exactly like `plotPhaseGrowthContingency`. Nothing here retrains or relabels.

All three functions live in `+visualization` and share the same inputs and the
same join logic (`plotDNAReplicationThreshold` and `...Setpoint` call
`plotDNAReplicationRelations` internally, so the cycle-matching is defined once).

| Function | Question it answers | Main output |
|---|---|---|
| `plotDNAReplicationRelations` | How does replication co-vary with phase, N/C ratio and nuclear size? | 4-panel figure + per-phase trend stats |
| `plotDNAReplicationThreshold` | Does replication switch ON/OFF at a consistent nuclear volume / N/C ratio? | logistic 50% switch value + AUC (+ bootstrap CI) per edge/predictor |
| `plotDNAReplicationSetpoint` | Is the ON switch a **batch-invariant** volume set-point? | per-batch + pooled thresholds, set-point figure, auto-flagged N.D. batches |

---

## 1. Inputs (common to all three)

| Arg | What it is | Typical source |
|---|---|---|
| `phaseTbl` | per-cycle table with `DropletID`, `CycleInDroplet`, a phase column, and (multi-batch) `BatchName` | `out.pred` (one condition) or `out_Summary.sup.combined` (many batches) |
| `Ts` | `extractShapeFeatures` table(s) — supply `Position/Droplet` + geometry columns | `out.T`, or the `Ts` cell array |
| `dataSets` | `dataSet` struct(s); each needs `.cycle` with the DNA fold-change columns | `B.dataSet`, or `cellfun(@(r) r.dataSet, raw, "uni",0)` |
| `batchNames` | string label(s), aligned with `Ts`/`dataSets` | `batchName`, or the `batchNames` array |

`Ts` / `dataSets` may be passed as a single table/struct (one batch) or as cell
arrays (many batches). `Relations` accepts either; `Threshold` and `Setpoint`
expect cell arrays for the multi-batch case.

### Data requirement — DNA fold change

The DNA metric is read straight from `dataSet.cycle`, produced by
`visualization.calcCycleAdditionalFeatures`:

* `DNA_FC_CYCLE`   — current/previous cycle **Q90** DNA (1 = no net replication,
  2 = one full round). This is the default (`dnaMetric = "foldChange"`).
* `DNA_RATE_CYCLE` — replication rate per minute (`dnaMetric = "rate"`).

A batch whose `dataSet.cycle` lacks these columns will error — run
`calcCycleAdditionalFeatures` on that batch first. (Example: batch `20240821`
initially shipped without them.)

The Q90 "cross-cycle high-water mark" definition is the same one
`plotPhaseGrowthContingency` uses, chosen for robustness to mid-cycle intensity
peaks from imaging / chromosome packing.

---

## 2. `plotDNAReplicationRelations`

```matlab
out = visualization.plotDNAReplicationRelations(phaseTbl, Ts, dataSets, batchNames, ...
        phaseCol="PhasePred", dnaMetric="foldChange", phasesToShow=[1 2 3], ...
        plot=true, saveDir="");
```

Four panels: (1) DNA fold change by phase (box + jitter, Kruskal–Wallis p),
(2) DNA vs N/C ratio with **per-phase** trend lines, (3) DNA vs nuclear volume
(log x) with per-phase trend lines, (4) the N/C-vs-volume geometry landscape
coloured by DNA.

`out.stats.withinPhase` is the key table — per-phase Spearman ρ and OLS slope of
DNA against N/C ratio and against `log10(nuclear volume)`. **The pooled sign can
reverse per phase** (Simpson's paradox), so always read the per-phase rows, not
just the pooled ρ.

---

## 3. `plotDNAReplicationThreshold`

```matlab
out = visualization.plotDNAReplicationThreshold(phaseTbl, Ts, dataSets, batchNames, ...
        conditionName="ctrl", fcThreshold=1.3, onPhases=1, offPhases=[2 3], ...
        nBoot=500, cycleTable=[], plot=true, saveDir="");
```

DNA-vs-geometry is inverted-U shaped, so there are **two edges**:

* **ON edge**  (`onPhases`, default P1): response = replicating, `DNA >= fcThreshold`.
* **OFF edge** (`offPhases`, default P2+P3): response = arrested, `DNA < fcThreshold`.

For each edge × predictor (`nucVol` as `log10`, `ncRatio`) a logistic regression
gives the **50% switch value** (natural units) and an **AUC** (how cleanly that
one value separates the two states). `nBoot` adds percentile CIs. A sharp,
high-AUC, tight-CI edge is a real threshold; a flat, AUC≈0.5, exploding-CI edge
is not.

`out.thresholds` — one row per (Edge, Predictor), tagged with `Condition`. To
**compare conditions** (e.g. control vs inhibitor), call once per condition and
`vertcat` the tables. Pass `cycleTable=<prev>.cycleTable` to skip re-joining.

---

## 4. `plotDNAReplicationSetpoint`

```matlab
S  = out_Summary.sup.combined;                 % combined predictions
ds = cellfun(@(r) r.dataSet, raw, "uni", 0);   % dataSet per batch
out = visualization.plotDNAReplicationSetpoint(S, Ts, ds, batchNames, ...
        predictor="nucVol", onPhases=1, fcThreshold=1.3, nBoot=300, ...
        embryoBand=[8000 30000], embryoLabel="embryo st.1-8", saveDir="...");
```

Fits the ON switch **per batch and pooled**, then shows whether the per-batch
switch volumes cluster despite very different nuclear-size ranges between batches
— the test for an absolute set-point.

* Left panel: each batch's ON-phase nuclear-size distribution vs the pooled
  set-point band; identifiable batches get a red threshold ± CI.
* Right panel: forest of identifiable thresholds + pooled, with the optional
  in-vivo reference band.

**Auto-flagging.** A batch whose entire size range lies above the set-point
cannot locate the threshold (no cells straddle it → AUC≈0.5, CI explodes). That
is the *expected signature of an absolute set-point*, not a failure, so such
batches are flagged `Identifiable = false` and drawn as "thr N.D." rather than
dropped. Controlled by `minAUC` (default 0.65) and `maxCIratio` (default 50).

`out.perBatch` carries, per batch: `Threshold/ThreshLo/ThreshHi`, `AUC`,
`FracBelowSetpoint`, `FracReplicating`, `Identifiable`. `out.setpoint` is the
pooled ON threshold.

---

## 5. How to read the results

* **Phase.** DNA fold change is highest in **P2** and lowest in **P3**
  (near "no replication"); P1 is intermediate — a non-monotonic, phase-structured
  pattern, not a simple gradient.
* **Sign reversal.** Within P1 the DNA–geometry trend is **positive** (bigger
  nucleus → more replication); within P2 it flips **negative** (bigger nucleus →
  replication stalling); P3 is weak. Pooling hides this — use `withinPhase`.
* **Volume vs N/C.** N/C ratio and nuclear volume are strongly collinear
  (ρ ≈ 0.7–0.95). Controlling for phase, **absolute nuclear volume** is the
  better unique predictor (partial correlation), but cross-batch the two are not
  separable. Do not over-claim one over the other from the cross-batch view.
* **ON is a threshold, OFF is not.** Replication turning **ON** happens at a
  fairly consistent nuclear volume (AUC ≈ 0.76–0.86). **Arrest (OFF)** has no
  sharp fixed threshold (AUC ≈ 0.55–0.62, CI diverges) — it is graded and driven
  by phase/state, not a single critical size.

### Findings so far (this project)

* 5 control batches, nuclear-size medians spanning ~12×: pooled ON set-point
  **≈ 6.9k µm³ [5.7–8.4k]** (AUC 0.78). The four identifiable batches cluster at
  ~4–11k µm³ and, crucially, the threshold does **not** track batch size
  (smallest-nuclei batch has the highest threshold) → **near-absolute set-point**.
* The one batch whose nuclei sit entirely above the set-point (`20240821`) is
  correctly N.D. and ~69% uniformly replicating — a positive control for the
  set-point picture.
* Chk1 inhibition raises the ON volume threshold ~1.8–2×, robust to the
  `fcThreshold` choice (same 1.3 in both), alongside a drop in the P2 fraction.
* The set-point (~7k µm³) coincides with the embryo stage-8 nuclear size (~8k),
  suggesting the in-vitro replication-competence threshold and the in-vivo
  MBT-associated nuclear shrinkage sit on the same size–competence curve, traversed
  in opposite directions.

### Caveats

* Single-day comparisons: firm perturbation claims want multiple day-matched pairs.
* Absolute µm³ comparability in vitro vs in vivo (segmentation/scale) is assumed.
* `20250806` (smallest nuclei) gives the widest, least stable fits.

---

## 6. Where it is wired in

`scripts/<date>/make_phase_panel.m` runs `plotDNAReplicationRelations` and
`plotDNAReplicationThreshold` right after the phase panel, reusing `out.pred`,
`out.T` and `B.dataSet` (no reload), saving to `scripts/<date>/dna_relation/`.
For the cross-batch set-point, run `plotDNAReplicationSetpoint` over the batch
cell arrays used by the phase classifier (`Ts`, `raw`/`dataSets`, `batchNames`,
`out_Summary.sup.combined`).
