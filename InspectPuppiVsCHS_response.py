#!/usr/bin/env python3
"""
Corrected CHS jet response vs jet pT and pileup, using PUPPI (data + MC) and gen jets (MC) as references.

Follow-up to InspectPuppiVsCHS_plots.py: that script compares *uncorrected* RECO CHS and PUPPI jets
(inclusive mean ratio ~0.9). Here both jet collections get the same JEC as in the ntupler
(L1FastJet + L2Relative + L3Absolute, + L2L3Residual in data), applied on the fly in FWLite from text
files dumped out of the local JEC DBs with scripts/dumpJECtxt_cfg.py. Runs directly on AOD / RECOSIM;
no ntupler changes needed.

Two steps:
  1) fill: EDM files -> per-jet arrays (.npz)
     python3 InspectPuppiVsCHS_response.py fill run/InputData_Run2023C-EXOLLPJetHCAL-PromptReco-v1.txt \
         --jecTag Summer23Prompt23_RunCv123_V3_DATA --isData --maxEv 30000 --out resp_2023C_data
     python3 InspectPuppiVsCHS_response.py fill run/InputSignal_Run3_ggH_HToSSTobbbb_MH-125_MS-50_CTau3000_13p6TeV.txt \
         --jecTag Summer23BPixPrompt23_V3_MC --maxEv 30000 --out resp_2023BPix_sigMC
  2) plot: one or more .npz -> plots + summary CSV. Use --pair data.npz:mc.npz for data/MC double ratios.
     python3 InspectPuppiVsCHS_response.py plot resp_2023D_data.npz resp_2023BPix_sigMC.npz \
         --pair resp_2023D_data.npz:resp_2023BPix_sigMC.npz --outdir PuppiVsCHS_response
     (default: 2 figures answering the review -- CHSoverPUPPI_vsPt / _vsNPV; add --all for diagnostics)

Remote /store/... files are opened via --redirector (default root://cms-xrd-global.cern.ch/); needs a valid proxy.
"""

import os
import sys
import csv
import argparse
import numpy as np

# ----------------------------------------------------------------------------------------------
# Binning / selection (shared by fill and plot)
# ----------------------------------------------------------------------------------------------
PT_EDGES   = np.array([20, 30, 40, 50, 60, 80, 120, 300])
ETA_REGIONS = [(0.0, 1.3, "|#eta|<1.3"), (1.3, 2.5, "1.3<|#eta|<2.5")]
GEN_ETA_MAX = 1.26        # |eta| range of the main reco/gen response figure (HB)
GEN_PU_PTMIN = 40.0       # corrected-pT cut for the reco/gen response vs N_PU panel
NPV_EDGES  = np.array([0, 20, 30, 40, 50, 60, 80])
RHO_EDGES  = np.array([0, 15, 20, 25, 30, 35, 50])
NPU_EDGES  = np.array([0, 30, 40, 50, 60, 70, 100])
PT_SLICES  = [(40, np.inf), (60, np.inf), (40, 60)]  # jets passing the analysis 40 / 60 GeV cuts (+ the 40-60 band)
THRESHOLDS = [40, 60]
DR_MATCH   = 0.2
JET_ETA_MAX = 2.5
JET_PT_MIN  = 15.0     # corrected CHS pT
REF_PT_MIN  = 10.0     # corrected PUPPI / gen pT for the reference collection

# colors (categorical slots of the default palette; data in black by HEP convention)
C_DATA, C_MC, C_RAW, C_ALT = "#000000", "#2a78d6", "#eb6834", "#1baf7a"


def pt_label(lo, hi):
    return f"p$_T$>{lo:g} GeV" if not np.isfinite(hi) else f"{lo:g}<p$_T$<{hi:g} GeV"


def eta_label(lo, hi):
    return f"|η|<{hi}" if lo == 0 else f"{lo}<|η|<{hi}"


# ----------------------------------------------------------------------------------------------
# FILL
# ----------------------------------------------------------------------------------------------
def make_corrector(ROOT, jec_dir, tag, jet_type, levels):
    vpar = ROOT.std.vector('JetCorrectorParameters')()
    for lvl in levels:
        path = os.path.join(jec_dir, f"{tag}_{lvl}_{jet_type}.txt")
        if not os.path.exists(path):
            sys.exit(f"Missing JEC text file {path} -- run scripts/dumpJECtxt_cfg.py jecTag={tag} jetType={jet_type}")
        vpar.push_back(ROOT.JetCorrectorParameters(path))
    return ROOT.FactorizedJetCorrector(vpar), vpar   # keep vpar alive


def corr_factor(corr, jet, rho, raw_pt):
    corr.setJetEta(jet.eta())
    corr.setJetPhi(jet.phi())   # needed: 2023 BPix L2Relative is phi-dependent
    corr.setJetPt(raw_pt)       # AOD ak4PFJets* are uncorrected; for MiniAOD pass the "Uncorrected" pT
    corr.setJetA(jet.jetArea())
    corr.setRho(rho)
    return corr.getCorrection()


def pass_tight_id(j, mini=False):
    """Run 3 AK4 CHS tight ID, |eta| < 2.6 (JetMET recommendation; the ntupler's jet_PassIDTight is a placeholder).
    MiniAOD pat::Jets may have dropped daughters, so count constituents from the stored multiplicities."""
    ncon = j.chargedMultiplicity() + j.neutralMultiplicity() if mini else j.nConstituents()
    return (j.neutralHadronEnergyFraction() < 0.99 and j.neutralEmEnergyFraction() < 0.90
            and ncon > 1 and j.chargedHadronEnergyFraction() > 0.01
            and j.chargedMultiplicity() > 0)


def dphi(a, b):
    d = abs(a - b)
    return 2 * np.pi - d if d > np.pi else d


def best_match(etas, phis, ref_eta, ref_phi):
    """Index of closest reference to each jet (or -1) and the dR^2."""
    idx = np.full(len(etas), -1)
    d2 = np.full(len(etas), 99.)
    if len(ref_eta) == 0:
        return idx, d2
    for i, (e, p) in enumerate(zip(etas, phis)):
        dp = np.abs(ref_phi - p)
        dp = np.where(dp > np.pi, 2 * np.pi - dp, dp)
        dd = (ref_eta - e) ** 2 + dp ** 2
        k = int(np.argmin(dd))
        idx[i], d2[i] = k, dd[k]
    return idx, d2


def mutual_match(a_eta, a_phi, b_eta, b_phi, dr):
    """For each a: index of b if a<->b are mutual closest matches within dr, else -1."""
    ab, d2 = best_match(a_eta, a_phi, b_eta, b_phi)
    ba, _ = best_match(b_eta, b_phi, a_eta, a_phi)
    out = np.full(len(a_eta), -1)
    for i, k in enumerate(ab):
        if k >= 0 and d2[i] < dr * dr and ba[k] == i:
            out[i] = k
    return out


def run_fill(args):
    sys.stdout.reconfigure(line_buffering=True)   # progress shows up live in nohup/condor logs
    if not os.environ.get("CMSSW_BASE"):
        sys.exit("CMSSW environment not set: run `eval $(scramv1 runtime -sh)` (cmsenv) in CMSSW_13_2_0/src first.")
    import ROOT
    ROOT.gROOT.SetBatch(True)
    from DataFormats.FWLite import Events, Handle     # loads + enables FWLite
    if ROOT.gSystem.Load("libCondFormatsJetMETObjects") < 0:
        sys.exit("Could not load libCondFormatsJetMETObjects (is the CMSSW environment set?)")

    with open(args.filelist) as f:
        files = [l.strip() for l in f if l.strip() and not l.startswith("#")]
    if args.nFiles > 0:
        files = files[:args.nFiles]
    files = [args.redirector + x if x.startswith("/store/") else x for x in files]
    if not files:
        sys.exit("File list empty or invalid.")

    levels = ["L1FastJet", "L2Relative", "L3Absolute"] + (["L2L3Residual"] if args.isData else [])
    corr_chs, _k1 = make_corrector(ROOT, args.jecDir, args.jecTag, "AK4PFchs", levels)
    corr_pup, _k2 = make_corrector(ROOT, args.jecDir, args.jecTag, "AK4PFPuppi", levels)
    print(f"Loaded {len(files)} files; JEC {args.jecTag} levels {levels}; up to {args.maxEv} events.")

    # Open files one at a time: FWLite's Events(list) opens *every* file up front to count entries,
    # which takes hours for ~10k remote files and dies on the first unreadable one.
    stat = {"opened": 0, "skipped": 0}

    def iter_events():
        for fn in files:
            try:
                evs = Events([fn])
                stat["opened"] += 1
                for i, ev in enumerate(evs):
                    if args.maxEvPerFile > 0 and i >= args.maxEvPerFile:
                        break          # spread --maxEv over many files/runs
                    yield ev
            except Exception as exc:
                stat["skipped"] += 1
                print(f"  skipping {fn}: {str(exc).strip().splitlines()[-1][:150]}")

    events = iter_events()
    mini = args.miniAOD
    jtype = "std::vector<pat::Jet>" if mini else "std::vector<reco::PFJet>"
    lab = ({"chs": "slimmedJets", "pup": "slimmedJetsPuppi", "pv": "offlineSlimmedPrimaryVertices",
            "gen": "slimmedGenJets", "pu": "slimmedAddPileupInfo"} if mini else
           {"chs": "ak4PFJetsCHS", "pup": "ak4PFJetsPuppi", "pv": "offlinePrimaryVertices",
            "gen": "ak4GenJets", "pu": "addPileupInfo"})
    raw_pt = (lambda j: j.pt() * j.jecFactor("Uncorrected")) if mini else (lambda j: j.pt())
    h_chs, h_pup = Handle(jtype), Handle(jtype)
    h_rho, h_pv = Handle("double"), Handle("std::vector<reco::Vertex>")
    h_gen, h_pu = Handle("std::vector<reco::GenJet>"), Handle("std::vector<PileupSummaryInfo>")

    cols = {k: [] for k in ["chs_raw", "chs_pt", "chs_eta", "pup_raw", "pup_pt", "gen_pt",
                            "npv", "rho", "npu", "run"]}
    def save_npz(n_events, complete):
        """Write (or overwrite) the output; called after every file so a killed job keeps what it read."""
        out = {k: np.asarray(v, dtype=np.float32) for k, v in cols.items()}
        tmp = args.out + ".tmp.npz"
        np.savez_compressed(tmp, isData=args.isData, jecTag=args.jecTag, nEvents=n_events, complete=complete,
                            label=args.label or os.path.basename(args.out), **out)
        os.replace(tmp, args.out + ".npz")
        return out

    n_ev = 0
    files_seen = 0
    for iev, ev in enumerate(events):
        if args.maxEv > 0 and iev >= args.maxEv:
            break
        if stat["opened"] != files_seen:            # a new file started: checkpoint what we have so far
            if n_ev > 0:
                save_npz(n_ev, False)
                print(f"  file {files_seen} done: {n_ev} events, {len(cols['chs_pt'])} CHS jets so far (checkpoint saved)")
            files_seen = stat["opened"]
        n_ev += 1
        if iev % 2000 == 0:
            print(f"  event {iev}  (files tried {stat['opened']}, failed {stat['skipped']})")
        ev.getByLabel(lab["chs"], h_chs)
        ev.getByLabel(lab["pup"], h_pup)
        ev.getByLabel("fixedGridRhoFastjetAll", h_rho)
        ev.getByLabel(lab["pv"], h_pv)
        if not (h_chs.isValid() and h_pup.isValid() and h_rho.isValid() and h_pv.isValid()):
            continue
        rho = float(h_rho.product()[0])
        npv = sum(1 for v in h_pv.product() if not v.isFake() and v.ndof() > 4 and abs(v.z()) < 24 and v.position().rho() < 2)
        npu = -1.
        gen_eta = gen_phi = gen_pt = np.array([])
        if not args.isData:
            ev.getByLabel(lab["pu"], h_pu)
            if h_pu.isValid():
                for p in h_pu.product():
                    if p.getBunchCrossing() == 0:
                        npu = p.getTrueNumInteractions()
            ev.getByLabel(lab["gen"], h_gen)
            if h_gen.isValid():
                g = [j for j in h_gen.product() if j.pt() > REF_PT_MIN]
                gen_eta = np.array([j.eta() for j in g]); gen_phi = np.array([j.phi() for j in g])
                gen_pt = np.array([j.pt() for j in g])

        # corrected CHS jets passing selection
        chs = []
        for j in h_chs.product():
            if abs(j.eta()) > JET_ETA_MAX or not pass_tight_id(j, mini):
                continue
            r = raw_pt(j)
            c = corr_factor(corr_chs, j, rho, r)
            if r * c > JET_PT_MIN:
                chs.append((r, r * c, j.eta(), j.phi()))
        if not chs:
            continue
        pup = []
        for j in h_pup.product():
            if abs(j.eta()) > JET_ETA_MAX + 0.4:
                continue
            r = raw_pt(j)
            c = corr_factor(corr_pup, j, rho, r)
            if r * c > REF_PT_MIN:
                pup.append((r, r * c, j.eta(), j.phi()))

        c_eta = np.array([x[2] for x in chs]); c_phi = np.array([x[3] for x in chs])
        p_eta = np.array([x[2] for x in pup]); p_phi = np.array([x[3] for x in pup])
        m_pup = mutual_match(c_eta, c_phi, p_eta, p_phi, DR_MATCH)
        m_gen = mutual_match(c_eta, c_phi, gen_eta, gen_phi, DR_MATCH) if len(gen_pt) else np.full(len(chs), -1)

        for i, (raw, pt, eta, _phi) in enumerate(chs):
            cols["chs_raw"].append(raw); cols["chs_pt"].append(pt); cols["chs_eta"].append(eta)
            k = m_pup[i]
            cols["pup_raw"].append(pup[k][0] if k >= 0 else -1.)
            cols["pup_pt"].append(pup[k][1] if k >= 0 else -1.)
            g = m_gen[i]
            cols["gen_pt"].append(gen_pt[g] if g >= 0 else -1.)
            cols["npv"].append(npv); cols["rho"].append(rho); cols["npu"].append(npu)
            cols["run"].append(ev.eventAuxiliary().run())

    out = save_npz(n_ev, True)
    n_pm = int((out["pup_pt"] > 0).sum())
    print(f"Processed {n_ev} events from {stat['opened']} files tried ({stat['skipped']} failed), {len(out['chs_pt'])} CHS jets, {n_pm} PUPPI-matched -> {args.out}.npz")
    if n_pm:
        r = out["pup_raw"][out["pup_raw"] > 0] / out["chs_raw"][out["pup_raw"] > 0]
        print(f"  cross-check vs old plot: mean raw PUPPI/CHS (all matched, pT>{JET_PT_MIN}) = {r.mean():.3f}")
    if len(out["npv"]):
        q = np.percentile(out["npv"], [5, 50, 95])
        print(f"  distinct runs: {len(np.unique(out['run']))};  N_PV 5/50/95% (per jet) = {q[0]:.0f}/{q[1]:.0f}/{q[2]:.0f}")


# ----------------------------------------------------------------------------------------------
# PLOT
# ----------------------------------------------------------------------------------------------
def core_mean(x, nsig=1.5, nit=5):
    """Mean of the Gaussian core, iteratively truncated at +-nsig sigma (sigma seeded from MAD)."""
    if len(x) < 10:
        return np.nan
    m = np.median(x)
    s = 1.4826 * np.median(np.abs(x - m))
    for _ in range(nit):
        sel = x[np.abs(x - m) < nsig * s]
        if len(sel) < 10:
            break
        m, s = sel.mean(), sel.std()
    return m


def estimate(x, how, nboot=50, rng=np.random.default_rng(1)):
    """(value, stat error) with bootstrap errors."""
    f = np.median if how == "median" else core_mean
    if len(x) < 20:
        return np.nan, np.nan
    v = f(x)
    boots = [f(rng.choice(x, len(x))) for _ in range(nboot)]
    return v, np.nanstd(boots)


def binned(var, resp, edges, how):
    vals, errs, ns = [], [], []
    for lo, hi in zip(edges[:-1], edges[1:]):
        sel = (var >= lo) & (var < hi)
        v, e = estimate(resp[sel], how)
        vals.append(v); errs.append(e); ns.append(int(sel.sum()))
    return np.array(vals), np.array(errs), np.array(ns)


class Sample:
    def __init__(self, path):
        d = np.load(path, allow_pickle=True)
        self.path = path
        self.label = str(d["label"]); self.isData = bool(d["isData"]); self.jecTag = str(d["jecTag"])
        self.legend = self.label          # display text; overridden with plot --legend file=text
        for k in ["chs_raw", "chs_pt", "chs_eta", "pup_raw", "pup_pt", "gen_pt", "npv", "rho", "npu"]:
            setattr(self, k, d[k])
        self.aeta = np.abs(self.chs_eta)
        if "complete" in d.files and not bool(d["complete"]):
            print(f"WARNING: {path} is a partial checkpoint ({int(d['nEvents'])} events) -- the fill job did not finish")

    def sel(self, ref, eta_lo, eta_hi):
        m = (self.aeta >= eta_lo) & (self.aeta < eta_hi)
        if ref == "puppi":
            m &= self.pup_pt > 0
        elif ref == "gen":
            m &= self.gen_pt > 0
        return m

    def resp(self, kind):
        return {"corr":       self.chs_pt / np.where(self.pup_pt > 0, self.pup_pt, 1),
                "raw":        self.chs_raw / np.where(self.pup_raw > 0, self.pup_raw, 1),
                "chs_gen":    self.chs_pt / np.where(self.gen_pt > 0, self.gen_pt, 1),
                "puppi_gen":  self.pup_pt / np.where(self.gen_pt > 0, self.gen_pt, 1)}[kind]


def bin_centers(edges):
    return 0.5 * (edges[1:] + edges[:-1]), 0.5 * (edges[1:] - edges[:-1])


def style_ax(ax, xlabel, ylabel, ylim=(0.85, 1.15)):
    ax.set_xlabel(xlabel); ax.set_ylabel(ylabel)
    ax.axhline(1.0, color="#888888", lw=1, ls="--", zorder=0)
    for y in (0.98, 1.02):
        ax.axhline(y, color="#cccccc", lw=0.8, ls=":", zorder=0)
    ax.set_ylim(*ylim)
    ax.grid(True, ls=":", lw=0.5, color="#dddddd")


ANALYSIS_PT_MIN = 40.0    # analysis uses jets with corrected pT > 40 GeV only


def mark_analysis_cut(ax, text=True):
    """Red line at the analysis jet threshold; jets to the left are not used in the analysis."""
    ax.axvline(ANALYSIS_PT_MIN, color="#d62728", lw=1.6, zorder=3)
    if text:
        ax.text(ANALYSIS_PT_MIN * 1.03, 0.04, f"analysis jets: p$_T$ > {ANALYSIS_PT_MIN:g} GeV",
                transform=ax.get_xaxis_transform(), color="#d62728", fontsize=8, ha="left", va="bottom")


def log_pt_axis(ax):
    ax.set_xscale("log"); ax.set_xlim(PT_EDGES[0], PT_EDGES[-1])
    ticks = [20, 30, 40, 60, 100, 200, 300]
    ax.set_xticks(ticks); ax.set_xticklabels([str(t) for t in ticks]); ax.minorticks_off()


def draw(ax, x, xerr, y, yerr, color, label, marker="o", fill=True):
    ok = np.isfinite(y)
    ax.errorbar(x[ok], y[ok], xerr=xerr[ok], yerr=yerr[ok], fmt=marker, ms=5, lw=1.5, color=color,
                mfc=color if fill else "white", label=label, capsize=0)


def run_plot(args):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import TwoSlopeNorm

    os.makedirs(args.outdir, exist_ok=True)
    samples = [Sample(p) for p in args.npz]
    for item in args.legend:
        path, _, text = item.partition("=")
        for s in samples:
            if s.path == path:
                s.legend = text
    byPath = {s.path: s for s in samples}
    how = args.estimator
    ylab_est = "median" if how == "median" else "core mean"
    color_of = lambda s: C_DATA if s.isData else C_MC
    xc, xw = bin_centers(PT_EDGES)

    def save(fig, name):
        fig.tight_layout()
        for ext in ("png", "pdf"):
            fig.savefig(os.path.join(args.outdir, f"{name}.{ext}"))
        plt.close(fig)

    # ================= main figures: what the reviewer asked for =================
    # Corrected CHS/PUPPI vs pT and vs N_PV around the 40/60 GeV thresholds; data and MC overlaid,
    # with a data/MC panel when a --pair is given. Central eta only unless --all.
    eta_regions = ETA_REGIONS if args.all else ETA_REGIONS[:1]
    pt_slices = PT_SLICES if args.all else PT_SLICES[:2]          # pT>40 (40 GeV cut), pT>60 (60 GeV cut)
    groups = [[byPath[x] for x in pr.split(":")] for pr in args.pair] or [[s] for s in samples]

    for grp in groups:
        ratio = len(grp) == 2
        tag = f"{grp[0].label}_over_{grp[1].label}" if ratio else grp[0].label
        pc, pw = bin_centers(NPV_EDGES)
        for kind, cols, xlab in [("Pt", eta_regions, "CHS jet p$_T$ [GeV]"), ("NPV", pt_slices, "N$_{PV}$")]:
            nc = len(cols)
            fig, axs = plt.subplots(2 if ratio else 1, nc, figsize=(5.5 * nc, 6.5 if ratio else 4.3), sharex="col",
                                    squeeze=False, gridspec_kw={"height_ratios": [2, 1]} if ratio else None)
            for c, col in enumerate(cols):
                ys = []
                for s in grp:
                    if kind == "Pt":
                        m = s.sel("puppi", col[0], col[1])
                        y, e, _ = binned(s.chs_pt[m], s.resp("corr")[m], PT_EDGES, how); x, xe = xc, xw
                        title = eta_label(col[0], col[1])
                    else:
                        m = s.sel("puppi", 0, 1.3) & (s.chs_pt >= col[0]) & (s.chs_pt < col[1])
                        y, e, _ = binned(s.npv[m], s.resp("corr")[m], NPV_EDGES, how); x, xe = pc, pw
                        title = f"{eta_label(0, 1.3)},  {pt_label(col[0], col[1])}"
                    draw(axs[0, c], x, xe, y, e, color_of(s), s.legend); ys.append((y, e))
                yall = np.concatenate([y for y, _ in ys])
                yr = (min(0.9, np.nanmin(yall) - 0.02), max(1.1, np.nanmax(yall) + 0.02)) if np.isfinite(yall).any() else (0.9, 1.1)
                style_ax(axs[0, c], "" if ratio else xlab,
                         f"p$_T$(CHS)/p$_T$(PUPPI), corrected, {ylab_est}" if c == 0 else "", yr)
                axs[0, c].set_title(title, fontsize=10)
                if ratio:
                    (yd, ed), (ym, em) = ys
                    rr = yd / ym; er = rr * np.sqrt((ed / yd) ** 2 + (em / ym) ** 2)
                    draw(axs[1, c], x, xe, rr, er, C_DATA, "data / MC")
                    ok = np.isfinite(rr)
                    rlim = (min(0.96, np.min(rr[ok] - er[ok]) - 0.005), max(1.04, np.max(rr[ok] + er[ok]) + 0.005)) if ok.any() else (0.96, 1.04)
                    style_ax(axs[1, c], xlab, "data / MC" if c == 0 else "", rlim)
                if kind == "Pt":
                    for r, ax in enumerate(axs[:, c]):
                        log_pt_axis(ax)
                        mark_analysis_cut(ax, text=(r == 0))
            axs[0, 0].legend(fontsize=8, frameon=False, loc="upper right")
            save(fig, f"CHSoverPUPPI_vs{kind}_{tag}")

        # ---- N_PV coverage: which pileup range each sample actually probes ----
        fig, ax = plt.subplots(figsize=(5.5, 4.0))
        nb = np.arange(0, 91, 2)
        print(f"\n--- N_PV coverage ({tag}; matched jets, |eta|<1.3, corrected pT>40) ---")
        for s in grp:
            m = s.sel("puppi", 0, 1.3) & (s.chs_pt > 40)
            ax.hist(s.npv[m], bins=nb, density=True, histtype="step", lw=1.8, color=color_of(s), label=s.legend)
            q = np.percentile(s.npv[m], [5, 50, 95]) if m.any() else [np.nan] * 3
            print(f"  {s.label:<28} jets {m.sum():>7}  N_PV 5/50/95% = {q[0]:.0f}/{q[1]:.0f}/{q[2]:.0f}  "
                  f"frac>40 = {(s.npv[m] > 40).mean() if m.any() else np.nan:.3f}")
        ax.set_xlabel("N$_{PV}$"); ax.set_ylabel("jets (normalised)")
        ax.set_title(f"{eta_label(0, 1.3)}, corrected p$_T$>40 GeV", fontsize=10)
        ax.legend(fontsize=8, frameon=False)
        save(fig, f"NPV_distribution_{tag}")

    # ---- absolute response in MC: CHS/gen and PUPPI/gen (|eta| < GEN_ETA_MAX) ----
    # Left: vs corrected reco pT (each jet type binned in its own corrected pT).
    # Right: vs true N_PU for jets with corrected pT > GEN_PU_PTMIN (each type cut on its own corrected pT).
    pc, pw = bin_centers(NPU_EDGES)
    for s in [x for x in samples if not x.isData]:
        m = s.sel("gen", 0, GEN_ETA_MAX)
        if m.sum() < 100:
            print(f"[{s.label}] too few gen-matched jets, skipping gen-response figure"); continue
        fig, axs = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
        ys, rows = [], []
        for kind, ptv, mask, col, lab, mk in [("chs_gen", s.chs_pt, m, C_MC, "CHS / gen", "o"),
                                              ("puppi_gen", s.pup_pt, m & (s.pup_pt > 0), C_RAW, "PUPPI / gen", "s")]:
            y, e, _ = binned(ptv[mask], s.resp(kind)[mask], PT_EDGES, how)
            draw(axs[0], xc, xw, y, e, col, lab, marker=mk); ys.append(y); rows.append((lab, y))
            mm = mask & (ptv > GEN_PU_PTMIN)
            y, e, _ = binned(s.npu[mm], s.resp(kind)[mm], NPU_EDGES, how)
            draw(axs[1], pc, pw, y, e, col, lab, marker=mk); ys.append(y)
        yall = np.concatenate(ys)
        yr = (min(0.85, np.nanmin(yall) - 0.03), max(1.1, np.nanmax(yall) + 0.03))
        style_ax(axs[0], "corrected jet p$_T$ [GeV]", f"p$_T^{{reco}}$/p$_T^{{gen}}$, {ylab_est}", yr)
        log_pt_axis(axs[0])
        mark_analysis_cut(axs[0])
        style_ax(axs[1], "true N$_{PU}$", "", yr)
        axs[0].set_title(f"|$\\eta$|<{GEN_ETA_MAX}", fontsize=10)
        axs[1].set_title(f"|$\\eta$|<{GEN_ETA_MAX},  corrected p$_T$>{GEN_PU_PTMIN:g} GeV", fontsize=10)
        axs[0].legend(fontsize=8, frameon=False, loc="upper left")
        fig.suptitle(f"{s.legend} (JEC applied, matched to gen jets)", fontsize=11)
        save(fig, f"responseGen_{s.label}")
        print(f"\n--- [{s.label}] reco/gen response, |eta|<{GEN_ETA_MAX}, binned in corrected pT ({how}) ---")
        print("            " + "  ".join(f"{int(a)}-{int(b)}".ljust(7) for a, b in zip(PT_EDGES[:-1], PT_EDGES[1:])))
        for lab, y in rows:
            print(f"{lab:<12}" + "  ".join(f"{v:.3f}".ljust(7) for v in y))

    # ================= diagnostics (only with --all) =================
    if args.all:
        # ---- 1. CHS/PUPPI vs pT, corrected vs raw, per eta region (one figure per sample) ----
        for s in samples:
            fig, axs = plt.subplots(1, 2, figsize=(11, 4.2), sharey=True)
            for ax, (lo, hi, _) in zip(axs, ETA_REGIONS):
                m = s.sel("puppi", lo, hi)
                for kind, col, lab, fill in [("corr", color_of(s), "corrected (JEC)", True),
                                             ("raw", C_RAW, "uncorrected (as in old plot)", False)]:
                    ptvar = s.chs_pt if kind == "corr" else s.chs_raw
                    y, e, _ = binned(ptvar[m], s.resp(kind)[m], PT_EDGES, how)
                    draw(ax, xc, xw, y, e, col, lab, fill=fill)
                style_ax(ax, "CHS jet p$_T$ [GeV]", f"p$_T$(CHS)/p$_T$(PUPPI), {ylab_est}", (0.8, 1.3))
                log_pt_axis(ax)
                ax.set_title(f"{s.legend}   {eta_label(lo, hi)}", fontsize=10)
            axs[0].legend(fontsize=8, frameon=False, loc="lower right")
            save(fig, f"respVsPt_{s.label}")

        # ---- 1b. binning-variable check: bin in CHS pT vs PUPPI pT vs average ----
        for s in samples:
            fig, ax = plt.subplots(figsize=(6, 4.2))
            m = s.sel("puppi", 0, 1.3)
            for var, col, lab, mk in [(s.chs_pt, color_of(s), "binned in CHS p$_T$", "o"),
                                      (s.pup_pt, C_RAW, "binned in PUPPI p$_T$", "s"),
                                      (0.5 * (s.chs_pt + s.pup_pt), C_ALT, "binned in average p$_T$", "^")]:
                y, e, _ = binned(var[m], s.resp("corr")[m], PT_EDGES, how)
                draw(ax, xc, xw, y, e, col, lab, marker=mk)
            style_ax(ax, "jet p$_T$ [GeV]", f"p$_T$(CHS)/p$_T$(PUPPI), {ylab_est}", (0.85, 1.15))
            log_pt_axis(ax)
            ax.set_title(f"{s.legend}   |η|<1.3  (binning bias check)", fontsize=10)
            ax.legend(fontsize=8, frameon=False)
            save(fig, f"respVsPt_binningCheck_{s.label}")

        # ---- 2. CHS/PUPPI vs pileup in pT slices around the thresholds ----
        pu_vars = [("npv", NPV_EDGES, "N$_{PV}$"), ("rho", RHO_EDGES, "ρ [GeV]")]
        for s in samples:
            for vname, edges, vlab in pu_vars + ([("npu", NPU_EDGES, "true N$_{PU}$")] if not s.isData else []):
                fig, axs = plt.subplots(len(ETA_REGIONS), len(PT_SLICES), figsize=(13, 7.5), sharex=True, sharey=True)
                pc, pw = bin_centers(edges)
                for r, (lo, hi, _) in enumerate(ETA_REGIONS):
                    for c, (plo, phi_) in enumerate(PT_SLICES):
                        ax = axs[r, c]
                        m = s.sel("puppi", lo, hi) & (s.chs_pt >= plo) & (s.chs_pt < phi_)
                        var = getattr(s, vname)[m]
                        for kind, col, lab, fill in [("corr", color_of(s), "corrected", True), ("raw", C_RAW, "uncorrected", False)]:
                            y, e, _ = binned(var, s.resp(kind)[m], edges, how)
                            draw(ax, pc, pw, y, e, col, lab, fill=fill)
                        style_ax(ax, vlab if r == len(ETA_REGIONS) - 1 else "",
                                 f"CHS/PUPPI, {ylab_est}" if c == 0 else "", (0.8, 1.3))
                        ax.set_title(f"{eta_label(lo, hi)}, {pt_label(plo, phi_)}", fontsize=9)
                axs[0, 0].legend(fontsize=8, frameon=False)
                fig.suptitle(s.legend, fontsize=11)
                save(fig, f"respVs{vname}_{s.label}")

        # ---- 3. 2D map pT x nPV (corrected, central) ----
        for s in samples:
            fig, ax = plt.subplots(figsize=(7, 4.8))
            m = s.sel("puppi", 0, 1.3)
            z = np.full((len(PT_EDGES) - 1, len(NPV_EDGES) - 1), np.nan)
            for i, (a, b) in enumerate(zip(PT_EDGES[:-1], PT_EDGES[1:])):
                for j, (c, d) in enumerate(zip(NPV_EDGES[:-1], NPV_EDGES[1:])):
                    mm = m & (s.chs_pt >= a) & (s.chs_pt < b) & (s.npv >= c) & (s.npv < d)
                    if mm.sum() >= 20:
                        z[i, j] = np.median(s.resp("corr")[mm])
            im = ax.pcolormesh(np.arange(len(NPV_EDGES)), np.arange(len(PT_EDGES)), z, cmap="RdBu_r",
                               norm=TwoSlopeNorm(1.0, 0.9, 1.1), edgecolors="white", linewidth=2)
            for i in range(z.shape[0]):
                for j in range(z.shape[1]):
                    if np.isfinite(z[i, j]):
                        ax.text(j + 0.5, i + 0.5, f"{z[i, j]:.3f}", ha="center", va="center", fontsize=8, color="#111111")
            ax.set_xticks(np.arange(len(NPV_EDGES))); ax.set_xticklabels(NPV_EDGES)
            ax.set_yticks(np.arange(len(PT_EDGES))); ax.set_yticklabels(PT_EDGES)
            ax.set_xlabel("N$_{PV}$"); ax.set_ylabel("CHS jet p$_T$ [GeV]")
            fig.colorbar(im, ax=ax, label="median p$_T$(CHS)/p$_T$(PUPPI), corrected")
            ax.set_title(f"{s.legend}   |η|<1.3", fontsize=10)
            save(fig, f"respMap_pt_npv_{s.label}")

        # ---- 4. MC closure: CHS/gen and PUPPI/gen vs pT and vs nPU ----
        for s in [x for x in samples if not x.isData]:
            if (s.gen_pt > 0).sum() < 100:
                print(f"[{s.label}] too few gen-matched jets, skipping closure plots"); continue
            fig, axs = plt.subplots(len(ETA_REGIONS), 2, figsize=(11, 7.5), sharey=True)
            for r, (lo, hi, _) in enumerate(ETA_REGIONS):
                m = s.sel("gen", lo, hi)
                mp = m & (s.pup_pt > 0)
                for kind, mask, col, lab, mk in [("chs_gen", m, C_MC, "CHS / gen", "o"),
                                                 ("puppi_gen", mp, C_RAW, "PUPPI / gen", "s")]:
                    y, e, _ = binned(s.gen_pt[mask], s.resp(kind)[mask], PT_EDGES, how)
                    draw(axs[r, 0], xc, xw, y, e, col, lab, marker=mk)
                    pc, pw = bin_centers(NPU_EDGES)
                    mm = mask & (s.gen_pt >= 30) & (s.gen_pt < 70)
                    y, e, _ = binned(s.npu[mm], s.resp(kind)[mm], NPU_EDGES, how)
                    draw(axs[r, 1], pc, pw, y, e, col, lab, marker=mk)
                style_ax(axs[r, 0], "gen jet p$_T$ [GeV]", f"response, {ylab_est}", (0.8, 1.2))
                log_pt_axis(axs[r, 0])
                style_ax(axs[r, 1], "true N$_{PU}$", "", (0.8, 1.2))
                axs[r, 0].set_title(f"{eta_label(lo, hi)}", fontsize=9)
                axs[r, 1].set_title(f"{eta_label(lo, hi)}, 30<p$_T^{{gen}}$<70 GeV", fontsize=9)
            axs[0, 0].legend(fontsize=8, frameon=False)
            fig.suptitle(f"{s.legend}  (MC closure, matched to gen jets)", fontsize=11)
            save(fig, f"closureGen_{s.label}")

    # ---- 6. summary table ----
    rows = []
    for s in samples:
        for lo, hi, _ in ETA_REGIONS:
            m = s.sel("puppi", lo, hi)
            for kind in ("corr", "raw"):
                ptvar = s.chs_pt if kind == "corr" else s.chs_raw
                for a, b in zip(PT_EDGES[:-1], PT_EDGES[1:]):
                    mm = m & (ptvar >= a) & (ptvar < b)
                    x = s.resp(kind)[mm]
                    med, emed = estimate(x, "median")
                    cm, ecm = estimate(x, "core")
                    rows.append(dict(sample=s.label, isData=s.isData, jecTag=s.jecTag, eta=eta_label(lo, hi),
                                     ref="PUPPI", correction=kind, pt_lo=a, pt_hi=b, n=int(mm.sum()),
                                     median=round(med, 4), median_err=round(emed, 4),
                                     core_mean=round(cm, 4), core_mean_err=round(ecm, 4),
                                     mean=round(float(x.mean()), 4) if len(x) else np.nan))
            if not s.isData:
                mg = s.sel("gen", lo, hi)
                for a, b in zip(PT_EDGES[:-1], PT_EDGES[1:]):
                    mm = mg & (s.gen_pt >= a) & (s.gen_pt < b)
                    x = s.resp("chs_gen")[mm]
                    med, emed = estimate(x, "median"); cm, ecm = estimate(x, "core")
                    rows.append(dict(sample=s.label, isData=s.isData, jecTag=s.jecTag, eta=eta_label(lo, hi),
                                     ref="gen", correction="corr", pt_lo=a, pt_hi=b, n=int(mm.sum()),
                                     median=round(med, 4), median_err=round(emed, 4),
                                     core_mean=round(cm, 4), core_mean_err=round(ecm, 4),
                                     mean=round(float(x.mean()), 4) if len(x) else np.nan))
    csv_path = os.path.join(args.outdir, "response_summary.csv")
    with open(csv_path, "w", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0].keys())); w.writeheader(); w.writerows(rows)

    print(f"\n--- Response near the thresholds ({ylab_est}; central |η|<1.3) ---")
    print(f"{'sample':28s} {'ref':6s} {'corr':5s} " + " ".join(f"{a}-{b:<6}" for a, b in zip(PT_EDGES[:-1], PT_EDGES[1:]) if a in (30, 40, 50, 60)))
    key = "median" if how == "median" else "core_mean"
    for s in samples:
        for ref, kind in [("PUPPI", "raw"), ("PUPPI", "corr")] + ([("gen", "corr")] if not s.isData else []):
            vals = [r[key] for r in rows if r["sample"] == s.label and r["ref"] == ref and r["correction"] == kind
                    and r["eta"] == eta_label(0, 1.3) and r["pt_lo"] in (30, 40, 50, 60)]
            print(f"{s.label:28s} {ref:6s} {kind:5s} " + " ".join(f"{v:<9.3f}" for v in vals))
    print(f"\nSaved plots and {csv_path}")


# ----------------------------------------------------------------------------------------------
def run_merge(args):
    ds = [np.load(x, allow_pickle=True) for x in args.npz]
    keys = ["chs_raw", "chs_pt", "chs_eta", "pup_raw", "pup_pt", "gen_pt", "npv", "rho", "npu", "run"]
    if len({str(d["jecTag"]) for d in ds}) != 1 or len({bool(d["isData"]) for d in ds}) != 1:
        sys.exit("merge: inputs have different jecTag/isData")
    complete = all(bool(d["complete"]) if "complete" in d.files else True for d in ds)
    n_ev = sum(int(d["nEvents"]) for d in ds)
    out = {k: np.concatenate([d[k] for d in ds]) for k in keys}
    np.savez_compressed(args.out + ".npz", isData=bool(ds[0]["isData"]), jecTag=str(ds[0]["jecTag"]), nEvents=n_ev,
                        complete=complete, label=args.label or os.path.basename(args.out), **out)
    print(f"merged {len(ds)} files: {n_ev} events, {len(out['chs_pt'])} CHS jets, "
          f"{len(np.unique(out['run']))} runs, complete={complete} -> {args.out}.npz")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = ap.add_subparsers(dest="cmd", required=True)
    here = os.path.dirname(os.path.abspath(__file__))

    f = sub.add_parser("fill", help="EDM files -> .npz of matched jets")
    f.add_argument("filelist", help="Text file listing EDM ROOT files (one per line)")
    f.add_argument("--jecTag", required=True, help="e.g. Summer23Prompt23_RunCv123_V3_DATA / Summer23BPixPrompt23_V3_MC")
    f.add_argument("--isData", action="store_true", help="apply L2L3Residual, skip gen/PU info")
    f.add_argument("--jecDir", default=os.path.join(here, "data", "JEC_JER", "txt"))
    f.add_argument("--maxEv", type=int, default=20000)
    f.add_argument("--miniAOD", action="store_true",
                   help="input is MiniAOD: slimmedJets/slimmedJetsPuppi (uncorrected pT re-corrected with --jecTag), "
                        "offlineSlimmedPrimaryVertices, slimmedGenJets, slimmedAddPileupInfo")
    f.add_argument("--maxEvPerFile", type=int, default=-1, help="cap events read per file (spreads --maxEv over many files/runs)")
    f.add_argument("--nFiles", type=int, default=-1, help="use only the first N files of the list")
    f.add_argument("--redirector", default="root://cms-xrd-global.cern.ch/")
    f.add_argument("--label", default="", help="sample label used in plots (default: --out basename)")
    f.add_argument("--out", required=True, help="output prefix (.npz appended)")

    p = sub.add_parser("plot", help=".npz files -> plots + summary CSV")
    p.add_argument("npz", nargs="+")
    p.add_argument("--pair", action="append", default=[], help="data.npz:mc.npz for a data/MC double ratio (repeatable)")
    p.add_argument("--estimator", choices=["median", "core"], default="median")
    p.add_argument("--legend", action="append", default=[], help="file.npz=Legend text (repeatable; display only, file names unchanged)")
    p.add_argument("--outdir", default="PuppiVsCHS_response")
    p.add_argument("--all", action="store_true",
                   help="also make diagnostic plots (raw vs corrected, binning check, rho/nPU, 2D map, gen closure, forward eta)")

    m = sub.add_parser("merge", help="concatenate several fill .npz files (e.g. one per batch job) into one")
    m.add_argument("npz", nargs="+")
    m.add_argument("--out", required=True, help="output prefix (.npz appended)")
    m.add_argument("--label", default="", help="sample label (default: --out basename)")

    args = ap.parse_args()
    if args.cmd == "fill":
        run_fill(args)
    elif args.cmd == "merge":
        run_merge(args)
    else:
        for pr in args.pair:
            for x in pr.split(":"):
                if x not in args.npz:
                    sys.exit(f"--pair file {x} must also be listed as an input npz")
        run_plot(args)


if __name__ == "__main__":
    main()
