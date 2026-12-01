#!/usr/bin/env python3
"""Arctic LTER moss biomass extraction (section 77). READ-ONLY on the inputs, writes only into a NEW output directory (refuses to overwrite).
NOT TO BE RUN until the CSVs exist: with no matching file it prints what is missing and exits 2 without writing anything.

Usage:  python3 lter_extract_s77.py [--in DIR ...] [--out NEWDIR] [--discover-only] [--cfrac 0.45]
Default inputs: /workspace/uploads and /workspace/uploads/lter (searched recursively for *.csv). Chat attachments: copy them into one of those dirs first.

Recognised files (original EDI names, case-insensitive substring of the file name): see PACKAGES below (package id and revision are the citation).
Step 1 (always): discovery.txt lists, per file, the columns found and the unique values of Site, Treatment, Growth Form, Species, Tissue, Biomass Category/Type and Date, and the moss rows' count.
         NOTHING is assumed about live vs dead moss: the Tissue and Biomass Category breakdown of the moss rows is written out so the live/dead split is decided from the data.
Step 2 (unless --discover-only): control plots only (Treatment contains "control", or is "c"/"ctl"/"con"; if no such value exists the file is skipped and said so),
         moss rows (Growth Form or Species matching moss|bryophyte|sphagnum|hylocomium|aulacomnium|tomenthypnum|dicranum|polytrichum|drepanocladus|pleurozium|ptilidium|sphagn|racomitrium|scorpidium|campylium|hypnum|brachythecium|moss; lichens are separate and reported separately),
         per-quadrat g m-2 (columns B?Q? ending 'gm2' if present, else the plain B?Q? columns, flagged "assumed g m-2" unless the header says quad), summed over moss rows within (Site, Date, Treatment) per quadrat,
         then mean, SE (sd/sqrt(n)) and n over quadrats. gC = g DM x %C when a %C column exists (mean of the file's moss rows), else x --cfrac (default 0.45), flagged.
Outputs (in OUT): discovery.txt, moss_by_site_date.csv, moss_by_site_date_tissue.csv, lichen_by_site_date.csv, rows_used_<file>.csv, README_run.txt (md5 of every input, package id.revision, filters, warnings).
"""
import argparse, hashlib, re, sys, time
from pathlib import Path
import numpy as np, pandas as pd

PACKAGES = {  # substring of the file name -> (package.revision, description)
    "1982gsasbm": ("knb-lter-arc.1400.9", "wet sedge, Atigun, 1982"),
    "2001gswsbm": ("knb-lter-arc.1394.9", "wet sedge experimental sites, 2001"),
    "2000gsttbm": ("knb-lter-arc.1390.14", "MAT81, 2000"),
    "1982_2015gs81tusbm": ("knb-lter-arc.10004.8", "MAT81 1982-2015"),
    "2002gsttbm": ("knb-lter-arc.1398.14", "MAT 2002"),
    "2006lgmatbmcn": ("knb-lter-arc.10026.5", "MAT 2006 incl %C %N"),
    "1994gswsbmnp": ("knb-lter-arc.1381.7", "wet sedge 1994 (flagged anomalously low by Shaver 2014)"),
    "1988gssabm": ("knb-lter-arc.1376.8", "Sag toposequence 1988"),
    "1995gsttbm": ("knb-lter-arc.1383.11", "MAT81 1995"),
    "1982gsttbm": ("knb-lter-arc.1403.8", "tussock 1982"),
    "1997lg3sbm": ("knb-lter-arc.1404.9", "1997 tussock/watertrack/snowbed"),
}
MOSS = re.compile(r"moss|bryophyt|sphagn|hylocom|aulacomn|tomenthyp|dicranum|polytrich|drepanoclad|pleuroz|ptilid|racomitr|scorpid|campyl|hypnum|brachyth|calliergon|rhytidium", re.I)
LICH = re.compile(r"lichen|cladon|cetraria|peltigera|thamnolia|flavocetraria|alectoria|stereocaulon", re.I)

def col(df, *pats):
    for p in pats:
        for c in df.columns:
            if re.fullmatch(p, str(c).strip(), re.I): return c
    return None

def main():
    ap = argparse.ArgumentParser(); ap.add_argument("--in", dest="ind", action="append"); ap.add_argument("--out"); ap.add_argument("--discover-only", action="store_true"); ap.add_argument("--cfrac", type=float, default=0.45)
    a = ap.parse_args(); dirs = [Path(d) for d in (a.ind or ["/workspace/uploads", "/workspace/uploads/lter"])]
    files = sorted({f for d in dirs if d.exists() for f in d.rglob("*.csv") if any(k.lower() in f.name.lower() for k in PACKAGES)})
    if not files:
        print("NO INPUT FILES FOUND (looked in %s for *.csv whose name contains one of: %s). Nothing written. See LTER_download_instructions_s76.md." % (", ".join(map(str, dirs)), ", ".join(PACKAGES)), file=sys.stderr); sys.exit(2)
    out = Path(a.out or f"/workspace/hg/nloss/lter77/extract_{time.strftime('%Y%m%d_%H%M%S')}")
    if out.exists(): sys.exit(f"refusing to overwrite {out}")
    out.mkdir(parents=True); disc = []; warn = []; meta = []; agg = []; aggt = []; lich = []
    for f in files:
        key = next(k for k in PACKAGES if k.lower() in f.name.lower()); pkg, desc = PACKAGES[key]
        raw = f.read_bytes(); meta.append(f"{f}  md5={hashlib.md5(raw).hexdigest()}  {pkg} ({desc})")
        try: df = pd.read_csv(f, encoding="latin-1", low_memory=False, comment=None)
        except Exception as e: warn.append(f"{f.name}: cannot parse ({e})"); continue
        df.columns = [str(c).strip() for c in df.columns]
        cS, cT, cG, cSp, cTi = col(df, "Site"), col(df, "Treatment"), col(df, "Growth Form"), col(df, "Species"), col(df, "Tissue")
        cB = col(df, "Biomass Cat\\w*", "Biomass Type", "Biomass Category"); cD = col(df, "Date")
        qg = [c for c in df.columns if re.fullmatch(r"B\d+Q\d+gm2", c, re.I)]; qp = [c for c in df.columns if re.fullmatch(r"B\d+Q\d+", c, re.I)]
        pc = [c for c in df.columns if re.fullmatch(r"B\d+\s*%C", c, re.I)] + [c for c in df.columns if re.fullmatch(r"%C|Percent C", c, re.I)]
        disc.append(f"=== {f.name}  [{pkg}: {desc}]  rows {len(df)}\nCOLUMNS: {list(df.columns)}")
        for nm, c in (("Site", cS), ("Treatment", cT), ("Growth Form", cG), ("Tissue", cTi), ("Biomass category", cB)):
            disc.append(f"  {nm} [{c}]: {sorted(map(str, df[c].dropna().unique()))[:60] if c else 'COLUMN NOT FOUND'}")
        if cD: disc.append(f"  Date [{cD}]: {sorted(map(str, df[cD].dropna().unique()))[:40]}")
        if cSp: disc.append(f"  Species [{cSp}]: {sorted(map(str, df[cSp].dropna().unique()))[:120]}")
        isM = pd.Series(False, index=df.index); isL = isM.copy()
        for c in (cG, cSp):
            if c: isM |= df[c].astype(str).str.contains(MOSS); isL |= df[c].astype(str).str.contains(LICH)
        isL &= ~isM; disc.append(f"  moss rows {int(isM.sum())}, lichen rows {int(isL.sum())}; quadrat cols gm2 {len(qg)}, plain {len(qp)}, %C cols {pc}")
        if a.discover_only: continue
        q = qg if qg else qp
        if not q or cT is None or cD is None or cS is None: warn.append(f"{f.name}: needs Site, Date, Treatment and B?Q? columns; skipped"); continue
        if not qg and not any("quad" in c.lower() for c in df.columns): warn.append(f"{f.name}: plain B?Q? columns taken as g m-2 (no 'gm2' columns; check the EML unit)")
        ctrl = df[cT].astype(str).str.strip().str.lower().isin(["c", "ctl", "con", "ctrl"]) | df[cT].astype(str).str.lower().str.contains("control")
        if not ctrl.any(): warn.append(f"{f.name}: no control Treatment value; skipped (values: {sorted(map(str, df[cT].dropna().unique()))[:20]})"); continue
        for lab, mask, sink in (("moss", isM, agg), ("lichen", isL, lich)):
            d = df[mask & ctrl].copy()
            if d.empty: continue
            d[q] = d[q].apply(pd.to_numeric, errors="coerce"); d.to_csv(out / f"rows_used_{lab}_{f.stem}.csv", index=False)
            pcv = np.nanmean(d[pc].apply(pd.to_numeric, errors="coerce").values) if pc else np.nan
            fC = pcv / 100 if np.isfinite(pcv) else a.cfrac; flag = "from file %C" if np.isfinite(pcv) else f"assumed cfrac {a.cfrac}"
            for (s, dt, tr), g in d.groupby([cS, cD, cT]):
                tot = g[q].sum(axis=0, min_count=1).dropna(); n = len(tot)
                if n == 0: continue
                m = float(tot.mean()); se = float(tot.std(ddof=1) / np.sqrt(n)) if n > 1 else np.nan
                sink.append(dict(file=f.name, package=pkg, site=s, date=dt, treatment=tr, group=lab, n_quadrats=n, g_DM_m2=m, SE=se, gC_m2=m * fC, C_source=flag, n_moss_rows=len(g)))
                if lab == "moss":
                    for (ti, bc), gg in g.groupby([g[cTi] if cTi else "NA", g[cB] if cB else "NA"]):
                        t2 = gg[q].sum(axis=0, min_count=1).dropna()
                        if len(t2): aggt.append(dict(file=f.name, package=pkg, site=s, date=dt, tissue=ti, biomass_category=bc, n_quadrats=len(t2), g_DM_m2=float(t2.mean()), SE=float(t2.std(ddof=1) / np.sqrt(len(t2))) if len(t2) > 1 else np.nan))
    (out / "discovery.txt").write_text("\n".join(disc) + "\n")
    if agg: pd.DataFrame(agg).to_csv(out / "moss_by_site_date.csv", index=False)
    if aggt: pd.DataFrame(aggt).to_csv(out / "moss_by_site_date_tissue.csv", index=False)
    if lich: pd.DataFrame(lich).to_csv(out / "lichen_by_site_date.csv", index=False)
    (out / "README_run.txt").write_text("inputs:\n" + "\n".join(meta) + "\n\nwarnings:\n" + "\n".join(warn) + "\n\nSE = sd/sqrt(n) over quadrats of the per-quadrat sum over moss rows; control plots only; live vs dead is NOT assumed (see moss_by_site_date_tissue.csv).\n")
    print("done ->", out); print("\n".join(warn))
main()
