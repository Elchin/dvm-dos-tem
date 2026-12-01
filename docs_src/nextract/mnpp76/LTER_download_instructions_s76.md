# Arctic LTER moss and plant biomass: what is reachable without a login, and how to fetch the rest (section 76, LTERDATA)

## Outcome of the access retry (Dec 1 2026, no account, no credentials, nothing worked around)
| route | result |
|---|---|
| PASTA `https://pasta.lternet.edu/package/eml/knb-lter-arc/<id>/newest` and `/package/data/eml/...` | HTTP 403 from the box, the VM and WebFetch, for every package including the controls |
| `https://portal.edirepository.org/nis/mapbrowse?packageid=...` and `dataviewer` | returns the EDI login page, no data |
| legacy `metacat.lternet.edu/das/dataAccessServlet`, `ecosystems.mbl.edu` | HTTP 500; `arc-lter.ecosystems.mbl.edu` fails TLS |
| `gmn.lternet.edu` member node object URLs | Apache 403 |
| **DataONE coordinating-node solr/object endpoints** | **work for EML metadata only** (13 current EML files saved in `ref/lter76/`: titles, methods, entity names, column names); no data tables |

So no moss biomass numbers were extracted from the LTER packages. The 1994 wet sedge numbers I quoted in section 75 (Shaver et al. 1998; moss 0-12 g m-2 at Toolik, 140 at Sag) are still unverified in the original, and Shaver 2014 (Toolik chapter) calls the 1994 wet sedge harvest "anomalously low production and biomass", so do not use them as targets.

## What Elchin can do (the portal download takes about 5 minutes; the portal accepts a free ORCID or Google login, or the files can come from the LTER data catalog page)
For each package open `https://portal.edirepository.org/nis/mapbrowse?packageid=knb-lter-arc.<id>.<rev>`, scroll to "Data Entities", click the CSV name, then "Download". Equivalent direct data link (needs the same login or an allowed browser): `https://portal.edirepository.org/nis/dataviewer?packageid=knb-lter-arc.<id>.<rev>&entityid=<entityid>` (entity ids are the hashes at the end of the PASTA URLs below). Drop the CSVs in `/workspace/uploads/lter/` (or attach them in chat), keeping the original file names.

Priority order (the first two are the wet-sedge moss that matters for the CMT06 wet sedge target; the next four give the moist acidic tussock (MAT) moss; the last is optional):
| # | package.revision | file to download | what it is | entity id (hash in the PASTA URL) |
|---|---|---|---|---|
| 1 | knb-lter-arc.1400.9 | `1982gsasbm.csv` | wet sedge, Atigun, 1982 harvest | 82fbb65771e0fa738f8cda14e5b70df8 |
| 2 | knb-lter-arc.1394.9 | `2001gswsbm_n.csv` | wet sedge experimental sites, 2001 (biomass, N, C) | 5f8e902b766f3d05f71fa0d1dae3b7e6 |
| 3 | knb-lter-arc.1390.14 | `2000gsttbm.csv` (skip the roots file) | MAT81, 2000 harvest | 45eeecf7fead2a8e36dd993f645180a4 |
| 4 | knb-lter-arc.10004.8 | `1982_2015gs81tusbm.csv` | MAT81 1982-2015, all harvests (the best moss time series) | a93e86f3704defd7141a61f938f78552 |
| 5 | knb-lter-arc.1398.14 | `2002gsttbm_ver14.csv` | MAT 2002 | f2f8753c7c18612a194dd973c1b6d660 |
| 6 | knb-lter-arc.10026.5 | `2006lgmatbmcn.csv` | MAT 2006 incl. %C and %N | 05e3452a818947311b4d4d092a3c6b7a |
| 7 | knb-lter-arc.1381.7 | `1994gswsbmnp.csv` | wet sedge 1994 (only to check the "anomalously low" year; this one is served through the legacy metacat URL and may not be downloadable at all) | n/a |
| opt | knb-lter-arc.1376.8 (Sag toposequence 1988, wet sedge site), 1383.11 (MAT81 1995), 1403.8 (tussock 1982) | the csv named in the EML | extra years / sites | see `ref/lter76/eml_summary.txt` |

(Entity ids are copied from the PASTA URLs in `ref/lter76/eml_summary.txt`; the Download button on the mapbrowse page does not need them.)

## Columns I will use
`Date`, `Site`, `Treatment` (control only), `Growth Form` (rows equal to moss, mosses, bryophyte, or lichen; I will list the unique values first), `Species`, `Tissue` (keep green or new; list the codes and check the methods for a live versus dead split), `Biomass Category` / `Biomass Type` (New Above vs Old Above), the per-quadrat columns `BxQy` (or `BxQygm2` when present) and `Average` / `Average g/m2`, `Std. Err.`, `Count`, and `%C` columns where present (to turn g DM into gC; otherwise cfrac 0.45).
Output: per site and year, live moss g DM m-2 and gC m-2 (mean, SE, n), with the package id and revision as the citation, for Toolik/Imnavait wet sedge and MAT.

## Metadata facts read from the open DataONE EML (usable now)
- MAT81 (10004.8) has harvests 1982-2015, 8 quadrats in each of 4 blocks (B1Q1..B4Q8), per-quadrat g m-2, plus %C and %N summaries.
- The `Biomass Category` split is "New Above" (includes new leaves, new stems and "new above (for forbs and mosses)") vs "Old Above" vs "Below"; so the moss rows may already be live (new) vs old; the data are needed to see whether brown moss is listed separately.
