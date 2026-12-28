"""
Data access for the single-object deep dive on candidate #2 (LEDA 4572013).

Every remote call is cached under data/deep_dive/, so the notebook re-runs
offline once the cache exists. Delete a cache file (or pass refresh=True) to
re-fetch it. Nothing here interprets the data; that happens in the notebook.

Sources
  - SDSS SkyServer DR17 SQL (galSpecLine / galSpecExtra / galSpecInfo / SpecObj / PhotoObj)
  - SDSS SAS: the spectrum FITS file itself
  - VizieR (Harvard mirror, ASU interface): ALFALFA, AllWISE, GALEX GUVcat_AIS, LoTSS DR2
  - ESA Euclid, ESA Gaia, ESO and NOIRLab Data Lab (DESI) TAP services: coverage probes only
  - Legacy Survey viewer: grz JPEG cutouts
  - SIMBAD TAP (Harvard mirror): titles of the papers SIMBAD associates with the object
  - Crossref: verifies the class-literature references (title + DOI) instead of trusting memory
"""
import html
import io
import os
import re
import time
from pathlib import Path

import pandas as pd
import requests

from query_data import MAX_LINE_FLUX

ROOT = Path(__file__).resolve().parent.parent
CACHE = ROOT / "data" / "deep_dive"

# The target is fixed by the candidate catalogue (data/sdss_anomaly_candidates.csv, rank 2).
TARGET = {
    "name": "LEDA 4572013",
    "alt_names": ["HS 1248+3523", "AGC 227547", "SDSS J125116.57+350648.4"],
    "specObjID": 2237320683103217664,
    "bestObjID": 1237665025444741310,
    "plate": 1987,
    "mjd": 53765,
    "fiberID": 573,
    "run2d": 26,
    "ra": 192.81909,
    "dec": 35.113453,
    "z": 0.03337908,
    "agc": 227547,
}

SKYSERVER_SQL = "https://skyserver.sdss.org/dr17/SkyServerWS/SearchTools/SqlSearch"
VIZIER_ASU = "https://vizier.cfa.harvard.edu/viz-bin/asu-tsv"
SIMBAD_TAP = "https://simbad.harvard.edu/simbad/sim-tap"
HEADERS = {"User-Agent": "bpt-diagram-sdss-deep-dive/0.1"}


def _path(name: str) -> Path:
    CACHE.mkdir(parents=True, exist_ok=True)
    return CACHE / name


def sql(query: str, name: str, refresh: bool = False, timeout: int = 180) -> pd.DataFrame:
    """Run a SkyServer SQL query, cache the CSV, return a DataFrame."""
    p = _path(f"{name}.csv")
    if p.exists() and not refresh:
        return pd.read_csv(p)
    r = requests.get(SKYSERVER_SQL, params={"format": "csv", "cmd": query},
                     headers=HEADERS, timeout=timeout)
    r.raise_for_status()
    text = r.text
    if text.lstrip().lower().startswith(("error", "<")) or "ERROR" in text[:200]:
        raise RuntimeError(f"SkyServer rejected query '{name}': {text[:300]}")
    df = pd.read_csv(io.StringIO(text), comment="#")
    df.to_csv(p, index=False)
    return df


# ---------------------------------------------------------------- the target
def target_tables(refresh: bool = False) -> dict:
    """All SDSS/MPA-JHU tables for the target, one row each."""
    sid = TARGET["specObjID"]
    out = {
        "lines": sql(f"SELECT * FROM galSpecLine WHERE specObjID={sid}", "target_galSpecLine", refresh),
        "extra": sql(f"SELECT * FROM galSpecExtra WHERE specObjID={sid}", "target_galSpecExtra", refresh),
        "info": sql(f"SELECT * FROM galSpecInfo WHERE specObjID={sid}", "target_galSpecInfo", refresh),
        "spec": sql(f"SELECT * FROM SpecObj WHERE specObjID={sid}", "target_SpecObj", refresh),
        "photo": sql(
            "SELECT objID, ra, dec, type, flags, "
            "modelMag_u, modelMag_g, modelMag_r, modelMag_i, modelMag_z, "
            "modelMagErr_u, modelMagErr_g, modelMagErr_r, modelMagErr_i, modelMagErr_z, "
            "cModelMag_r, psfMag_r, petroR50_r, petroR90_r, fracDeV_r, "
            "extinction_u, extinction_g, extinction_r, extinction_i, extinction_z "
            f"FROM PhotoObjAll WHERE objID={TARGET['bestObjID']}", "target_photo", refresh),
    }
    return out


def spectrum_path(refresh: bool = False) -> Path:
    """Download the SDSS 'lite' spectrum FITS (about 170 kB) if it is not cached."""
    t = TARGET
    p = _path(f"spec-{t['plate']}-{t['mjd']}-{t['fiberID']:04d}.fits")
    if p.exists() and not refresh:
        return p
    url = (f"https://data.sdss.org/sas/dr17/sdss/spectro/redux/{t['run2d']}/spectra/lite/"
           f"{t['plate']}/spec-{t['plate']}-{t['mjd']}-{t['fiberID']:04d}.fits")
    r = requests.get(url, headers=HEADERS, timeout=120)
    r.raise_for_status()
    if not r.content.startswith(b"SIMPLE"):
        raise RuntimeError("SAS did not return a FITS file")
    p.write_bytes(r.content)
    return p


def spec_neighbours(radius_deg: float = 0.6, dv_kms: float = 2000.0, refresh: bool = False) -> pd.DataFrame:
    """SDSS spectroscopic neighbours near the target and within +-dv_kms of its redshift."""
    import numpy as np
    t = TARGET
    dz = dv_kms / 299792.458 * (1 + t["z"])
    dra = radius_deg / np.cos(np.radians(t["dec"]))
    q = (
        "SELECT s.specObjID, s.ra, s.dec, s.z, s.class, s.subClass, "
        "p.modelMag_r, p.modelMag_g, p.petroR50_r "
        "FROM SpecObj AS s JOIN PhotoObjAll AS p ON p.objID = s.bestObjID "
        f"WHERE s.ra BETWEEN {t['ra']-dra} AND {t['ra']+dra} "
        f"AND s.dec BETWEEN {t['dec']-radius_deg} AND {t['dec']+radius_deg} "
        f"AND s.z BETWEEN {t['z']-dz} AND {t['z']+dz} AND s.sciencePrimary = 1"
    )
    return sql(q, "target_spec_neighbours", refresh)


# ---------------------------------------------------------------- controls
_CONTROL_FILTER = (
    "s.class = 'GALAXY' AND s.zWarning = 0 AND s.sciencePrimary = 1 AND i.reliable = 1 "
)
_CONTROL_FROM = (
    "FROM SpecObj AS s JOIN galSpecInfo AS i ON s.specObjID = i.specObjID "
    "JOIN galSpecExtra AS e ON s.specObjID = e.specObjID "
    "JOIN galSpecLine AS l ON s.specObjID = l.specObjID "
)


def drop_broken_fluxes(df: pd.DataFrame) -> pd.DataFrame:
    """Removes rows whose line fluxes are physically impossible (see query_data.MAX_LINE_FLUX)."""
    flux = [c for c in df.columns if c.endswith("_flux")]
    return df[~(df[flux].abs() >= MAX_LINE_FLUX).any(axis=1)].reset_index(drop=True)


def mzr_control(refresh: bool = False) -> pd.DataFrame:
    """
    Star-forming galaxies with MPA-JHU stellar mass and gas-phase O/H.
    Two pieces: a general random draw and a dedicated low-mass slice (otherwise
    the dwarf regime is nearly empty in a random draw).
    """
    cols = ("s.specObjID, s.z, e.lgm_tot_p50, e.oh_p16, e.oh_p50, e.oh_p84, "
            "e.sfr_tot_p50, e.specsfr_tot_p50, l.h_alpha_eqw, l.h_alpha_flux, l.h_beta_flux, "
            "l.nii_6584_flux, l.oiii_5007_flux, l.oii_3726_flux, l.oii_3729_flux")
    common = (f"WHERE {_CONTROL_FILTER} AND e.bptclass = 1 AND e.oh_p50 > 0 "
              "AND e.lgm_tot_p50 > 0 AND s.z BETWEEN 0.01 AND 0.12 ")
    general = sql(f"SELECT TOP 30000 {cols} {_CONTROL_FROM} {common} ORDER BY ABS(CHECKSUM(s.specObjID))",
                  "control_mzr_general", refresh)
    low = sql(f"SELECT TOP 6000 {cols} {_CONTROL_FROM} {common} AND e.lgm_tot_p50 BETWEEN 7.3 AND 8.9 "
              "ORDER BY ABS(CHECKSUM(s.specObjID))", "control_mzr_lowmass", refresh)
    df = pd.concat([general.assign(slice="general"), low.assign(slice="lowmass")])
    return drop_broken_fluxes(df.drop_duplicates("specObjID"))


def te_control(refresh: bool = False) -> pd.DataFrame:
    """
    Star-forming galaxies with a detected [O III] 4363 line (formal S/N >= 5):
    the control set on which the direct-Te code is validated and the target is compared.
    Note: MPA-JHU gives no recommended error rescaling for 4363, so S/N here is formal.
    """
    cols = ("s.specObjID, s.z, i.e_bv_sfd, e.lgm_tot_p50, e.oh_p50, e.sfr_tot_p50, "
            "l.oii_3726_flux, l.oii_3726_flux_err, l.oii_3729_flux, l.oii_3729_flux_err, "
            "l.h_beta_flux, l.h_beta_flux_err, l.h_alpha_flux, l.h_alpha_flux_err, "
            "l.h_gamma_flux, l.h_gamma_flux_err, "
            "l.oiii_4363_flux, l.oiii_4363_flux_err, l.oiii_4959_flux, l.oiii_5007_flux, "
            "l.oiii_5007_flux_err, l.nii_6584_flux, l.nii_6584_flux_err, "
            "l.sii_6717_flux, l.sii_6731_flux, l.h_alpha_eqw")
    where = (f"WHERE {_CONTROL_FILTER} AND e.bptclass = 1 AND s.z BETWEEN 0.03 AND 0.30 "
             "AND l.oiii_4363_flux > 0 AND l.oiii_4363_flux_err > 0 "
             "AND l.oiii_4363_flux / l.oiii_4363_flux_err >= 5 "
             "AND l.h_beta_flux_err > 0 AND l.h_beta_flux / l.h_beta_flux_err >= 10 "
             "AND l.h_alpha_flux_err > 0 AND l.oii_3726_flux > 0 AND l.oii_3729_flux > 0 "
             "AND l.oiii_5007_flux > 0 AND l.oiii_4959_flux > 0 AND l.nii_6584_flux > 0 "
             "AND l.nii_6584_flux_err > 0 AND l.h_gamma_flux > 0")
    return drop_broken_fluxes(sql(f"SELECT TOP 8000 {cols} {_CONTROL_FROM} {where} ORDER BY ABS(CHECKSUM(s.specObjID))",
                                  "control_te", refresh))


# ---------------------------------------------------------------- VizieR
def vizier(source: str, name: str, ra=None, dec=None, radius_arcsec=None, where: str = "",
           cols: str = "*", max_rows: int = 20, refresh: bool = False) -> pd.DataFrame:
    """Query one VizieR table through the ASU TSV interface (Harvard mirror). Empty frame if no rows."""
    p = _path(f"{name}.csv")
    if p.exists() and not refresh:
        try:
            return pd.read_csv(p)
        except pd.errors.EmptyDataError:
            return pd.DataFrame()
    params = {"-source": source, "-out.max": max_rows, "-out": cols, "-oc.form": "d"}
    if ra is not None:
        params["-c"] = f"{ra:.6f} {dec:+.6f}"
        if radius_arcsec is not None:
            params["-c.rs"] = radius_arcsec
    q = "&".join(f"{k}={requests.utils.quote(str(v))}" for k, v in params.items())
    r = requests.get(f"{VIZIER_ASU}?{q}" + (f"&{where}" if where else ""), headers=HEADERS, timeout=90)
    r.raise_for_status()
    df = _parse_asu(r.text)
    df.to_csv(p, index=False)
    return df


def _parse_asu(text: str) -> pd.DataFrame:
    """Parse a VizieR ASU TSV answer (header, units, dashes, rows) into a DataFrame; empty if no rows."""
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.startswith("#")]
    if len(lines) < 4:
        return pd.DataFrame()
    header = [h.strip() for h in lines[0].split("\t")]
    rows = [[c.strip() for c in ln.split("\t")] for ln in lines[3:]]
    df = pd.DataFrame(rows, columns=header).replace("", pd.NA)
    for c in df.columns:
        conv = pd.to_numeric(df[c], errors="coerce")
        if conv.notna().sum() == df[c].notna().sum():
            df[c] = conv
    return df


def alfalfa(refresh: bool = False):
    """ALFALFA (Haynes+18) row for AGC 227547, and every ALFALFA source within 10 arcmin."""
    t = TARGET
    row = vizier("J/ApJ/861/49/table2", "alfalfa_target", where=f"AGC={t['agc']}", refresh=refresh)
    near = vizier("J/ApJ/861/49/table2", "alfalfa_within_10arcmin", ra=t["ra"], dec=t["dec"],
                  radius_arcsec=600, cols="AGC,Name,RAJ2000,DEJ2000,RAO,DEO,Vhel,W50,HIflux,SNR,Dist,logMHI,HI",
                  max_rows=50, refresh=refresh)
    return row, near


HI_BOX = {"ra_min": 175.0, "ra_max": 210.0, "dec_min": 20.0, "dec_max": 40.0}


def hi_control(refresh: bool = False):
    """
    H I control sample for the gas-fraction test: every ALFALFA source in a sky box around
    the target, plus MPA-JHU stellar masses of SDSS galaxies in the same box. The notebook
    matches them on the ALFALFA optical-counterpart position, so the control has the same
    ALFALFA depth and the same SDSS mass estimator as the target.
    """
    b = HI_BOX
    ra_c, dec_c = (b["ra_min"] + b["ra_max"]) / 2, (b["dec_min"] + b["dec_max"]) / 2
    w, h = b["ra_max"] - b["ra_min"], b["dec_max"] - b["dec_min"]
    # ASU box search is in the tangent plane; widen a little and clip in the notebook
    hi = vizier("J/ApJ/861/49/table2", "alfalfa_box", ra=ra_c, dec=dec_c, radius_arcsec=None,
                where=f"-c.bd={w:.1f}x{h:.1f}",
                cols="AGC,RAO,DEO,Vhel,W50,HIflux,SNR,Dist,logMHI,e_logMHI,HI",
                max_rows=20000, refresh=refresh)
    sdss = sql(
        "SELECT s.specObjID, s.ra, s.dec, s.z, e.lgm_tot_p50, e.bptclass, e.sfr_tot_p50 "
        "FROM SpecObj AS s JOIN galSpecInfo AS i ON s.specObjID = i.specObjID "
        "JOIN galSpecExtra AS e ON s.specObjID = e.specObjID "
        f"WHERE s.class = 'GALAXY' AND s.zWarning = 0 AND s.sciencePrimary = 1 AND i.reliable = 1 "
        f"AND s.z BETWEEN 0.001 AND 0.06 AND e.lgm_tot_p50 > 0 "
        f"AND s.ra BETWEEN {b['ra_min']} AND {b['ra_max']} AND s.dec BETWEEN {b['dec_min']} AND {b['dec_max']}",
        "sdss_masses_hi_box", refresh)
    return hi, sdss


def allwise(refresh: bool = False) -> pd.DataFrame:
    t = TARGET
    return vizier("II/328/allwise", "allwise", ra=t["ra"], dec=t["dec"], radius_arcsec=6,
                  cols="AllWISE,RAJ2000,DEJ2000,W1mag,e_W1mag,W2mag,e_W2mag,W3mag,e_W3mag,W4mag,e_W4mag,ccf,ext",
                  refresh=refresh)


def galex(refresh: bool = False) -> pd.DataFrame:
    t = TARGET
    return vizier("II/335/galex_ais", "galex_ais", ra=t["ra"], dec=t["dec"], radius_arcsec=15,
                  cols="Name,RAJ2000,DEJ2000,FUVmag,e_FUVmag,NUVmag,e_NUVmag,Nafl,Nexf", refresh=refresh)


# ---------------------------------------------------------------- images
def legacy_cutout(name: str, pixscale: float, size: int, refresh: bool = False) -> Path:
    t = TARGET
    p = _path(f"{name}.jpg")
    if p.exists() and not refresh:
        return p
    r = requests.get("https://www.legacysurvey.org/viewer/jpeg-cutout",
                     params={"ra": t["ra"], "dec": t["dec"], "layer": "ls-dr10",
                             "pixscale": pixscale, "size": size},
                     headers=HEADERS, timeout=90)
    r.raise_for_status()
    p.write_bytes(r.content)
    return p


# ---------------------------------------------------------------- literature
def simbad_references(bibcodes, refresh: bool = False) -> pd.DataFrame:
    """Titles / years / DOIs for the bibcodes SIMBAD lists for the object."""
    p = _path("simbad_references.csv")
    if p.exists() and not refresh:
        return pd.read_csv(p)
    import pyvo
    quoted = ",".join("'" + b.replace("'", "''") + "'" for b in bibcodes)
    svc = pyvo.dal.TAPService(SIMBAD_TAP)
    res = svc.search(f'SELECT bibcode, title, "year", journal, doi FROM ref WHERE bibcode IN ({quoted})')
    df = res.to_table().to_pandas()
    df.to_csv(p, index=False)
    return df


def crossref_lookup(queries: dict, refresh: bool = False, name: str = "crossref_lookup") -> pd.DataFrame:
    """
    For each {key: free-text citation} return Crossref's best match (title, first author,
    year, DOI). The caller must read the result and confirm it is the intended paper;
    this is a lookup, not a verification by itself. `name` is the cache file, so a second
    notebook can look up its own references without overwriting the first one's.
    """
    p = _path(f"{name}.csv")
    if p.exists() and not refresh:
        return pd.read_csv(p)
    rows = []
    for key, text in queries.items():
        for attempt in range(5):
            r = requests.get("https://api.crossref.org/works",
                             params={"query.bibliographic": text, "rows": 1,
                                     "select": "title,author,issued,DOI,container-title"},
                             headers=HEADERS, timeout=60)
            if r.status_code != 429:
                break
            time.sleep(float(r.headers.get("Retry-After", 5)) + 2 * attempt)
        r.raise_for_status()
        items = r.json()["message"]["items"]
        if not items:
            rows.append({"key": key, "query": text})
            continue
        it = items[0]

        def clean(s):  # Crossref titles can carry HTML tags and entities
            return re.sub(r"\s+", " ", html.unescape(re.sub(r"<[^>]+>", "", s))).strip()

        rows.append({
            "key": key, "query": text,
            "title": clean((it.get("title") or [""])[0]),
            "first_author": (it.get("author") or [{}])[0].get("family", ""),
            "year": (it.get("issued", {}).get("date-parts") or [[None]])[0][0],
            "journal": clean((it.get("container-title") or [""])[0]),
            "doi": it.get("DOI", ""),
        })
        time.sleep(1.5)
    df = pd.DataFrame(rows)
    df.to_csv(p, index=False)
    return df


# ---------------------------------------------------------------- newer archives
LOTSS_DR2 = "J/A+A/659/A1"  # LoTSS DR2 source catalogue (Shimwell+22), 144 MHz, 6 arcsec beam
EUCLID_TAP = "https://eas.esac.esa.int/tap-server/tap"
GAIA_TAP = "https://gea.esac.esa.int/tap-server/tap"
ESO_TAP = "https://archive.eso.org/tap_obs"
DATALAB_TAP = "https://datalab.noirlab.edu/tap"


def lotss_target(refresh: bool = False) -> pd.DataFrame:
    """LoTSS DR2 sources within 60 arcsec of the target, all columns (nearest first)."""
    t = TARGET
    return vizier(LOTSS_DR2, "lotss_dr2_target", ra=t["ra"], dec=t["dec"], radius_arcsec=60,
                  cols="**", max_rows=20, refresh=refresh)


def lotss_controls(controls: pd.DataFrame, radius_arcsec: float = 180.0, pause: float = 1.0,
                   refresh: bool = False) -> pd.DataFrame:
    """
    One LoTSS DR2 cone per control galaxy (needs specObjID, ra, dec). Returns one row per control:
    n_cone = LoTSS sources inside the cone (0 means the position is not covered, so a non-detection
    there is not an upper limit), rms_med (median island rms of the sources in the cone, mJy/beam,
    a local noise estimate), r_nearest, and the nearest source's fluxes. The cache is resumable:
    controls already present are skipped, so changing the columns needs refresh=True.
    """
    p = _path("lotss_controls.csv")
    done = pd.read_csv(p) if (p.exists() and not refresh) else pd.DataFrame()
    todo = controls[~controls.specObjID.isin(done.specObjID)] if len(done) else controls
    rows = []
    for _, c in todo.iterrows():
        params = {"-source": LOTSS_DR2, "-out.max": 50, "-out": "Source,Speak,e_Speak,SpeakTot,e_SpeakTot,Islrms,SCode,Maj,Min",
                  "-oc.form": "d", "-c": f"{c.ra:.6f} {c.dec:+.6f}", "-c.rs": radius_arcsec, "-out.add": "_r", "-sort": "_r"}
        for attempt in range(3):
            try:
                r = requests.get(VIZIER_ASU, params=params, headers=HEADERS, timeout=90)
                r.raise_for_status()
                break
            except requests.RequestException:
                time.sleep(5 * (attempt + 1))
        else:
            continue  # leave it out of the cache so a re-run retries it
        df = _parse_asu(r.text)
        row = {"specObjID": int(c.specObjID), "n_cone": len(df)}
        if len(df):
            row["rms_med"] = float(df["Islrms"].median())  # local noise level, for per-control upper limits
            n = df.iloc[0]
            row.update(r_nearest=n["_r"], Speak=n["Speak"], e_Speak=n["e_Speak"], Stot=n["SpeakTot"],
                       e_Stot=n["e_SpeakTot"], Islrms=n["Islrms"], SCode=n["SCode"])
        rows.append(row)
        time.sleep(pause)
    out = pd.concat([done, pd.DataFrame(rows)], ignore_index=True) if rows else done
    out.to_csv(p, index=False)
    return out


def _tap(url: str, query: str, timeout: int = 120) -> pd.DataFrame:
    r = requests.post(url + "/sync", data={"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": query},
                      headers=HEADERS, timeout=timeout)
    r.raise_for_status()
    return pd.read_csv(io.StringIO(r.text))


def gaia_target(radius_arcsec: float = 5.0, refresh: bool = False) -> pd.DataFrame:
    """
    Gaia DR3 and DR4 sources within radius_arcsec of the target, one row each, with a `release`
    column. Astrometric errors are in mas. `astrometric_params` 3 means a position-only (2-parameter)
    solution, so parallax and proper motion are empty.
    """
    p = _path("gaia_target.csv")
    if p.exists() and not refresh:
        return pd.read_csv(p)
    t = TARGET
    where = (f"1=CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {t['ra']}, {t['dec']}, {radius_arcsec / 3600}))")
    common = ("source_id, ra, dec, ra_error, dec_error, parallax, pmra, phot_g_mean_mag, phot_bp_mean_mag, "
              "phot_rp_mean_mag, classprob_dsc_combmod_star AS p_star, classprob_dsc_combmod_galaxy AS p_galaxy, ref_epoch")
    parts = []
    for rel, table, params in [("DR3", "gaiadr3.gaia_source", "astrometric_params_solved"),
                               ("DR4", "gaiadr4.gaia_source", "astrometric_params")]:
        df = _tap(GAIA_TAP, f"SELECT {common}, {params} AS astrometric_params FROM {table} WHERE {where}", timeout=180)
        df.insert(0, "release", rel)
        parts.append(df)
    out = pd.concat(parts, ignore_index=True)
    out.to_csv(p, index=False)
    return out


def new_data_coverage(refresh: bool = False) -> pd.DataFrame:
    """
    Does each newer archive hold anything at the target? One row per probe, with the result written
    as it was found, so the table records absences (no coverage / no source) as well as hits.
    Positions are in the same box/cone style the archives accept; a probe that fails is recorded as
    'unreachable' rather than as an absence.
    """
    p = _path("new_data_coverage.csv")
    if p.exists() and not refresh:
        return pd.read_csv(p)
    t = TARGET
    ra, dec = t["ra"], t["dec"]
    cosd = 0.8197  # cos(35.1 deg)

    def cone(rcol, dcol, r_deg):
        return f"1=CONTAINS(POINT('ICRS', {rcol}, {dcol}), CIRCLE('ICRS', {ra}, {dec}, {r_deg}))"

    def box(rcol, dcol, d):
        return f"{rcol} BETWEEN {ra - d / cosd} AND {ra + d / cosd} AND {dcol} BETWEEN {dec - d} AND {dec + d}"

    rows = []

    def probe(facility, dataset, fn, note):
        try:
            res = fn()
        except Exception as e:  # noqa: BLE001  record, never hide
            res = ("unreachable", f"{type(e).__name__}: {str(e)[:120]}")
        rows.append({"facility": facility, "dataset": dataset, "result": res[0], "detail": res[1], "note": note})

    def euclid(table, r):
        n = len(_tap(EUCLID_TAP, f"SELECT TOP 5 object_id FROM {table} WHERE {cone('right_ascension', 'declination', r)}"))
        return ("source found", f"{n} source(s)") if n else ("no source", f"none within {r * 3600:.0f} arcsec")

    def euclid_footprint():
        d = _tap(EUCLID_TAP, f"SELECT TOP 1 tile_index, ra, dec, DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra}, {dec})) "
                             f"AS d_deg FROM dr1.mosaic_product ORDER BY d_deg")
        return ("outside footprint", f"nearest DR1 mosaic tile centre is {d.d_deg.iloc[0]:.1f} deg away")

    def gaia(table):
        d = _tap(GAIA_TAP, f"SELECT TOP 5 source_id, phot_g_mean_mag FROM {table} WHERE {cone('ra', 'dec', 5 / 3600)}")
        return (("source found", "; ".join(f"G={g:.2f}" for g in d.phot_g_mean_mag)) if len(d) else ("no source", "none within 5 arcsec"))

    def eso():
        d = _tap(ESO_TAP, f"SELECT TOP 10 dp_id, instrument FROM dbo.raw WHERE {box('ra', 'dec', 0.05)}", timeout=90)
        return ("observed", f"{len(d)} raw frames") if len(d) else ("not observed", "no raw frames within 3 arcmin")

    def desi():
        near = _tap(DATALAB_TAP, f"SELECT targetid, z FROM desi_dr1.zpix WHERE {box('mean_fiber_ra', 'mean_fiber_dec', 10 / 3600)}")
        wide = _tap(DATALAB_TAP, f"SELECT TOP 100 targetid FROM desi_dr1.zpix WHERE {box('mean_fiber_ra', 'mean_fiber_dec', 0.05)}")
        if len(near):
            return ("observed", f"z = {', '.join(f'{z:.4f}' for z in near.z)}")
        return ("field covered, target not observed", f"{len(wide)} DESI DR1 spectra within 3 arcmin, none within 10 arcsec")

    def asu_cone(source, r_arcsec):
        d = vizier(source, "_probe_tmp", ra=ra, dec=dec, radius_arcsec=r_arcsec, cols="**", max_rows=5, refresh=True)
        _path("_probe_tmp.csv").unlink(missing_ok=True)
        return ("source found", f"{len(d)} source(s), nearest {d['_r'].iloc[0]:.2f} arcsec") if len(d) else ("no source", f"none within {r_arcsec} arcsec")

    probe("ESA Euclid", "Q1 MER catalogue", lambda: euclid("q1.mer_catalogue", 60 / 3600), "Quick release 1 (2025)")
    probe("ESA Euclid", "DR1 MER catalogue (wide survey)", lambda: euclid("dr1.mer_catalogue_wide_survey", 60 / 3600), "Cone search")
    probe("ESA Euclid", "DR1 footprint", euclid_footprint, "Distance from the target to the nearest DR1 mosaic tile")
    probe("ESA Gaia", "DR3 gaia_source", lambda: gaia("gaiadr3.gaia_source"), "Faint knots of the galaxy, not a star")
    probe("ESA Gaia", "DR4 gaia_source", lambda: gaia("gaiadr4.gaia_source"), "Faint knots of the galaxy, not a star")
    probe("ESO", "Raw archive (all instruments)", eso, "Any ESO frame within 3 arcmin")
    probe("DESI (US-led, European partners)", "DR1 zpix", desi, "Fibre spectra with redshifts")
    probe("LOFAR (ASTRON)", "LoTSS DR2 144 MHz", lambda: asu_cone(LOTSS_DR2, 5), "Radio continuum, 6 arcsec beam")
    probe("eROSITA (German half)", "eRASS1 main catalogue", lambda: asu_cone("J/A+A/682/A34", 60), "Empty may mean no detection or no coverage")
    probe("XMM-Newton", "4XMM-DR13", lambda: asu_cone("IX/69", 60), "Empty may mean no detection or no coverage")
    out = pd.DataFrame(rows)
    out.to_csv(p, index=False)
    return out


# ---------------------------------------------------------------- TON 618 in context
TON618 = {"name": "TON 618", "specObjID": 7294820502169999360, "plate": 6479, "mjd": 56364, "fiberID": 418,
          "ra": 187.10404, "dec": 31.477126, "z_sdss": 2.201275}
DR14Q_PROPS = "J/ApJS/249/17"  # Rakshit+20, spectral properties of SDSS DR14 quasars


def sample_extras(spec_ids, batch: int = 250, refresh: bool = False) -> pd.DataFrame:
    """MPA-JHU mass, SFR, specific SFR and O/H for a list of specObjIDs (batched IN queries, cached)."""
    p = _path("sample_extras.csv")
    if p.exists() and not refresh:
        return pd.read_csv(p)
    ids = [int(i) for i in spec_ids]
    parts = []
    for i in range(0, len(ids), batch):
        q = ("SELECT specObjID, lgm_tot_p50, sfr_tot_p50, specsfr_tot_p50, oh_p50 FROM galSpecExtra "
             f"WHERE specObjID IN ({','.join(map(str, ids[i:i + batch]))})")
        r = requests.get(SKYSERVER_SQL, params={"format": "csv", "cmd": q}, headers=HEADERS, timeout=180)
        r.raise_for_status()
        if "specObjID" not in r.text[:200]:
            raise RuntimeError(f"SkyServer rejected batch {i // batch}: {r.text[:200]}")
        parts.append(pd.read_csv(io.StringIO(r.text), comment="#"))
        time.sleep(1.1)  # SkyServer limits anonymous queries to about one per second
    out = pd.concat(parts, ignore_index=True)
    out.to_csv(p, index=False)
    return out


def ton618_catalogue(refresh: bool = False) -> pd.DataFrame:
    """The DR14Q spectral-properties row for TON 618 (all columns)."""
    return vizier(DR14Q_PROPS, "ton618_dr14q", ra=TON618["ra"], dec=TON618["dec"], radius_arcsec=5,
                  cols="**", max_rows=3, refresh=refresh)


def quasar_population(refresh: bool = False) -> pd.DataFrame:
    """Every DR14Q quasar at z = 2.1 to 2.3: redshift, luminosities, black hole mass and quality flags."""
    return vizier(DR14Q_PROPS, "quasars_z21_23", where="z=2.1..2.3",
                  cols="z,logL1350,logL3000,q_logL3000,logLbol,q_logLbol,logMBH,q_logMBH",
                  max_rows=300000, refresh=refresh)


def ton618_specobj(refresh: bool = False) -> pd.DataFrame:
    """SDSS SpecObj row for TON 618: redshift, class and the wavelength range the spectrum covers."""
    return sql("SELECT specObjID, plate, mjd, fiberID, class, subClass, z, zErr, waveMin, waveMax, snMedian "
               f"FROM SpecObj WHERE specObjID={TON618['specObjID']}", "ton618_specobj", refresh)


def fetch_all(refresh: bool = False) -> None:
    """Populate the whole cache (used once; the notebook only reads)."""
    target_tables(refresh)
    spectrum_path(refresh)
    spec_neighbours(refresh=refresh)
    mzr_control(refresh)
    te_control(refresh)
    alfalfa(refresh)
    hi_control(refresh)
    allwise(refresh)
    galex(refresh)
    legacy_cutout("legacy_120arcsec", 0.4, 300, refresh)
    legacy_cutout("legacy_8arcmin", 1.2, 400, refresh)


if __name__ == "__main__":
    fetch_all()
    print("cache:", sorted(p.name for p in CACHE.iterdir()))
