#!/usr/bin/env python
"""
Read-only check: why are BOK r-band galaxy cores blank?

For each galaxy it reports
  1. the coadd flux and weight at the galaxy center, and
  2. for every input exposure, the data-quality (ood) codes near the center,
     and whether the flagged pixels look truly saturated.

It opens files read-only and writes a text report (--out) and a one-line-per-galaxy
table with the same name ending in .csv.

USAGE (on draco):
  python ~/github/HalphaImaging/python3/BOK_check_blank_cores.py \
      --galaxies ~/github/HalphaImaging/docs/bok_blank_core_positions.csv \
      --indir /data-pool/Halpha/processed/BOK2021-22 \
      --coadddir /data-pool/Halpha/coadds-v20260330 --only VFID2648

Community Pipeline ood codes (integer codes, as used by legacypipe for 90prime):
  1 bad  2 no value  3 saturated  4 bleed  5 cosmic ray  6 low weight
  7 difference from the other exposures  8 long streak
"""
import argparse, csv, glob, os
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
import warnings
warnings.filterwarnings("ignore")

NAMES = {1: "bad", 2: "no value", 3: "saturated", 4: "bleed", 5: "cosmic ray",
         6: "low weight", 7: "difference", 8: "streak"}


def read_heads(fname):
    """Split a scamp .head file into one Header per CCD (None if missing)."""
    if not os.path.exists(fname):
        return None
    out, cards = [], []
    for line in open(fname, errors="ignore"):
        if line.strip() == "END":
            out.append(fits.Header.fromstring("\n".join(cards), sep="\n"))
            cards = []
        elif line.strip():
            cards.append(line.rstrip("\n"))
    return out


def ccd_wcs(hdr, head):
    if head is None:
        return WCS(hdr)
    h = fits.Header()
    h["NAXIS"], h["NAXIS1"], h["NAXIS2"] = 2, hdr["NAXIS1"], hdr["NAXIS2"]
    for c in head.cards:
        if c.keyword not in ("COMMENT", "HISTORY", ""):
            h[c.keyword] = c.value
    if any(k.startswith("PV") for k in h):   # scamp writes TAN + PV terms, which is really TPV
        for k in ("CTYPE1", "CTYPE2"):
            h[k] = h[k].replace("TAN", "TPV")
    return WCS(h)


def check_exposure(zname, indir, ra, dec, half):
    """Return a dict describing one exposure, or None if the galaxy is off it."""
    ooi = zname[2:] if zname.startswith("zm") else zname
    def path(n):
        # on draco the ksb science images were moved to ksb_images/
        for d in (indir, os.path.join(indir, "ksb_images")):
            if os.path.exists(os.path.join(d, n)):
                return os.path.join(d, n)
        return os.path.join(indir, n)

    heads = read_heads(path(zname.replace(".fits", ".head")))
    with fits.open(path(ooi)) as im, fits.open(path(ooi.replace("ooi", "ood"))) as dq:
        units = im[1].header.get("BUNIT", im[0].header.get("BUNIT", "?"))
        expt = im[0].header.get("EXPTIME", np.nan)
        for i in range(1, len(im)):
            hdr = im[i].header
            w = ccd_wcs(hdr, heads[i - 1] if heads and len(heads) >= i else None)
            x, y = w.all_world2pix(ra, dec, 0)
            if not (half < x < hdr["NAXIS1"] - half and half < y < hdr["NAXIS2"] - half):
                continue
            xi, yi = int(round(float(x))), int(round(float(y)))
            sl = (slice(yi - half, yi + half + 1), slice(xi - half, xi + half + 1))
            d = np.array(im[i].data[sl], float)
            q = np.array(dq[i].data[sl], int)
            codes = {int(c): int((q == c).sum()) for c in np.unique(q) if c > 0}
            f = q > 0
            res = dict(file=ooi, ccd=i, exptime=expt, units=units, wcs="scamp" if heads else "original",
                       codes=codes, peak=np.nanmax(d),
                       sat_hdr=hdr.get("SATURATE", im[0].header.get("SATURATE", "none")),
                       peak_unflagged=np.nanmax(d[~f]) if (~f).any() else np.nan)
            # a truly saturated core is flat: many pixels within 3% of the peak
            res["nflat"] = int((d > 0.97 * np.nanmax(d)).sum())
            res["nzero"] = int((d[f] == 0).sum()) if f.any() else 0
            return res
    return None


def main():
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--galaxies", required=True)
    p.add_argument("--indir", required=True, help="directory with ksb*ood*, zmksb*.head and the VFIDxxxx_r lists (ksb*ooi* may be in ksb_images/)")
    p.add_argument("--coadddir", required=True)
    p.add_argument("--only", default=None, help="one VFID, e.g. VFID2648")
    p.add_argument("--half", type=int, default=15, help="half width of the box in pixels")
    p.add_argument("--out", default="blank_core_check.txt")
    a = p.parse_args()
    lines, summary = [], []

    def say(s=""):
        print(s)
        lines.append(s)

    for g in csv.DictReader(open(a.galaxies)):
        if a.only and g["VFID"] != a.only:
            continue
        ra, dec = float(g["RA"]), float(g["DEC"])
        date, pointing = g["DATE"], g["POINTING"]
        say(f"\n=== {g['TAG']}")
        row = dict(TAG=g['TAG'], ZERO_WEIGHT_PIX="", NEAREST_PIX="", N_EXP=0, N_EXP_SATURATED=0)
        summary.append(row)
        found = sorted(glob.glob(os.path.join(a.coadddir, f"VF-*-BOK-{date}-{pointing}-r.fits")))
        if not found:
            say(f"  coadd not found in {a.coadddir}")
        for c in found:
            with fits.open(c) as h, fits.open(c.replace(".fits", ".weight.fits")) as hw:
                x, y = WCS(h[0].header).all_world2pix(ra, dec, 0)
                x, y, b = int(round(float(x))), int(round(float(y))), a.half
                sl = (slice(max(0, y - b), y + b + 1), slice(max(0, x - b), x + b + 1))
                d, w = np.array(h[0].data[sl]), np.array(hw[0].data[sl])
                bad = w <= 0
                yy, xx = np.indices(w.shape)
                row["ZERO_WEIGHT_PIX"] = int(bad.sum())
                if bad.any():   # distance from the galaxy center to the nearest zero-weight pixel
                    row["NEAREST_PIX"] = round(float(np.hypot(xx - min(x, b), yy - min(y, b))[bad].min()), 1)
                say(f"  coadd {os.path.basename(c)}")
                say(f"    zero-weight pixels near center: {bad.sum()};  of these, flux exactly 0: {(d[bad] == 0).sum()}")
                if bad.any():
                    say(f"    coadd flux in those pixels: median {np.median(d[bad]):.3g}, max {d[bad].max():.3g}")
                if (~bad).any():
                    say(f"    brightest pixel with valid weight: {d[~bad].max():.4g}")
        lst = os.path.join(a.indir, f"{pointing}_r")
        if not os.path.exists(lst):
            say(f"  input list not found: {lst}")
            continue
        for zname in [l.strip() for l in open(lst) if l.strip()]:
            try:
                r = check_exposure(zname, a.indir, ra, dec, a.half)
            except Exception as e:
                say(f"  {zname}: could not check ({type(e).__name__}: {e})")
                continue
            if r is None:
                say(f"  {zname}: galaxy not on this exposure")
                continue
            row["N_EXP"] += 1
            row["N_EXP_SATURATED"] += int(3 in r["codes"])
            codes = ", ".join(f"{k} ({NAMES.get(k, '?')}) x{v}" for k, v in r["codes"].items()) or "none"
            say(f"  {r['file']} ccd{r['ccd']} {r['exptime']}s [{r['units']}] wcs={r['wcs']} SATURATE={r['sat_hdr']}")
            say(f"    flags: {codes}")
            say(f"    peak {r['peak']:.5g}; brightest unflagged {r['peak_unflagged']:.5g}; "
                f"pixels within 3% of peak: {r['nflat']}; flagged pixels already 0: {r['nzero']}")
    with open(a.out, "w") as f:
        f.write("\n".join(lines) + "\n")
    table = os.path.splitext(a.out)[0] + ".csv"
    if summary:
        with open(table, "w", newline="") as f:
            cw = csv.DictWriter(f, summary[0].keys(), lineterminator="\n")
            cw.writeheader()
            cw.writerows(summary)
    print(f"\nSaved to {a.out} and {table}")


if __name__ == "__main__":
    main()
